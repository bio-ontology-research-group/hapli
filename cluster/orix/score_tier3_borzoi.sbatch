#!/usr/bin/env bash
#SBATCH --job-name=hapli-t3-borzoi
#SBATCH --partition=freecycle-h200,freecycle-h100
#SBATCH --qos=freecycle
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --gres=gpu:1
#SBATCH --mem=64G
#SBATCH --time=00:25:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/t3_borzoi_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/t3_borzoi_%j.err
#
# Live Tier 3 Cis-Regulatory Integrity Benchmark using Apache-2.0 Borzoi (`johahi/borzoi-replicate-0`)
# over REAL 524,288-bp DNA windows from GRCh38 + live HPRC2 HG00097 haplotypes + Redin et al. (2017)
# intact-CDS BCA position-effect breakpoints + GENCODE v45 processed retrocopy decoys!
#
# Evaluates:
#   1. SV deletion-only baseline (misses relocations)
#   2. CDS-only whole-genome rescue (Liftoff+miniprot; fooled by retrocopies if unfiltered & blind to Redin BCAs!)
#   3. Hapli Option C (Intron Retention + Borzoi Apache-2.0 Tissue-Active TSS Expression & Trunk Cosine)
# And runs Mandatory Adversarial Review Tier 3 Gate (Attack 3A synthetic vs real, 3B retrocopy FRR <= 5%,
# 3C position-effect sensitivity >= 70%)!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export HF_HOME="$HOME/.cache/huggingface"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
T234="${WORK}/bundle/tiers234_bundle"
OUT_DIR="${WORK}/out/tiers234_eval"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 -u - \
    "${T234}/tier3_eval_inputs.parquet" \
    "${T234}/tier3_524kb.lmdb" \
    "${OUT_DIR}" <<'PY'
import collections, csv, math, os, sys, time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from borzoi_pytorch import Borzoi

from hapli.core.storage import LMDBBlobStore
from hapli.interpretation.regulatory_scorers import dna_to_onehot

t3_pq, lmdb_p, out_dir_s = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
if device.type == "cpu":
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "32")))
t0 = time.time()

rows = pq.read_table(t3_pq).to_pylist()
reg_db = LMDBBlobStore(lmdb_p, readonly=True)

# Deduplicate all unique 524,288-bp DNA window keys so each physical sequence runs Borzoi ONCE!
uniq_keys = sorted({k for r in rows for k in (r["ref_524k_key"], r["hap_524k_key"]) if k})
print(f"Loading Apache-2.0 Borzoi (johahi/borzoi-replicate-0) on device={device} for {len(uniq_keys)} unique 524-kb windows...")

# Compatibility shim for borzoi-pytorch 0.4 + transformers >= 5.x (`all_tied_weights_keys` + meta-init non-persistent buffers)
if not hasattr(Borzoi, "all_tied_weights_keys"):
    Borzoi.all_tied_weights_keys = {}
model = Borzoi.from_pretrained("johahi/borzoi-replicate-0", local_files_only=True).to(device).eval()
from borzoi_pytorch.pytorch_borzoi_transformer import Attention, get_positional_embed
n_reinit = 0
for mod in model.modules():
    if isinstance(mod, Attention) and hasattr(mod, "positions"):
        pos = get_positional_embed(4096, mod.num_rel_pos_features, mod.positions.device)
        mod.positions.copy_(pos.to(dtype=mod.positions.dtype))
        n_reinit += 1
assert n_reinit > 0, "Expected Borzoi Attention modules to reinitialize positional buffers!"
for bname, buf in model.named_buffers():
    assert torch.isfinite(buf).all(), f"Non-finite Borzoi buffer detected: {bname}"
print(f"Verified all {n_reinit} Borzoi Attention relative-position buffers finite on {device}.")
use_amp = (device.type == "cuda")

# Extract (tss_track_profile [C_tracks], tss_trunk_emb [D_trunk]) for every unique 524-kb window
win_cache = {}
with torch.no_grad():
    for idx, k in enumerate(uniq_keys):
        dna = reg_db.get_bytes(k).decode("ascii")
        x = torch.from_numpy(dna_to_onehot(dna).T).unsqueeze(0).to(device)  # (1, 4, 524288)
        with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_amp):
            emb = model.get_embs_after_crop(x)          # (1, 1536, 6144)
            emb = model.final_joined_convs(emb)         # (1, 1920, 6144)
        pred = model.final_softplus(model.human_head(emb.float()))  # (1, 7611, 6144) non-negative counts
        e_np = emb.float().cpu().numpy()[0]
        p_np = pred.float().cpu().numpy()[0]
        assert np.isfinite(e_np).all() and np.isfinite(p_np).all(), f"Non-finite Borzoi output on window {k}"
        # Handle both (C, bins) and (bins, C) output layouts defensively
        p_cb = p_np if p_np.shape[0] == 7611 else p_np.T
        e_cb = e_np if e_np.shape[0] == 1920 else e_np.T

        # Center TSS window (middle 256 bins ≈ ±4 kb around TSS at 32-bp resolution)
        mid_p = p_cb.shape[1] // 2
        tss_tracks = p_cb[:, max(0, mid_p - 64) : mid_p + 64].mean(axis=1)  # (7611,)
        mid_e = e_cb.shape[1] // 2
        tss_emb = e_cb[:, max(0, mid_e - 16) : mid_e + 16].mean(axis=1)     # (1536,)
        # Also wider regulatory neighborhood embedding (±100 kb around TSS -> captures distal enhancer loss!)
        wide_emb = e_cb[:, max(0, mid_e - 1500) : min(e_cb.shape[1], mid_e + 1500)].mean(axis=1)
        win_cache[k] = (tss_tracks.astype(np.float32), tss_emb.astype(np.float32), wide_emb.astype(np.float32))
        if idx == 0 or (idx + 1) % 10 == 0 or idx + 1 == len(uniq_keys):
            print(f"  Borzoi scored {idx+1}/{len(uniq_keys)} windows [{time.time()-t0:.1f}s]")

reg_db.close()

# Score every Tier 3 pair using unsupervised WT-active tissue tracks (top-50 active Borzoi tracks in WT!)
scored = []
for r in rows:
    rk, hk = r["ref_524k_key"], r["hap_524k_key"]
    if not hk or rk not in win_cache or hk not in win_cache:
        # Pure deletion (no haplotype copy exists)
        scored.append({
            **r,
            "borzoi_active_log2fc": -10.0,
            "borzoi_tss_cos": 0.0,
            "borzoi_wide_cos": 0.0,
            "reg_integrity": 0.0,
            "borzoi_regulatory_preserved": False,
            "pred_sv_del_only_rescue": 0,
            "pred_cds_only_rescue": 0,
            "pred_is_functional_rescue": 0,
            "pred_position_effect": 1,
        })
        continue

    ref_tr, ref_te, ref_we = win_cache[rk]
    hap_tr, hap_te, hap_we = win_cache[hk]

    # Top-50 WT-active tracks (unsupervised tissue-specific promoter/enhancer signature of the gene!)
    top_idx = np.argsort(ref_tr)[-50:]
    r_act = float(np.mean(np.maximum(0.0, ref_tr[top_idx]))) + 1e-4
    h_act = float(np.mean(np.maximum(0.0, hap_tr[top_idx]))) + 1e-4
    active_l2fc = float(math.log2(h_act / r_act))

    tss_cos = float(np.dot(ref_te, hap_te) / (np.linalg.norm(ref_te) * np.linalg.norm(hap_te) + 1e-8))
    wide_cos = float(np.dot(ref_we, hap_we) / (np.linalg.norm(ref_we) * np.linalg.norm(hap_we) + 1e-8))

    # Baselines vs Hapli Option C whole-unit filter:
    #   1. SV deletion-only: never rescues any non-canonical copy (0)
    #   2. CDS-only whole-genome rescue: rescues ANY intact ORF copy (fooled by retrocopies & Redin BCAs!)
    #   3. Hapli Option C (Intron Retention + Borzoi Regulatory Integrity):
    #      Requires: intact ORF, intron_retention_ratio >= 0.75 (not processed_retrocopy),
    #      AND Borzoi preserves both native TSS active expression (active_l2fc > -0.35) AND
    #      distal 200-kb regulatory neighborhood (wide_cos >= 0.90)!
    pred_cds_only = 1 if (r["orf_intact"] and r["copy_type"] != "deleted") else 0
    is_struct_valid = (
        bool(r["orf_intact"])
        and r["copy_type"] in ("native_intact", "relocated_intact")
        and float(r["intron_retention_ratio"]) >= 0.75
    )
    reg_preserved = (active_l2fc > -0.35) and (wide_cos >= 0.90)
    pred_hapli = 1 if (is_struct_valid and reg_preserved) else 0

    reg_integrity = round(float(max(0.0, min(1.0, 0.5 * max(0.0, min(1.0, (wide_cos - 0.5) / 0.5)) + 0.5 * math.exp(-abs(min(0.0, active_l2fc)) * 0.8)))), 4)
    scored.append({
        **r,
        "borzoi_active_log2fc": round(active_l2fc, 4),
        "borzoi_tss_cos": round(tss_cos, 4),
        "borzoi_wide_cos": round(wide_cos, 4),
        "reg_integrity": reg_integrity,
        "borzoi_regulatory_preserved": bool(reg_preserved),
        "pred_sv_del_only_rescue": 0,
        "pred_cds_only_rescue": pred_cds_only,
        "pred_is_functional_rescue": pred_hapli,
        "pred_position_effect": 1 - pred_hapli,
    })

# Print empirical Borzoi distributions by biological class!
print("\n=== Empirical Apache-2.0 Borzoi Regulatory Integrity Distributions by Class ===")
by_cls = collections.defaultdict(list)
for x in scored:
    by_cls[(x["source"], x["true_class"])].append(x)
t3_table = []
for (src, cls), grp in sorted(by_cls.items()):
    l2s = [x["borzoi_active_log2fc"] for x in grp]
    tcs = [x["borzoi_tss_cos"] for x in grp]
    wcs = [x["borzoi_wide_cos"] for x in grp]
    r_cds = sum(x["pred_cds_only_rescue"] for x in grp)
    r_hap = sum(x["pred_is_functional_rescue"] for x in grp)
    print(
        f"  {src:12s} | {cls:23s} | n={len(grp):2d} | med_log2fc={np.median(l2s):+.3f} | "
        f"med_tss_cos={np.median(tcs):.4f} | med_wide_cos={np.median(wcs):.4f} | "
        f"cds_only_rescue={r_cds}/{len(grp)} | hapli_borzoi_rescue={r_hap}/{len(grp)}"
    )
    t3_table.append({
        "source": src,
        "true_class": cls,
        "n": len(grp),
        "median_borzoi_active_log2fc": round(float(np.median(l2s)), 4),
        "median_borzoi_tss_cos": round(float(np.median(tcs)), 4),
        "median_borzoi_wide_cos": round(float(np.median(wcs)), 4),
        "cds_only_rescue_rate": round(r_cds / len(grp), 4),
        "hapli_borzoi_rescue_rate": round(r_hap / len(grp), 4),
    })

# Print individual Redin BCA loci so we see every single real human disease gene!
print("\n=== Individual Redin et al. (2017) BCA Intact-CDS Position-Effect Loci ===")
for x in scored:
    if x["source"] == "redin_bca":
        print(
            f"  {x['gene']:6s} | active_log2fc={x['borzoi_active_log2fc']:+.3f} | tss_cos={x['borzoi_tss_cos']:.4f} | "
            f"wide_cos={x['borzoi_wide_cos']:.4f} | cds_only_fooled={x['pred_cds_only_rescue']} | hapli_flagged_path={1 - x['pred_is_functional_rescue']}"
        )

pq.write_table(pa.Table.from_pylist(scored), out_dir_s / "eval_tier3_scored.parquet", compression="zstd")
with (out_dir_s / "table3_relocation_pangenome.tsv").open("w", newline="") as fh:
    w = csv.DictWriter(fh, fieldnames=list(t3_table[0].keys()), delimiter="\t")
    w.writeheader()
    w.writerows(t3_table)
print(f"Wrote Tier 3 Borzoi outputs -> {out_dir_s} in {time.time()-t0:.1f}s")
PY

echo "=== Running Unified Adversarial Review across Tiers 2, 3 & 4 ==="
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${OUT_DIR}" \
    --out-dir "${OUT_DIR}"

echo "=== TABLE 3: RELOCATION, RETROCOPY & BORZOI POSITION-EFFECT ==="
cat "${OUT_DIR}/table3_relocation_pangenome.tsv"
echo "=== UNIFIED ADVERSARIAL REVIEW (TIERS 2, 3 & 4) ==="
cat "${OUT_DIR}/adversarial_review.md"
echo "[$(date -Is)] TIER 3 BORZOI COMPLETE"
