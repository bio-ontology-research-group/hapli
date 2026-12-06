#!/usr/bin/env bash
#SBATCH --job-name=hapli-t1-prosst
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_prosst_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_prosst_%j.err
#
# Tier 1 3D-Structural PLM Showdown: ProSST-2048 (3D-tokenized disentangled-attention PLM)
# Computes EXACT symmetric masked conditional epistasis (s_additive, s_joint, residual)
# conditioned on 3D quantized structure tokens (`bundle/tier1_prosst_tokens.json`) on ORIX H200:
#   - Tsuboyama Mega-scale stratified by official `mega_splits.pkl` (100% zero-shot!)
#   - Human ProteinGym multi-mutant assays (6 truly Tsuboyama-independent human functional DMS
#     assays + 17 Tsuboyama-overlap human assays tagged separately!)
#
# Zero CPU downloads or PDB quantization on GPU node (all pre-staged in `bundle/` & HF cache).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export HF_HOME="$HOME/.cache/huggingface"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/tier1_3d_showdown"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv

UTIL_CSV="${WORK}/logs/tier1_prosst_${SLURM_JOB_ID}_util.csv"
nvidia-smi --query-gpu=timestamp,index,utilization.gpu,memory.used --format=csv -l 5 > "${UTIL_CSV}" &
MON_PID=$!
trap 'kill ${MON_PID} 2>/dev/null || true' EXIT

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${BUNDLE}/tier1_prosst_tokens.json" \
    "${BUNDLE}/tsuboyama_pdbs.lmdb" \
    "${BUNDLE}/afdb_human_v4.lmdb" \
    "${BUNDLE}/mega_splits.pkl" \
    "${BUNDLE}/pg_human_uniprot.json" \
    "${OUT_DIR}/scores_prosst2048.parquet" <<'PY'
import collections, gzip, json, pickle, re, sys, time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from transformers import AutoModelForMaskedLM, AutoTokenizer

from hapli.core.storage import LMDBBlobStore
from hapli.interpretation.epistasis import classify_epistasis
from hapli.interpretation.structural_scorers import min_pairwise_cb_distance, parse_pdb_cb_coords

MUT_RE = re.compile(r"([A-Za-z])(\d+)([A-Za-z])")
t1_pq, tok_json, tsu_lmdb_p, afdb_lmdb_p, splits_pkl, pg_map_json, out_pq_s = sys.argv[1:8]
out_pq = Path(out_pq_s)

with open(splits_pkl, "rb") as fh:
    msplits = pickle.load(fh)
test_domains = set(msplits.get("test", []))
val_domains = set(msplits.get("val", []))

pg_uniprot_map = json.loads(Path(pg_map_json).read_text())
prosst_tokens = json.loads(Path(tok_json).read_text())
print(f"Loaded {len(prosst_tokens)} quantized ProSST-2048 structure sequences")

device = torch.device("cuda")
print("Loading AI4Protein/ProSST-2048 (local cache, bfloat16) onto H200...")
tokenizer = AutoTokenizer.from_pretrained("AI4Protein/ProSST-2048", trust_remote_code=True, local_files_only=True)
model = AutoModelForMaskedLM.from_pretrained(
    "AI4Protein/ProSST-2048", trust_remote_code=True, local_files_only=True
)
# CRITICAL FIX (transformers >= 5.x): ProSSTForMaskedLM declares list-style `_tied_weights_keys`
# from transformers 4.x, which transformers 5.x fails to tie automatically (leaving decoder random!).
model.cls.predictions.decoder.weight = model.prosst.embeddings.word_embeddings.weight
model = model.to(device=device, dtype=torch.bfloat16).eval()
assert (
    model.cls.predictions.decoder.weight.data_ptr()
    == model.prosst.embeddings.word_embeddings.weight.data_ptr()
), "FATAL: ProSST MLM decoder weight failed to tie to word_embeddings!"

# Startup sanity gate: verify tied ProSST-2048 achieves high WT residue recovery on a real protein!
with torch.no_grad():
    _k0 = sorted(prosst_tokens.keys())[0]
    _s0, _ss0 = prosst_tokens[_k0]["seq"], prosst_tokens[_k0]["sst"]
    _inp0 = tokenizer([_s0], return_tensors="pt").to(device)
    _ss_t0 = torch.tensor([[1] + [int(x) + 3 for x in _ss0] + [2]], dtype=torch.long, device=device)
    _lg0 = model(input_ids=_inp0["input_ids"], attention_mask=_inp0["attention_mask"], ss_input_ids=_ss_t0).logits
    _wt_acc = (_lg0[0, 1:-1].argmax(dim=-1) == _inp0["input_ids"][0, 1:-1]).float().mean().item()
    print(f"ProSST-2048 tied-weight sanity gate on {_k0} (L={len(_s0)}): WT recovery acc = {_wt_acc:.4f}")
    assert _wt_acc >= 0.50, f"FATAL: ProSST-2048 WT recovery acc too low ({_wt_acc:.4f})!"

vocab = tokenizer.get_vocab()
MASK_ID = int(tokenizer.mask_token_id)
CLS_ID = int(tokenizer.cls_token_id)
EOS_ID = int(tokenizer.eos_token_id)
AA_ID = {aa: int(vocab[aa]) for aa in "ACDEFGHIKLMNPQRSTVWY" if aa in vocab}
print(f"ProSST vocab ready: CLS={CLS_ID}, EOS={EOS_ID}, MASK={MASK_ID}, n_aa={len(AA_ID)}")


@torch.no_grad()
def _forward_masked_site_logprobs(
    base_ids: torch.Tensor,      # [L+2] long on GPU
    ss_ids: torch.Tensor,        # [L+2] long on GPU
    batch_rows: list[tuple[list[tuple[int, int]], int]],
    batch_size: int,
) -> np.ndarray:
    """Evaluate log_softmax at `mask_site` (0-based residue index) for a batch of masked inputs.

    Each entry in `batch_rows` is `(edits=[(pos0, aa_tok_id), ...], mask_pos0)`.
    Returns float32 array `[N, vocab_size]` of exact log-probabilities at the masked site!
    """
    n = len(batch_rows)
    if n == 0:
        return np.zeros((0, len(vocab)), dtype=np.float32)
    out = np.empty((n, len(vocab)), dtype=np.float32)
    seq_len = base_ids.size(0)
    attn_full = torch.ones((batch_size, seq_len), dtype=torch.long, device=device)
    ss_full = ss_ids.unsqueeze(0).expand(batch_size, seq_len)

    for start in range(0, n, batch_size):
        chunk = batch_rows[start : start + batch_size]
        bs = len(chunk)
        inp = base_ids.unsqueeze(0).repeat(bs, 1)
        mask_cols = torch.empty(bs, dtype=torch.long, device=device)
        for bi, (edits, mpos) in enumerate(chunk):
            for epos, tok in edits:
                inp[bi, epos + 1] = tok
            inp[bi, mpos + 1] = MASK_ID
            mask_cols[bi] = mpos + 1

        logits = model(
            input_ids=inp,
            attention_mask=attn_full[:bs],
            ss_input_ids=ss_full[:bs],
        ).logits  # [bs, L+2, V]
        row_idx = torch.arange(bs, device=device)
        site_logits = logits[row_idx, mask_cols, :].float()
        site_lp = torch.log_softmax(site_logits, dim=-1)
        out[start : start + bs] = site_lp.cpu().numpy()
    return out


def _score_protein_assay(
    seq: str,
    sst: list[int],
    cb_coords: dict[int, np.ndarray],
    rows: list[dict],
    model_label: str,
) -> list[dict]:
    L = len(seq)
    if L == 0 or len(sst) != L:
        return []

    valid = []
    wt_sites_needed = set()
    for r in rows:
        ms = MUT_RE.findall(r.get("mutant", ""))
        if len(ms) != 2:
            continue
        (w1, p1_s, m1), (w2, p2_s, m2) = ms
        p1, p2 = int(p1_s) - 1, int(p2_s) - 1
        if not (0 <= p1 < L and 0 <= p2 < L):
            continue
        if seq[p1] != w1 or seq[p2] != w2:
            continue
        if w1 not in AA_ID or m1 not in AA_ID or w2 not in AA_ID or m2 not in AA_ID:
            continue
        valid.append((r, p1, p2, w1, m1, w2, m2))
        wt_sites_needed.add(p1)
        wt_sites_needed.add(p2)

    if not valid:
        return []

    # Build base token tensor [CLS, aa_0, ..., aa_{L-1}, EOS] and shifted 3D ss_input_ids [1, s+3..., 2]
    unk_id = int(tokenizer.unk_token_id)
    base_list = [CLS_ID] + [AA_ID.get(ch, unk_id) for ch in seq] + [EOS_ID]
    ss_list = [1] + [int(s) + 3 for s in sst] + [2]
    base_ids = torch.tensor(base_list, dtype=torch.long, device=device)
    ss_ids = torch.tensor(ss_list, dtype=torch.long, device=device)

    # Dynamic batch size calibrated to keep H200 tensor cores saturated (~65k tokens/batch)
    bs = max(64, min(512, 65536 // (L + 2)))

    # Step 1: Cached single-site WT masked log-probs for all mutated positions in this protein
    wt_sites = sorted(wt_sites_needed)
    wt_jobs = [([], p) for p in wt_sites]
    wt_lps = _forward_masked_site_logprobs(base_ids, ss_ids, wt_jobs, batch_size=bs)
    wt_lp_map = {p: wt_lps[i] for i, p in enumerate(wt_sites)}

    # Step 2: Symmetric conditional double-mutant masked passes:
    #   job 2*k   : mutate p2 -> m2, mask p1  -> lp(p1 | m2, SS)
    #   job 2*k+1 : mutate p1 -> m1, mask p2  -> lp(p2 | m1, SS)
    mut_jobs = []
    for _, p1, p2, w1, m1, w2, m2 in valid:
        mut_jobs.append(([(p2, AA_ID[m2])], p1))
        mut_jobs.append(([(p1, AA_ID[m1])], p2))

    mut_lps = _forward_masked_site_logprobs(base_ids, ss_ids, mut_jobs, batch_size=bs)

    out = []
    for k, (r, p1, p2, w1, m1, w2, m2) in enumerate(valid):
        w1_id, m1_id = AA_ID[w1], AA_ID[m1]
        w2_id, m2_id = AA_ID[w2], AA_ID[m2]

        dl1_wt = float(wt_lp_map[p1][m1_id] - wt_lp_map[p1][w1_id])
        dl2_wt = float(wt_lp_map[p2][m2_id] - wt_lp_map[p2][w2_id])
        s_add = dl1_wt + dl2_wt

        lp_1_given_2 = mut_lps[2 * k]
        lp_2_given_1 = mut_lps[2 * k + 1]
        dl1_given_2 = float(lp_1_given_2[m1_id] - lp_1_given_2[w1_id])
        dl2_given_1 = float(lp_2_given_1[m2_id] - lp_2_given_1[w2_id])

        # Symmetric conditional joint log-likelihood ratio & exact epistatic residual
        s_jnt = 0.5 * ((dl1_wt + dl2_given_1) + (dl2_wt + dl1_given_2))
        res = s_jnt - s_add
        d_cb = min_pairwise_cb_distance(cb_coords, [p1 + 1, p2 + 1])

        out.append({
            "transcript": r["assay_id"],
            "haplotype": 1,
            "protein_sha256": r["protein_sha256"],
            "model_name": model_label,
            "n_variants": 2,
            "s_additive": round(s_add, 6),
            "s_joint": round(s_jnt, 6),
            "residual": round(res, 6),
            "min_cb_distance_angstrom": d_cb,
            "max_seq_separation": abs(p2 - p1),
            "epistasis_class": classify_epistasis(s_add, s_jnt, res),
        })
    return out


t1_rows = pq.read_table(t1_pq).to_pylist()
by_assay = collections.defaultdict(list)
for r in t1_rows:
    by_assay[(r["source"], r["assay_id"])].append(r)

tsu_db = LMDBBlobStore(Path(tsu_lmdb_p), readonly=True)
afdb_db = LMDBBlobStore(Path(afdb_lmdb_p), readonly=True)

t0 = time.time()
all_scores = []
counts = collections.Counter()

for (src, aid), grp in sorted(by_assay.items()):
    if src == "tsuboyama_2023":
        tok = prosst_tokens.get(f"tsu::{aid}")
        if not tok:
            continue
        pdb_b = tsu_db.get_bytes(aid) or tsu_db.get_bytes(aid.replace("|", "_"))
        cb = parse_pdb_cb_coords(gzip.decompress(pdb_b) if pdb_b and pdb_b[:2] == b"\x1f\x8b" else pdb_b) if pdb_b else {}
        if aid in test_domains:
            lbl = "prosst2048_tsuboyama_heldout_test"
        elif aid in val_domains:
            lbl = "prosst2048_tsuboyama_val_seen"
        else:
            lbl = "prosst2048_tsuboyama_train_seen"
        sc = _score_protein_assay(tok["seq"], tok["sst"], cb, grp, lbl)
        all_scores.extend(sc)
        counts[lbl] += len(sc)
    elif src == "proteingym_v1.3" and aid in pg_uniprot_map:
        acc = pg_uniprot_map[aid]
        tok = prosst_tokens.get(f"afdb::{acc}")
        if not tok:
            continue
        pdb_b = afdb_db.get_bytes(acc)
        cb = parse_pdb_cb_coords(gzip.decompress(pdb_b) if pdb_b and pdb_b[:2] == b"\x1f\x8b" else pdb_b) if pdb_b else {}
        is_tsu_mirror = "tsuboyama" in aid.lower()
        lbl = "prosst2048_human_pg_tsuboyama_overlap" if is_tsu_mirror else "prosst2048_human_pg_functional"
        sc = _score_protein_assay(tok["seq"], tok["sst"], cb, grp, lbl)
        all_scores.extend(sc)
        counts[lbl] += len(sc)
        print(f"  [Human PG] {aid} (L={len(tok['seq'])}) -> {len(sc)} pairs ({lbl}) [{time.time()-t0:.1f}s]")

tsu_db.close()
afdb_db.close()

dt = time.time() - t0
print(f"ProSST-2048 symmetric masked scoring complete: {len(all_scores)} pairs in {dt:.1f}s ({len(all_scores)/max(1e-6, dt):.1f} pairs/s)")
print("Counts by split:", dict(counts))

out_pq.parent.mkdir(parents=True, exist_ok=True)
tmp_pq = out_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(all_scores), tmp_pq, compression="zstd")
tmp_pq.replace(out_pq)
PY

kill "${MON_PID}" 2>/dev/null || true
echo "=== GPU Util Stats ==="
python3 - "${UTIL_CSV}" <<'PY'
import csv, statistics, sys
vals = []
with open(sys.argv[1]) as fh:
    for row in csv.DictReader(fh):
        try:
            vals.append(float(row[" utilization.gpu [%]"].strip().rstrip("%")))
        except Exception:
            pass
if vals:
    print(f"samples={len(vals)} mean_gpu_util={statistics.mean(vals):.1f}% median={statistics.median(vals):.1f}% max={max(vals):.1f}%")
PY
echo "[$(date -Is)] PROSST-2048 SCORING COMPLETE"
