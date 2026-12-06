#!/usr/bin/env bash
#SBATCH --job-name=hapli-optd-gpu
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=00:45:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_train_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_train_%j.err
#
# Option D (`HapliNet`) GPU training & ablation suite on ORIX H200 (141 GB):
#   1. `haplinet_option_d_full`           : ESM-2 + ProSST-2048 + ThermoMPNN-D + 3D C_beta + WT PLM/Attn + Physics
#   2. `haplinet_option_d_no_3d`          : Ablation zeroing ProSST-2048, ThermoMPNN-D & 3D C_beta geometry
#   3. `haplinet_option_d_mit_permissive` : Strictly MIT/Apache-2.0 clean (zero ProSST-2048 features)
#   4. `haplinet_option_d_loho_cv`        : 5-fold strictly fold-disjoint Leave-One-Human-Protein-Out CV
#
# Strict scientific safeguards:
#   - `additive_feature_indices=(0,1,2,3,4,5)` + `strict_decomposition=True` (zero joint leak into additive branch!)
#   - Modality dropout (`p=0.25`) on ThermoMPNN-D features `(2,10,11)` during training to counter Tsuboyama teacher overfitting!
#   - Within-assay pairwise ranking + tail-weighted post-isotonic specific epistasis supervision!
#   - Max 2 rolling checkpoint files per run (zero inode bloat).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
OUT_DIR="${WORK}/out/option_d"
mkdir -p "${OUT_DIR}/ckpts" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
MON_PID=""
UTIL_CSV="${WORK}/logs/optd_train_${SLURM_JOB_ID}_util.csv"
if command -v nvidia-smi >/dev/null 2>&1 && nvidia-smi -L >/dev/null 2>&1; then
    nvidia-smi --query-gpu=name,memory.total --format=csv
    nvidia-smi --query-gpu=timestamp,index,utilization.gpu,memory.used --format=csv -l 5 > "${UTIL_CSV}" &
    MON_PID=$!
    trap 'kill ${MON_PID} 2>/dev/null || true' EXIT
else
    echo "Running on CPU-only compute node (CPUs=${SLURM_CPUS_PER_TASK:-16})"
fi

SUBSET="${1:-all}"
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 -u - \
    "${OUT_DIR}/haplinet_tier1_dataset.parquet" \
    "${OUT_DIR}" \
    "${SUBSET}" <<'PY'
import json, math, sys, time
from dataclasses import asdict
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from scipy.stats import spearmanr

from hapli.interpretation.epistasis import classify_epistasis
from hapli.model.haplinet import HapliNet, HapliNetConfig, compute_multitask_loss

ds_pq, out_dir_s = Path(sys.argv[1]), Path(sys.argv[2])
subset = sys.argv[3] if len(sys.argv) > 3 else "all"
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
use_amp = (device.type == "cuda")
if device.type == "cpu":
    import os
    torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "16")))
t0 = time.time()

print(f"Loading {ds_pq} onto device={device} (threads={torch.get_num_threads()})...")
tbl = pq.read_table(ds_pq)
rows = tbl.to_pylist()
N = len(rows)

plm_np = np.array([r["plm_emb"] for r in rows], dtype=np.float32)          # [N, 192]
sc_np = np.array([r["struct_scalars"] for r in rows], dtype=np.float32)    # [N, 26]
aid_np = np.array([int(r["assay_idx"]) for r in rows], dtype=np.int64)
fit_np = np.array([float(r["fitness_target"]) for r in rows], dtype=np.float32)
add_np = np.array([float(r["add_target"]) for r in rows], dtype=np.float32)
epi_np = np.array([float(r["epi_target"]) for r in rows], dtype=np.float32)
ddg_mask_np = np.array([1.0 if r["ddg_target"] is not None else 0.0 for r in rows], dtype=np.float32)
ddg_np = np.array([float(r["ddg_target"]) if r["ddg_target"] is not None else 0.0 for r in rows], dtype=np.float32)
dddg_mask_np = np.array([1.0 if r["dddg_target"] is not None else 0.0 for r in rows], dtype=np.float32)
dddg_np = np.array([float(r["dddg_target"]) if r["dddg_target"] is not None else 0.0 for r in rows], dtype=np.float32)

splits = np.array([r["split"] for r in rows])
egroups = np.array([r["eval_group"] for r in rows])
hfolds = np.array([int(r["human_fold"]) for r in rows])

tr_idx = np.where(splits == "train")[0]
va_idx = np.where(splits == "val")[0]
te_tsu = np.where(egroups == "tsuboyama_heldout_test")[0]
te_hum = np.where(egroups == "human_functional_external")[0]
print(f"Loaded N={N} | train={len(tr_idx)} val={len(va_idx)} test_tsu={len(te_tsu)} test_hum={len(te_hum)} [{time.time()-t0:.1f}s]")

# Move full dataset to H200 VRAM once (~180 MB out of 141 GB!) for ultra-fast GPU-native batching
T_plm = torch.from_numpy(plm_np).to(device)
T_sc = torch.from_numpy(sc_np).to(device)
T_aid = torch.from_numpy(aid_np).to(device)
T_fit = torch.from_numpy(fit_np).to(device)
T_add = torch.from_numpy(add_np).to(device)
T_epi = torch.from_numpy(epi_np).to(device)
T_ddg = torch.from_numpy(ddg_np).to(device)
T_ddgm = torch.from_numpy(ddg_mask_np).to(device)
T_dddg = torch.from_numpy(dddg_np).to(device)
T_dddgm = torch.from_numpy(dddg_mask_np).to(device)

# Modality masks for clean controlled ablations:
# struct_scalars:
#   0:esm_add, 1:pro_add, 2:tmp_add, 3..5:phys_add,
#   6:esm_jnt, 7:esm_res, 8:pro_jnt, 9:pro_res, 10:tmp_jnt, 11:tmp_res,
#   12..15:d_cb_geom, 16:seq_sep, 17..20:esm_attn/cos, 21..22:pro_attn/cos, 23..24:phys_x, 25:n_var
NO_3D_ZERO_SC = [1, 2, 8, 9, 10, 11, 12, 13, 14, 15, 21, 22]
MIT_ONLY_ZERO_SC = [1, 8, 9, 21, 22]
TMPNN_COLS = [2, 10, 11]


def _apply_mask(plm: torch.Tensor, sc: torch.Tensor, mode: str) -> tuple[torch.Tensor, torch.Tensor]:
    if mode == "full":
        return plm, sc
    plm = plm.clone()
    sc = sc.clone()
    if mode == "no_3d":
        plm[:, 96:] = 0.0
        sc[:, NO_3D_ZERO_SC] = 0.0
    elif mode == "mit_only":
        plm[:, 96:] = 0.0
        sc[:, MIT_ONLY_ZERO_SC] = 0.0
    return plm, sc


def _train_one_variant(
    run_name: str,
    train_indices: np.ndarray,
    val_indices: np.ndarray,
    mode: str = "full",
    epochs: int = 24,
    batch_size: int = 1024,
    lr: float = 8e-4,
    tmpnn_dropout_p: float = 0.25,
    seed: int = 42,
    sample_weights: np.ndarray | None = None,
) -> tuple[HapliNet, dict]:
    torch.manual_seed(seed)
    np.random.seed(seed)
    cfg = HapliNetConfig(
        d_plm=192,
        d_struct_scalars=26,
        d_borzoi=16,
        d_reg_scalars=4,
        d_unit_topo=18,
        d_hidden=256,
        n_heads=4,
        dropout=0.20,
        additive_feature_indices=(0, 1, 2, 3, 4, 5),
        strict_decomposition=True,
    )
    model = HapliNet(cfg).to(device)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=2e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)

    tr_t = torch.from_numpy(train_indices).to(device)
    va_t = torch.from_numpy(val_indices).to(device)
    bz_zero = torch.zeros((batch_size, cfg.d_borzoi), dtype=torch.float32, device=device)
    rg_zero = torch.zeros((batch_size, cfg.d_reg_scalars), dtype=torch.float32, device=device)
    tp_zero = torch.zeros((batch_size, cfg.d_unit_topo), dtype=torch.float32, device=device)
    tp_zero[:, 0] = 1.0  # native_intact copy_type one-hot

    probs = None
    if sample_weights is not None:
        probs = torch.from_numpy(sample_weights / sample_weights.sum()).to(device=device, dtype=torch.float32)

    best_score = -1e9
    best_state = None
    t_start = time.time()
    n_tr = len(train_indices)
    steps_per_ep = max(1, (n_tr + batch_size - 1) // batch_size)

    for ep in range(epochs):
        model.train()
        if probs is None:
            perm = tr_t[torch.randperm(n_tr, device=device)]
        else:
            perm = tr_t[torch.multinomial(probs, n_tr, replacement=True)]

        ep_loss = 0.0
        for s in range(0, n_tr, batch_size):
            idx = perm[s : s + batch_size]
            bs = idx.size(0)
            if bs < 4:
                continue
            plm_b, sc_b = _apply_mask(T_plm[idx], T_sc[idx], mode)
            # Modality dropout on ThermoMPNN-D features during training to cure Tsuboyama teacher overfitting!
            if mode != "no_3d" and tmpnn_dropout_p > 0.0:
                drop_m = (torch.rand(bs, 1, device=device) < tmpnn_dropout_p)
                if drop_m.any():
                    sc_b = sc_b.clone()
                    sc_b[:, TMPNN_COLS] = sc_b[:, TMPNN_COLS].masked_fill(drop_m, 0.0)

            batch = {
                "assay_idx": T_aid[idx],
                "fitness_target": T_fit[idx],
                "fitness_mask": torch.ones(bs, device=device),
                "add_target": T_add[idx],
                "add_mask": torch.ones(bs, device=device),
                "epi_target": T_epi[idx],
                "epi_mask": torch.ones(bs, device=device),
                "ddg_target": T_ddg[idx],
                "ddg_mask": T_ddgm[idx],
                "dddg_target": T_dddg[idx],
                "dddg_mask": T_dddgm[idx],
            }
            opt.zero_grad(set_to_none=True)
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_amp):
                out = model(plm_b, sc_b, bz_zero[:bs], rg_zero[:bs], tp_zero[:bs])
                loss, _ = compute_multitask_loss(
                    out, batch,
                    w_ddg=0.5, w_dddg=1.5, w_fitness=1.0, w_epi=2.5, w_path=0.0, w_epi_l1=0.01,
                )
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
            ep_loss += float(loss.item())
        sched.step()

        # Validation: track composite of fitness Spearman + post-isotonic epistasis Spearman!
        model.eval()
        with torch.no_grad():
            va_add, va_epi = [], []
            for s in range(0, len(val_indices), 2048):
                idx = va_t[s : s + 2048]
                bs = idx.size(0)
                plm_b, sc_b = _apply_mask(T_plm[idx], T_sc[idx], mode)
                bz = torch.zeros((bs, cfg.d_borzoi), dtype=torch.float32, device=device)
                rg = torch.zeros((bs, cfg.d_reg_scalars), dtype=torch.float32, device=device)
                tp = torch.zeros((bs, cfg.d_unit_topo), dtype=torch.float32, device=device)
                tp[:, 0] = 1.0
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_amp):
                    o = model(plm_b, sc_b, bz, rg, tp)
                va_add.append(o["coding_additive"].float().cpu().numpy())
                va_epi.append(o["epistasis_delta"].float().cpu().numpy())
            p_add = np.concatenate(va_add)
            p_epi = np.concatenate(va_epi)
            p_jnt = p_add + p_epi
            r_fit = float(spearmanr(p_jnt, fit_np[val_indices]).correlation or 0.0)
            r_epi = float(spearmanr(p_epi, epi_np[val_indices]).correlation or 0.0)
            score = 0.4 * r_fit + 0.6 * r_epi
            if score > best_score:
                best_score = score
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}

    model.load_state_dict({k: v.to(device) for k, v in best_state.items()})
    ckpt_p = out_dir_s / "ckpts" / f"{run_name}_best.pt"
    torch.save({"model_cfg": asdict(cfg), "model": best_state, "best_val_score": best_score}, ckpt_p)
    dt = time.time() - t_start
    print(f"  [{run_name}] done in {dt:.1f}s | best_val_score={best_score:.4f} (mode={mode})")
    return model, {"run_name": run_name, "mode": mode, "best_val_score": round(best_score, 4), "elapsed_s": round(dt, 1)}


@torch.no_grad()
def _predict_variant(model: HapliNet, indices: np.ndarray, mode: str, model_label: str) -> list[dict]:
    model.eval()
    idx_t = torch.from_numpy(indices).to(device)
    cfg = model.cfg
    out_add, out_epi = [], []
    for s in range(0, len(indices), 2048):
        idx = idx_t[s : s + 2048]
        bs = idx.size(0)
        plm_b, sc_b = _apply_mask(T_plm[idx], T_sc[idx], mode)
        bz = torch.zeros((bs, cfg.d_borzoi), dtype=torch.float32, device=device)
        rg = torch.zeros((bs, cfg.d_reg_scalars), dtype=torch.float32, device=device)
        tp = torch.zeros((bs, cfg.d_unit_topo), dtype=torch.float32, device=device)
        tp[:, 0] = 1.0
        with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_amp):
            o = model(plm_b, sc_b, bz, rg, tp)
        out_add.append(o["coding_additive"].float().cpu().numpy())
        out_epi.append(o["epistasis_delta"].float().cpu().numpy())
    p_add = np.concatenate(out_add)
    p_epi = np.concatenate(out_epi)

    res_rows = []
    for k, i in enumerate(indices):
        r = rows[int(i)]
        sa = float(p_add[k])
        re = float(p_epi[k])
        sj = sa + re
        res_rows.append({
            "transcript": r["assay_id"],
            "haplotype": 1,
            "protein_sha256": r["protein_sha256"],
            "model_name": model_label,
            "n_variants": 2,
            "s_additive": round(sa, 6),
            "s_joint": round(sj, 6),
            "residual": round(re, 6),
            "min_cb_distance_angstrom": r["min_cb_distance_angstrom"],
            "max_seq_separation": int(r["max_seq_separation"]),
            "epistasis_class": classify_epistasis(sa, sj, re),
        })
    return res_rows


all_preds = []
summary = []

# 1–3. Zero-Shot Transfer Suite (trained strictly on Tsuboyama train, early-stopped on Tsuboyama val!)
if subset in ("all", "zero_shot"):
    for vname, mode in [
        ("haplinet_option_d_full", "full"),
        ("haplinet_option_d_no_3d", "no_3d"),
        ("haplinet_option_d_mit_permissive", "mit_only"),
    ]:
        ckpt_existing = out_dir_s / "ckpts" / f"{vname}_best.pt"
        if ckpt_existing.exists():
            st = torch.load(ckpt_existing, map_location=device, weights_only=False)
            cdict = dict(st["model_cfg"])
            if cdict.get("additive_feature_indices") is not None:
                cdict["additive_feature_indices"] = tuple(cdict["additive_feature_indices"])
            mod = HapliNet(HapliNetConfig(**cdict)).to(device)
            mod.load_state_dict({k: v.to(device) for k, v in st["model"].items()})
            info = {"run_name": vname, "mode": mode, "best_val_score": round(float(st.get("best_val_score", 0.0)), 4), "elapsed_s": 0.0, "resumed": True}
            print(f"  [{vname}] loaded cached best checkpoint ({ckpt_existing.name}, best_val={info['best_val_score']:.4f})")
        else:
            mod, info = _train_one_variant(vname, tr_idx, va_idx, mode=mode, epochs=24, seed=42)
        summary.append(info)
        all_preds.extend(_predict_variant(mod, te_tsu, mode, f"{vname}__tsuboyama_test"))
        all_preds.extend(_predict_variant(mod, te_hum, mode, f"{vname}__human_zeroshot"))

# 4. Strict 5-Fold Leave-One-Human-Protein-Out CV (Tsuboyama train + 4 unrelated human folds -> held-out 5th human fold!)
# Note: Use Tsuboyama val strictly for early stopping so the held-out human fold is NEVER touched!
fold_set = (
    [0, 1, 2, 3, 4] if subset == "all"
    else ([0, 1, 2] if subset == "loho_012" else ([3, 4] if subset == "loho_34" else []))
)
for fold in fold_set:
    val_h = np.where((egroups == "human_functional_external") & (hfolds == fold))[0]
    tr_h = np.where((egroups == "human_functional_external") & (hfolds != fold))[0]
    if len(val_h) == 0:
        continue
    tr_comb = np.concatenate([tr_idx, tr_h])
    sw = np.ones(len(tr_comb), dtype=np.float32)
    sw[len(tr_idx):] = float(len(tr_idx)) / max(1.0, float(len(tr_h)))
    mod_f, info_f = _train_one_variant(
        f"haplinet_loho_fold{fold}", tr_comb, va_idx,
        mode="full", epochs=20, tmpnn_dropout_p=0.35, seed=100 + fold, sample_weights=sw,
    )
    summary.append(info_f)
    all_preds.extend(_predict_variant(mod_f, val_h, "full", "haplinet_option_d_loho_cv__human"))

suffix = "" if subset == "all" else f"_{subset}"
out_pq = out_dir_s / f"scores_haplinet{suffix}.parquet"
tmp_pq = out_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(all_preds), tmp_pq, compression="zstd")
tmp_pq.replace(out_pq)
(out_dir_s / f"train_summary{suffix}.json").write_text(json.dumps(summary, indent=2))
print(f"Saved {len(all_preds)} HapliNet Option D predictions (subset={subset}) -> {out_pq} in {time.time()-t0:.1f}s total")
PY

if [ -n "${MON_PID}" ]; then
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
fi
echo "[$(date -Is)] OPTION D HAPLINET TRAINING COMPLETE"
