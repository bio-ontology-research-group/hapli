#!/usr/bin/env bash
#SBATCH --job-name=hapli-optd-base
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=00:30:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_baselines_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_baselines_%j.err
#
# Mandatory Adversarial Baselines for Option D (CPU-only):
#   1. `baseline_ridge_stacking_null` (Zero-shot Tsuboyama-trained L2 Ridge stacking on exact Option C scalars)
#   2. `baseline_hgbm_tabular_null`   (Zero-shot Tsuboyama-trained HistGradientBoosting on exact Option C scalars + 3D)
#   3. `baseline_ridge_loho_cv`       (5-fold Leave-One-Human-Fold-Out CV Ridge stacking)
#   4. `baseline_hgbm_loho_cv`        (5-fold Leave-One-Human-Fold-Out CV HistGradientBoosting)
#
# Strict additive/epistatic isolation:
#   - `s_additive` fitted ONLY on cols 0..5 (single-variant additive scores + physics sums)
#   - `residual`   fitted on ALL cols 0..24 against specific epistasis `epi_target`
#   - `s_joint = s_additive + residual`
# If Option D (`HapliNet`) cannot beat these strong tabular nulls, our Adversarial Review will flag it!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
OUT_DIR="${WORK}/out/option_d"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${OUT_DIR}/haplinet_tier1_dataset.parquet" \
    "${OUT_DIR}/scores_baselines.parquet" <<'PY'
import sys, time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from sklearn.ensemble import HistGradientBoostingRegressor
from sklearn.linear_model import Ridge

from hapli.interpretation.epistasis import classify_epistasis

ds_pq, out_pq_s = sys.argv[1:3]
t0 = time.time()
tbl = pq.read_table(ds_pq, columns=[
    "assay_id", "protein_sha256", "split", "eval_group", "human_fold",
    "min_cb_distance_angstrom", "max_seq_separation", "struct_scalars",
    "add_target", "epi_target", "fitness_target",
])
rows = tbl.to_pylist()
X = np.array([r["struct_scalars"] for r in rows], dtype=np.float32)
X_add = X[:, :6]
X_all = X[:, :25]
y_add = np.array([r["add_target"] for r in rows], dtype=np.float32)
y_epi = np.array([r["epi_target"] for r in rows], dtype=np.float32)

splits = np.array([r["split"] for r in rows])
egroups = np.array([r["eval_group"] for r in rows])
hfolds = np.array([r["human_fold"] for r in rows])

tr_idx = np.where(splits == "train")[0]
te_tsu = np.where(egroups == "tsuboyama_heldout_test")[0]
te_hum = np.where(egroups == "human_functional_external")[0]
print(f"Baselines dataset: train={len(tr_idx)}, test_tsu={len(te_tsu)}, test_hum={len(te_hum)}")

def _emit_scores(indices: np.ndarray, s_add: np.ndarray, res: np.ndarray, model_name: str) -> list[dict]:
    out = []
    for k, i in enumerate(indices):
        r = rows[int(i)]
        sa = float(s_add[k])
        re = float(res[k])
        sj = sa + re
        out.append({
            "transcript": r["assay_id"],
            "haplotype": 1,
            "protein_sha256": r["protein_sha256"],
            "model_name": model_name,
            "n_variants": 2,
            "s_additive": round(sa, 6),
            "s_joint": round(sj, 6),
            "residual": round(re, 6),
            "min_cb_distance_angstrom": r["min_cb_distance_angstrom"],
            "max_seq_separation": int(r["max_seq_separation"]),
            "epistasis_class": classify_epistasis(sa, sj, re),
        })
    return out

all_out = []

# 1. Zero-shot Transfer Baselines (trained strictly on Tsuboyama train)
ridge_add = Ridge(alpha=10.0).fit(X_add[tr_idx], y_add[tr_idx])
ridge_epi = Ridge(alpha=100.0).fit(X_all[tr_idx], y_epi[tr_idx])
for lbl, idx in [("baseline_ridge_null_tsuboyama_test", te_tsu), ("baseline_ridge_null_human_zeroshot", te_hum)]:
    all_out.extend(_emit_scores(idx, ridge_add.predict(X_add[idx]), ridge_epi.predict(X_all[idx]), lbl))

hgbm_add = HistGradientBoostingRegressor(max_depth=5, max_iter=200, learning_rate=0.05, l2_regularization=10.0, random_state=42)
hgbm_add.fit(X_add[tr_idx], y_add[tr_idx])
hgbm_epi = HistGradientBoostingRegressor(max_depth=5, max_iter=250, learning_rate=0.05, l2_regularization=20.0, random_state=42)
hgbm_epi.fit(X_all[tr_idx], y_epi[tr_idx])
for lbl, idx in [("baseline_hgbm_null_tsuboyama_test", te_tsu), ("baseline_hgbm_null_human_zeroshot", te_hum)]:
    all_out.extend(_emit_scores(idx, hgbm_add.predict(X_add[idx]), hgbm_epi.predict(X_all[idx]), lbl))
print(f"Zero-shot Ridge & HGBM baselines complete [{time.time()-t0:.1f}s]")

# 2. 5-Fold Leave-One-Human-Fold-Out CV Baselines (Tsuboyama train + 4 unrelated human folds -> held-out 5th human fold)
for fold in range(5):
    val_h = np.where((egroups == "human_functional_external") & (hfolds == fold))[0]
    tr_h = np.where((egroups == "human_functional_external") & (hfolds != fold))[0]
    if len(val_h) == 0:
        continue
    tr_comb = np.concatenate([tr_idx, tr_h])
    # Balance sample weights so the 4 human folds have equal total weight to Tsuboyama stability!
    sw = np.ones(len(tr_comb), dtype=np.float32)
    sw[len(tr_idx):] = float(len(tr_idx)) / max(1.0, float(len(tr_h)))

    r_a = Ridge(alpha=10.0).fit(X_add[tr_comb], y_add[tr_comb], sample_weight=sw)
    r_e = Ridge(alpha=100.0).fit(X_all[tr_comb], y_epi[tr_comb], sample_weight=sw)
    all_out.extend(_emit_scores(val_h, r_a.predict(X_add[val_h]), r_e.predict(X_all[val_h]), "baseline_ridge_loho_cv_human"))

    g_a = HistGradientBoostingRegressor(max_depth=5, max_iter=200, learning_rate=0.05, l2_regularization=10.0, random_state=42 + fold)
    g_a.fit(X_add[tr_comb], y_add[tr_comb], sample_weight=sw)
    g_e = HistGradientBoostingRegressor(max_depth=5, max_iter=250, learning_rate=0.05, l2_regularization=20.0, random_state=42 + fold)
    g_e.fit(X_all[tr_comb], y_epi[tr_comb], sample_weight=sw)
    all_out.extend(_emit_scores(val_h, g_a.predict(X_add[val_h]), g_e.predict(X_all[val_h]), "baseline_hgbm_loho_cv_human"))

out_pq = Path(out_pq_s)
tmp_pq = out_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(all_out), tmp_pq, compression="zstd")
tmp_pq.replace(out_pq)
print(f"Saved {len(all_out)} adversarial baseline predictions -> {out_pq} in {time.time()-t0:.1f}s")
PY
echo "[$(date -Is)] OPTION D BASELINES COMPLETE"
