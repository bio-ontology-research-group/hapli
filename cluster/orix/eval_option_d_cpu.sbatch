#!/usr/bin/env bash
#SBATCH --job-name=hapli-optd-eval
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=48G
#SBATCH --time=00:25:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_eval_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_eval_%j.err
#
# Unified Head-to-Head Adversarial Showdown on `cpu-only`:
# Compares EVERY Option C unimodal model (MaskedESM2, ProSST-2048, ThermoMPNN-D)
# against Strong Tabular Nulls (Ridge Stacking, HistGradientBoosting)
# against Option D (`HapliNet` Full, No-3D, MIT-Only, and 5-Fold LOHO-CV)
# on the EXACT SAME held-out Tsuboyama `test` domains (17,920 pairs, <30% local seq id)
# AND the EXACT SAME 6 Tsuboyama-independent Human Functional DMS assays!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_d"
EVAL_DIR="${OUT_DIR}/final_showdown"
mkdir -p "${EVAL_DIR}"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${OUT_DIR}/haplinet_tier1_dataset.parquet" \
    "${WORK}/out/tier1_eval/option_c_protein_scores.parquet" \
    "${WORK}/out/tier1_3d_showdown/scores_prosst2048.parquet" \
    "${WORK}/out/tier1_3d_showdown/scores_thermompnn_d.parquet" \
    "${OUT_DIR}/scores_baselines.parquet" \
    "${OUT_DIR}/scores_haplinet.parquet" \
    "${EVAL_DIR}" <<'PY'
import sys
from pathlib import Path
import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from scipy.stats import spearmanr
from sklearn.metrics import roc_auc_score

t1_pq, ds_pq, esm_pq, prosst_pq, tmpnn_pq, base_pq, hap_pq, eval_dir_s = sys.argv[1:9]
eval_dir = Path(eval_dir_s)

# Restrict EVERY model to the exact held-out test keys in `haplinet_tier1_dataset.parquet`
ds_rows = pq.read_table(ds_pq, columns=["assay_id", "protein_sha256", "eval_group", "min_cb_distance_angstrom", "max_seq_separation"]).to_pylist()
tsu_keys = {(r["assay_id"], r["protein_sha256"]): r for r in ds_rows if r["eval_group"] == "tsuboyama_heldout_test"}
hum_keys = {(r["assay_id"], r["protein_sha256"]): r for r in ds_rows if r["eval_group"] == "human_functional_external"}
print(f"Exact aligned test evaluation keys: Tsuboyama heldout_test={len(tsu_keys)}, Human functional={len(hum_keys)}")

# Normalize Option C models to the exact same key space so comparison is 100% apples-to-apples!
esm_by_sha = {r["protein_sha256"]: r for r in pq.read_table(esm_pq).to_pylist()}
pro_by_pair = {(str(r["transcript"]), r["protein_sha256"]): r for r in pq.read_table(prosst_pq).to_pylist()}
tmp_by_pair = {(str(r["transcript"]), r["protein_sha256"]): r for r in pq.read_table(tmpnn_pq).to_pylist()}

combined = []
def _copy_row(src_r: dict, aid: str, sha: str, meta_r: dict, mname: str) -> dict:
    return {
        "transcript": aid,
        "haplotype": 1,
        "protein_sha256": sha,
        "model_name": mname,
        "n_variants": 2,
        "s_additive": float(src_r["s_additive"]),
        "s_joint": float(src_r["s_joint"]),
        "residual": float(src_r["residual"]),
        "min_cb_distance_angstrom": meta_r["min_cb_distance_angstrom"],
        "max_seq_separation": int(meta_r["max_seq_separation"]),
        "epistasis_class": str(src_r.get("epistasis_class", "additive")),
    }

for group_suffix, kmap in [("tsuboyama_test", tsu_keys), ("human_zeroshot", hum_keys)]:
    for (aid, sha), meta_r in kmap.items():
        if sha in esm_by_sha:
            combined.append(_copy_row(esm_by_sha[sha], aid, sha, meta_r, f"optC_masked_esm2__{group_suffix}"))
        if (aid, sha) in pro_by_pair:
            combined.append(_copy_row(pro_by_pair[(aid, sha)], aid, sha, meta_r, f"optC_prosst2048__{group_suffix}"))
        if (aid, sha) in tmp_by_pair:
            combined.append(_copy_row(tmp_by_pair[(aid, sha)], aid, sha, meta_r, f"optC_thermompnn_d__{group_suffix}"))

# Append baselines and all HapliNet Option D shard parquets
hap_dir = Path(hap_pq).parent
hap_shards = sorted(hap_dir.glob("scores_haplinet*.parquet"))
print(f"Loading HapliNet prediction shards: {[p.name for p in hap_shards]}")
for extra_pq in [Path(base_pq)] + hap_shards:
    if not extra_pq.exists():
        continue
    for r in pq.read_table(extra_pq).to_pylist():
        combined.append({
            "transcript": str(r["transcript"]),
            "haplotype": 1,
            "protein_sha256": r["protein_sha256"],
            "model_name": r["model_name"],
            "n_variants": 2,
            "s_additive": float(r["s_additive"]),
            "s_joint": float(r["s_joint"]),
            "residual": float(r["residual"]),
            "min_cb_distance_angstrom": r["min_cb_distance_angstrom"],
            "max_seq_separation": int(r["max_seq_separation"]),
            "epistasis_class": str(r.get("epistasis_class", "additive")),
        })

out_sc = eval_dir / "option_c_protein_scores.parquet"
pq.write_table(pa.Table.from_pylist(combined), out_sc, compression="zstd")
print(f"Wrote combined aligned showdown parquet: {len(combined)} rows across {len({r['model_name'] for r in combined})} models")

# Direct Paired Bootstrap Audit: Does HapliNet Option D beat Ridge Null & Best Option C?
t1_map = {(str(r["assay_id"]), r["protein_sha256"]): r for r in pq.read_table(t1_pq).to_pylist()}
by_m = {}
for r in combined:
    by_m.setdefault(r["model_name"], {})[(r["transcript"], r["protein_sha256"])] = r

def _paired_assay_test(m_new: str, m_ref: str, metric: str = "joint_sab") -> str:
    d_new, d_ref = by_m.get(m_new, {}), by_m.get(m_ref, {})
    shared = sorted(set(d_new) & set(d_ref) & set(t1_map))
    if len(shared) < 20:
        return f"{m_new} vs {m_ref}: INSUFFICIENT_DATA"
    assays = sorted({k[0] for k in shared})
    deltas = []
    new_vals, ref_vals = [], []
    for a in assays:
        ks = [k for k in shared if k[0] == a]
        if len(ks) < 12:
            continue
        if metric == "joint_sab":
            y = np.array([float(t1_map[k]["s_ab_norm"]) for k in ks])
            pn = np.array([d_new[k]["s_joint"] for k in ks])
            pr = np.array([d_ref[k]["s_joint"] for k in ks])
        else:
            y = np.array([float(t1_map[k]["e_exp"]) for k in ks])
            pn = np.array([d_new[k]["residual"] for k in ks])
            pr = np.array([d_ref[k]["residual"] for k in ks])
        rn = spearmanr(pn, y).correlation
        rr = spearmanr(pr, y).correlation
        if np.isfinite(rn) and np.isfinite(rr):
            new_vals.append(rn)
            ref_vals.append(rr)
            deltas.append(rn - rr)
    if not deltas:
        return f"{m_new} vs {m_ref}: NO_VALID_ASSAYS"
    d_arr = np.asarray(deltas)
    rng = np.random.default_rng(42)
    boots = [float(np.median(rng.choice(d_arr, size=len(d_arr), replace=True))) for _ in range(1000)]
    p = (sum(1 for b in boots if b <= 0.0) + 1.0) / 1001.0
    wins = int(np.sum(d_arr > 0))
    return (
        f"| `{m_new}` vs `{m_ref}` | {metric} | {np.median(ref_vals):.4f} -> {np.median(new_vals):.4f} "
        f"| {np.median(d_arr):+.4f} | {wins}/{len(deltas)} | p={p:.4f} |"
    )

lines = [
    "# Direct Paired Per-Assay Bootstrap Audit (Option D vs Baselines vs Option C)",
    "",
    "| Comparison | Metric | Ref -> New Median Rho | Median Delta | Assay Wins | Bootstrap p |",
    "| :--- | :--- | :---: | :---: | :---: | :---: |",
]
pairs = [
    ("haplinet_option_d_full__tsuboyama_test", "optC_thermompnn_d__tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "optC_thermompnn_d__tsuboyama_test", "res_eexp"),
    ("haplinet_option_d_full__tsuboyama_test", "optC_prosst2048__tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "optC_masked_esm2__tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "baseline_ridge_null_tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "baseline_ridge_null_tsuboyama_test", "res_eexp"),
    ("haplinet_option_d_full__tsuboyama_test", "baseline_hgbm_null_tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "haplinet_option_d_no_3d__tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__tsuboyama_test", "haplinet_option_d_mit_permissive__tsuboyama_test", "joint_sab"),
    ("haplinet_option_d_full__human_zeroshot", "optC_masked_esm2__human_zeroshot", "joint_sab"),
    ("haplinet_option_d_full__human_zeroshot", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("haplinet_option_d_full__human_zeroshot", "optC_thermompnn_d__human_zeroshot", "joint_sab"),
    ("haplinet_option_d_full__human_zeroshot", "baseline_ridge_null_human_zeroshot", "joint_sab"),
    ("haplinet_option_d_full__human_zeroshot", "baseline_hgbm_null_human_zeroshot", "joint_sab"),
    ("haplinet_option_d_loho_cv__human", "optC_masked_esm2__human_zeroshot", "joint_sab"),
    ("haplinet_option_d_loho_cv__human", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("haplinet_option_d_loho_cv__human", "baseline_ridge_loho_cv_human", "joint_sab"),
    ("haplinet_option_d_loho_cv__human", "baseline_hgbm_loho_cv_human", "joint_sab"),
]
for a, b, met in pairs:
    lines.append(_paired_assay_test(a, b, met))
(eval_dir / "paired_bootstrap_showdown.md").write_text("\n".join(lines) + "\n")
PY

ln -sf "${BUNDLE}/bench_tier1.parquet" "${EVAL_DIR}/bench_tier1.parquet"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${EVAL_DIR}" \
    --out-dir "${EVAL_DIR}"

echo "=== PAIRED BOOTSTRAP SHOWDOWN ==="
cat "${EVAL_DIR}/paired_bootstrap_showdown.md"
echo "=== TABLE 1: ALL MODELS (OPTION C vs BASELINES vs OPTION D) ==="
cat "${EVAL_DIR}/table1_dms_epistasis.tsv"
echo "=== MANDATORY ADVERSARIAL REVIEW ==="
cat "${EVAL_DIR}/adversarial_review.md"
echo "[$(date -Is)] OPTION D FINAL SHOWDOWN COMPLETE"
