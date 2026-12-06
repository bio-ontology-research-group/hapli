#!/usr/bin/env bash
#SBATCH --job-name=hapli-t1-esm2
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_esm2_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_esm2_%j.err
#
# Real-Data Tier 1 Falsification Experiment on ORIX H200 (141 GB):
#   1. Scores all 326,084 real ProteinGym v1.3 + Tsuboyama Mega-scale double mutants
#      from `bundle/unique_alleles.lmdb` using vectorized WT-cached `MaskedESM2Scorer`
#   2. Continuously logs real-I/O GPU utilization (`nvidia-smi -l 15`) to verify >=75%
#      utilization on genuine LMDB input (not synthetic tensors!)
#   3. Immediately runs `benchmarks/ismb/evaluate_all.py` to emit `table1_dms_epistasis.tsv`
#      and `adversarial_review.{json,md}` (Otwinowski global-epistasis null, permutation null,
#      and leave-one-assay-out stability!).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/tier1_eval"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
nvidia-smi --query-gpu=name,memory.total,driver_version --format=csv

UTIL_CSV="${WORK}/logs/tier1_esm2_${SLURM_JOB_ID}_util.csv"
nvidia-smi --query-gpu=timestamp,index,utilization.gpu,memory.used --format=csv -l 15 > "${UTIL_CSV}" &
MON_PID=$!
trap 'kill ${MON_PID} 2>/dev/null || true' EXIT

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/unique_alleles.lmdb" "${BUNDLE}/bench_tier1.parquet" "${OUT_DIR}" <<'PY'
import logging, sys, time
from pathlib import Path
from hapli.interpretation.structural_scorers import MaskedESM2Scorer, score_allele_lmdb_to_parquet

logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
almdb, t1_pq, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
scores_pq = out_dir / "option_c_protein_scores.parquet"

t0 = time.time()
scorer = MaskedESM2Scorer("esm2_t33_650M_UR50D", device="cuda", max_tokens_per_forward=49_152)
score_allele_lmdb_to_parquet(
    scorer,
    almdb,
    scores_pq,
    max_tokens_per_batch=65_536,
    max_items_per_batch=512,
)
print(f"Finished scoring Tier 1 LMDB in {time.time() - t0:.1f}s -> {scores_pq}")
PY

kill "${MON_PID}" 2>/dev/null || true

echo "=== Running Mandatory Adversarial Falsification Gate (evaluate_all.py) ==="
ln -sf "${BUNDLE}/bench_tier1.parquet" "${OUT_DIR}/bench_tier1.parquet"
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${OUT_DIR}" \
    --out-dir "${OUT_DIR}"

echo "=== Real-LMDB GPU Utilization Stats ==="
python3 - "${UTIL_CSV}" <<'PY'
import csv, statistics, sys
vals = []
with open(sys.argv[1]) as fh:
    for i, row in enumerate(csv.reader(fh)):
        if i == 0 or len(row) < 3:
            continue
        try:
            vals.append(float(row[2].replace("%", "").strip()))
        except ValueError:
            pass
if vals:
    print(f"n_samples={len(vals)} | min={min(vals):.0f}% | median={statistics.median(vals):.1f}% | mean={statistics.mean(vals):.1f}% | max={max(vals):.0f}%")
PY

echo "=== Table 1 (DMS Epistasis) ==="
cat "${OUT_DIR}/table1_dms_epistasis.tsv"
echo "=== Adversarial Review ==="
cat "${OUT_DIR}/adversarial_review.md"
