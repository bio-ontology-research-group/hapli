#!/usr/bin/env bash
#SBATCH --job-name=hapli-prosst-eval
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/prosst_eval_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/prosst_eval_%j.err
#
# Runs the Mandatory Adversarial Falsification Gate (`evaluate_all.py`) on `cpu-only`
# for ProSST-2048 (3D-tokenized PLM) across held-out Tsuboyama + independent Human Functional DMS!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/tier1_prosst2048"
mkdir -p "${OUT_DIR}"

ln -sf "${BUNDLE}/bench_tier1.parquet" "${OUT_DIR}/bench_tier1.parquet"
ln -sf "${WORK}/out/tier1_3d_showdown/scores_prosst2048.parquet" "${OUT_DIR}/option_c_protein_scores.parquet"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${OUT_DIR}" \
    --out-dir "${OUT_DIR}"

echo "=== Table 1: ProSST-2048 3D-Tokenized PLM ==="
cat "${OUT_DIR}/table1_dms_epistasis.tsv"
echo "=== Adversarial Review: ProSST-2048 ==="
cat "${OUT_DIR}/adversarial_review.md"
