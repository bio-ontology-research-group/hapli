#!/usr/bin/env bash
#SBATCH --job-name=hapli-3d-eval
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=00:20:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/tmpnn_eval_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/tmpnn_eval_%j.err
#
# Runs the Mandatory Adversarial Falsification Gate (`evaluate_all.py`) on `cpu-only`
# comparing ThermoMPNN-D (held-out Tsuboyama test + zero-shot Human ProteinGym) vs MaskedESM2!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/tier1_3d_showdown"
mkdir -p "${OUT_DIR}"

ln -sf "${BUNDLE}/bench_tier1.parquet" "${OUT_DIR}/bench_tier1.parquet"
ln -sf "${OUT_DIR}/scores_thermompnn_d.parquet" "${OUT_DIR}/option_c_protein_scores.parquet"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${OUT_DIR}" \
    --out-dir "${OUT_DIR}"

echo "=== Table 1: ThermoMPNN-D 3D Showdown ==="
cat "${OUT_DIR}/table1_dms_epistasis.tsv"
echo "=== Adversarial Review: ThermoMPNN-D 3D Showdown ==="
cat "${OUT_DIR}/adversarial_review.md"
