#!/usr/bin/env bash
#SBATCH --job-name=hapli-optC-prot
#SBATCH --partition=freecycle-h200
#SBATCH --qos=freecycle
#SBATCH --requeue
#SBATCH --signal=B:USR1@90
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:h200:1
#SBATCH --time=20:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optC_prot_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optC_prot_%j.err
#
# Phase I — Option C GPU Protein & 3D Structural Epistasis Scoring on ORIX H200 (141 GB).
# Pure batched GPU inference over pre-packed `bundle/unique_alleles.lmdb` + `bundle/afdb_human_v4.lmdb`.
# Zero CPU unzipping or genome parsing on GPU nodes!

set -euo pipefail

MODEL_KEY="${1:-esm2_masked}"  # esm2_masked | prosst | thermompnn_d | poet | esm_msr
export PATH="$HOME/.pixi/bin:$PATH"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_c"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] model=${MODEL_KEY} node=$(hostname) job=${SLURM_JOB_ID} restart=${SLURM_RESTART_COUNT:-0}"
nvidia-smi --query-gpu=name,memory.total --format=csv

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${MODEL_KEY}" "${BUNDLE}/unique_alleles.lmdb" "${BUNDLE}/afdb_human_v4.lmdb" \
    "${OUT_DIR}/scores_${MODEL_KEY}.parquet" <<'PY'
import sys
from pathlib import Path
from hapli.interpretation.structural_scorers import (
    ESMMSRScorer, MaskedESM2Scorer, PoETScorer, ProSSTScorer,
    ThermoMPNNDScorer, score_allele_lmdb_to_parquet,
)

mkey, almdb, afdb, out_pq = sys.argv[1:5]
if mkey == "esm2_masked":
    scorer = MaskedESM2Scorer("esm2_t33_650M_UR50D", device="cuda")
elif mkey == "prosst":
    scorer = ProSSTScorer("AI4Protein/ProSST-2048", device="cuda")
elif mkey == "thermompnn_d":
    scorer = ThermoMPNNDScorer(Path("/mnt/data/u/hohndor/hapli-ismb/weights/thermompnn_d.ckpt"), device="cuda")
elif mkey == "poet":
    scorer = PoETScorer(Path("/mnt/data/u/hohndor/hapli-ismb/weights/poet.ckpt"), device="cuda")
elif mkey == "esm_msr":
    scorer = ESMMSRScorer("SKTeamLab/esm-msr", device="cuda")
else:
    raise SystemExit(f"Unknown model key: {mkey}")

score_allele_lmdb_to_parquet(
    scorer,
    Path(almdb),
    Path(out_pq),
    afdb_lmdb=Path(afdb) if Path(afdb).exists() else None,
    max_tokens_per_batch=65_536,  # saturates H200 141 GB >=75% util
)
print(f"Finished {mkey} -> {out_pq}")
PY
