#!/usr/bin/env bash
#SBATCH --job-name=hapli-orix-weights
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/setup_models_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/setup_models_%j.err
#
# Pre-stages external Option C structural/epistasis model code & open weights on ORIX
# using the `cpu-only` partition so GPU nodes NEVER spend time cloning repos or downloading
# checkpoints (strictly respecting ORIX >=75% GPU utilization compliance!).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export RATTLER_CACHE_DIR="/mnt/data/u/${USER}/cache/rattler"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
EXT="${WORK}/ext_models"
WEIGHTS="${WORK}/weights"
MANIFEST="${SRC}/cluster/orix/pixi.toml"
mkdir -p "${EXT}" "${WEIGHTS}" "${WORK}/logs"

echo "[$(date -Is)] Staging external Option C repositories on $(hostname) (cpu-only)..."

clone_or_pull() {
    local url="$1"
    local dst="$2"
    if [[ -d "${dst}/.git" ]]; then
        git -C "${dst}" pull --ff-only || true
    else
        git clone --depth 1 "${url}" "${dst}"
    fi
}

clone_or_pull "https://github.com/Kuhlman-Lab/ThermoMPNN-D.git" "${EXT}/ThermoMPNN-D"
clone_or_pull "https://github.com/OpenProteinAI/PoET.git"       "${EXT}/PoET"
clone_or_pull "https://github.com/SKTeamLab/esm-msr.git"        "${EXT}/esm-msr"

echo "[$(date -Is)] Pre-caching open HuggingFace weights (ProSST-2048 & Borzoi Apache 2.0) into ${HF_HOME}..."
PYTHONPATH="${SRC}" pixi run --manifest-path "${MANIFEST}" python3 - <<'PY'
import os
from huggingface_hub import snapshot_download

for repo in ["AI4Protein/ProSST-2048", "johahi/borzoi-replicate-0"]:
    try:
        p = snapshot_download(repo_id=repo, resume_download=True)
        print(f"Cached {repo} -> {p}")
    except Exception as exc:
        print(f"[WARN] Could not pre-cache {repo}: {exc}")
PY

echo "[$(date -Is)] Checking pre-existing ESM-2 weights in ${TORCH_HOME}:"
ls -lh "${TORCH_HOME}" 2>/dev/null || true
echo "[$(date -Is)] Note: AlphaGenome weights (inference-only) require accepting Google DeepMind terms on HF; stage manually to ${WEIGHTS}/alphagenome_all_folds.safetensors if desired."
echo "[$(date -Is)] EXTRA MODEL STAGING COMPLETE"
