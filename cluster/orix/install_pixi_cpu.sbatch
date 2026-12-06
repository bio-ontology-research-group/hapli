#!/usr/bin/env bash
#SBATCH --job-name=hapli-orix-pixi
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=02:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/install_pixi_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/install_pixi_%j.err
#
# Installs the ORIX Pixi GPU environment on the `cpu-only` partition (NEVER on a GPU node,
# strictly respecting ORIX compliance rules!). Keeps heavy caches under `/mnt/data/u/hohndor/`.

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export RATTLER_CACHE_DIR="/mnt/data/u/${USER}/cache/rattler"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"

WORK="/mnt/data/u/${USER}/hapli-ismb"
MANIFEST="${WORK}/src/cluster/orix/pixi.toml"
mkdir -p "${WORK}/logs"

echo "[$(date -Is)] Installing Pixi environment on $(hostname) (cpu-only)..."
pixi install --manifest-path "${MANIFEST}"

echo "[$(date -Is)] Verifying CUDA-enabled PyTorch & imports inside Pixi env..."
PYTHONPATH="${WORK}/src" pixi run --manifest-path "${MANIFEST}" python3 -c "
import torch, pyarrow, lmdb, transformers, peft, esm
from hapli.model.haplinet import HapliNet
from hapli.interpretation.structural_scorers import MaskedESM2Scorer
from hapli.interpretation.regulatory_scorers import AlphaGenomeScorer, BorzoiScorer
assert torch.version.cuda is not None, f'Expected CUDA-enabled PyTorch, got CPU-only {torch.__version__}'
print('ORIX PIXI ENV OK | torch:', torch.__version__, '| cuda:', torch.version.cuda, '| transformers:', transformers.__version__)
"
echo "[$(date -Is)] PIXI INSTALL COMPLETE"
