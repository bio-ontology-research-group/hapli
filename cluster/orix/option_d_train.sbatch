#!/usr/bin/env bash
#SBATCH --job-name=hapli-optD-train
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=24:00:00
#SBATCH --signal=B:USR1@90
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optD_train_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optD_train_%j.err
#
# Phase II — Option D (`HapliNet`) Multimodal Whole-Unit Training on ORIX H200 (141 GB).
# Uses ONLY license-clean Borzoi (Apache 2.0) regulatory features + ProSST/ThermoMPNN-D +
# UnitInventory features under strict <=30% MMseqs2 & gene-disjoint splits.
# Maintains max 2 checkpoint files (`checkpoint_latest.pt` + `best_model.pt`).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
TRAIN_PQ="${WORK}/out/option_d/haplinet_dataset.parquet"
RUN_DIR="${WORK}/out/option_d/run_v1"
mkdir -p "${RUN_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID} restart=${SLURM_RESTART_COUNT:-0}"
nvidia-smi --query-gpu=name,memory.total --format=csv

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${TRAIN_PQ}" "${RUN_DIR}" <<'PY'
import json, sys
from pathlib import Path
from hapli.model.haplinet import HapliNetConfig
from hapli.model.train import TrainConfig, load_split_tensors_from_parquet, train_haplinet

pq_path, run_dir = Path(sys.argv[1]), Path(sys.argv[2])
mcfg = HapliNetConfig()
tcfg = TrainConfig(epochs=40, batch_size=1024, lr=3e-4, num_workers=8, use_bf16=True)

tr = load_split_tensors_from_parquet(pq_path, mcfg, split="train", verify_splits=True)
va = load_split_tensors_from_parquet(pq_path, mcfg, split="val", verify_splits=False)
res = train_haplinet(tr, va, run_dir, model_cfg=mcfg, train_cfg=tcfg, device_str="cuda")
print(json.dumps(res, indent=2))
PY
