#!/usr/bin/env bash
#SBATCH --job-name=hapli-optC-reg
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=08:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optC_reg_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optC_reg_%j.err
#
# Phase I — Option C 1-Mb Regulatory Integrity Scoring (AlphaGenome + Borzoi) on ORIX H200.
# Runs ONLY on relocated / rearranged / Redin BCA windows in `reg_1mb_windows.lmdb`.
# License enforcement: AlphaGenome runs inference-only; ONLY Borzoi (Apache 2.0) exports
# trunk delta embeddings into `borzoi_embeddings.lmdb` for Option D training!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_c"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier3.parquet" "${BUNDLE}/reg_1mb_windows.lmdb" "${OUT_DIR}" <<'PY'
import sys
from pathlib import Path
import pyarrow.parquet as pq
from hapli.interpretation.regulatory_scorers import (
    AlphaGenomeScorer, BorzoiScorer, RegulatoryWindowPair, score_regulatory_lmdb_to_parquet,
)

t3_pq, reg_lmdb, out_dir = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
rows = pq.read_table(t3_pq).to_pylist()
pairs = [
    RegulatoryWindowPair(
        gene=r["gene"],
        haplotype=1,
        copy_id=f"{r['gene']}_{r['scenario']}",
        ref_window_key=r["ref_window_key"],
        hap_window_key=r["hap_window_key"],
    )
    for r in rows
    if r.get("ref_window_key") and r.get("hap_window_key")
]
print(f"Scoring {len(pairs)} 1-Mb regulatory window pairs...")

# 1. Borzoi (Apache 2.0): Option C scores + license-clean delta embeddings for Option D
bz = BorzoiScorer(device="cuda")
score_regulatory_lmdb_to_parquet(
    bz,
    pairs,
    reg_lmdb,
    out_dir / "reg_borzoi.parquet",
    out_embedding_lmdb=out_dir / "borzoi_embeddings.lmdb",
)

# 2. AlphaGenome: Option C zero-shot inference ONLY (no training embedding export!)
ag_weights = Path("/mnt/data/u/hohndor/hapli-ismb/weights/alphagenome_all_folds.safetensors")
if ag_weights.exists():
    ag = AlphaGenomeScorer(ag_weights, device="cuda")
    score_regulatory_lmdb_to_parquet(ag, pairs, reg_lmdb, out_dir / "reg_alphagenome.parquet")
PY
