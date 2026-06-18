#!/usr/bin/env bash
#SBATCH --job-name=hapli-B1.2-hprc
#SBATCH --account=c2014
#SBATCH --partition=batch
#SBATCH --array=1-100%20
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --time=12:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/hapli-bench/logs/hprc_%A_%a.out
#SBATCH --error=/ibex/scratch/projects/c2014/hapli-bench/logs/hprc_%A_%a.err
#
# B1.2 — HPRC R2 Mode B per-sample analysis at scale (target 100 samples × 80 ACMG SF v3.2 genes).
#
# - One array task per sample (1..100). %20 throttle = 20 concurrent jobs to keep cluster footprint <2 nodes worth.
# - Each task lifts both haps once (Liftoff cache) then runs `hapli assess`
#   for all 80 genes serially. Per-task wall ≈ 30 min lift + ~80 × 5 s analysis = ~35 min.
# - Per-sample output lands under $HAPLI_BENCH/results/hprc/<sample>/
# - After ALL array tasks finish, run hprc_aggregate.sh (see bottom).
#
# Submit:
#   ssh ibex 'cd /ibex/scratch/projects/c2014/hapli-bench && sbatch hprc_scale.sbatch'
#
# Inspect:
#   ssh ibex 'squeue -u hohndor -j <jobid>'
#   ssh ibex 'tail -f /ibex/scratch/projects/c2014/hapli-bench/logs/hprc_<jobid>_<task>.out'

set -euo pipefail

HAPLI_BENCH="${HAPLI_BENCH:-/ibex/scratch/projects/c2014/hapli-bench}"
SRC="${HAPLI_BENCH}/src"
SAMPLE_LIST="${SRC}/benchmarks/hprc/sample_list_full.tsv"
GENE_PANEL="${SRC}/benchmarks/1000g_acmg/acmg_sf_v3_2.tsv"
REF="${HAPLI_BENCH}/refs/GRCh38.fa"
GFF="${HAPLI_BENCH}/refs/gencode.v45.annotation.gff3"
RESULTS="${HAPLI_BENCH}/results/hprc"

cd "$SRC"

# Resolve this task's sample (1-based array index; skip header line)
SAMPLE=$(awk -v n=$SLURM_ARRAY_TASK_ID 'NR>1 && $1 !~ /^#/ {i++; if (i==n) {print $1; exit}}' "$SAMPLE_LIST")
if [[ -z "${SAMPLE:-}" ]]; then
    echo "ERROR: no sample at array index ${SLURM_ARRAY_TASK_ID} in ${SAMPLE_LIST}" >&2
    exit 1
fi
HAP1="${HAPLI_BENCH}/assemblies/${SAMPLE}/assembly/${SAMPLE}.hap1.fa"
HAP2="${HAPLI_BENCH}/assemblies/${SAMPLE}/assembly/${SAMPLE}.hap2.fa"
[[ -f "$HAP1" && -f "$HAP2" ]] || { echo "ERROR: ${SAMPLE} assemblies missing ($HAP1, $HAP2)" >&2; exit 1; }

OUT_DIR="${RESULTS}/${SAMPLE}"
mkdir -p "$OUT_DIR"

echo "[$(date -Iseconds)] sample=${SAMPLE} task=${SLURM_ARRAY_TASK_ID}"
echo "[$(date -Iseconds)] hap1=${HAP1}"
echo "[$(date -Iseconds)] hap2=${HAP2}"
echo "[$(date -Iseconds)] out=${OUT_DIR}"

# Iterate genes (column 1 of acmg_sf_v3_2.tsv); skip header
while IFS=$'\t' read -r GENE _rest; do
    [[ "$GENE" =~ ^# ]] && continue
    [[ "$GENE" == "gene" ]] && continue
    [[ -z "$GENE" ]] && continue
    echo "[$(date -Iseconds)] ${SAMPLE} ${GENE}"
    uv run hapli assess \
        --gene "$GENE" --sample "$SAMPLE" \
        --hap1 "$HAP1" --hap2 "$HAP2" \
        --reference "$REF" --gff "$GFF" \
        --output-dir "$OUT_DIR" \
        > "${OUT_DIR}/${SAMPLE}_${GENE}.assess.log" 2>&1 \
        || { echo "  WARN: ${SAMPLE} ${GENE} exit=$?"; continue; }
done < "$GENE_PANEL"

echo "[$(date -Iseconds)] sample=${SAMPLE} done"

# ─────────────────────────────────────────────────────────────────────────
# Aggregation step — run this ONCE after ALL array tasks complete:
#
#   ssh ibex 'cd /ibex/scratch/projects/c2014/hapli-bench/src && uv run hapli aggregate \
#       "/ibex/scratch/projects/c2014/hapli-bench/results/hprc/*/*_*_analysis.json" \
#       --per-sample /ibex/scratch/projects/c2014/hapli-bench/results/hprc/per_sample.tsv \
#       --per-gene   /ibex/scratch/projects/c2014/hapli-bench/results/hprc/per_gene.tsv'
#
# Then copy the two TSVs back to the laptop for figure-building:
#   scp ibex:/ibex/scratch/projects/c2014/hapli-bench/results/hprc/per_*.tsv \
#       benchmarks/hprc/results/
# ─────────────────────────────────────────────────────────────────────────
