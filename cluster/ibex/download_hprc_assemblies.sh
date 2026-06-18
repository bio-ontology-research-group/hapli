#!/usr/bin/env bash
#
# cluster/ibex/download_hprc_assemblies.sh
#
# Stage HPRC R2 phased diploid assemblies + dipcall SV truth set for the
# additional 80 samples needed to take B1.2 from 20 → 100 samples.
#
# RUN THIS ON A DATA-MOVER NODE (dm01 / dm02), NOT A LOGIN NODE.
#
#   ssh hohndor@dm02.kaust.edu.sa 'bash -s' < cluster/ibex/download_hprc_assemblies.sh
#
# - Reads sample IDs from $HAPLI_BENCH/benchmarks/hprc/sample_list_full.tsv
#   (extend the existing 20-sample list to 100 — first column is the HPRC sample id).
# - Mirrors per-sample folders into $HAPLI_BENCH/assemblies/<sample>/
# - Skips samples whose target file is already present.

set -euo pipefail

HAPLI_BENCH="${HAPLI_BENCH:-/ibex/scratch/projects/c2014/hapli-bench}"
SAMPLE_LIST="${HAPLI_BENCH}/benchmarks/hprc/sample_list_full.tsv"
ASM_ROOT="${HAPLI_BENCH}/assemblies"
S3_ROOT="s3://human-pangenomics/working/HPRC_R2"

mkdir -p "$ASM_ROOT" "${HAPLI_BENCH}/logs"

if [[ ! -f "$SAMPLE_LIST" ]]; then
    echo "ERROR: sample list missing at $SAMPLE_LIST" >&2
    echo "       Extend benchmarks/hprc/sample_list.tsv to ≥100 samples first." >&2
    exit 1
fi

# Strip header + comments
mapfile -t SAMPLES < <(awk 'NR>1 && $1 !~ /^#/ {print $1}' "$SAMPLE_LIST")
echo "[$(date -Iseconds)] downloading ${#SAMPLES[@]} HPRC R2 samples into $ASM_ROOT"

# AWS CLI is the standard tool on KAUST data-movers; no creds needed for HPRC public bucket.
which aws >/dev/null || { echo "ERROR: aws cli not on PATH on this data-mover" >&2; exit 1; }

for s in "${SAMPLES[@]}"; do
    dest="${ASM_ROOT}/${s}"
    if [[ -f "${dest}/.complete" ]]; then
        echo "[$(date -Iseconds)] skip ${s} (marker present)"
        continue
    fi
    mkdir -p "$dest"
    echo "[$(date -Iseconds)] fetching ${s}"
    # Phased assemblies (hap1 + hap2 FASTAs)
    aws s3 sync --no-sign-request \
        "${S3_ROOT}/${s}/assemblies/year1_freeze_assembly_v2/" \
        "${dest}/assembly/" \
        --exclude "*" --include "*hap1*fa*" --include "*hap2*fa*"
    # dipcall SV truth set per sample (for B1.2 confusion matrix)
    aws s3 sync --no-sign-request \
        "${S3_ROOT}/${s}/assemblies/year1_freeze_assembly_v2/dipcall/" \
        "${dest}/dipcall/" \
        --exclude "*" --include "*.dip.vcf.gz*" --include "*.dip.bed"
    touch "${dest}/.complete"
done

echo "[$(date -Iseconds)] all ${#SAMPLES[@]} samples done."
echo "[$(date -Iseconds)] next: sbatch ${HAPLI_BENCH}/hprc_scale.sbatch  (from a login node)"
