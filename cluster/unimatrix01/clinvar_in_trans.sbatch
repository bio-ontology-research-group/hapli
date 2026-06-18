#!/usr/bin/env bash
#SBATCH --job-name=hapli-B1.5-clinvar
#SBATCH --partition=debug
#SBATCH --cpus-per-task=8
#SBATCH --mem=32G
#SBATCH --time=02:00:00
#SBATCH --output=/storage/hapli-bench/logs/clinvar_in_trans_%j.out
#SBATCH --error=/storage/hapli-bench/logs/clinvar_in_trans_%j.err
#
# B1.5 — Synthetic ClinVar in-trans compound-het detection benchmark.
#
# - Selects pathogenic variant pairs in known recessive genes from ClinVar.
# - Builds 50 synthetic phased VCFs with the pair in trans (hap1 carries v1, hap2 carries v2)
#   and 50 controls with the pair in cis (both on hap1).
# - Runs `hapli analyze` on each; tabulates precision/recall of compound_het_lof=True
#   on the in-trans set with the in-cis set as negative control.
#
# Submit:
#   ssh unimatrix01 'cd /storage/hapli-bench && sbatch clinvar_in_trans.sbatch'
#
# Inspect:
#   ssh unimatrix01 'squeue -u hohndor'
#   ssh unimatrix01 'scontrol show job <id>'   # sacct is down on unimatrix01

set -euo pipefail

HAPLI_BENCH="${HAPLI_BENCH:-/storage/hapli-bench}"
SRC="${HAPLI_BENCH}/src"
BENCH="${SRC}/benchmarks/compound_het"
WORK="/scratch/${SLURM_JOB_ID:-clinvar_local}"
RESULTS="${HAPLI_BENCH}/results/clinvar_in_trans"
CLINVAR_VCF="${HAPLI_BENCH}/refs/clinvar.vcf.gz"
REF="${HAPLI_BENCH}/refs/GRCh38.fa"
GFF="${HAPLI_BENCH}/refs/gencode.v45.annotation.gff3"

mkdir -p "$WORK" "$RESULTS"
cd "$SRC"

# 1. Select pathogenic in-trans pairs from ClinVar in recessive genes (writes manifest)
echo "[$(date -Iseconds)] selecting ClinVar in-trans pairs"
uv run python3 "${BENCH}/fetch.py" \
    --clinvar "$CLINVAR_VCF" \
    --recessive-gene-list "${SRC}/benchmarks/compound_het/recessive_genes.tsv" \
    --n-cases 50 \
    --out-manifest "${WORK}/manifest.tsv"

# 2. Build synthetic phased VCFs (50 in-trans + 50 in-cis controls)
echo "[$(date -Iseconds)] building synthetic VCFs"
uv run python3 "${BENCH}/prepare.py" \
    --manifest "${WORK}/manifest.tsv" \
    --reference "$REF" \
    --out-dir "${WORK}/synthetic"

# 3. Run hapli analyze on each synthetic case
echo "[$(date -Iseconds)] running hapli analyze on all cases"
while IFS=$'\t' read -r CASE_ID GENE VCF CONFIG; do
    [[ -z "$CASE_ID" || "$CASE_ID" == case_id ]] && continue
    OUT="${WORK}/results/${CASE_ID}"
    mkdir -p "$OUT"
    uv run hapli analyze \
        --gene "$GENE" --sample "$CASE_ID" \
        --vcf "$VCF" --reference "$REF" --gff "$GFF" \
        --output-dir "$OUT" \
        > "${OUT}/${CASE_ID}.log" 2>&1 \
        || { echo "  WARN: ${CASE_ID} ${GENE} exit=$?"; continue; }
done < "${WORK}/synthetic/manifest.tsv"

# 4. Score precision / recall of compound_het_lof on in-trans vs in-cis
echo "[$(date -Iseconds)] scoring precision/recall"
uv run python3 "${BENCH}/analyze.py" \
    --results-dir "${WORK}/results" \
    --manifest "${WORK}/synthetic/manifest.tsv" \
    --out "${RESULTS}/compound_het_precision_recall.tsv"

# 5. Persist the manifest + result to /storage; scratch is auto-cleaned
cp "${WORK}/manifest.tsv" "${RESULTS}/clinvar_pair_manifest.tsv"
cp "${WORK}/synthetic/manifest.tsv" "${RESULTS}/synthetic_case_manifest.tsv"

echo "[$(date -Iseconds)] done."
echo "  precision/recall  → ${RESULTS}/compound_het_precision_recall.tsv"
echo "  pull back:  scp unimatrix01:${RESULTS}/*.tsv benchmarks/compound_het/results/"
