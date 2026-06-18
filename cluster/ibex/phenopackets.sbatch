#!/usr/bin/env bash
#SBATCH --job-name=hapli-B1.4-pp
#SBATCH --account=c2014
#SBATCH --partition=batch
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=24:00:00
#SBATCH --output=/ibex/scratch/projects/c2014/hapli-bench/logs/phenopackets_%j.out
#SBATCH --error=/ibex/scratch/projects/c2014/hapli-bench/logs/phenopackets_%j.err
#
# B1.4 — Phenopacket benchmark comparator runs.
#
# Drives all the head-to-head tools on the curated phenopacket-store subset:
#   - hapli analyze + hapli prioritize (jaccard, resnik, indigena*)
#   - SvAnna
#   - AnnotSV
#   * INDIGENA only runs if the model bundle is present in resources/indigena/v1/
#
# Sequential within one allocation — each per-case run is small (<1 min total
# across tools) and Snakemake's rule-level fan-out is overkill for ~500 cases.
# If yield grows past ~2000 cases, switch to a job array (one task per case batch).
#
# Submit:
#   ssh ibex 'cd /ibex/scratch/projects/c2014/hapli-bench && sbatch phenopackets.sbatch'

set -euo pipefail

HAPLI_BENCH="${HAPLI_BENCH:-/ibex/scratch/projects/c2014/hapli-bench}"
SRC="${HAPLI_BENCH}/src"
BENCH="${SRC}/benchmarks/phenopackets"
PP_STORE="${HAPLI_BENCH}/phenopacket-store"
RESULTS="${HAPLI_BENCH}/results/phenopackets"
REF="${HAPLI_BENCH}/refs/GRCh38.fa"
GFF="${HAPLI_BENCH}/refs/gencode.v45.annotation.gff3"

# External tool data dirs / models — adjust per cluster install
SVANNA_DATA="${HAPLI_BENCH}/svanna_data"
ANNOTSV_ANNOT="${HAPLI_BENCH}/annotsv_annotations"
INDIGENA_MODEL="${SRC}/resources/indigena/v1"
HCOP="${SRC}/resources/indigena/hcop_human_mouse.tsv"
HPO_OBO="${SRC}/resources/indigena/hp.obo"
HPOA="${SRC}/resources/indigena/phenotype.hpoa"
GENE2PHENO="${SRC}/resources/indigena/genes_to_phenotype.txt"

mkdir -p "$RESULTS"/{hapli_analyses,hapli_prioritize,svanna,annotsv,summary}

cd "$SRC"

# 1. Filter phenopacket-store down to parseable cases (writes a manifest TSV)
if [[ ! -f "${BENCH}/manifest.tsv" ]]; then
    echo "[$(date -Iseconds)] curating phenopacket subset"
    uv run python3 "${BENCH}/prepare.py" \
        --store "$PP_STORE" \
        --reference "$REF" --gff "$GFF" \
        --manifest "${BENCH}/manifest.tsv" \
        --out-dir "${BENCH}/cases"
fi

N_CASES=$(awk 'NR>1' "${BENCH}/manifest.tsv" | wc -l)
echo "[$(date -Iseconds)] N_CASES=${N_CASES}"

# 2. Drive each case through every comparator. Each tool writes a per-case TSV;
#    analyze.py joins them into the final rank-of-causal-gene table.
while IFS=$'\t' read -r CASE_ID GENE HPO_TERMS VCF VARIANT_CLASS; do
    [[ -z "$CASE_ID" || "$CASE_ID" == case_id ]] && continue
    CASE_DIR="${BENCH}/cases/${CASE_ID}"
    HPL_DIR="${RESULTS}/hapli_analyses/${CASE_ID}"
    mkdir -p "$HPL_DIR"

    echo "[$(date -Iseconds)] ${CASE_ID} | gene=${GENE} | class=${VARIANT_CLASS}"

    # --- hapli analyze (per-gene; restrict to the gene panel for the case) ---
    while IFS=, read -r G; do
        [[ -z "$G" ]] && continue
        uv run hapli analyze \
            --gene "$G" --sample "$CASE_ID" \
            --vcf "$VCF" --reference "$REF" --gff "$GFF" \
            --output-dir "$HPL_DIR" \
            >/dev/null 2>&1 || true
    done < <(awk -F'\t' 'NR>1{print $1}' "${SRC}/benchmarks/1000g_acmg/acmg_sf_v3_2.tsv")

    # --- hapli prioritize (jaccard, always available) ---
    uv run hapli prioritize \
        --sample "$CASE_ID" --hpo "$HPO_TERMS" \
        --analyses "${HPL_DIR}/${CASE_ID}_*_analysis.json" \
        --phenotype-scorer jaccard \
        --gene2pheno "$GENE2PHENO" \
        --output "${RESULTS}/hapli_prioritize/${CASE_ID}.jaccard.tsv" \
        --include-zero \
        2>>"${RESULTS}/hapli_prioritize/jaccard.errors.log" || true

    # --- hapli prioritize (resnik, requires HPO obo + HPOA) ---
    if [[ -f "$HPO_OBO" && -f "$HPOA" ]]; then
        uv run hapli prioritize \
            --sample "$CASE_ID" --hpo "$HPO_TERMS" \
            --analyses "${HPL_DIR}/${CASE_ID}_*_analysis.json" \
            --phenotype-scorer resnik \
            --hpo-obo "$HPO_OBO" --hpoa "$HPOA" --gene2pheno "$GENE2PHENO" \
            --output "${RESULTS}/hapli_prioritize/${CASE_ID}.resnik.tsv" \
            --include-zero \
            2>>"${RESULTS}/hapli_prioritize/resnik.errors.log" || true
    fi

    # --- hapli prioritize (indigena, requires checkpoint + HCOP) ---
    if [[ -f "${INDIGENA_MODEL}/entity_embeddings.pt" && -f "$HCOP" ]]; then
        uv run hapli prioritize \
            --sample "$CASE_ID" --hpo "$HPO_TERMS" \
            --analyses "${HPL_DIR}/${CASE_ID}_*_analysis.json" \
            --phenotype-scorer indigena \
            --indigena-model "$INDIGENA_MODEL" --hcop "$HCOP" \
            --output "${RESULTS}/hapli_prioritize/${CASE_ID}.indigena.tsv" \
            --include-zero \
            2>>"${RESULTS}/hapli_prioritize/indigena.errors.log" || true
    fi

    # --- SvAnna (requires svanna-cli + data dir) ---
    if command -v svanna-cli >/dev/null && [[ -d "$SVANNA_DATA" ]]; then
        # Pass HPO terms as repeated --phenotype-term flags
        SVANNA_FLAGS=$(echo "$HPO_TERMS" | tr ',' '\n' | sed 's/^/--phenotype-term /' | tr '\n' ' ')
        svanna-cli prioritize -d "$SVANNA_DATA" \
            --vcf "$VCF" $SVANNA_FLAGS \
            --output-format tsv --out-dir "${RESULTS}/svanna" --prefix "$CASE_ID" \
            >/dev/null 2>>"${RESULTS}/svanna/errors.log" || true
    fi

    # --- AnnotSV (requires AnnotSV + annotation dir) ---
    if command -v AnnotSV >/dev/null && [[ -d "$ANNOTSV_ANNOT" ]]; then
        AnnotSV \
            -SVinputFile "$VCF" \
            -outputFile "${RESULTS}/annotsv/${CASE_ID}.annotsv.tsv" \
            -annotationsDir "$ANNOTSV_ANNOT" \
            -genomeBuild GRCh38 \
            >/dev/null 2>>"${RESULTS}/annotsv/errors.log" || true
    fi
done < "${BENCH}/manifest.tsv"

# 3. Build the rank-of-causal-gene table per tool × variant class
echo "[$(date -Iseconds)] aggregating per-tool ranks → summary tables"
uv run python3 "${BENCH}/analyze.py" \
    --manifest "${BENCH}/manifest.tsv" \
    --results-dir "$RESULTS" \
    --out "${RESULTS}/summary/rank_of_causal_gene.tsv"

echo "[$(date -Iseconds)] done. Pull back with:"
echo "  scp ibex:${RESULTS}/summary/rank_of_causal_gene.tsv benchmarks/phenopackets/results/"
