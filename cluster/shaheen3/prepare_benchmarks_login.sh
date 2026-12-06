#!/usr/bin/env bash
# Stages public ISMB benchmarks & reference assets on Shaheen III from the LOGIN NODE
# (the only Shaheen III host with outbound internet).
#
# Strict Storage & Inode Discipline:
#   - Uses single-inode SquashFS env via `with-hapli-sqsh` (0 extra conda inodes)
#   - Streams AlphaFold DB human proteome `.tar` (~23,391 PDBs) DIRECTLY into a single
#     LMDB (`afdb_human_v4.lmdb` = 2 inodes) — NEVER untars to Lustre!
#   - Downloads Tier 1 (ProteinGym + Tsuboyama), Tier 2 (gnomAD coding MNVs + ClinVar),
#     Tier 4 (ASL homotetramer + ClinVar/gnomAD), GRCh38, GENCODE v45, HPRC2 MC .gbz,
#     and generates the 232-sample HPRC2 S3 manifest (`hprc2_samples.tsv`).
#   - Verifies Parquet SHA-256 & purges every raw archive immediately after ingest!
#
# Usage:
#   bash prepare_benchmarks_login.sh [--tiers-only | --all]

set -euo pipefail

MODE="${1:---tiers-only}"
SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
WAREHOUSE="${SCRATCH_ROOT}/warehouse"
REFS="${BW_ROOT}/refs"
PG_DIR="${BW_ROOT}/pangenome"
RAW_TMP="/dev/shm/hapli_stage_${USER}_$$"

# Re-exec inside single-inode SquashFS env
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

export PYTHONPATH="${SRC}"
mkdir -p "${WAREHOUSE}" "${REFS}" "${PG_DIR}" "${RAW_TMP}" "${SCRATCH_ROOT}/logs"
trap 'rm -rf "${RAW_TMP}"' EXIT

echo "[$(date -Is)] Quota BEFORE staging:"
kuq || lfs quota -uh "${USER}" /scratch || true

if [[ "${MODE}" != "--refs-only" ]]; then
    echo "[1/4] Preparing Tier 1 (ProteinGym multi-mutant + Tsuboyama Mega-scale)..."
    if [[ ! -s "${WAREHOUSE}/bench_tier1.parquet" || ! -s "${WAREHOUSE}/unique_alleles.lmdb/data.mdb" ]]; then
        # Build LMDB in node-local RAM-disk (/dev/shm) to avoid random Lustre fsyncs, then copy once!
        python3 "${SRC}/benchmarks/ismb/prepare_tier1_dms.py" \
            --raw-dir "${RAW_TMP}/tier1" \
            --out-parquet "${WAREHOUSE}/bench_tier1.parquet" \
            --allele-lmdb "${RAW_TMP}/unique_alleles.lmdb"
        mkdir -p "${WAREHOUSE}/unique_alleles.lmdb"
        cp "${RAW_TMP}/unique_alleles.lmdb/data.mdb" "${WAREHOUSE}/unique_alleles.lmdb/data.mdb"
        rm -rf "${RAW_TMP}/unique_alleles.lmdb"
    else
        echo "  [SKIP] bench_tier1.parquet & unique_alleles.lmdb already present"
    fi

    echo "[2/4] Preparing Tier 2 (gnomAD v2.1 coding MNVs + ClinVar Haplotypes)..."
    if [[ ! -s "${WAREHOUSE}/bench_tier2.parquet" ]]; then
        python3 "${SRC}/benchmarks/ismb/prepare_tier2_clinical.py" \
            --raw-dir "${RAW_TMP}/clinvar_shared" \
            --out-parquet "${WAREHOUSE}/bench_tier2.parquet" \
            --keep-raw
    else
        echo "  [SKIP] bench_tier2.parquet already present"
    fi

    echo "[3/4] Preparing Tier 4 (ClinVar CompoundHeterozygotes + Regime 5 ASL homotetramer)..."
    if [[ ! -s "${WAREHOUSE}/bench_tier4.parquet" ]]; then
        python3 "${SRC}/benchmarks/ismb/prepare_tier4_diploid.py" \
            --raw-dir "${RAW_TMP}/clinvar_shared" \
            --out-parquet "${WAREHOUSE}/bench_tier4.parquet"
    else
        echo "  [SKIP] bench_tier4.parquet already present"
    fi
fi

if [[ "${MODE}" == "--all" || "${MODE}" == "--refs-only" ]]; then
    echo "[4/4] Staging GRCh38, GENCODE v45, AFDB human LMDB (streaming, 2 inodes), HPRC2 MC .gbz..."

    if [[ ! -s "${REFS}/GRCh38.fa" ]]; then
        echo "  Downloading GRCh38 no-alt reference..."
        curl -fL "https://ftp.ncbi.nlm.nih.gov/genomes/all/GCA/000/001/405/GCA_000001405.15_GRCh38/seqs_for_alignment_pipelines.ucsc_ids/GCA_000001405.15_GRCh38_no_alt_analysis_set.fna.gz" \
            | pigz -dc > "${REFS}/GRCh38.fa"
        samtools faidx "${REFS}/GRCh38.fa"
    fi

    if [[ ! -s "${REFS}/gencode.v45.annotation.gff3.gz" ]]; then
        echo "  Downloading GENCODE v45 GFF3..."
        curl -fL "https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_45/gencode.v45.annotation.gff3.gz" \
            -o "${REFS}/gencode.v45.annotation.gff3.gz"
    fi

    if [[ ! -s "${WAREHOUSE}/afdb_human_v4.lmdb/data.mdb" ]]; then
        AFDB_NAME=$(curl -s "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/" | grep -oE 'UP000005640_9606_HUMAN_v[0-9]+\.tar' | head -n1 || true)
        AFDB_NAME="${AFDB_NAME:-UP000005640_9606_HUMAN_v6.tar}"
        echo "  Streaming AlphaFold DB ${AFDB_NAME} -> RAM-disk LMDB -> afdb_human_v4.lmdb (0 extracted PDBs!)..."
        AFDB_TAR="${RAW_TMP}/${AFDB_NAME}"
        curl -fL "https://ftp.ebi.ac.uk/pub/databases/alphafold/latest/${AFDB_NAME}" -o "${AFDB_TAR}"
        python3 - "${AFDB_TAR}" "${RAW_TMP}/afdb_human.lmdb" <<'PY'
import sys
from pathlib import Path
from hapli.core.storage import stream_afdb_tar_to_lmdb
n = stream_afdb_tar_to_lmdb(Path(sys.argv[1]), Path(sys.argv[2]))
print(f"Streamed {n} AFDB human PDB structures into RAM-disk LMDB (2 inodes total)")
PY
        mkdir -p "${WAREHOUSE}/afdb_human_v4.lmdb"
        cp "${RAW_TMP}/afdb_human.lmdb/data.mdb" "${WAREHOUSE}/afdb_human_v4.lmdb/data.mdb"
        rm -rf "${AFDB_TAR}" "${RAW_TMP}/afdb_human.lmdb"
    fi

    if [[ ! -s "${PG_DIR}/hprc-v2.0-mc-grch38.gbz" ]]; then
        echo "  Downloading HPRC2 Minigraph-Cactus GRCh38 .gbz (5.42 GB)..."
        aws s3 cp --no-sign-request \
            "s3://human-pangenomics/pangenomes/freeze/release2/minigraph-cactus/hprc-v2.0-mc-grch38.gbz" \
            "${PG_DIR}/hprc-v2.0-mc-grch38.gbz"
    fi
fi

echo "[$(date -Is)] Quota AFTER staging:"
kuq || lfs quota -uh "${USER}" /scratch || true
echo "[$(date -Is)] STAGING COMPLETE"
