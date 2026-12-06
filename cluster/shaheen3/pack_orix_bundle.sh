#!/usr/bin/env bash
# Pack the compact Shaheen III -> ORIX GPU work bundle (~20 GB, <25 files)
# and transfer cleanly via rsync (run on Shaheen III login node; compute nodes have no outbound network).
# Zero raw FASTAs or uncompressed PDBs ever cross to ORIX!

set -euo pipefail

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
WAREHOUSE="${SCRATCH_ROOT}/warehouse"
BUNDLE="${SCRATCH_ROOT}/orix_gpu_bundle"
ORIX_DEST="${1:-orix:/mnt/data/u/${USER}/hapli-ismb/bundle/}"

mkdir -p "${BUNDLE}"

# Copy ONLY compact Parquet tables + 3 single-environment LMDBs (zero small files!)
for f in \
    bench_tier1.parquet \
    bench_tier2.parquet \
    bench_tier3.parquet \
    bench_tier4.parquet \
    hprc2_units.parquet \
    hprc2_mc_units.parquet \
    train_splits.parquet \
    manifest.jsonl
do
    [[ -f "${WAREHOUSE}/${f}" ]] && cp -u "${WAREHOUSE}/${f}" "${BUNDLE}/${f}"
done

for db in unique_alleles.lmdb afdb_human_v4.lmdb reg_1mb_windows.lmdb; do
    if [[ -d "${WAREHOUSE}/${db}" ]]; then
        mkdir -p "${BUNDLE}/${db}"
        cp -u "${WAREHOUSE}/${db}/data.mdb" "${BUNDLE}/${db}/data.mdb"
    fi
done

echo "Bundle footprint:"
du -sh "${BUNDLE}"
echo "Bundle file count (inodes): $(find "${BUNDLE}" | wc -l)"

echo "Syncing bundle -> ${ORIX_DEST}"
rsync -avh --partial --progress "${BUNDLE}/" "${ORIX_DEST}"
