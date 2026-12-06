#!/usr/bin/env bash
# Cleanup script for ORIX after Option C & Option D runs complete and outputs are synced back.
# Verifies final Parquet tables & best_model.pt exist before removing scratch/temp files.

set -euo pipefail

WORK="/mnt/data/u/${USER}/hapli-ismb"
OUT_C="${WORK}/out/option_c"
OUT_D="${WORK}/out/option_d"

echo "[ORIX CLEANUP] Checking final artifacts..."
ls -lh "${OUT_C}"/*.parquet "${OUT_D}"/run_v1/best_model.pt 2>/dev/null || {
    echo "WARNING: Not all expected final artifacts exist yet; refusing destructive purge." >&2
    exit 1
}

# Remove rolling checkpoint (keep best_model.pt), temp bundle copies, and compress logs
rm -f "${OUT_D}"/run_v1/checkpoint_latest.pt
if [[ -d "${WORK}/logs" ]]; then
    tar -cf - -C "${WORK}" logs | gzip > "${WORK}/logs_archive.tar.gz"
    rm -rf "${WORK}/logs"
fi
echo "[ORIX CLEANUP] Remaining footprint:"
du -sh "${WORK}"
find "${WORK}" | wc -l
