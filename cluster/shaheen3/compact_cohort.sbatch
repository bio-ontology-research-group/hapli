#!/usr/bin/env bash
#SBATCH --job-name=hapli-compact
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=00:25:00
#SBATCH --output=/scratch/%u/hapli-ismb/logs/compact_%j.out
#SBATCH --error=/scratch/%u/hapli-ismb/logs/compact_%j.err
set -euo pipefail

WORK="/scratch/${USER}/hapli-ismb"
BW="/scratch/${USER}/bandwidth/hapli-ismb"
echo "[$(date -Is)] Starting HPRC2 cohort compaction, adversarial relocation audit & verified purge on $(hostname)"

"${WORK}/src/cluster/shaheen3/with-hapli-sqsh" python3 "${WORK}/src/cluster/shaheen3/compact_and_audit_cohort.py" \
    --work-dir "${WORK}" \
    --bandwidth-dir "${BW}" \
    --out-parquet "${WORK}/warehouse/hprc2_cohort_units.parquet" \
    --out-summary "${WORK}/warehouse/hprc2_cohort_summary.json" \
    --out-reloc-audit "${WORK}/warehouse/hprc2_reloc_adversarial.json" \
    --purge-verified-wave-fastas

echo "=== Disk usage after verified purge ==="
du -sh "${WORK}/warehouse" "${WORK}/waves" "${BW}/wave_in" 2>/dev/null || true
find "${WORK}/warehouse" -maxdepth 2 -ls
echo "[$(date -Is)] COMPACT COMPLETE"
