#!/usr/bin/env bash
#SBATCH --job-name=hapli-1samp-pilot
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=02:00:00
#SBATCH --output=/scratch/hohndor/hapli-ismb/logs/pilot_1samp_%j.out
#SBATCH --error=/scratch/hohndor/hapli-ismb/logs/pilot_1samp_%j.err
#
# Mandatory 1-sample HPRC2 RAM/Runtime Pilot on Shaheen III `workq` (AMD Genoa, 192c / 384 GB):
# Empirically measures Peak RSS, wall-clock time, /dev/shm footprint, and real biological copy
# classifications across ALL ~19,500 GENCODE v45 protein-coding genes on ONE real HPRC2 diploid
# assembly (`HG00408`) BEFORE calibrating `MAX_PAR` for 232-sample production waves!

set -euo pipefail

SAMPLE="${1:-HG00408}"
THREADS="${2:-32}"
SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

export PYTHONPATH="${SRC}"
REF="${BW_ROOT}/refs/GRCh38.fa"
GFF="${BW_ROOT}/refs/gencode.v45.annotation.gff3.gz"
IN_DIR="${BW_ROOT}/wave_in/pilot_${SAMPLE}"
OUT_DIR="${SCRATCH_ROOT}/pilot_${SAMPLE}"
SHM_DIR="/dev/shm/hapli_pilot_${SLURM_JOB_ID}"
mkdir -p "${OUT_DIR}" "${SHM_DIR}"
trap 'rm -rf "${SHM_DIR}"' EXIT

echo "[$(date -Is)] sample=${SAMPLE} node=$(hostname) job=${SLURM_JOB_ID}"
echo "Input FASTAs:"
ls -lh "${IN_DIR}/${SAMPLE}.hap1.fa.gz" "${IN_DIR}/${SAMPLE}.hap2.fa.gz"

/usr/bin/time -v python3 -m hapli.cli.main assess-genome \
    --sample "${SAMPLE}" \
    --hap1 "${IN_DIR}/${SAMPLE}.hap1.fa.gz" \
    --hap2 "${IN_DIR}/${SAMPLE}.hap2.fa.gz" \
    --reference "${REF}" \
    --gff "${GFF}" \
    --out-parquet "${OUT_DIR}/${SAMPLE}.parquet" \
    --allele-lmdb "${SHM_DIR}/alleles.lmdb" \
    --reg-lmdb "${SHM_DIR}/reg.lmdb" \
    --tmp-dir "${SHM_DIR}" \
    --threads "${THREADS}"

echo "=== Peak /dev/shm footprint before cleanup ==="
du -sh "${SHM_DIR}" "${SHM_DIR}"/* 2>/dev/null || true

echo "=== Real Biological Audit of ${SAMPLE} (~19,500 protein-coding genes) ==="
python3 - "${OUT_DIR}/${SAMPLE}.parquet" "${SHM_DIR}/alleles.lmdb" "${SHM_DIR}/reg.lmdb" <<'PY'
import collections, sys
from pathlib import Path
import pyarrow.parquet as pq
from hapli.core.storage import LMDBBlobStore

pq_p, a_db, r_db = [Path(x) for x in sys.argv[1:4]]
tbl = pq.read_table(pq_p)
rows = tbl.to_pylist()
print(f"Parquet: {pq_p} | rows={len(rows)} | size={pq_p.stat().st_size/1e6:.2f} MB")
print("Unique genes:", len({r["gene"] for r in rows}))
print("copy_type counts:", dict(sorted(collections.Counter(r["copy_type"] for r in rows).items())))
print("orf_intact counts:", dict(collections.Counter(r["orf_intact"] for r in rows)))
print("relocation_chrom_changed:", sum(1 for r in rows if r["relocation_chrom_changed"]))
print("frameshift_restored:", sum(1 for r in rows if r["frameshift_restored"]))
reloc = [r for r in rows if r["copy_type"] in ("relocated_intact", "dispersed_dup", "processed_retrocopy")][:10]
for r in reloc:
    print(f"  example {r['copy_type']}: gene={r['gene']} hap={r['haplotype']} contig={r['contig']} cov={r['coverage']:.2f} id={r['sequence_identity']:.3f} exons={r['exon_count_obs']}/{r['exon_count_ref']} orf={r['orf_intact']}")
with LMDBBlobStore(a_db, readonly=True) as db:
    print(f"unique mutated protein alleles in sample: {db.count()}")
with LMDBBlobStore(r_db, readonly=True) as db:
    print(f"1-Mb regulatory windows extracted: {db.count()}")
PY

echo "[$(date -Is)] 1-SAMPLE PILOT COMPLETE"
