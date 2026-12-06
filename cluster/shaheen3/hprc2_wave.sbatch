#!/usr/bin/env bash
#SBATCH --job-name=hapli-hprc2-wave
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=03:00:00
#SBATCH --output=/scratch/hohndor/hapli-ismb/logs/hprc2_wave_%j.out
#SBATCH --error=/scratch/hohndor/hapli-ismb/logs/hprc2_wave_%j.err
#
# Runs ONE wave of up to 20 HPRC2 diploid assemblies across ALL ~19,500 protein-coding
# genes on a single 192-core / 384 GB AMD Genoa node on Shaheen III (k10018).
#
# Zero Lustre inode explosion:
#   - Uses single-inode SquashFS env mounted via `with-hapli-sqsh` (`squashfuse_ll`)
#   - Stages + decompresses FASTAs & Liftoff/miniprot tmp inside node-local `/dev/shm`
#   - Emits ONLY 1 ZSTD Parquet file per sample to `$SCRATCH/hapli-ismb/waves/<WAVE>/`
#   - Cleans `/dev/shm/$SLURM_JOB_ID` unconditionally via EXIT trap.

set -euo pipefail

WAVE_ID="${1:?Usage: sbatch hprc2_wave.sbatch <WAVE_ID> <WAVE_MANIFEST_TSV>}"
WAVE_TSV="${2:?Usage: sbatch hprc2_wave.sbatch <WAVE_ID> <WAVE_MANIFEST_TSV>}"

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
IOPS_ROOT="/scratch/${USER}/iops/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

REF="${BW_ROOT}/refs/GRCh38.fa"
GFF="${BW_ROOT}/refs/gencode.v45.annotation.gff3.gz"
WAVE_IN="${BW_ROOT}/wave_in/${WAVE_ID}"
WAVE_OUT="${SCRATCH_ROOT}/waves/${WAVE_ID}"
mkdir -p "${WAVE_OUT}" "${SCRATCH_ROOT}/logs"

# Node-local RAM-disk scratch (0 Lustre inodes!)
SHM_DIR="/dev/shm/hapli_${SLURM_JOB_ID}"
mkdir -p "${SHM_DIR}"
trap 'rm -rf "${SHM_DIR}"' EXIT

echo "[$(date -Is)] wave=${WAVE_ID} node=$(hostname) job=${SLURM_JOB_ID}"

# Empirically calibrated from 1-sample HG00097 pilot (41.5 GB peak RSS/sample) + 4-wave Shaheen III run:
# 6 concurrent samples spiked over 384 GB RAM + 192 GB /dev/shm; 4 concurrent samples x 48 cores = 192 cores
# stays safely under ~200 GB RAM and <100 GB /dev/shm.
MAX_PAR=4
THREADS_PER_SAMPLE=48
export PYTHONPATH="${SRC}"

run_one_sample() {
    set -euo pipefail
    local sample="$1"
    local h1="${WAVE_IN}/${sample}.hap1.fa.gz"
    local h2="${WAVE_IN}/${sample}.hap2.fa.gz"
    local out_pq="${WAVE_OUT}/${sample}.parquet"
    local sample_shm="${SHM_DIR}/${sample}"
    mkdir -p "${sample_shm}"

    if [[ -s "${out_pq}" ]]; then
        echo "[SKIP] ${sample} already emitted ${out_pq}"
        return 0
    fi
    if [[ ! -f "${h1}" || ! -f "${h2}" ]]; then
        echo "[ERROR] Missing FASTAs for ${sample} in ${WAVE_IN}" >&2
        return 1
    fi

    python3 -m hapli.cli.main assess-genome \
        --sample "${sample}" \
        --hap1 "${h1}" \
        --hap2 "${h2}" \
        --reference "${REF}" \
        --gff "${GFF}" \
        --out-parquet "${out_pq}" \
        --allele-lmdb "${sample_shm}/alleles.lmdb" \
        --reg-lmdb "${sample_shm}/reg.lmdb" \
        --tmp-dir "${sample_shm}" \
        --threads "${THREADS_PER_SAMPLE}"

    # Export per-sample unique alleles & reg windows into compact wave Parquet/LMDB merge dir
    mv "${sample_shm}/alleles.lmdb" "${WAVE_OUT}/${sample}.alleles.lmdb" 2>/dev/null || true
    mv "${sample_shm}/reg.lmdb" "${WAVE_OUT}/${sample}.reg.lmdb" 2>/dev/null || true
    rm -rf "${sample_shm}"
    echo "[DONE] ${sample} -> ${out_pq}"
}

export -f run_one_sample
export WAVE_IN WAVE_OUT SHM_DIR SRC REF GFF THREADS_PER_SAMPLE SCRATCH_ROOT BW_ROOT IOPS_ROOT PATH PYTHONPATH

awk 'NR>1 && $1 !~ /^#/ && NF>=1 {print $1}' "${WAVE_TSV}" \
    | xargs -P "${MAX_PAR}" -I {} bash -c 'run_one_sample "$@"' _ {}

echo "[$(date -Is)] wave=${WAVE_ID} COMPLETE"
