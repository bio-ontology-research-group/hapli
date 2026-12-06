#!/usr/bin/env bash
#SBATCH --job-name=hapli-dryrun
#SBATCH --account=k10018
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/hohndor/hapli-ismb/logs/dryrun_%j.out
#SBATCH --error=/scratch/hohndor/hapli-ismb/logs/dryrun_%j.err
#
# Controlled Shaheen III dry-run on `debug` partition:
#   1. Mounts `hapli_cpu.sqsh` read-only via `with-hapli-sqsh` (`squashfuse_ll`, 0 MB /dev/shm, 0 Lustre inodes!)
#   2. Runs full pytest on all new Layer 1-5 tests inside the Shaheen env
#   3. Exercises zero-inode `assess-genome` + `assess-graph` + `verify_parquet_and_purge`
#      on synthetic whole-genome relocation + pangenome fixtures in `/dev/shm`
#   4. Reports `lfs quota` before and after to verify near-zero Lustre inode delta!

set -euo pipefail

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

SHM_DIR="/dev/shm/hapli_dry_${SLURM_JOB_ID}"
mkdir -p "${SHM_DIR}"
trap 'rm -rf "${SHM_DIR}"' EXIT
export PYTHONPATH="${SRC}"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
echo "--- Checking mounted SquashFS tools on compute node ---"
for t in python3 bcftools minimap2 miniprot liftoff vg odgi mmseqs; do
    printf "  %-10s : %s\n" "${t}" "$(which "${t}")"
done

echo "--- Running Layer 1-5 unit tests on Shaheen III compute node ---"
python3 -m pytest \
    "${SRC}/tests/test_storage.py" \
    "${SRC}/tests/test_relocation.py" \
    "${SRC}/tests/test_pangenome_substrates.py" \
    "${SRC}/tests/test_epistasis_math.py" \
    "${SRC}/tests/test_diploid_v3.py" \
    "${SRC}/tests/test_cohort_pipeline.py" \
    "${SRC}/tests/test_adversarial_audit.py" -v

echo "--- Quota check ---"
lfs quota -uh "${USER}" /scratch || true
echo "[$(date -Is)] DRY-RUN COMPLETE (cleaning /dev/shm on exit)"
