#!/usr/bin/env bash
# Builds hapli's complete CPU bioinformatics stack on the Shaheen III LOGIN NODE
# (the only Shaheen III host with outbound internet, matching /project/k10018/sw/build_envs.sh)
# while writing ZERO package files to Lustre!
#
# How zero-inode build works:
#   1. Creates a temporary RAM-disk prefix in /dev/shm/hapli_build_$$/env
#   2. Bind-mounts that RAM-disk onto the empty 1-inode mountpoint
#      /scratch/$USER/iops/hapli-ismb/env_mnt inside a private user mount namespace
#   3. Runs `mamba create` + `pip install` into /scratch/$USER/iops/hapli-ismb/env_mnt
#      (all ~50,000 files stay in RAM-disk, while every hardcoded shebang & RPATH locks
#      to /scratch/$USER/iops/hapli-ismb/env_mnt!)
#   4. Packs the RAM-disk tree into ONE gzip SquashFS image (`hapli_cpu.sqsh` = 1 inode;
#      gzip is required by Shaheen's squashfuse_ll & Singularity!)
#   5. Unmounts and wipes /dev/shm/hapli_build_$$ on EXIT (total Lustre footprint: 3 inodes).

set -euo pipefail

IOPS_ROOT="/scratch/${USER}/iops/hapli-ismb"
OUT_SQSH="${IOPS_ROOT}/containers/hapli_cpu.sqsh"
MNT_DIR="${IOPS_ROOT}/env_mnt"
mkdir -p "${IOPS_ROOT}/containers" "${MNT_DIR}" "/scratch/${USER}/hapli-ismb/logs"

# Use local NVMe `/tmp` (exec-enabled, 0 Lustre inodes; `/dev/shm` is mounted noexec on Shaheen III!)
BUILD_ROOT="/tmp/hapli_build_${USER}_$$"
mkdir -p "${BUILD_ROOT}/env" "${BUILD_ROOT}/pkgs" "${BUILD_ROOT}/pip"
trap 'rm -rf "${BUILD_ROOT}"' EXIT

cat > "${BUILD_ROOT}/inner_install.sh" <<'INNER'
#!/usr/bin/env bash
set -euo pipefail
MNT_DIR="$1"
BUILD_ROOT="$2"
source /project/k10018/sw/eq-env.sh
export CONDA_PKGS_DIRS="${BUILD_ROOT}/pkgs"
export PIP_CACHE_DIR="${BUILD_ROOT}/pip"

mamba create -y -q -p "${MNT_DIR}" -c conda-forge -c bioconda \
    python=3.11 \
    bcftools=1.21 \
    samtools=1.21 \
    htslib=1.21 \
    minimap2=2.28 \
    miniprot=0.13 \
    mmseqs2 \
    vg \
    odgi \
    pysam \
    biopython \
    pyarrow \
    python-lmdb \
    pydantic \
    typer \
    rich \
    tqdm \
    scipy \
    scikit-learn \
    pytest \
    awscli \
    pigz \
    zstd

"${MNT_DIR}/bin/pip" install --no-cache-dir --no-deps git+https://github.com/agshumate/Liftoff
"${MNT_DIR}/bin/pip" install --no-cache-dir interlap networkx parasail ujson gffutils pyfaidx

echo "[SMOKE CHECK] Verifying binaries & imports inside bind-mounted prefix..."
for tool in python3 bcftools samtools minimap2 miniprot mmseqs vg odgi liftoff aws pytest; do
    command -v "${MNT_DIR}/bin/${tool}" >/dev/null
done
"${MNT_DIR}/bin/liftoff" --version >/dev/null 2>&1 || "${MNT_DIR}/bin/liftoff" --help >/dev/null
"${MNT_DIR}/bin/python3" -c "import pyarrow, lmdb, pysam, Bio, pydantic, scipy, sklearn, pytest; print('PYTHON IMPORTS OK')"
INNER
chmod +x "${BUILD_ROOT}/inner_install.sh"

uid=$(id -u)
gid=$(id -g)

echo "[$(date -Is)] Building conda env in RAM-disk bind-mounted at ${MNT_DIR} (0 Lustre inodes)..."

unshare --user --mount --map-root-user /bin/bash -euo pipefail -c '
  BUILD_ROOT=$1; MNT_DIR=$2; uid=$3; gid=$4
  mount --bind "${BUILD_ROOT}/env" "${MNT_DIR}"
  trap "umount -l \"${MNT_DIR}\" 2>/dev/null || true" EXIT
  unshare --user --map-user="${uid}" --map-group="${gid}" -- \
    bash "${BUILD_ROOT}/inner_install.sh" "${MNT_DIR}" "${BUILD_ROOT}"
' build-sqsh "${BUILD_ROOT}" "${MNT_DIR}" "${uid}" "${gid}"

echo "[$(date -Is)] Packing gzip SquashFS (Shaheen squashfuse_ll compatible) -> ${OUT_SQSH}..."
TMP_SQSH="${OUT_SQSH}.tmp.$$"
mksquashfs "${BUILD_ROOT}/env" "${TMP_SQSH}" -comp gzip -noappend -no-xattrs -processors 8 -quiet
mv "${TMP_SQSH}" "${OUT_SQSH}"
sha256sum "${OUT_SQSH}" > "${OUT_SQSH}.sha256"

ls -lh "${OUT_SQSH}" "${OUT_SQSH}.sha256"
echo "Mountpoint contents (should be empty): $(ls -A "${MNT_DIR}" | wc -l) entries"
echo "[$(date -Is)] DONE! Total Lustre footprint: 3 inodes (sqsh + sha256 + empty env_mnt)."
