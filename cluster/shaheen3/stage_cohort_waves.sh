#!/usr/bin/env bash
# Selects 24 geographically diverse HPRC Release 2 diploid assemblies (4 waves x 6 samples;
# combined with HG00097 = 25 diploid genomes = 50 haplotypes, >1.02M gene-haplotype calls),
# downloads each 6-sample wave via HTTPS (`curl`, zero FUSE overhead!) into `$BW_ROOT/wave_in/w0X/`,
# verifies all 12 FASTAs are > 500 MB, and submits `hprc2_wave.sbatch` immediately per wave!

set -euo pipefail

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"

mkdir -p "${SCRATCH_ROOT}/waves" "${BW_ROOT}/wave_in"

# Select 24 diverse HPRC2 samples evenly strided across the 232-sample manifest (excluding HG00097)
python3 - "${SCRATCH_ROOT}/warehouse/hprc2_samples.tsv" "${SCRATCH_ROOT}/waves/cohort24_selected.tsv" <<'PY'
import sys
from pathlib import Path

src_tsv, out_tsv = Path(sys.argv[1]), Path(sys.argv[2])
lines = [l for l in src_tsv.read_text().splitlines() if l.strip()]
hdr, body = lines[0], [l for l in lines[1:] if not l.startswith("HG00097\t")]
step = max(1, len(body) // 24)
picked = [body[i * step] for i in range(24)]
out_tsv.write_text("\n".join([hdr] + picked) + "\n")
print("Selected 24 diverse HPRC2 samples:", ", ".join(l.split("\t")[0] for l in picked))
PY

for w in 1 2 3 4; do
    WID=$(printf "w%02d" "${w}")
    WTSV="${SCRATCH_ROOT}/waves/${WID}.tsv"
    WIN="${BW_ROOT}/wave_in/${WID}"
    mkdir -p "${WIN}"

    head -n 1 "${SCRATCH_ROOT}/waves/cohort24_selected.tsv" > "${WTSV}"
    SROW=$(( (w - 1) * 6 + 2 ))
    EROW=$(( w * 6 + 1 ))
    sed -n "${SROW},${EROW}p" "${SCRATCH_ROOT}/waves/cohort24_selected.tsv" >> "${WTSV}"

    echo "[$(date -Is)] [${WID}] Downloading 6 diploid assemblies (12 FASTAs) from HPRC S3 HTTPS..."
    PIDS=()
    while IFS=$'\t' read -r sample s1 s2; do
        [[ "${sample}" == "sample" || -z "${sample}" ]] && continue
        u1="${s1/s3:\/\/human-pangenomics\//https://s3-us-west-2.amazonaws.com/human-pangenomics/}"
        u2="${s2/s3:\/\/human-pangenomics\//https://s3-us-west-2.amazonaws.com/human-pangenomics/}"
        f1="${WIN}/${sample}.hap1.fa.gz"
        f2="${WIN}/${sample}.hap2.fa.gz"
        if [[ ! -s "${f1}" || $(stat -c%s "${f1}" 2>/dev/null || echo 0) -lt 500000000 ]]; then
            curl -fsSL --retry 3 -o "${f1}.tmp" "${u1}" && mv "${f1}.tmp" "${f1}" &
            PIDS+=($!)
        fi
        if [[ ! -s "${f2}" || $(stat -c%s "${f2}" 2>/dev/null || echo 0) -lt 500000000 ]]; then
            curl -fsSL --retry 3 -o "${f2}.tmp" "${u2}" && mv "${f2}.tmp" "${f2}" &
            PIDS+=($!)
        fi
    done < "${WTSV}"

    for pid in "${PIDS[@]}"; do
        wait "${pid}"
    done

    N_OK=$(find "${WIN}" -maxdepth 1 -name '*.fa.gz' -size +500M | wc -l)
    echo "[$(date -Is)] [${WID}] Verified ${N_OK}/12 FASTAs (>500 MB each), total=$(du -sh "${WIN}" | awk '{print $1}')"
    if [[ "${N_OK}" -ne 12 ]]; then
        echo "[ERROR] Expected 12 complete FASTAs in ${WIN}, got ${N_OK}" >&2
        exit 1
    fi
    JID=$(sbatch --parsable "${SRC}/cluster/shaheen3/hprc2_wave.sbatch" "${WID}" "${WTSV}")
    echo "[$(date -Is)] [${WID}] Submitted hprc2_wave.sbatch -> job=${JID}"
done
echo "[$(date -Is)] ALL 4 HPRC2 WAVES (24 DIPLOID GENOMES) SUBMITTED!"
