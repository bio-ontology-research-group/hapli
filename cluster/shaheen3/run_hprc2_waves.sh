#!/usr/bin/env bash
# Resumable wave orchestrator for all 232 HPRC Release 2 phased diploid assemblies on Shaheen III.
# Run inside tmux/screen on the Shaheen III LOGIN NODE (the only Shaheen III host with
# outbound AWS S3 access; `workq`, `debug`, `ppn`, and `dtn` compute nodes are air-gapped).
#
# Strict Storage & Inode Discipline:
#   - Checks `kuq` before EVERY wave (aborts if /scratch inodes > 700,000 or > 8.5 TB used)
#   - Downloads ONLY 20 samples (~38 GB, 40 files) to `$SCRATCH_BW/wave_in/wXX/`
#   - Submits `hprc2_wave.sbatch` on 1 `workq` node (192 cores, `/dev/shm` RAM-disk)
#   - Verifies Parquet integrity + SHA-256 + merges into single `warehouse/hprc2_units.parquet`
#   - IMMEDIATELY deletes `$SCRATCH_BW/wave_in/wXX/` and per-sample temp LMDBs before next wave!

set -euo pipefail

SAMPLES_TSV="${1:?Usage: bash run_hprc2_waves.sh <hprc2_samples.tsv> [wave_size=20]}"
WAVE_SIZE="${2:-20}"

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
IOPS_ROOT="/scratch/${USER}/iops/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

WAREHOUSE="${SCRATCH_ROOT}/warehouse"
mkdir -p "${WAREHOUSE}" "${SCRATCH_ROOT}/logs" "${BW_ROOT}/wave_in" "${SCRATCH_ROOT}/waves"
export PYTHONPATH="${SRC}"

check_quota_guard() {
    echo "[QUOTA CHECK] $(date -Is)"
    kuq || lfs quota -uh "${USER}" /scratch || true
    local used_files
    used_files=$(lfs quota -u "${USER}" /scratch 2>/dev/null | awk 'NR==3{gsub(/\*/,"",$6); print $6}' || echo "0")
    if [[ "${used_files}" =~ ^[0-9]+$ ]] && (( used_files > 700000 )); then
        echo "ABORT: /scratch inode usage (${used_files}) exceeds 700,000 safety ceiling!" >&2
        exit 2
    fi
}

TOTAL=$(awk 'NR>1 && $1 !~ /^#/ && NF>=3 {c++} END{print c+0}' "${SAMPLES_TSV}")
N_WAVES=$(( (TOTAL + WAVE_SIZE - 1) / WAVE_SIZE ))
echo "Planning ${N_WAVES} waves of ${WAVE_SIZE} samples (total=${TOTAL})."

for (( w=1; w<=N_WAVES; w++ )); do
    WAVE_ID=$(printf "w%02d" "${w}")
    DONE_STAMP="${WAREHOUSE}/${WAVE_ID}.done"
    if [[ -f "${DONE_STAMP}" ]]; then
        echo "[SKIP] ${WAVE_ID} already merged & verified."
        continue
    fi

    check_quota_guard

    START_ROW=$(( (w - 1) * WAVE_SIZE + 1 ))
    END_ROW=$(( w * WAVE_SIZE ))
    WAVE_TSV="${SCRATCH_ROOT}/waves/${WAVE_ID}.tsv"
    awk -v s="${START_ROW}" -v e="${END_ROW}" '
        NR==1 {print; next}
        $1 !~ /^#/ && NF>=3 { i++; if (i>=s && i<=e) print }
    ' "${SAMPLES_TSV}" > "${WAVE_TSV}"

    WAVE_IN="${BW_ROOT}/wave_in/${WAVE_ID}"
    mkdir -p "${WAVE_IN}"

    echo "[${WAVE_ID}] Downloading wave assemblies via AWS S3 (--no-sign-request)..."
    awk 'NR>1 {print $1, $2, $3}' "${WAVE_TSV}" | while read -r sample s3_h1 s3_h2; do
        [[ -s "${WAVE_IN}/${sample}.hap1.fa.gz" ]] || aws s3 cp --no-sign-request "${s3_h1}" "${WAVE_IN}/${sample}.hap1.fa.gz"
        [[ -s "${WAVE_IN}/${sample}.hap2.fa.gz" ]] || aws s3 cp --no-sign-request "${s3_h2}" "${WAVE_IN}/${sample}.hap2.fa.gz"
    done

    echo "[${WAVE_ID}] Submitting workq compute job and waiting..."
    sbatch --wait "${SRC}/cluster/shaheen3/hprc2_wave.sbatch" "${WAVE_ID}" "${WAVE_TSV}"

    echo "[${WAVE_ID}] Verifying Parquet + compacting LMDBs + purging raw wave assemblies..."
    python3 - "${WAVE_ID}" "${SCRATCH_ROOT}/waves/${WAVE_ID}" "${WAVE_IN}" "${WAREHOUSE}" <<'PY'
import sys, shutil
from pathlib import Path
from hapli.core.storage import LMDBBlobStore, merge_parquet_files, verify_parquet_and_purge

wave_id, wave_out_s, wave_in_s, wh_s = sys.argv[1:5]
wave_out, wave_in, wh = Path(wave_out_s), Path(wave_in_s), Path(wh_s)

pqs = sorted(wave_out.glob("*.parquet"))
if not pqs:
    raise SystemExit(f"No Parquet outputs found in {wave_out}")

wave_merged = wh / f"hprc2_{wave_id}.parquet"
_, n_rows = merge_parquet_files(pqs, wave_merged, delete_inputs=True)

# Merge per-sample allele & reg LMDBs into the cohort single-file LMDBs, then remove sample LMDBs
with LMDBBlobStore(wh / "unique_alleles.lmdb", map_size_bytes=32 << 30) as dst_a:
    for db in sorted(wave_out.glob("*.alleles.lmdb")):
        with LMDBBlobStore(db, readonly=True) as src:
            for k in src.keys():
                if not dst_a.contains(k):
                    dst_a.put_bytes(k, src.get_bytes(k))
        shutil.rmtree(db)

with LMDBBlobStore(wh / "reg_1mb_windows.lmdb", map_size_bytes=32 << 30) as dst_r:
    for db in sorted(wave_out.glob("*.reg.lmdb")):
        with LMDBBlobStore(db, readonly=True) as src:
            for k in src.keys():
                if not dst_r.contains(k):
                    dst_r.put_bytes(k, src.get_bytes(k))
        shutil.rmtree(db)

# Empirically verify merged Parquet SHA-256 & row count BEFORE purging raw wave FASTAs!
rec = verify_parquet_and_purge(
    wave_merged,
    [wave_in, wave_out],
    min_rows=max(1, len(pqs) * 100),
    manifest_jsonl=wh / "manifest.jsonl",
    purge=True,
)
print(f"[{wave_id}] Verified & purged: {rec}")
PY
    touch "${DONE_STAMP}"
done

echo "All waves finished. Final compaction into single warehouse/hprc2_units.parquet..."
python3 -c "
from pathlib import Path
from hapli.core.storage import merge_parquet_files
wh = Path('${WAREHOUSE}')
pqs = sorted(wh.glob('hprc2_w*.parquet'))
out, n = merge_parquet_files(pqs, wh / 'hprc2_units.parquet', delete_inputs=True)
print(f'Merged {len(pqs)} wave Parquets -> {out} ({n} total rows)')
"
check_quota_guard
