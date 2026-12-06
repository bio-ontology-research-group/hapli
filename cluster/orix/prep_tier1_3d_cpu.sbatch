#!/usr/bin/env bash
#SBATCH --job-name=hapli-3d-prep
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=01:00:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/prep_3d_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/prep_3d_%j.err
#
# Prepares 3D structures & dependencies on ORIX `cpu-only` (ZERO GPU hours spent on I/O/install!):
#   1. Updates Pixi env with ThermoMPNN-D deps (`omegaconf`, `pytorch-lightning`, `torchmetrics`, `pandas`)
#      and verifies CUDA PyTorch remains intact.
#   2. Downloads Tsuboyama Zenodo 7992926 `AlphaFold_model_PDBs.zip` (14 MB) and streams all PDBs
#      directly into a 2-inode LMDB `bundle/tsuboyama_pdbs.lmdb` (zero unpacked PDBs!).
#   3. Clones `ai4protein/ProSST` (for official 3D PDB structure tokenizer) into `ext_models/ProSST`.
#   4. Annotates existing Tier 1 `MaskedESM2` scores with exact 3D Cβ distances (`<8Å` vs `>=8Å`)
#      using `tsuboyama_pdbs.lmdb` + `afdb_human_v4.lmdb` and runs `evaluate_all.py` so we immediately
#      get the first 3D contact vs. allosteric collapse adversarial audit on MaskedESM2!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export RATTLER_CACHE_DIR="/mnt/data/u/${USER}/cache/rattler"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export TORCH_HOME="/mnt/data/u/${USER}/esm2"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
EXT="${WORK}/ext_models"
MANIFEST="${SRC}/cluster/orix/pixi.toml"
mkdir -p "${BUNDLE}" "${EXT}" "${WORK}/logs"

echo "[$(date -Is)] [1/4] Updating Pixi env on $(hostname) (cpu-only)..."
pixi install --manifest-path "${MANIFEST}"
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${MANIFEST}" python3 -c "
import torch, omegaconf, pytorch_lightning, torchmetrics, pandas
assert torch.version.cuda is not None
print('PIXI 3D ENV OK | torch:', torch.__version__, '| cuda:', torch.version.cuda)
"

echo "[$(date -Is)] [2/4] Cloning ai4protein/ProSST for 3D structure quantizer..."
if [[ ! -d "${EXT}/ProSST/.git" ]]; then
    git clone --depth 1 "https://github.com/ai4protein/ProSST.git" "${EXT}/ProSST"
fi

echo "[$(date -Is)] [3/4] Streaming Zenodo 7992926 AlphaFold_model_PDBs.zip (14 MB) -> tsuboyama_pdbs.lmdb..."
TMPZ="/tmp/tsuboyama_pdbs_${SLURM_JOB_ID}.zip"
trap 'rm -f "${TMPZ}"' EXIT
if [[ ! -s "${BUNDLE}/tsuboyama_pdbs.lmdb/data.mdb" ]]; then
    curl -fL "https://zenodo.org/records/7992926/files/AlphaFold_model_PDBs.zip?download=1" -o "${TMPZ}"
    PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${MANIFEST}" python3 - "${TMPZ}" "${BUNDLE}/tsuboyama_pdbs.lmdb" <<'PY'
import sys, zipfile
from pathlib import Path
from hapli.core.storage import LMDBBlobStore

zpath, lmdb_dir = Path(sys.argv[1]), Path(sys.argv[2])
batch = []
with zipfile.ZipFile(zpath, "r") as zf:
    for name in zf.namelist():
        if name.startswith("__MACOSX/") or Path(name).name.startswith("._") or not name.endswith(".pdb"):
            continue
        stem = Path(name).name  # e.g. 1PIN.pdb or 2K5P.pdb
        raw = zf.read(name)
        batch.append((stem, raw))
        batch.append((stem.removesuffix(".pdb"), raw))
with LMDBBlobStore(lmdb_dir, map_size_bytes=2 << 30, sync=False) as db:
    n = db.put_bytes_batch(batch)
print(f"Streamed {n} Tsuboyama PDB keys into {lmdb_dir} (2 inodes)")
PY
    rm -f "${TMPZ}"
fi

echo "[$(date -Is)] [4/4] Computing 3D Cβ distances (<8Å vs >=8Å) for Tier 1 MaskedESM2 scores & running Adversarial Audit..."
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${MANIFEST}" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${BUNDLE}/tsuboyama_pdbs.lmdb" \
    "${BUNDLE}/afdb_human_v4.lmdb" \
    "${WORK}/out/tier1_eval/option_c_protein_scores.parquet" <<'PY'
import re, sys
from pathlib import Path
import pyarrow as pa, pyarrow.parquet as pq
from hapli.core.storage import LMDBBlobStore
from hapli.interpretation.structural_scorers import min_pairwise_cb_distance, parse_pdb_cb_coords

t1_pq, tsu_lmdb, afdb_lmdb, sc_pq = [Path(x) for x in sys.argv[1:5]]
t1_rows = pq.read_table(t1_pq).to_pylist()
# Map protein_sha256 -> (assay_id, positions_1based)
mut_re = re.compile(r"[A-Za-z](\d+)[A-Za-z]")
sha_meta = {}
for r in t1_rows:
    sha = r["protein_sha256"]
    if sha not in sha_meta:
        pos = [int(m.group(1)) for m in mut_re.finditer(r.get("mutant", ""))]
        sha_meta[sha] = (r["source"], r["assay_id"], r["gene"], pos)

cb_cache = {}
tsu_db = LMDBBlobStore(tsu_lmdb, readonly=True) if (tsu_lmdb / "data.mdb").exists() else None
afdb_db = LMDBBlobStore(afdb_lmdb, readonly=True) if (afdb_lmdb / "data.mdb").exists() else None

def get_cb(source, assay_id, gene):
    key = (source, assay_id)
    if key in cb_cache:
        return cb_cache[key]
    raw = None
    if source == "tsuboyama_2023" and tsu_db is not None:
        raw = tsu_db.get_bytes(assay_id) or tsu_db.get_bytes(assay_id.replace("|", "_")) or tsu_db.get_bytes(gene)
    cb = parse_pdb_cb_coords(raw) if raw else {}
    cb_cache[key] = cb
    return cb

sc_rows = pq.read_table(sc_pq).to_pylist()
populated = 0
near_n = 0
far_n = 0
for r in sc_rows:
    meta = sha_meta.get(r["protein_sha256"])
    if not meta:
        continue
    src, aid, gene, pos = meta
    if len(pos) >= 2:
        cb = get_cb(src, aid, gene)
        if cb:
            d = min_pairwise_cb_distance(cb, pos)
            if d is not None:
                r["min_cb_distance_angstrom"] = d
                populated += 1
                if d < 8.0:
                    near_n += 1
                else:
                    far_n += 1

if tsu_db: tsu_db.close()
if afdb_db: afdb_db.close()

tmp = sc_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(sc_rows), tmp, compression="zstd")
tmp.replace(sc_pq)
print(f"Annotated 3D Cβ distances: {populated}/{len(sc_rows)} alleles (<8Å={near_n}, >=8Å={far_n})")
PY

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${MANIFEST}" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${WORK}/out/tier1_eval" \
    --out-dir "${WORK}/out/tier1_eval"

echo "=== Updated Table 1 (with <8Å vs >=8Å 3D Stratification!) ==="
cat "${WORK}/out/tier1_eval/table1_dms_epistasis.tsv"
echo "=== Updated Adversarial Review ==="
cat "${WORK}/out/tier1_eval/adversarial_review.md"
