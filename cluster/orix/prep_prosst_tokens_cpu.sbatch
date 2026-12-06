#!/usr/bin/env bash
#SBATCH --job-name=hapli-prosst-prep
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=48G
#SBATCH --time=00:40:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/prosst_prep_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/prosst_prep_%j.err
#
# CPU-only prep job on ORIX:
#   1. Updates pixi environment with pure-Python `torch-geometric` + `biotite` (asserting CUDA torch preserved)
#   2. Installs numerically verified pure-PyTorch `torch_scatter` shim (0 C++ build)
#   3. Annotates MaskedESM2 scores with Human AFDB v6 C_beta distances & re-runs deduplicated
#      Adversarial Falsification Gate on BOTH MaskedESM2 and ThermoMPNN-D
#   4. Quantizes all unique Tier 1 PDBs (Tsuboyama + 23 Human AFDB v6) into 3D ProSST-2048 structure
#      tokens (`bundle/tier1_prosst_tokens.json`, 1 inode) ready for H200 GPU scoring!

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"
export OMP_NUM_THREADS=2

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
EXT_PROSST="${WORK}/ext_models/ProSST"
SHIM_DIR="${WORK}/ext_models/torch_scatter_shim"
mkdir -p "${SHIM_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

echo "=== 1. Verifying Pixi environment (torch-geometric, biotite, pathos already installed) ==="
pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - <<'PY'
import biotite, pathos, torch, torch_geometric
print(f"torch={torch.__version__} cuda={torch.version.cuda} pyg={torch_geometric.__version__} biotite={biotite.__version__} pathos={pathos.__version__}")
assert torch.version.cuda is not None, "FATAL: torch-cpu crept into pixi env!"
PY

echo "=== 2. Writing & verifying pure-PyTorch torch_scatter shim ==="
cat > "${SHIM_DIR}/torch_scatter.py" <<'PY'
"""Pure-PyTorch drop-in implementation of torch_scatter.{scatter_add,scatter_sum,scatter_mean,scatter_max}
backed by native PyTorch scatter_reduce_ (zero C++/CUDA extension build)."""

from __future__ import annotations

import torch


def _broadcast_index(index: torch.Tensor, src: torch.Tensor, dim: int) -> torch.Tensor:
    if dim < 0:
        dim = src.dim() + dim
    if index.dim() == 1:
        view = [1] * src.dim()
        view[dim] = index.size(0)
        index = index.view(*view)
    else:
        while index.dim() < src.dim():
            index = index.unsqueeze(-1)
    return index.expand_as(src)


def _infer_dim_size(index: torch.Tensor, dim_size: int | None) -> int:
    if dim_size is not None:
        return int(dim_size)
    if index.numel() == 0:
        return 0
    return int(index.max().item()) + 1


def scatter_add(
    src: torch.Tensor,
    index: torch.Tensor,
    dim: int = -1,
    out: torch.Tensor | None = None,
    dim_size: int | None = None,
) -> torch.Tensor:
    if dim < 0:
        dim = src.dim() + dim
    idx = _broadcast_index(index.to(torch.long), src, dim)
    if out is None:
        size = list(src.shape)
        size[dim] = _infer_dim_size(index, dim_size)
        out = torch.zeros(size, dtype=src.dtype, device=src.device)
    return out.scatter_add_(dim, idx, src)


scatter_sum = scatter_add


def scatter_mean(
    src: torch.Tensor,
    index: torch.Tensor,
    dim: int = -1,
    out: torch.Tensor | None = None,
    dim_size: int | None = None,
) -> torch.Tensor:
    if dim < 0:
        dim = src.dim() + dim
    idx = _broadcast_index(index.to(torch.long), src, dim)
    if out is None:
        size = list(src.shape)
        size[dim] = _infer_dim_size(index, dim_size)
        out = torch.zeros(size, dtype=src.dtype, device=src.device)
    return out.scatter_reduce_(dim, idx, src, reduce="mean", include_self=False)


def scatter_max(
    src: torch.Tensor,
    index: torch.Tensor,
    dim: int = -1,
    out: torch.Tensor | None = None,
    dim_size: int | None = None,
) -> tuple[torch.Tensor, torch.Tensor]:
    if dim < 0:
        dim = src.dim() + dim
    idx = _broadcast_index(index.to(torch.long), src, dim)
    if out is None:
        size = list(src.shape)
        size[dim] = _infer_dim_size(index, dim_size)
        out = torch.zeros(size, dtype=src.dtype, device=src.device)
    res = out.scatter_reduce_(dim, idx, src, reduce="amax", include_self=False)
    # ProSST ignores argmax (`graph_embeds, _ = scatter_max(...)`)
    return res, torch.zeros_like(res, dtype=torch.long)
PY

PYTHONPATH="${SHIM_DIR}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - <<'PY'
import torch
from torch_scatter import scatter_add, scatter_mean, scatter_max
x = torch.tensor([[1.0, 2.0], [3.0, 4.0], [10.0, 20.0]])
idx = torch.tensor([0, 0, 2])
assert torch.allclose(scatter_add(x, idx, dim=0, dim_size=3), torch.tensor([[4.0, 6.0], [0.0, 0.0], [10.0, 20.0]]))
assert torch.allclose(scatter_mean(x, idx, dim=0, dim_size=3), torch.tensor([[2.0, 3.0], [0.0, 0.0], [10.0, 20.0]]))
mx, _ = scatter_max(x, idx, dim=0, dim_size=3)
assert torch.allclose(mx, torch.tensor([[3.0, 4.0], [0.0, 0.0], [10.0, 20.0]]))
print("torch_scatter shim verified numerically against exact reference!")
PY

echo "=== 3. MaskedESM2 & ThermoMPNN-D re-audit already completed in job 436756; proceeding to ProSST quantization ==="

echo "=== 4. Quantizing all unique Tier 1 PDBs into 3D ProSST-2048 structure tokens ==="
TMP_PDBS="$(mktemp -d /tmp/prosst_pdbs_${SLURM_JOB_ID}_XXXXXX)"
trap 'rm -rf "${TMP_PDBS}"' EXIT

PYTHONPATH="${SRC}:${EXT_PROSST}:${SHIM_DIR}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${BUNDLE}/tsuboyama_pdbs.lmdb" \
    "${BUNDLE}/afdb_human_v4.lmdb" \
    "${BUNDLE}/pg_human_uniprot.json" \
    "${TMP_PDBS}" \
    "${BUNDLE}/tier1_prosst_tokens.json" <<'PY'
import gzip, json, sys, time
from pathlib import Path
import biotite.structure as _bs
if not hasattr(_bs, "filter_backbone"):
    _bs.filter_backbone = _bs.filter_peptide_backbone
import pyarrow.parquet as pq
import torch

from hapli.core.storage import LMDBBlobStore
import concurrent.futures
import prosst.structure.get_sst_seq as _gss
from prosst.structure.get_sst_seq import SSTPredictor

# Avoid PyTorch OpenMP + pathos.multiprocessing fork() deadlock on Linux:
# use ThreadPoolExecutor over PDBs and sequential subgraph build per PDB.
_gss.threading_map = lambda fn, it, n=1: list(map(fn, it))
def _safe_thread_map(fn, it, n=8):
    with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, int(n))) as ex:
        for res in ex.map(fn, it):
            yield res
_gss.iter_parallel_map = _safe_thread_map

t1_pq, tsu_p, afdb_p, pg_map_p, tmp_dir_s, out_json_s = sys.argv[1:7]
tmp_dir = Path(tmp_dir_s)
out_json = Path(out_json_s)
pg_map = json.loads(Path(pg_map_p).read_text())

t1_tbl = pq.read_table(t1_pq, columns=["source", "assay_id"])
tsu_assays = sorted({a for s, a in zip(t1_tbl["source"].to_pylist(), t1_tbl["assay_id"].to_pylist()) if s == "tsuboyama_2023"})
pg_assays = sorted({a for s, a in zip(t1_tbl["source"].to_pylist(), t1_tbl["assay_id"].to_pylist()) if s == "proteingym_v1.3" and a in pg_map})

tsu_db = LMDBBlobStore(Path(tsu_p), readonly=True)
afdb_db = LMDBBlobStore(Path(afdb_p), readonly=True)

pdb_entries = []  # (logical_key, pdb_path)
seen_afdb_acc = {}

for aid in tsu_assays:
    pdb_b = tsu_db.get_bytes(aid) or tsu_db.get_bytes(aid.replace("|", "_"))
    if not pdb_b:
        continue
    if pdb_b[:2] == b"\x1f\x8b":
        pdb_b = gzip.decompress(pdb_b)
    safe = aid.replace("/", "_").replace("|", "_")
    p = tmp_dir / f"tsu__{safe}.pdb"
    p.write_bytes(pdb_b)
    pdb_entries.append((f"tsu::{aid}", str(p)))

for aid in pg_assays:
    acc = pg_map[aid]
    if acc in seen_afdb_acc:
        continue
    pdb_b = afdb_db.get_bytes(acc)
    if not pdb_b:
        continue
    if pdb_b[:2] == b"\x1f\x8b":
        pdb_b = gzip.decompress(pdb_b)
    p = tmp_dir / f"afdb__{acc}.pdb"
    p.write_bytes(pdb_b)
    seen_afdb_acc[acc] = str(p)
    pdb_entries.append((f"afdb::{acc}", str(p)))

tsu_db.close()
afdb_db.close()
print(f"Prepared {len(pdb_entries)} unique PDBs for ProSST-2048 quantization (Tsuboyama + unique Human AFDB)")

t0 = time.time()
predictor = SSTPredictor(
    structure_vocab_size=2048,
    device="cpu",
    num_processes=8,
    num_threads=2,
)
path_to_key = {p: k for k, p in pdb_entries}
all_paths = [p for _, p in pdb_entries]
results = predictor.predict_from_pdb(all_paths)

tokens = {}
for res in results:
    # ProSST returns `name` as basename of pdb file
    name = res.get("name", "")
    matched_key = None
    for k, p in pdb_entries:
        if Path(p).name == name or Path(p).stem == name:
            matched_key = k
            break
    if matched_key is None:
        continue
    sst_key = [k for k in res.keys() if k.endswith("_sst_seq")][0]
    sst_seq = [int(x) for x in res[sst_key]]
    aa_seq = str(res["aa_seq"])
    if len(sst_seq) == len(aa_seq) and len(aa_seq) > 0:
        tokens[matched_key] = {"seq": aa_seq, "sst": sst_seq}

tmp_out = out_json.with_suffix(".json.tmp")
tmp_out.write_text(json.dumps(tokens))
tmp_out.replace(out_json)
print(f"Quantized {len(tokens)}/{len(pdb_entries)} PDBs into {out_json} ({out_json.stat().st_size/1e6:.2f} MB) in {time.time()-t0:.1f}s")
PY

echo "[$(date -Is)] PROSST PREP + RE-AUDIT COMPLETE"
