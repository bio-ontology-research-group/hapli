#!/usr/bin/env bash
#SBATCH --job-name=hapli-t1-tmpnn
#SBATCH --partition=pi-hohndor
#SBATCH --qos=pi-hohndor
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=128G
#SBATCH --gres=gpu:1
#SBATCH --time=00:45:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_tmpnn_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/tier1_tmpnn_%j.err
#
# Tier 1 3D-Structural Showdown: ThermoMPNN (additive) vs. ThermoMPNN-D (Siamese 3D epistatic)
# on ORIX H200 across:
#   1. Tsuboyama Mega-scale STRICTLY stratified into `thermompnn_d_heldout_test` (zero leakage
#      via official `mega_splits.pkl`!) vs `thermompnn_d_tsuboyama_train_val` (audit-only!)
#   2. Human ProteinGym multi-mutant assays (100% ZERO-SHOT external validation via AFDB v6 PDBs!)
#
# Zero CPU downloads on GPU node: `mega_splits.pkl`, `tsuboyama_pdbs.lmdb`, and `afdb_human_v4.lmdb`
# are pre-staged in `bundle/`.

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
export PIXI_CACHE_DIR="/mnt/data/u/${USER}/cache/pixi"
export HF_HOME="/mnt/data/u/${USER}/cache/huggingface"

WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
EXT_TMPNN="${WORK}/ext_models/ThermoMPNN-D"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/tier1_3d_showdown"
mkdir -p "${OUT_DIR}" "${WORK}/logs"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
nvidia-smi --query-gpu=name,memory.total --format=csv

UTIL_CSV="${WORK}/logs/tier1_tmpnn_${SLURM_JOB_ID}_util.csv"
nvidia-smi --query-gpu=timestamp,index,utilization.gpu,memory.used --format=csv -l 10 > "${UTIL_CSV}" &
MON_PID=$!
trap 'kill ${MON_PID} 2>/dev/null || true' EXIT

PYTHONPATH="${SRC}:${EXT_TMPNN}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${BUNDLE}/tsuboyama_pdbs.lmdb" \
    "${BUNDLE}/afdb_human_v4.lmdb" \
    "${BUNDLE}/mega_splits.pkl" \
    "${BUNDLE}/pg_human_uniprot.json" \
    "${EXT_TMPNN}" \
    "${OUT_DIR}/scores_thermompnn_d.parquet" <<'PY'
import collections, gzip, json, os, pickle, re, sys, tempfile, time, types
from pathlib import Path

# Stub optional training logger `wandb` (imported unconditionally by thermompnn.train_thermompnn)
if "wandb" not in sys.modules:
    sys.modules["wandb"] = types.ModuleType("wandb")

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
from omegaconf import OmegaConf
from torch.utils.data import DataLoader

from hapli.core.storage import LMDBBlobStore
from hapli.interpretation.epistasis import classify_epistasis
from hapli.interpretation.structural_scorers import min_pairwise_cb_distance, parse_pdb_cb_coords

from thermompnn.datasets.dataset_utils import Mutation
from thermompnn.datasets.v2_datasets import tied_featurize_mut
from thermompnn.ssm_utils import load_pdb
from thermompnn.train_thermompnn import parse_cfg
from thermompnn.trainer.v2_trainer import TransferModelPLv2, TransferModelPLv2Siamese
from v2_ssm import SSMDataset, run_double, run_single_ssm

ALPHABET = "ACDEFGHIKLMNPQRSTVWYX"
AA_TO_IDX = {a: i for i, a in enumerate(ALPHABET)}
MUT_RE = re.compile(r"([A-Za-z])(\d+)([A-Za-z])")

t1_pq, tsu_lmdb_p, afdb_lmdb_p, splits_pkl, pg_map_json, tmpnn_dir_s, out_pq_s = sys.argv[1:8]
tmpnn_dir = Path(tmpnn_dir_s)
out_pq = Path(out_pq_s)

# 1. Load official ThermoMPNN-D train/val/test split to prevent train/test leakage!
with open(splits_pkl, "rb") as fh:
    msplits = pickle.load(fh)
test_domains = set(msplits.get("test", []))
val_domains = set(msplits.get("val", []))
train_domains = set(msplits.get("train", []))
print(f"Loaded official mega_splits.pkl: train={len(train_domains)}, val={len(val_domains)}, test={len(test_domains)}")

pg_uniprot_map = json.loads(Path(pg_map_json).read_text()) if Path(pg_map_json).exists() else {}

# 2. Load ThermoMPNN single + ThermoMPNN-D double ensembles (3 checkpoints each)
def _load_cfg(yaml_name: str):
    local = OmegaConf.load(tmpnn_dir / "examples/configs/local.yaml")
    local.platform.thermompnn_dir = str(tmpnn_dir)
    aux = OmegaConf.load(tmpnn_dir / "examples/configs" / yaml_name)
    return parse_cfg(OmegaConf.merge(local, aux))

cfg_s = _load_cfg("single.yaml")
cfg_d = _load_cfg("epistatic.yaml")

models_s = [
    TransferModelPLv2.load_from_checkpoint(str(tmpnn_dir / f"model_weights/ThermoMPNN-ens{k}.ckpt"), cfg=cfg_s).model.cuda().eval()
    for k in (1, 2, 3)
]
models_d = [
    TransferModelPLv2Siamese.load_from_checkpoint(str(tmpnn_dir / f"model_weights/ThermoMPNN-D-ens{k}.ckpt"), cfg=cfg_d).model.cuda().eval()
    for k in (1, 2, 3)
]
print("Loaded ThermoMPNN (3-ens additive) + ThermoMPNN-D (3-ens Siamese epistatic) onto H200")

# 3. Group Tier 1 double mutants by (source, assay_id)
t1_rows = pq.read_table(t1_pq).to_pylist()
by_assay = collections.defaultdict(list)
for r in t1_rows:
    by_assay[(r["source"], r["assay_id"])].append(r)

tsu_db = LMDBBlobStore(Path(tsu_lmdb_p), readonly=True)
afdb_db = LMDBBlobStore(Path(afdb_lmdb_p), readonly=True) if (Path(afdb_lmdb_p) / "data.mdb").exists() else None

def _score_one_protein(pdb_bytes: bytes, rows: list[dict], model_label: str) -> list[dict]:
    if pdb_bytes[:2] == b"\x1f\x8b":
        pdb_bytes = gzip.decompress(pdb_bytes)
    cb_coords = parse_pdb_cb_coords(pdb_bytes)

    with tempfile.NamedTemporaryFile(suffix=".pdb", delete=False) as tf:
        tf.write(pdb_bytes)
        tmp_pdb = Path(tf.name)
    try:
        pdb = load_pdb(str(tmp_pdb), None)
        pdb_seq = pdb["seq"]
        L = len(pdb_seq)

        # Match mutations against PDB sequence (0-based index)
        valid_rows = []
        pos_list, wt_list, mut_list = [], [], []
        for r in rows:
            ms = MUT_RE.findall(r.get("mutant", ""))
            if len(ms) != 2:
                continue
            (w1, p1_s, m1), (w2, p2_s, m2) = ms
            p1, p2 = int(p1_s) - 1, int(p2_s) - 1
            if not (0 <= p1 < L and 0 <= p2 < L):
                continue
            if pdb_seq[p1] != w1 or pdb_seq[p2] != w2:
                continue
            if w1 not in AA_TO_IDX or m1 not in AA_TO_IDX or w2 not in AA_TO_IDX or m2 not in AA_TO_IDX:
                continue
            valid_rows.append((r, p1, p2, w1, m1, w2, m2))
            pos_list.append([p1, p2])
            wt_list.append([AA_TO_IDX[w1], AA_TO_IDX[w2]])
            mut_list.append([AA_TO_IDX[m1], AA_TO_IDX[m2]])

        if not valid_rows:
            return []

        # Additive 3-model ensemble: ddG_add = ddG(m1) + ddG(m2)
        with torch.no_grad():
            ddg_mats = [run_single_ssm(dict(pdb), cfg_s, ms)[0].detach().cpu().numpy() for ms in models_s]
        ddg_mat = np.mean(ddg_mats, axis=0)  # [L, 21]

        # Epistatic Siamese 3-model ensemble on exact double mutants
        pos_t = torch.tensor(pos_list, dtype=torch.long)
        wt_t = torch.tensor(wt_list, dtype=torch.long)
        mut_t = torch.tensor(mut_list, dtype=torch.long)
        ds = SSMDataset(pos_t, wt_t, mut_t)
        bs = min(4096, len(ds))
        loader = DataLoader(ds, batch_size=bs, shuffle=False, num_workers=0)

        pdb_d = dict(pdb)
        pdb_d["mutation"] = Mutation([0], ["A"], ["A"], [0.0], "")
        batch = tied_featurize_mut([pdb_d])
        X, S, mask, lengths, chain_M, chain_enc, res_idx, _, _, _, _, _ = batch
        X = torch.nan_to_num(X.cuda(), nan=0.0)
        S, mask, chain_M, chain_enc, res_idx = S.cuda(), mask.cuda(), chain_M.cuda(), chain_enc.cuda(), res_idx.cuda()

        epi_preds = []
        with torch.no_grad():
            for md in models_d:
                all_hid, mpnn_emb, _, mpnn_edges = md.prot_mpnn(X, S, mask, chain_M, res_idx, chain_enc)
                pr = run_double(all_hid, mpnn_emb, cfg_d, loader, bs, md, X, mask, mpnn_edges)
                epi_preds.append(np.atleast_1d(np.asarray(pr, dtype=np.float32)))
        ddg_jnt = np.mean(epi_preds, axis=0)

        out = []
        for idx, (r, p1, p2, w1, m1, w2, m2) in enumerate(valid_rows):
            da = float(ddg_mat[p1, AA_TO_IDX[m1]])
            db = float(ddg_mat[p2, AA_TO_IDX[m2]])
            ddg_add = da + db
            dj = float(ddg_jnt[idx])
            # Convert ddG (destabilizing > 0) to fitness convention (higher = more stable/fitter)
            s_add = -ddg_add
            s_jnt = -dj
            res = s_jnt - s_add  # = -(ddg_joint - ddg_add) = -dddG_pred
            d_cb = min_pairwise_cb_distance(cb_coords, [p1 + 1, p2 + 1])
            out.append({
                "transcript": r["assay_id"],
                "haplotype": 1,
                "protein_sha256": r["protein_sha256"],
                "model_name": model_label,
                "n_variants": 2,
                "s_additive": round(s_add, 6),
                "s_joint": round(s_jnt, 6),
                "residual": round(res, 6),
                "ddg_additive_kcal": round(ddg_add, 6),
                "ddg_joint_kcal": round(dj, 6),
                "dddg_epistasis_kcal": round(dj - ddg_add, 6),
                "min_cb_distance_angstrom": d_cb,
                "max_seq_separation": abs(p2 - p1),
                "epistasis_class": classify_epistasis(s_add, s_jnt, res),
            })
        return out
    finally:
        tmp_pdb.unlink(missing_ok=True)
        Path(str(tmp_pdb) + ".renum.pdb").unlink(missing_ok=True)

t0 = time.time()
all_scores = []
counts = collections.Counter()
for (src, aid), grp in sorted(by_assay.items()):
    if src == "tsuboyama_2023":
        pdb_b = tsu_db.get_bytes(aid) or tsu_db.get_bytes(aid.replace("|", "_"))
        if not pdb_b:
            continue
        if aid in test_domains:
            lbl = "thermompnn_d_tsuboyama_heldout_test"
        elif aid in val_domains:
            lbl = "thermompnn_d_tsuboyama_val_seen"
        else:
            lbl = "thermompnn_d_tsuboyama_train_seen"
        sc = _score_one_protein(pdb_b, grp, lbl)
        all_scores.extend(sc)
        counts[lbl] += len(sc)
    elif src == "proteingym_v1.3" and afdb_db is not None and aid in pg_uniprot_map:
        acc = pg_uniprot_map[aid]
        pdb_b = afdb_db.get_bytes(acc)
        if not pdb_b:
            continue
        sc = _score_one_protein(pdb_b, grp, "thermompnn_d_human_pg_zeroshot")
        all_scores.extend(sc)
        counts["thermompnn_d_human_pg_zeroshot"] += len(sc)

tsu_db.close()
if afdb_db:
    afdb_db.close()

print(f"ThermoMPNN-D scoring complete in {time.time() - t0:.1f}s | counts={dict(counts)}")
out_pq.parent.mkdir(parents=True, exist_ok=True)
tmp_pq = out_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(all_scores), tmp_pq, compression="zstd")
tmp_pq.replace(out_pq)
PY

kill "${MON_PID}" 2>/dev/null || true
echo "=== GPU Util Stats ==="
python3 - "${UTIL_CSV}" <<'PY'
import csv, statistics, sys
vals = [float(r[2].replace("%","").strip()) for i, r in enumerate(csv.reader(open(sys.argv[1]))) if i > 0 and len(r) >= 3]
if vals:
    print(f"n={len(vals)} | min={min(vals):.0f}% | median={statistics.median(vals):.1f}% | mean={statistics.mean(vals):.1f}% | max={max(vals):.0f}%")
PY
echo "[$(date -Is)] THERMOMPNN-D GPU JOB COMPLETE"
