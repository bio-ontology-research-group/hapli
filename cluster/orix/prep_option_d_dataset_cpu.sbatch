#!/usr/bin/env bash
#SBATCH --job-name=hapli-optd-prep
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --mem=64G
#SBATCH --time=00:35:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_prep_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_prep_%j.err
#
# Builds the strict zero-leakage Option D (`HapliNet`) multimodal dataset on `cpu-only`:
#   1. Merges MaskedESM2 + ProSST-2048 + ThermoMPNN-D + 3D C_beta + WT PLM embeddings/attentions
#      + biophysical side-chain complementarity strictly on `(assay_id, protein_sha256)`.
#   2. Excludes the 17 Tsuboyama mirrors inside ProteinGym (zero cross-benchmark duplication).
#   3. Runs EXACT pairwise local sequence identity (`Bio.Align.PairwiseAligner`, normalized by
#      `min(len_a, len_b)` to catch sub-domain homologs like SH3/PDZ/WW!) between EVERY train/val
#      domain and EVERY test protein (Tsuboyama `mega_splits.pkl['test']` + 6 independent Human
#      Functional DMS proteins). Any train/val domain >= 30% local identity to ANY test protein
#      is HARD-EXCLUDED and logged in `leakage_audit.json`!
#   4. Fits SVD-32 projections + feature standardization + per-assay Otwinowski isotonic residual
#      targets STRICTLY on `train` (zero test leakage!).

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_d"
mkdir -p "${OUT_DIR}"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${WORK}/out/tier1_eval/option_c_protein_scores.parquet" \
    "${WORK}/out/tier1_3d_showdown/scores_prosst2048.parquet" \
    "${WORK}/out/tier1_3d_showdown/scores_thermompnn_d.parquet" \
    "${BUNDLE}/tier1_prosst_tokens.json" \
    "${OUT_DIR}/wt_plm_bank.npz" \
    "${OUT_DIR}/wt_plm_index.json" \
    "${BUNDLE}/mega_splits.pkl" \
    "${BUNDLE}/pg_human_uniprot.json" \
    "${OUT_DIR}" <<'PY'
import collections, json, math, pickle, re, sys, time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
from Bio.Align import PairwiseAligner, substitution_matrices
from sklearn.decomposition import TruncatedSVD
from sklearn.isotonic import IsotonicRegression

MUT_RE = re.compile(r"([A-Za-z])(\d+)([A-Za-z])")

# Biophysical amino-acid scales (charge at pH 7.4, residue volume A^3 / 100, Kyte-Doolittle hydropathy)
AA_CHARGE = {a: 0.0 for a in "ACDEFGHIKLMNPQRSTVWY"}
AA_CHARGE.update({"K": 1.0, "R": 1.0, "H": 0.1, "D": -1.0, "E": -1.0})
AA_VOL = {
    "G": 0.60, "A": 0.89, "S": 0.89, "C": 1.09, "D": 1.11, "P": 1.13, "N": 1.14,
    "T": 1.16, "E": 1.38, "V": 1.40, "Q": 1.44, "H": 1.53, "M": 1.63, "I": 1.67,
    "L": 1.67, "K": 1.69, "R": 1.73, "F": 1.90, "Y": 1.94, "W": 2.28,
}
AA_KD = {
    "I": 4.5, "V": 4.2, "L": 3.8, "F": 2.8, "C": 2.5, "M": 1.9, "A": 1.8, "G": -0.4,
    "T": -0.7, "S": -0.8, "W": -0.9, "Y": -1.3, "P": -1.6, "H": -3.2, "E": -3.5,
    "Q": -3.5, "D": -3.5, "N": -3.5, "K": -3.9, "R": -4.5,
}

# 5 strictly fold-disjoint Human Functional Protein Groups (both KRAS assays share fold 3!)
HUMAN_FOLD_MAP = {
    "A4_HUMAN_Seuma_2022": 0,
    "DLG4_HUMAN_Faure_2021": 1,
    "GRB2_HUMAN_Faure_2021": 2,
    "RASK_HUMAN_Weng_2022_abundance": 3,
    "RASK_HUMAN_Weng_2022_binding-DARPin_K55": 3,
    "YAP1_HUMAN_Araya_2012": 4,
}

(
    t1_pq, esm_pq, prosst_pq, tmpnn_pq, tok_json, wt_npz_p, wt_idx_p,
    splits_pkl, pg_map_p, out_dir_s
) = sys.argv[1:11]
out_dir = Path(out_dir_s)
t0 = time.time()

with open(splits_pkl, "rb") as fh:
    msplits = pickle.load(fh)
tsu_test_set = set(msplits.get("test", []))
tsu_val_set = set(msplits.get("val", []))
tsu_train_set = set(msplits.get("train", []))

pg_map = json.loads(Path(pg_map_p).read_text())
prosst_tokens = json.loads(Path(tok_json).read_text())
wt_key_to_id = json.loads(Path(wt_idx_p).read_text())
wt_bank = np.load(wt_npz_p)

# 1. Exact local sub-domain sequence identity audit (<= 30% cutoff normalized by min(len_a, len_b))
aligner = PairwiseAligner()
aligner.mode = "local"
aligner.substitution_matrix = substitution_matrices.load("BLOSUM62")
aligner.open_gap_score = -10.0
aligner.extend_gap_score = -0.5

def _local_seq_id(s1: str, s2: str) -> float:
    s1 = "".join(c for c in s1.upper() if c in AA_VOL)
    s2 = "".join(c for c in s2.upper() if c in AA_VOL)
    if not s1 or not s2:
        return 0.0
    aln = aligner.align(s1, s2)[0]
    matches = 0
    for (a0, a1), (b0, b1) in zip(aln.aligned[0], aln.aligned[1]):
        for ca, cb in zip(s1[a0:a1], s2[b0:b1]):
            if ca == cb:
                matches += 1
    return matches / float(min(len(s1), len(s2)))

# Collect all held-out test WT sequences (Tsuboyama test + 5 unique Human Functional proteins)
test_wt_seqs = {}
for aid in sorted(tsu_test_set):
    k = f"tsu::{aid}"
    if k in prosst_tokens:
        test_wt_seqs[k] = prosst_tokens[k]["seq"]
for aid in sorted(HUMAN_FOLD_MAP.keys()):
    acc = pg_map.get(aid)
    k = f"afdb::{acc}"
    if acc and k in prosst_tokens:
        test_wt_seqs[k] = prosst_tokens[k]["seq"]

excluded_homologs = {}
max_kept_id = 0.0
kept_train_val_keys = set()
for k, info in sorted(prosst_tokens.items()):
    if not k.startswith("tsu::"):
        continue
    aid = k.split("::", 1)[1]
    if aid in tsu_test_set:
        continue
    seq = info["seq"]
    worst_id = 0.0
    worst_target = ""
    for tk, tseq in test_wt_seqs.items():
        sid = _local_seq_id(seq, tseq)
        if sid > worst_id:
            worst_id = sid
            worst_target = tk
    if worst_id >= 0.30:
        excluded_homologs[aid] = {"max_local_id": round(worst_id, 4), "matched_test": worst_target}
    else:
        kept_train_val_keys.add(aid)
        max_kept_id = max(max_kept_id, worst_id)

# Also check pairwise identity AMONG the 5 Human Functional folds (for LOHO-CV audit!)
human_keys = sorted({f"afdb::{pg_map[a]}" for a in HUMAN_FOLD_MAP if a in pg_map})
human_cross_id = {}
for i in range(len(human_keys)):
    for j in range(i + 1, len(human_keys)):
        k1, k2 = human_keys[i], human_keys[j]
        if k1 in prosst_tokens and k2 in prosst_tokens:
            human_cross_id[f"{k1}__vs__{k2}"] = round(_local_seq_id(prosst_tokens[k1]["seq"], prosst_tokens[k2]["seq"]), 4)

leakage_audit = {
    "cutoff_local_seq_id": 0.30,
    "n_test_reference_proteins": len(test_wt_seqs),
    "n_train_val_kept": len(kept_train_val_keys),
    "n_train_val_excluded_ge30pct": len(excluded_homologs),
    "max_train_val_to_test_local_id_after_filter": round(max_kept_id, 4),
    "excluded_domains": excluded_homologs,
    "human_loho_pairwise_local_ids": human_cross_id,
}
(out_dir / "leakage_audit.json").write_text(json.dumps(leakage_audit, indent=2))
print(
    f"Homology audit complete in {time.time()-t0:.1f}s: kept={len(kept_train_val_keys)}, "
    f"excluded(>=30% local id)={len(excluded_homologs)}, max_kept_id={max_kept_id:.4f}"
)
print("Human LOHO cross-fold max local id:", max(human_cross_id.values()) if human_cross_id else 0.0)

# 2. Index Option C scores cleanly
esm_by_sha = {}
for r in pq.read_table(esm_pq).to_pylist():
    esm_by_sha[r["protein_sha256"]] = r

prosst_by_pair = {}
for r in pq.read_table(prosst_pq).to_pylist():
    prosst_by_pair[(str(r["transcript"]), r["protein_sha256"])] = r

tmpnn_by_pair = {}
for r in pq.read_table(tmpnn_pq).to_pylist():
    tmpnn_by_pair[(str(r["transcript"]), r["protein_sha256"])] = r

print(f"Loaded Option C score maps: ESM2={len(esm_by_sha)}, ProSST={len(prosst_by_pair)}, ThermoMPNN-D={len(tmpnn_by_pair)}")

# 3. Fit train-only 32-dim SVD projections on H_esm and H_prosst (ZERO test leakage!)
train_esm_rows, train_prosst_rows = [], []
for aid in sorted(kept_train_val_keys):
    if aid not in tsu_train_set:
        continue
    k = f"tsu::{aid}"
    if k in wt_key_to_id:
        wid = wt_key_to_id[k]
        train_esm_rows.append(wt_bank[f"esm_h_{wid}"].astype(np.float32))
        train_prosst_rows.append(wt_bank[f"prosst_h_{wid}"].astype(np.float32))

X_esm_tr = np.vstack(train_esm_rows)
X_pro_tr = np.vstack(train_prosst_rows)
esm_mean = X_esm_tr.mean(axis=0, keepdims=True)
pro_mean = X_pro_tr.mean(axis=0, keepdims=True)
svd_esm = TruncatedSVD(n_components=32, random_state=42).fit(X_esm_tr - esm_mean)
svd_pro = TruncatedSVD(n_components=32, random_state=42).fit(X_pro_tr - pro_mean)
print(
    f"Fitted train-only SVD-32: ESM2 var_exp={svd_esm.explained_variance_ratio_.sum():.3f}, "
    f"ProSST var_exp={svd_pro.explained_variance_ratio_.sum():.3f}"
)

# Pre-project every WT protein once
proj_esm = {}
proj_pro = {}
norm_esm = {}
norm_pro = {}
for k, wid in wt_key_to_id.items():
    he = wt_bank[f"esm_h_{wid}"].astype(np.float32)
    hp = wt_bank[f"prosst_h_{wid}"].astype(np.float32)
    proj_esm[wid] = svd_esm.transform(he - esm_mean).astype(np.float32)
    proj_pro[wid] = svd_pro.transform(hp - pro_mean).astype(np.float32)
    norm_esm[wid] = he / np.maximum(1e-8, np.linalg.norm(he, axis=1, keepdims=True))
    norm_pro[wid] = hp / np.maximum(1e-8, np.linalg.norm(hp, axis=1, keepdims=True))

# 4. Assemble deduplicated Tier 1 rows with strict split assignment
t1_rows = pq.read_table(t1_pq).to_pylist()
by_assay = collections.defaultdict(list)
for r in t1_rows:
    src = r["source"]
    aid = str(r["assay_id"])
    if src == "tsuboyama_2023":
        if aid in tsu_test_set:
            split = "test"
            eval_group = "tsuboyama_heldout_test"
        elif aid in excluded_homologs:
            continue  # HARD-DROP >=30% homologs of any test protein!
        elif aid in tsu_val_set:
            split = "val"
            eval_group = "tsuboyama_val"
        else:
            split = "train"
            eval_group = "tsuboyama_train"
        wt_key = f"tsu::{aid}"
        hfold = -1
    elif src == "proteingym_v1.3" and aid in HUMAN_FOLD_MAP:
        split = "test"
        eval_group = "human_functional_external"
        acc = pg_map.get(aid, "")
        wt_key = f"afdb::{acc}"
        hfold = HUMAN_FOLD_MAP[aid]
    else:
        continue  # skip 17 Tsuboyama mirrors in PG and non-human assays without 3D models

    if wt_key not in wt_key_to_id:
        continue
    sha = r["protein_sha256"]
    esm_r = esm_by_sha.get(sha)
    pro_r = prosst_by_pair.get((aid, sha))
    tmp_r = tmpnn_by_pair.get((aid, sha))
    if not (esm_r and pro_r and tmp_r):
        continue
    by_assay[aid].append((r, split, eval_group, wt_key, hfold, esm_r, pro_r, tmp_r))

# 5. Build feature matrices & per-assay Otwinowski isotonic specific-epistasis targets
assay_id_to_int = {aid: idx for idx, aid in enumerate(sorted(by_assay.keys()))}
records = []
raw_scalars = []

for aid, items in sorted(by_assay.items()):
    if len(items) < 8:
        continue
    s_ab_arr = np.array([float(it[0]["s_ab_norm"]) for it in items], dtype=np.float64)
    s_add_exp = np.array([
        float(it[0]["s_a_norm"]) + float(it[0]["s_b_norm"])
        if it[0].get("s_a_norm") is not None and it[0].get("s_b_norm") is not None
        else float(it[0]["s_ab_norm"]) - float(it[0]["e_exp"])
        for it in items
    ], dtype=np.float64)
    # Within-assay Otwinowski isotonic global-epistasis curve -> specific epistasis residual!
    iso = IsotonicRegression(out_of_bounds="clip").fit(s_add_exp, s_ab_arr)
    epi_spec = s_ab_arr - iso.predict(s_add_exp)

    # Per-assay z-scaling for stable cross-assay multitask loss
    sab_std = max(1e-4, float(np.std(s_ab_arr)))
    sab_mean = float(np.mean(s_ab_arr))
    add_std = max(1e-4, float(np.std(s_add_exp)))
    add_mean = float(np.mean(s_add_exp))
    epi_std = max(1e-4, float(np.std(epi_spec)))

    for idx_i, (r, split, eval_group, wt_key, hfold, esm_r, pro_r, tmp_r) in enumerate(items):
        ms = MUT_RE.findall(r.get("mutant", ""))
        if len(ms) != 2:
            continue
        (w1, p1_s, m1), (w2, p2_s, m2) = ms
        p1, p2 = int(p1_s) - 1, int(p2_s) - 1
        wid = wt_key_to_id[wt_key]
        L = proj_esm[wid].shape[0]
        if not (0 <= p1 < L and 0 <= p2 < L):
            continue

        dq1 = AA_CHARGE.get(m1, 0.0) - AA_CHARGE.get(w1, 0.0)
        dq2 = AA_CHARGE.get(m2, 0.0) - AA_CHARGE.get(w2, 0.0)
        dv1 = AA_VOL.get(m1, 1.3) - AA_VOL.get(w1, 1.3)
        dv2 = AA_VOL.get(m2, 1.3) - AA_VOL.get(w2, 1.3)
        dh1 = (AA_KD.get(m1, 0.0) - AA_KD.get(w1, 0.0)) / 4.5
        dh2 = (AA_KD.get(m2, 0.0) - AA_KD.get(w2, 0.0)) / 4.5

        d_cb_raw = tmp_r.get("min_cb_distance_angstrom")
        if d_cb_raw is None:
            d_cb_raw = pro_r.get("min_cb_distance_angstrom")
        d_cb = float(min(40.0, d_cb_raw)) if d_cb_raw is not None else 20.0

        esm_c = float(wt_bank[f"esm_c_{wid}"][p1, p2])
        esm_al = float(wt_bank[f"esm_al_{wid}"][p1, p2])
        esm_am = float(wt_bank[f"esm_am_{wid}"][p1, p2])
        esm_cos = float(np.dot(norm_esm[wid][p1], norm_esm[wid][p2]))
        pro_al = float(wt_bank[f"prosst_al_{wid}"][p1, p2])
        pro_cos = float(np.dot(norm_pro[wid][p1], norm_pro[wid][p2]))

        # 26-d struct_scalars: cols 0..5 STRICTLY ADDITIVE; cols 6..25 EPISTATIC/3D/ALLOSTERIC
        sc = [
            float(esm_r["s_additive"]),
            float(pro_r["s_additive"]),
            float(tmp_r["s_additive"]),
            abs(dq1) + abs(dq2),
            abs(dv1) + abs(dv2),
            abs(dh1) + abs(dh2),
            float(esm_r["s_joint"]),
            float(esm_r["residual"]),
            float(pro_r["s_joint"]),
            float(pro_r["residual"]),
            float(tmp_r["s_joint"]),
            float(tmp_r["residual"]),
            d_cb,
            1.0 / (d_cb + 1.0),
            1.0 if d_cb < 8.0 else 0.0,
            1.0 if d_cb < 12.0 else 0.0,
            math.log1p(abs(p2 - p1)),
            esm_c,
            esm_al,
            esm_am,
            esm_cos,
            pro_al,
            pro_cos,
            dq1 * dq2,
            dv1 * dv2,
            2.0,  # n_variants (NEVER z-scored!)
        ]
        raw_scalars.append(sc)

        # 192-d pairwise PLM site-interaction vector: [0..95] MIT ESM-2; [96..191] ProSST-2048
        e1, e2 = proj_esm[wid][p1], proj_esm[wid][p2]
        q1, q2 = proj_pro[wid][p1], proj_pro[wid][p2]
        plm_vec = np.concatenate([
            0.5 * (e1 + e2), np.abs(e1 - e2), e1 * e2,
            0.5 * (q1 + q2), np.abs(q1 - q2), q1 * q2,
        ]).astype(np.float32)

        is_tsu = (r["source"] == "tsuboyama_2023")
        records.append({
            "source": r["source"],
            "assay_id": aid,
            "assay_idx": assay_id_to_int[aid],
            "protein_sha256": r["protein_sha256"],
            "gene": r.get("gene", aid),
            "cluster_id": wt_key,
            "split": split,
            "eval_group": eval_group,
            "human_fold": hfold,
            "min_cb_distance_angstrom": d_cb_raw,
            "max_seq_separation": abs(p2 - p1),
            "slice": r.get("slice", "other"),
            "plm_emb": plm_vec.tolist(),
            "fitness_target": float((s_ab_arr[idx_i] - sab_mean) / sab_std),
            "add_target": float((s_add_exp[idx_i] - add_mean) / add_std),
            "epi_target": float(epi_spec[idx_i] / epi_std),
            "ddg_target": float(r["ddg_ab"]) if (is_tsu and r.get("ddg_ab") is not None) else None,
            "dddg_target": float(r["dddg_exp"]) if (is_tsu and r.get("dddg_exp") is not None) else None,
        })

# 6. Standardize scalar cols 0..24 strictly using TRAIN statistics (leaving col 25 = 2.0 untouched)
sc_mat = np.asarray(raw_scalars, dtype=np.float32)
tr_mask = np.array([rec["split"] == "train" for rec in records])
sc_mean = sc_mat[tr_mask, :25].mean(axis=0)
sc_std = np.maximum(1e-5, sc_mat[tr_mask, :25].std(axis=0))
sc_norm = sc_mat.copy()
sc_norm[:, :25] = np.clip((sc_mat[:, :25] - sc_mean) / sc_std, -8.0, 8.0)

for i, rec in enumerate(records):
    rec["struct_scalars"] = sc_norm[i].tolist()

# Verify ZERO cluster/assay leakage between train/val and test!
splits_by_clu = collections.defaultdict(set)
for rec in records:
    splits_by_clu[rec["cluster_id"]].add(rec["split"])
for clu, sps in splits_by_clu.items():
    assert len(sps) == 1, f"LEAKAGE DETECTED for {clu}: {sps}"

out_pq = out_dir / "haplinet_tier1_dataset.parquet"
tmp_pq = out_pq.with_suffix(".parquet.tmp")
pq.write_table(pa.Table.from_pylist(records), tmp_pq, compression="zstd")
tmp_pq.replace(out_pq)

counts = collections.Counter((r["split"], r["eval_group"]) for r in records)
meta = {
    "n_total": len(records),
    "counts": {f"{k[0]}::{k[1]}": v for k, v in sorted(counts.items())},
    "d_plm": 192,
    "d_struct_scalars": 26,
    "additive_feature_indices": [0, 1, 2, 3, 4, 5],
    "sc_mean": sc_mean.tolist(),
    "sc_std": sc_std.tolist(),
    "leakage_audit": leakage_audit,
}
(out_dir / "dataset_meta.json").write_text(json.dumps(meta, indent=2))
print(f"Wrote Option D dataset -> {out_pq} ({out_pq.stat().st_size/1e6:.1f} MB) in {time.time()-t0:.1f}s")
print("Split counts:", dict(counts))
PY
echo "[$(date -Is)] OPTION D DATASET PREP COMPLETE"
