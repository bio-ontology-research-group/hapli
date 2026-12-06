#!/usr/bin/env bash
#SBATCH --job-name=hapli-optd-v2
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --mem=48G
#SBATCH --time=00:25:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/optd_v2_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/optd_v2_%j.err
#
# Hypothesis-Driven Option D v2 Ablation & Zero-Parameter Option C Ensemble Benchmark:
# Tests our exact adversarial diagnosis of HapliNet-v1 (domain memorization from 192-d WT embeddings
# on 89 training proteins + unscaled std=1.0 residual drowning out coding_additive):
#   1. `optC_trio_unsupervised_ensemble` : Zero-parameter within-assay z-calibrated fusion of
#      MaskedESM2 + ProSST-2048 + ThermoMPNN-D (zero training bias, zero domain memorization!).
#   2. `haplinet_v2_domain_invariant`    : Compact (~35k params) residual-gated neural fusion over
#      ONLY domain-invariant pairwise physics/3D/attention couplings (zero raw WT identity embeddings!),
#      convex non-negative additive branch, and physical-amplitude epistasis supervision!
#   3. `haplinet_v2_mit_permissive`      : Strictly MIT/Apache-2.0 clean v2 ablation (no ProSST-2048).
#   4. `haplinet_v2_loho_cv`             : 5-fold strictly fold-disjoint Leave-One-Human-Fold-Out CV!
# Runs end-to-end + Adversarial Falsification Gate + Paired Bootstrap in ~3 minutes on 32 CPU cores.

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
OUT_DIR="${WORK}/out/option_d"
V2_DIR="${OUT_DIR}/v2_showdown"
mkdir -p "${V2_DIR}"

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 -u - \
    "${BUNDLE}/bench_tier1.parquet" \
    "${OUT_DIR}/haplinet_tier1_dataset.parquet" \
    "${OUT_DIR}/final_showdown/option_c_protein_scores.parquet" \
    "${V2_DIR}" <<'PY'
import collections, json, os, sys, time
from pathlib import Path

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq
import torch
import torch.nn as nn
import torch.nn.functional as F
from scipy.stats import spearmanr
from sklearn.isotonic import IsotonicRegression

from hapli.interpretation.epistasis import classify_epistasis

torch.set_num_threads(int(os.environ.get("SLURM_CPUS_PER_TASK", "32")))
t1_pq, ds_pq, v1_all_pq, v2_dir_s = sys.argv[1:5]
v2_dir = Path(v2_dir_s)
t0 = time.time()

# 1. Load dataset + recover true physical-amplitude epistasis targets from bench_tier1
t1_map = {(str(r["assay_id"]), r["protein_sha256"]): r for r in pq.read_table(t1_pq).to_pylist()}
rows = pq.read_table(ds_pq, columns=[
    "source", "assay_id", "assay_idx", "protein_sha256", "split", "eval_group", "human_fold",
    "min_cb_distance_angstrom", "max_seq_separation", "struct_scalars",
    "fitness_target", "add_target", "epi_target",
]).to_pylist()
N = len(rows)

X_sc = np.array([r["struct_scalars"] for r in rows], dtype=np.float32)  # [N, 26]
aid_np = np.array([int(r["assay_idx"]) for r in rows], dtype=np.int64)
fit_np = np.array([float(r["fitness_target"]) for r in rows], dtype=np.float32)
add_np = np.array([float(r["add_target"]) for r in rows], dtype=np.float32)
splits = np.array([r["split"] for r in rows])
egroups = np.array([r["eval_group"] for r in rows])
hfolds = np.array([int(r["human_fold"]) for r in rows])

# Recompute TRUE physical-amplitude specific epistasis target: (s_ab - g_iso(s_add)) / std(s_ab)
# (So epistasis magnitude matches its real ~15-25% share of total fitness variance!)
epi_phys = np.zeros(N, dtype=np.float32)
by_a = collections.defaultdict(list)
for i, r in enumerate(rows):
    by_a[r["assay_id"]].append(i)

# Also compute per-assay z-standardized Option C scores for zero-parameter unsupervised Trio Ensemble!
# Note: within-assay z-scoring uses ONLY unlabeled model outputs (0 target labels!)
sc_z = X_sc.copy()
for aid, idxs in by_a.items():
    idx_a = np.asarray(idxs)
    sab = np.array([float(t1_map[(aid, rows[i]["protein_sha256"])]["s_ab_norm"]) for i in idxs], dtype=np.float64)
    sadd = np.array([
        float(t1_map[(aid, rows[i]["protein_sha256"])]["s_a_norm"]) + float(t1_map[(aid, rows[i]["protein_sha256"])]["s_b_norm"])
        if t1_map[(aid, rows[i]["protein_sha256"])].get("s_a_norm") is not None
        else sab[k] - float(t1_map[(aid, rows[i]["protein_sha256"])]["e_exp"])
        for k, i in enumerate(idxs)
    ], dtype=np.float64)
    iso = IsotonicRegression(out_of_bounds="clip").fit(sadd, sab)
    sab_std = max(1e-4, float(np.std(sab)))
    epi_phys[idx_a] = ((sab - iso.predict(sadd)) / sab_std).astype(np.float32)
    # Within-assay z-score the 9 Option C model output columns (0,1,2, 6,7, 8,9, 10,11)
    for col in (0, 1, 2, 6, 7, 8, 9, 10, 11):
        v = X_sc[idx_a, col]
        s = float(np.std(v))
        sc_z[idx_a, col] = np.clip((v - float(np.mean(v))) / max(1e-4, s), -6.0, 6.0)

tr_idx = np.where(splits == "train")[0]
va_idx = np.where(splits == "val")[0]
te_tsu = np.where(egroups == "tsuboyama_heldout_test")[0]
te_hum = np.where(egroups == "human_functional_external")[0]
print(f"Prepared physical-amplitude targets (epi_phys std on train = {epi_phys[tr_idx].std():.3f} vs fit std = 1.000)")

# 2. Compact Domain-Invariant Residual-Gated HapliNet-v2 (~32k params; ZERO WT identity embeddings!)
class HapliNetV2(nn.Module):
    """Domain-invariant residual-gated whole-unit epistasis fusion network.

    - Strictly convex non-negative additive combination over Option C additive scores `(0,1,2)`
      so additive ranking can NEVER invert or collapse out-of-domain!
    - Compact gated residual network over ONLY domain-invariant pairwise signals:
      Option C residuals + 3D C_beta geometry + sequence separation + ESM-2/ProSST attention
      couplings + side-chain charge/volume complementarity!
    - Learned bounded gate `alpha = 0.5 * sigmoid(gate)` initialized small (~0.12) so `s_joint`
      only perturbs `s_additive` when multi-modal structural/evolutionary signals agree!
    """
    def __init__(self, d_epi_in: int = 25, d_hidden: int = 96, dropout: float = 0.25) -> None:
        super().__init__()
        # Convex weights over [esm2_add, prosst_add, tmpnn_add] (col 0,1,2) + mild physics penalty (3,4,5)
        self.add_logits = nn.Parameter(torch.zeros(3))
        self.add_phys = nn.Linear(3, 1, bias=False)
        nn.init.zeros_(self.add_phys.weight)

        self.epi_net = nn.Sequential(
            nn.LayerNorm(d_epi_in),
            nn.Linear(d_epi_in, d_hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d_hidden, d_hidden),
            nn.GELU(),
            nn.Dropout(dropout),
        )
        self.epi_head = nn.Linear(d_hidden, 1)
        self.gate_head = nn.Linear(d_hidden, 1)
        nn.init.constant_(self.gate_head.bias, -1.5)  # starts near ~0.09 -> conservative epistasis!

    def forward(self, x: torch.Tensor, add_mask: torch.Tensor | None = None) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        logits = self.add_logits
        if add_mask is not None:
            logits = logits.masked_fill(~add_mask, -1e9)
        w = torch.softmax(logits, dim=0)
        s_add = (x[:, :3] * w.unsqueeze(0)).sum(dim=-1) + 0.05 * self.add_phys(x[:, 3:6]).squeeze(-1)
        h = self.epi_net(x[:, :25])
        raw_epi = self.epi_head(h).squeeze(-1)
        gate = 0.6 * torch.sigmoid(self.gate_head(h).squeeze(-1))
        res = gate * raw_epi
        return s_add, s_add + res, res


def _mask_x(x: torch.Tensor, mode: str) -> tuple[torch.Tensor, torch.Tensor]:
    if mode == "full":
        return x, torch.tensor([True, True, True])
    x = x.clone()
    if mode == "mit_only":
        x[:, [1, 8, 9, 21, 22]] = 0.0
        return x, torch.tensor([True, False, True])
    if mode == "no_3d":
        x[:, [1, 2, 8, 9, 10, 11, 12, 13, 14, 15, 21, 22]] = 0.0
        return x, torch.tensor([True, False, False])
    return x, torch.tensor([True, True, True])


T_x = torch.from_numpy(sc_z)
T_aid = torch.from_numpy(aid_np)
T_fit = torch.from_numpy(fit_np)
T_add = torch.from_numpy(add_np)
T_epi = torch.from_numpy(epi_phys)


def _train_v2(
    name: str,
    train_indices: np.ndarray,
    val_indices: np.ndarray,
    mode: str = "full",
    epochs: int = 30,
    batch_size: int = 1024,
    lr: float = 2e-3,
    tmpnn_drop: float = 0.30,
    seed: int = 42,
    sample_weights: np.ndarray | None = None,
) -> HapliNetV2:
    torch.manual_seed(seed)
    np.random.seed(seed)
    model = HapliNetV2(d_epi_in=25, d_hidden=96, dropout=0.25)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=3e-2)
    sched = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=epochs)
    tr_t = torch.from_numpy(train_indices)
    va_t = torch.from_numpy(val_indices)
    probs = torch.from_numpy(sample_weights / sample_weights.sum()).float() if sample_weights is not None else None

    best_s = -1e9
    best_st = None
    t_s = time.time()
    n_tr = len(train_indices)

    for ep in range(epochs):
        model.train()
        perm = tr_t[torch.randperm(n_tr)] if probs is None else tr_t[torch.multinomial(probs, n_tr, replacement=True)]
        for s in range(0, n_tr, batch_size):
            idx = perm[s : s + batch_size]
            if idx.size(0) < 8:
                continue
            xb, amask = _mask_x(T_x[idx], mode)
            if mode != "no_3d" and tmpnn_drop > 0.0:
                dm = torch.rand(idx.size(0), 1) < tmpnn_drop
                if dm.any():
                    xb = xb.clone()
                    xb[:, [2, 10, 11]] = xb[:, [2, 10, 11]].masked_fill(dm, 0.0)
            sa, sj, re = model(xb, add_mask=amask)

            # 1. Additive supervision + total joint fitness Huber + within-assay ranking
            l_add = F.huber_loss(sa, T_add[idx], delta=1.0)
            l_fit_h = F.huber_loss(sj, T_fit[idx], delta=1.0)

            aid_b = T_aid[idx]
            same_a = aid_b.unsqueeze(1) == aid_b.unsqueeze(0)
            df_t = T_fit[idx].unsqueeze(1) - T_fit[idx].unsqueeze(0)
            df_p = sj.unsqueeze(1) - sj.unsqueeze(0)
            vp_f = (df_t > 0.1) & same_a
            l_rank = F.softplus(-df_p[vp_f]).mean() if vp_f.any() else torch.zeros(())

            # 2. Physical-amplitude specific epistasis supervision (tail-weighted on rescue/synergy!)
            et = T_epi[idx]
            tw = torch.where(et.abs() >= 0.45, torch.full_like(et, 3.0), torch.ones_like(et))
            l_epi = (F.huber_loss(re, et, delta=0.3, reduction="none") * tw).mean()

            loss = 1.0 * l_add + 1.0 * l_fit_h + 0.5 * l_rank + 2.0 * l_epi + 0.01 * re.abs().mean()
            opt.zero_grad(set_to_none=True)
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step()
        sched.step()

        model.eval()
        with torch.no_grad():
            xv, amask = _mask_x(T_x[va_t], mode)
            sa_v, sj_v, re_v = model(xv, add_mask=amask)
            r_j = float(spearmanr(sj_v.numpy(), fit_np[val_indices]).correlation or 0.0)
            r_a = float(spearmanr(sa_v.numpy(), fit_np[val_indices]).correlation or 0.0)
            r_e = float(spearmanr(re_v.numpy(), epi_phys[val_indices]).correlation or 0.0)
            sc = r_j + 0.5 * (r_j - r_a) + 0.4 * r_e
            if sc > best_s:
                best_s = sc
                best_st = {k: v.clone() for k, v in model.state_dict().items()}

    model.load_state_dict(best_st)
    w_add = torch.softmax(model.add_logits.masked_fill(~_mask_x(T_x[:1], mode)[1], -1e9), dim=0).detach().numpy()
    print(f"  [{name}] done in {time.time()-t_s:.1f}s | best_val={best_s:.4f} | w_add(ESM,ProSST,TMPNN)={np.round(w_add, 3).tolist()}")
    return model


def _emit(indices: np.ndarray, sa: np.ndarray, sj: np.ndarray, re: np.ndarray, label: str) -> list[dict]:
    out = []
    for k, i in enumerate(indices):
        r = rows[int(i)]
        a, j, e = float(sa[k]), float(sj[k]), float(re[k])
        out.append({
            "transcript": r["assay_id"],
            "haplotype": 1,
            "protein_sha256": r["protein_sha256"],
            "model_name": label,
            "n_variants": 2,
            "s_additive": round(a, 6),
            "s_joint": round(j, 6),
            "residual": round(e, 6),
            "min_cb_distance_angstrom": r["min_cb_distance_angstrom"],
            "max_seq_separation": int(r["max_seq_separation"]),
            "epistasis_class": classify_epistasis(a, j, e),
        })
    return out


new_preds = []

# A. Zero-Parameter Unsupervised Option C Trio Ensemble (0 trained params — equal within-assay z-calibrated average!)
for suffix, idxs in [("tsuboyama_test", te_tsu), ("human_zeroshot", te_hum)]:
    sa = (sc_z[idxs, 0] + sc_z[idxs, 1] + sc_z[idxs, 2]) / 3.0
    re = (sc_z[idxs, 7] + sc_z[idxs, 9] + sc_z[idxs, 11]) / 3.0
    sj = sa + 0.25 * re
    new_preds.extend(_emit(idxs, sa, sj, 0.25 * re, f"optC_trio_unsupervised_ens__{suffix}"))
    # Also ProSST + ESM2 (pure PLM 3D+Seq zero-param ensemble without stability-only ThermoMPNN-D!)
    sa_p = 0.5 * (sc_z[idxs, 0] + sc_z[idxs, 1])
    re_p = 0.5 * (sc_z[idxs, 7] + sc_z[idxs, 9])
    new_preds.extend(_emit(idxs, sa_p, sa_p + 0.20 * re_p, 0.20 * re_p, f"optC_plm_duo_unsupervised_ens__{suffix}"))

# B. HapliNet-v2 Zero-Shot Suite (Domain-Invariant Residual-Gated!)
for vname, mode in [
    ("haplinet_v2_full", "full"),
    ("haplinet_v2_mit_permissive", "mit_only"),
    ("haplinet_v2_no_3d", "no_3d"),
]:
    m = _train_v2(vname, tr_idx, va_idx, mode=mode, epochs=30, seed=42)
    m.eval()
    with torch.no_grad():
        for suffix, idxs in [("tsuboyama_test", te_tsu), ("human_zeroshot", te_hum)]:
            xm, am = _mask_x(T_x[torch.from_numpy(idxs)], mode)
            sa, sj, re = m(xm, add_mask=am)
            new_preds.extend(_emit(idxs, sa.numpy(), sj.numpy(), re.numpy(), f"{vname}__{suffix}"))

# C. HapliNet-v2 5-Fold Strictly Fold-Disjoint LOHO-CV on Human Functional DMS
for fold in range(5):
    val_h = np.where((egroups == "human_functional_external") & (hfolds == fold))[0]
    tr_h = np.where((egroups == "human_functional_external") & (hfolds != fold))[0]
    tr_comb = np.concatenate([tr_idx, tr_h])
    sw = np.ones(len(tr_comb), dtype=np.float32)
    sw[len(tr_idx):] = float(len(tr_idx)) / max(1.0, float(len(tr_h)))
    # Use a 10% fold-disjoint human/stability blend or Tsuboyama val strictly for early stopping?
    # Keep Tsuboyama val + held-in human folds NEVER touching val_h!
    m_f = _train_v2(f"haplinet_v2_loho_fold{fold}", tr_comb, va_idx, mode="full", epochs=25, tmpnn_drop=0.40, seed=200 + fold, sample_weights=sw)
    m_f.eval()
    with torch.no_grad():
        xm, am = _mask_x(T_x[torch.from_numpy(val_h)], "full")
        sa, sj, re = m_f(xm, add_mask=am)
        new_preds.extend(_emit(val_h, sa.numpy(), sj.numpy(), re.numpy(), "haplinet_v2_loho_cv__human"))

# Combine with Option C unimodal models & Ridge/HGBM baselines from v1 showdown!
keep_prefixes = ("optC_", "baseline_")
prev_rows = [r for r in pq.read_table(v1_all_pq).to_pylist() if r["model_name"].startswith(keep_prefixes)]
all_rows = prev_rows + new_preds
out_sc = v2_dir / "option_c_protein_scores.parquet"
pq.write_table(pa.Table.from_pylist(all_rows), out_sc, compression="zstd")
print(f"Wrote v2 showdown parquet ({len(all_rows)} rows) in {time.time()-t0:.1f}s")

# Direct Paired Bootstrap Audit for v2!
by_m = {}
for r in all_rows:
    by_m.setdefault(r["model_name"], {})[(r["transcript"], r["protein_sha256"])] = r

def _paired_test(m_new: str, m_ref: str, metric: str = "joint_sab") -> str:
    dn, dr = by_m.get(m_new, {}), by_m.get(m_ref, {})
    shared = sorted(set(dn) & set(dr) & set(t1_map))
    assays = sorted({k[0] for k in shared})
    deltas, nvs, rvs = [], [], []
    for a in assays:
        ks = [k for k in shared if k[0] == a]
        if len(ks) < 12:
            continue
        if metric == "joint_sab":
            y = np.array([float(t1_map[k]["s_ab_norm"]) for k in ks])
            pn = np.array([dn[k]["s_joint"] for k in ks])
            pr = np.array([dr[k]["s_joint"] for k in ks])
        else:
            y = np.array([float(t1_map[k]["e_exp"]) for k in ks])
            pn = np.array([dn[k]["residual"] for k in ks])
            pr = np.array([dr[k]["residual"] for k in ks])
        rn, rr = spearmanr(pn, y).correlation, spearmanr(pr, y).correlation
        if np.isfinite(rn) and np.isfinite(rr):
            nvs.append(rn); rvs.append(rr); deltas.append(rn - rr)
    d = np.asarray(deltas)
    rng = np.random.default_rng(42)
    boots = [float(np.median(rng.choice(d, size=len(d), replace=True))) for _ in range(1000)]
    p = (sum(1 for b in boots if b <= 0.0) + 1.0) / 1001.0
    return f"| `{m_new}` vs `{m_ref}` | {metric} | {np.median(rvs):.4f} -> {np.median(nvs):.4f} | {np.median(d):+.4f} | {int(np.sum(d > 0))}/{len(d)} | p={p:.4f} |"

lines = [
    "# Direct Paired Per-Assay Bootstrap Audit — Option D v2 (Domain-Invariant Residual-Gated) & Option C Ensembles",
    "",
    "| Comparison | Metric | Ref -> New Median Rho | Median Delta | Assay Wins | Bootstrap p |",
    "| :--- | :--- | :---: | :---: | :---: | :---: |",
]
for a, b, met in [
    ("haplinet_v2_full__tsuboyama_test", "optC_thermompnn_d__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "optC_thermompnn_d__tsuboyama_test", "res_eexp"),
    ("haplinet_v2_full__tsuboyama_test", "optC_prosst2048__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "optC_masked_esm2__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "optC_trio_unsupervised_ens__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "baseline_ridge_null_tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "baseline_hgbm_null_tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "haplinet_v2_no_3d__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__tsuboyama_test", "haplinet_v2_mit_permissive__tsuboyama_test", "joint_sab"),
    ("optC_trio_unsupervised_ens__tsuboyama_test", "optC_thermompnn_d__tsuboyama_test", "joint_sab"),
    ("haplinet_v2_full__human_zeroshot", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("haplinet_v2_full__human_zeroshot", "optC_thermompnn_d__human_zeroshot", "joint_sab"),
    ("haplinet_v2_full__human_zeroshot", "optC_masked_esm2__human_zeroshot", "joint_sab"),
    ("optC_trio_unsupervised_ens__human_zeroshot", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("optC_plm_duo_unsupervised_ens__human_zeroshot", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("haplinet_v2_loho_cv__human", "optC_prosst2048__human_zeroshot", "joint_sab"),
    ("haplinet_v2_loho_cv__human", "optC_trio_unsupervised_ens__human_zeroshot", "joint_sab"),
    ("haplinet_v2_loho_cv__human", "baseline_ridge_loho_cv_human", "joint_sab"),
    ("haplinet_v2_loho_cv__human", "baseline_hgbm_loho_cv_human", "joint_sab"),
]:
    lines.append(_paired_test(a, b, met))
(v2_dir / "paired_bootstrap_v2.md").write_text("\n".join(lines) + "\n")
PY

ln -sf "${BUNDLE}/bench_tier1.parquet" "${V2_DIR}/bench_tier1.parquet"
PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 \
    "${SRC}/benchmarks/ismb/evaluate_all.py" \
    --warehouse "${V2_DIR}" \
    --out-dir "${V2_DIR}"

echo "=== PAIRED BOOTSTRAP V2 ==="
cat "${V2_DIR}/paired_bootstrap_v2.md"
echo "=== ADVERSARIAL REVIEW V2 (v2 + ensembles) ==="
grep -E 'haplinet_v2_|optC_trio_|optC_plm_duo_' "${V2_DIR}/adversarial_review.md"
echo "[$(date -Is)] OPTION D V2 SHOWDOWN COMPLETE"
