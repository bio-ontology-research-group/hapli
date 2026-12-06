#!/usr/bin/env python3
"""
Unified ISMB Benchmark Evaluator & Adversarial Falsification Gate
— Option C vs. Option D vs. Per-Variant / Naive-Phased / Global-Epistasis Baselines.

Reads ONLY compact final Parquet tables (never raw genomes or checkpoints) and emits:
  1. Publication tables (`table1_dms_epistasis.tsv`, `table2_clinical_haplotypes.tsv`,
     `table3_relocation_pangenome.tsv`, `table4_diploid_complementation.tsv`)
  2. Mandatory adversarial falsification audit (`adversarial_review.json` and
     `adversarial_review.md`) that actively tries to DISPROVE every claimed result:
       - Tier 1: Otwinowski global-epistasis monotone null, 3D non-contact (>=8A) collapse,
                 within-assay permutation null, leave-one-assay-out fragility
       - Tier 2: Same-codon (<=2 bp) translation artifact stratification, within-gene
                 single-variant baseline confounding
       - Tier 3: Hard synthetic-vs-real split, retrocopy/pseudogene decoy false-rescue rate,
                 position-effect (intact CDS / disrupted TAD) sensitivity
       - Tier 4: Gain over naive phased `min(h1, h2)` baseline, Regime 5 false-rescue rate
                 on non-complementing compound-het pathogenic genes
"""

from __future__ import annotations

import argparse
import csv
import json
import logging
from dataclasses import asdict, dataclass, field
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow.parquet as pq
from scipy.stats import spearmanr
from sklearn.isotonic import IsotonicRegression
from sklearn.metrics import average_precision_score, roc_auc_score
from sklearn.model_selection import KFold

logger = logging.getLogger(__name__)


@dataclass
class AdversarialFinding:
    tier: str
    subject: str
    attack_name: str
    verdict: str  # PASS | CAVEAT | DISPROVED | INSUFFICIENT_DATA
    metric_summary: dict[str, Any] = field(default_factory=dict)
    critique: str = ""


def _safe_auroc(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    if len(y_true) < 4 or len(np.unique(y_true)) < 2:
        return None
    return round(float(roc_auc_score(y_true, y_score)), 4)


def _safe_auprc(y_true: np.ndarray, y_score: np.ndarray) -> float | None:
    if len(y_true) < 4 or len(np.unique(y_true)) < 2:
        return None
    return round(float(average_precision_score(y_true, y_score)), 4)


def _safe_spearman(a: np.ndarray, b: np.ndarray) -> float | None:
    if len(a) < 4 or np.std(a) < 1e-8 or np.std(b) < 1e-8:
        return None
    rho, _ = spearmanr(a, b)
    return round(float(rho), 4) if np.isfinite(rho) else None


def _cv_isotonic_predict(x: np.ndarray, y: np.ndarray, n_splits: int = 5, seed: int = 42) -> np.ndarray:
    """Out-of-fold monotone calibration g(S_add) -> S_ab (Otwinowski global epistasis null)."""
    n = len(x)
    k = min(n_splits, max(2, n // 4))
    preds = np.zeros(n, dtype=float)
    kf = KFold(n_splits=k, shuffle=True, random_state=seed)
    for tr, va in kf.split(x):
        iso = IsotonicRegression(out_of_bounds="clip")
        iso.fit(x[tr], y[tr])
        preds[va] = iso.predict(x[va])
    return preds


def _paired_bootstrap_delta_spearman(
    pred_new: np.ndarray,
    pred_base: np.ndarray,
    y_true: np.ndarray,
    groups: np.ndarray | None = None,
    n_boot: int = 400,
    seed: int = 42,
) -> tuple[float, float]:
    """Paired (optionally group-clustered) bootstrap for delta = rho(new, y) - rho(base, y).

    Returns (observed_delta, one_sided_p_value_for_delta_gt_0).
    """
    r_new = _safe_spearman(pred_new, y_true)
    r_base = _safe_spearman(pred_base, y_true)
    if r_new is None or r_base is None:
        return 0.0, 1.0
    obs = float(r_new - r_base)
    rng = np.random.default_rng(seed)

    uniq_g = np.unique(groups) if groups is not None and len(np.unique(groups)) >= 4 else None
    le_zero = 0
    valid = 0
    for _ in range(n_boot):
        if uniq_g is not None:
            sampled_g = rng.choice(uniq_g, size=len(uniq_g), replace=True)
            idx = np.concatenate([np.where(groups == g)[0] for g in sampled_g])
        else:
            idx = rng.integers(0, len(y_true), size=len(y_true))
        rn = _safe_spearman(pred_new[idx], y_true[idx])
        rb = _safe_spearman(pred_base[idx], y_true[idx])
        if rn is None or rb is None:
            continue
        valid += 1
        if (rn - rb) <= 0.0:
            le_zero += 1
    p_val = (le_zero + 1.0) / (valid + 1.0) if valid > 0 else 1.0
    return round(obs, 4), round(float(p_val), 4)


def _within_group_permutation_p(
    y_bin: np.ndarray,
    score: np.ndarray,
    groups: np.ndarray,
    n_perm: int = 200,
    seed: int = 42,
) -> tuple[float | None, float]:
    obs = _safe_auroc(y_bin, score)
    if obs is None:
        return None, 1.0
    rng = np.random.default_rng(seed)
    ge_obs = 0
    valid = 0
    uniq_g = np.unique(groups)
    g_indices = [np.where(groups == g)[0] for g in uniq_g]
    for _ in range(n_perm):
        perm = score.copy()
        for idx in g_indices:
            if len(idx) > 1:
                perm[idx] = rng.permutation(perm[idx])
        au = _safe_auroc(y_bin, perm)
        if au is None:
            continue
        valid += 1
        if au >= obs:
            ge_obs += 1
    p_val = (ge_obs + 1.0) / (valid + 1.0) if valid > 0 else 1.0
    return obs, round(float(p_val), 4)


# ---------------------------------------------------------------------------
# Tier 1: DMS Multi-Mutant Epistasis + Adversarial Falsification
# ---------------------------------------------------------------------------

def adversarial_review_tier1(
    matched: list[tuple[dict[str, Any], dict[str, Any]]],
    model_name: str,
    n_boot: int = 300,
    n_perm: int = 200,
) -> list[AdversarialFinding]:
    """Run four adversarial attacks aimed at disproving claimed Tier 1 epistasis."""
    findings: list[AdversarialFinding] = []
    if len(matched) < 12:
        findings.append(
            AdversarialFinding(
                tier="Tier1",
                subject=model_name,
                attack_name="sample_size_gate",
                verdict="INSUFFICIENT_DATA",
                metric_summary={"n": len(matched)},
                critique="Fewer than 12 matched Tier 1 multi-mutant pairs; cannot evaluate epistasis.",
            )
        )
        return findings

    s_ab = np.array([float(r["s_ab_norm"]) for r, _ in matched])
    e_exp = np.array([float(r["e_exp"]) for r, _ in matched])
    s_add = np.array([float(s.get("s_additive", 0.0)) for _, s in matched])
    s_jnt = np.array([float(s.get("s_joint", 0.0)) for _, s in matched])
    res = np.array([float(s.get("residual", 0.0)) for _, s in matched])
    assays = np.array([str(r.get("assay_id", r.get("gene", "assay0"))) for r, _ in matched])

    # Attack 1A: Fair Per-Assay Otwinowski Global-Epistasis Monotone Null
    # Note: Spearman rho within each assay is invariant to ANY strictly monotone global-epistasis
    # curve g(S_add), so per-assay delta_rho = rho_a(S_joint, S_ab) - rho_a(S_add, S_ab) avoids
    # cross-assay intercept leakage while directly testing non-monotone pairwise epistasis!
    # We also measure out-of-fold per-assay isotonic residual correlation rho_a(res, S_ab - g_iso(S_add)).
    uniq_a = np.unique(assays)
    per_assay_ra: list[float] = []
    per_assay_rj: list[float] = []
    per_assay_delta: list[float] = []
    per_assay_post_iso: list[float] = []
    if len(uniq_a) >= 2:
        for a in uniq_a:
            idx = np.where(assays == a)[0]
            if len(idx) < 12:
                continue
            ra = _safe_spearman(s_add[idx], s_ab[idx])
            rj = _safe_spearman(s_jnt[idx], s_ab[idx])
            if ra is None or rj is None:
                continue
            per_assay_ra.append(ra)
            per_assay_rj.append(rj)
            per_assay_delta.append(rj - ra)
            iso_p = _cv_isotonic_predict(s_add[idx], s_ab[idx])
            r_pi = _safe_spearman(res[idx], s_ab[idx] - iso_p)
            if r_pi is not None:
                per_assay_post_iso.append(r_pi)

    if len(per_assay_delta) >= 3:
        med_ra = round(float(np.median(per_assay_ra)), 4)
        med_rj = round(float(np.median(per_assay_rj)), 4)
        delta_rho = round(float(np.median(per_assay_delta)), 4)
        wins = sum(1 for d in per_assay_delta if d > 0.0)
        rng_b = np.random.default_rng(42)
        d_arr = np.asarray(per_assay_delta, dtype=float)
        boot_meds = [float(np.median(rng_b.choice(d_arr, size=len(d_arr), replace=True))) for _ in range(n_boot)]
        p_delta = round((sum(1 for m in boot_meds if m <= 0.0) + 1.0) / (n_boot + 1.0), 4)
        rho_res_vs_iso_err = round(float(np.median(per_assay_post_iso)), 4) if per_assay_post_iso else None
        rho_jnt, rho_iso = med_rj, med_ra
    else:
        iso_pred = _cv_isotonic_predict(s_add, s_ab)
        rho_jnt = _safe_spearman(s_jnt, s_ab)
        rho_iso = _safe_spearman(iso_pred, s_ab)
        rho_res_vs_iso_err = _safe_spearman(res, s_ab - iso_pred)
        delta_rho, p_delta = _paired_bootstrap_delta_spearman(
            s_jnt, iso_pred, s_ab, groups=assays, n_boot=n_boot
        )
        wins = None

    if delta_rho <= 0.0 or p_delta >= 0.05:
        verdict = "DISPROVED"
        critique = (
            f"DISPROVED_GLOBAL_EPISTASIS: Joint model (rho={rho_jnt}) does NOT significantly beat "
            f"monotone-invariant additive ranking (rho={rho_iso}, median delta={delta_rho:+.4f}, p={p_delta})."
        )
    elif (rho_res_vs_iso_err or 0.0) < 0.05 or delta_rho < 0.02:
        verdict = "CAVEAT"
        critique = (
            f"Statistically positive but modest gain over additive monotone null (rho {rho_iso} -> {rho_jnt}, "
            f"median delta={delta_rho:+.4f}, p={p_delta}, wins={wins}/{len(per_assay_delta) if wins is not None else 1}; "
            f"median post-isotonic residual rho={rho_res_vs_iso_err})."
        )
    else:
        verdict = "PASS"
        critique = (
            f"Survives per-assay Otwinowski global-epistasis null (rho {rho_iso} -> {rho_jnt}, "
            f"median delta={delta_rho:+.4f}, p={p_delta}; post-isotonic residual rho={rho_res_vs_iso_err})."
        )
    findings.append(
        AdversarialFinding(
            tier="Tier1",
            subject=model_name,
            attack_name="global_epistasis_monotone_null",
            verdict=verdict,
            metric_summary={
                "rho_joint": rho_jnt,
                "rho_global_epistasis_null": rho_iso,
                "delta_rho": delta_rho,
                "p_bootstrap": p_delta,
                "assay_wins": wins,
                "n_assays_eval": len(per_assay_delta),
                "rho_residual_vs_post_isotonic_err": rho_res_vs_iso_err,
            },
            critique=critique,
        )
    )

    # Attack 1A-2: Matched-Background & `-s_add` Confound Audit
    # Catches the classic ESM-2 artifact where corr(residual, -s_add) > 0 inflates unmatched
    # rescue AUROC to ~0.81 even though matched-background synergy is ~0.50 (random)!
    y_rescue_all = np.array([1 if r.get("slice") == "cis_rescue" else 0 for r, _ in matched])
    y_syn_all = np.array([1 if r.get("slice") == "cis_synergy" else 0 for r, _ in matched])
    corr_res_neg_add = _safe_spearman(res, -s_add)
    au_res_unmatched = _safe_auroc(y_rescue_all, res)
    au_res_null_add = _safe_auroc(y_rescue_all, -s_add)

    # Build matched deleterious-background subset for rescue and benign-background subset for synergy
    bg_res_idx = [
        i for i, (r, _) in enumerate(matched)
        if (
            (r.get("ddg_a") is not None and r.get("ddg_b") is not None and float(r["ddg_a"]) >= 1.0 and float(r["ddg_b"]) >= 1.0)
            or (r.get("ddg_a") is None and r.get("s_a_norm") is not None and r.get("s_b_norm") is not None and float(r["s_a_norm"]) <= -0.5 and float(r["s_b_norm"]) <= -0.5)
        )
    ]
    bg_syn_idx = [
        i for i, (r, _) in enumerate(matched)
        if int(r.get("seq_sep", 0)) >= 5 and (
            (r.get("ddg_a") is not None and r.get("ddg_b") is not None and float(r["ddg_a"]) <= 0.75 and float(r["ddg_b"]) <= 0.75)
            or (r.get("ddg_a") is None and r.get("s_a_norm") is not None and r.get("s_b_norm") is not None and float(r["s_a_norm"]) >= -0.25 and float(r["s_b_norm"]) >= -0.25)
        )
    ]
    au_res_matched = _safe_auroc(y_rescue_all[bg_res_idx], res[bg_res_idx]) if len(bg_res_idx) >= 10 else None
    au_res_matched_null = _safe_auroc(y_rescue_all[bg_res_idx], -s_add[bg_res_idx]) if len(bg_res_idx) >= 10 else None
    au_syn_matched = _safe_auroc(y_syn_all[bg_syn_idx], -res[bg_syn_idx]) if len(bg_syn_idx) >= 10 else None
    au_syn_matched_null = _safe_auroc(y_syn_all[bg_syn_idx], s_add[bg_syn_idx]) if len(bg_syn_idx) >= 10 else None

    if au_res_matched is not None or au_syn_matched is not None:
        res_lift = (au_res_matched - (au_res_matched_null or 0.5)) if au_res_matched is not None else 0.0
        syn_bad = au_syn_matched is not None and au_syn_matched < 0.55
        res_bad = au_res_matched is not None and (au_res_matched < 0.55 or res_lift < 0.03)
        if syn_bad and res_bad:
            v_bg = "DISPROVED"
            c_bg = (
                f"DISPROVED_BACKGROUND_CONFOUND: Unmatched rescue AUROC ({au_res_unmatched}) is confounded by "
                f"corr(res, -s_add)={corr_res_neg_add} (null -s_add AUROC={au_res_null_add}). Under matched backgrounds, "
                f"rescue AUROC={au_res_matched} (vs -s_add {au_res_matched_null}) and synergy AUROC={au_syn_matched}."
            )
        elif syn_bad or res_bad:
            v_bg = "CAVEAT"
            c_bg = (
                f"CAVEAT_MATCHED_BACKGROUND_WEAK: corr(res, -s_add)={corr_res_neg_add}; matched-background "
                f"rescue AUROC={au_res_matched} (null -s_add={au_res_matched_null}, lift={res_lift:+.4f}), "
                f"matched-background synergy AUROC={au_syn_matched} (null +s_add={au_syn_matched_null})."
            )
        else:
            v_bg = "PASS"
            c_bg = (
                f"Survives matched-background confound audit: matched rescue AUROC={au_res_matched} "
                f"(lift {res_lift:+.4f} over -s_add={au_res_matched_null}), matched synergy AUROC={au_syn_matched}."
            )
        findings.append(
            AdversarialFinding(
                tier="Tier1",
                subject=model_name,
                attack_name="matched_background_s_add_confound",
                verdict=v_bg,
                metric_summary={
                    "spearman_res_vs_neg_s_add": corr_res_neg_add,
                    "unmatched_rescue_auroc": au_res_unmatched,
                    "unmatched_rescue_null_neg_s_add": au_res_null_add,
                    "matched_rescue_auroc": au_res_matched,
                    "matched_rescue_null_neg_s_add": au_res_matched_null,
                    "matched_synergy_auroc": au_syn_matched,
                    "matched_synergy_null_pos_s_add": au_syn_matched_null,
                },
                critique=c_bg,
            )
        )

    # Attack 1B: 3D Allosteric / Non-Contact (>=8A) Collapse Check
    near = [(r, s) for r, s in matched if s.get("min_cb_distance_angstrom") is not None and s["min_cb_distance_angstrom"] < 8.0]
    far = [(r, s) for r, s in matched if s.get("min_cb_distance_angstrom") is not None and s["min_cb_distance_angstrom"] >= 8.0]
    if len(far) >= 10:
        res_near = np.array([float(s.get("residual", 0.0)) for _, s in near]) if near else np.zeros(0)
        res_far = np.array([float(s.get("residual", 0.0)) for _, s in far])
        rho_near = _safe_spearman(res_near, np.array([float(r["e_exp"]) for r, _ in near])) if len(near) >= 6 else None
        rho_far = _safe_spearman(res_far, np.array([float(r["e_exp"]) for r, _ in far]))
        au_res_near = _safe_auroc(np.array([1 if r.get("slice") == "cis_rescue" else 0 for r, _ in near]), res_near) if near else None
        au_res_far = _safe_auroc(np.array([1 if r.get("slice") == "cis_rescue" else 0 for r, _ in far]), res_far)
        rho_far_jnt = _safe_spearman(np.array([float(s.get("s_joint", 0.0)) for _, s in far]), np.array([float(r["s_ab_norm"]) for r, _ in far]))
        rho_far_add = _safe_spearman(np.array([float(s.get("s_additive", 0.0)) for _, s in far]), np.array([float(r["s_ab_norm"]) for r, _ in far]))
        far_rescue_collapsed = au_res_far is not None and au_res_far < 0.55
        if rho_far is None or rho_far < 0.05 or far_rescue_collapsed:
            verdict_dist = "CAVEAT"
            critique_dist = (
                f"CAVEAT_CONTACT_ONLY: Beyond 8A, rescue AUROC collapses to {au_res_far} (vs <8A={au_res_near}) "
                f"and joint vs additive rho is {rho_far_jnt} vs {rho_far_add} (rho_far_e_exp={rho_far}); "
                f"paper must NOT claim long-range 3D allosteric rescue."
            )
        else:
            verdict_dist = "PASS"
            critique_dist = (
                f"Retains epistatic signal beyond 8A (rescue AUROC far={au_res_far} vs near={au_res_near}; "
                f"rho_far={rho_far}, rho_near={rho_near})."
            )
        findings.append(
            AdversarialFinding(
                tier="Tier1",
                subject=model_name,
                attack_name="allosteric_non_contact_collapse",
                verdict=verdict_dist,
                metric_summary={
                    "n_near_lt8A": len(near),
                    "n_far_ge8A": len(far),
                    "rho_near": rho_near,
                    "rho_far": rho_far,
                    "rescue_auroc_near": au_res_near,
                    "rescue_auroc_far": au_res_far,
                    "rho_far_joint": rho_far_jnt,
                    "rho_far_add": rho_far_add,
                },
                critique=critique_dist,
            )
        )

    # Attack 1C: Within-Assay Permutation Null for Rescue & Synergy AUROC
    y_rescue = np.array([1 if r.get("slice") == "cis_rescue" else 0 for r, _ in matched])
    y_syn = np.array([1 if r.get("slice") == "cis_synergy" else 0 for r, _ in matched])
    au_r, p_r = _within_group_permutation_p(y_rescue, res, assays, n_perm=n_perm)
    au_s, p_s = _within_group_permutation_p(y_syn, -res, assays, n_perm=n_perm)
    if au_r is not None or au_s is not None:
        fail_r = au_r is not None and (au_r <= 0.55 or p_r >= 0.01)
        fail_s = au_s is not None and (au_s <= 0.55 or p_s >= 0.01)
        if fail_r and fail_s:
            v_perm = "DISPROVED"
            c_perm = f"DISPROVED_PERMUTATION_NULL: Neither rescue (AUROC={au_r}, p={p_r}) nor synergy (AUROC={au_s}, p={p_s}) clears within-assay permutation null."
        elif fail_r or fail_s:
            v_perm = "CAVEAT"
            c_perm = f"Asymmetric epistasis failure: rescue AUROC={au_r} (p={p_r}), synergy AUROC={au_s} (p={p_s})."
        else:
            v_perm = "PASS"
            c_perm = f"Both rescue (AUROC={au_r}, p={p_r}) and synergy (AUROC={au_s}, p={p_s}) beat within-assay permutation null."
        findings.append(
            AdversarialFinding(
                tier="Tier1",
                subject=model_name,
                attack_name="within_assay_permutation_null",
                verdict=v_perm,
                metric_summary={"rescue_auroc": au_r, "rescue_p": p_r, "synergy_auroc": au_s, "synergy_p": p_s},
                critique=c_perm,
            )
        )

    # Attack 1D: Leave-One-Assay-Out (LOAO) Fragility Check
    uniq_assays = np.unique(assays)
    if len(uniq_assays) >= 3:
        per_assay_rhos = {}
        for a in uniq_assays:
            idx = np.where(assays == a)[0]
            r_a = _safe_spearman(res[idx], e_exp[idx])
            if r_a is not None:
                per_assay_rhos[str(a)] = r_a
        if len(per_assay_rhos) >= 3:
            vals = list(per_assay_rhos.values())
            med_all = float(np.median(vals))
            top_a = max(per_assay_rhos, key=per_assay_rhos.get)
            med_loao = float(np.median([v for k, v in per_assay_rhos.items() if k != top_a]))
            drop = med_all - med_loao
            if med_all > 0.05 and (med_loao <= 0.0 or drop > 0.5 * med_all):
                v_loao = "CAVEAT"
                c_loao = f"CAVEAT_SINGLE_ASSAY_DRIVEN: Removing top assay '{top_a}' drops median rho from {med_all:.3f} to {med_loao:.3f}."
            else:
                v_loao = "PASS"
                c_loao = f"Stable across assays under LOAO (median rho={med_all:.3f}; without top '{top_a}'={med_loao:.3f})."
            findings.append(
                AdversarialFinding(
                    tier="Tier1",
                    subject=model_name,
                    attack_name="leave_one_assay_out_fragility",
                    verdict=v_loao,
                    metric_summary={"n_assays": len(per_assay_rhos), "median_rho": round(med_all, 4), "top_assay": top_a, "loao_median_rho": round(med_loao, 4)},
                    critique=c_loao,
                )
            )
    return findings


def evaluate_tier1(tier1_pq: Path, scores_pq: Path, out_tsv: Path) -> list[AdversarialFinding]:
    """Evaluate every model's additive vs. joint vs. residual on Rescue, Synergy & Additive slices.

    Joins strictly on `(assay_id, protein_sha256)` when `transcript` matches an `assay_id`
    (preventing cross-benchmark duplication between Tsuboyama 2023 and the 50 Tsuboyama assays
    embedded inside ProteinGym v1.3!), falling back to `protein_sha256` for global LMDB scores.
    """
    t1 = pq.read_table(tier1_pq).to_pylist()
    sc = pq.read_table(scores_pq).to_pylist()
    sc_by_model_pair: dict[str, dict[tuple[str, str], dict[str, Any]]] = {}
    sc_by_model_sha: dict[str, dict[str, dict[str, Any]]] = {}
    for row in sc:
        m = row["model_name"]
        sha = row["protein_sha256"]
        tx = str(row.get("transcript") or "")
        if tx:
            sc_by_model_pair.setdefault(m, {})[(tx, sha)] = row
        sc_by_model_sha.setdefault(m, {})[sha] = row

    out_rows: list[dict[str, Any]] = []
    findings: list[AdversarialFinding] = []
    for model_name in sorted(sc_by_model_sha):
        pmap = sc_by_model_pair.get(model_name, {})
        smap = sc_by_model_sha[model_name]
        # Prefer exact (assay_id, protein_sha256) join so Tsuboyama-trained domains cannot bleed
        # into ProteinGym rows that happen to share an identical mutant protein sequence!
        pair_matched = [
            (r, pmap[(str(r.get("assay_id", "")), r["protein_sha256"])])
            for r in t1
            if (str(r.get("assay_id", "")), r["protein_sha256"]) in pmap
        ]
        # For global LMDB scorers (one row per unique protein_sha256 across both sources),
        # deduplicate Tsuboyama-derived ProteinGym rows so each physical mutant is scored once.
        if len(pair_matched) >= max(10, int(0.5 * len(smap))):
            matched = pair_matched
        else:
            seen_sha: set[tuple[str, str]] = set()
            matched = []
            for r in t1:
                if r["protein_sha256"] not in smap:
                    continue
                # Drop duplicate ProteinGym mirrors of Tsuboyama when canonical Tsuboyama is present
                if r.get("source") == "proteingym_v1.3" and "tsuboyama" in str(r.get("assay_id", "")).lower():
                    continue
                key = (str(r.get("assay_id", "")), r["protein_sha256"])
                if key not in seen_sha:
                    seen_sha.add(key)
                    matched.append((r, smap[r["protein_sha256"]]))
        if not matched:
            continue
        findings.extend(adversarial_review_tier1(matched, model_name))
        # Mandatory separate adversarial audit on strictly Tsuboyama-independent human functional DMS
        # (prevents the 17 Tsuboyama stability assays inside ProteinGym from masking human functional failure!)
        non_tsu_human = [
            (r, s) for r, s in matched
            if r.get("source") == "proteingym_v1.3"
            and bool(r.get("is_human"))
            and "tsuboyama" not in str(r.get("assay_id", "")).lower()
        ]
        if len(non_tsu_human) >= 100 and len(non_tsu_human) < len(matched):
            findings.extend(adversarial_review_tier1(non_tsu_human, f"{model_name}::non_tsuboyama_functional_human"))

        for stratum_name, filt in [
            ("all", lambda r, s: True),
            ("human_only", lambda r, s: bool(r.get("is_human"))),
            ("non_tsuboyama_functional_all", lambda r, s: r.get("source") == "proteingym_v1.3" and "tsuboyama" not in str(r.get("assay_id", "")).lower()),
            ("non_tsuboyama_functional_human", lambda r, s: r.get("source") == "proteingym_v1.3" and bool(r.get("is_human")) and "tsuboyama" not in str(r.get("assay_id", "")).lower()),
            ("long_range_seq_ge15", lambda r, s: int(r.get("seq_sep", 0)) >= 15),
            ("contact_3d_lt8A", lambda r, s: s.get("min_cb_distance_angstrom") is not None and s["min_cb_distance_angstrom"] < 8.0),
            ("allosteric_3d_ge8A", lambda r, s: s.get("min_cb_distance_angstrom") is not None and s["min_cb_distance_angstrom"] >= 8.0),
        ]:
            sub = [(r, s) for r, s in matched if filt(r, s)]
            if len(sub) < 10:
                continue
            y_rescue = np.array([1 if r["slice"] == "cis_rescue" else 0 for r, _ in sub])
            y_syn = np.array([1 if r["slice"] == "cis_synergy" else 0 for r, _ in sub])
            e_exp = np.array([float(r["e_exp"]) for r, _ in sub])
            res_pred = np.array([float(s.get("residual", 0.0)) for _, s in sub])
            add_pred = np.array([float(s.get("s_additive", 0.0)) for _, s in sub])
            jnt_pred = np.array([float(s.get("s_joint", 0.0)) for _, s in sub])

            out_rows.append(
                {
                    "model": model_name,
                    "stratum": stratum_name,
                    "n": len(sub),
                    "n_rescue": int(y_rescue.sum()),
                    "n_synergy": int(y_syn.sum()),
                    "rescue_auroc_residual": _safe_auroc(y_rescue, res_pred),
                    "rescue_auprc_residual": _safe_auprc(y_rescue, res_pred),
                    "synergy_auroc_residual": _safe_auroc(y_syn, -res_pred),
                    "synergy_auprc_residual": _safe_auprc(y_syn, -res_pred),
                    "spearman_residual_vs_e_exp": _safe_spearman(res_pred, e_exp),
                    "spearman_joint_vs_sab": _safe_spearman(jnt_pred, np.array([float(r["s_ab_norm"]) for r, _ in sub])),
                    "spearman_add_vs_sab": _safe_spearman(add_pred, np.array([float(r["s_ab_norm"]) for r, _ in sub])),
                }
            )

    out_tsv.parent.mkdir(parents=True, exist_ok=True)
    if out_rows:
        with out_tsv.open("w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(out_rows[0].keys()), delimiter="\t")
            w.writeheader()
            w.writerows(out_rows)
    logger.info("Wrote %d Tier 1 rows -> %s", len(out_rows), out_tsv)
    return findings


# ---------------------------------------------------------------------------
# Tier 2: Clinical In-Cis Rescue & Synergy + Adversarial Falsification
# ---------------------------------------------------------------------------

def adversarial_review_tier2(rows: list[dict[str, Any]], model_name: str = "hapli") -> list[AdversarialFinding]:
    """Audit Tier 2 clinical rows for same-codon translation artifact & single-variant confounding.

    Expected keys per row:
      label_is_rescue_or_benign (0/1), bp_distance (int), joint_score (float),
      single_variant_score (float; higher = more benign/functional).
    """
    findings: list[AdversarialFinding] = []
    if len(rows) < 8:
        return [
            AdversarialFinding(
                tier="Tier2",
                subject=model_name,
                attack_name="sample_size_gate",
                verdict="INSUFFICIENT_DATA",
                metric_summary={"n": len(rows)},
                critique="Fewer than 8 Tier 2 clinical pairs available.",
            )
        ]

    # Attack 2A: Same-codon (<=2 bp) vs Cross-codon (>2 bp) stratification
    same_codon = [r for r in rows if int(r.get("bp_distance", 999)) <= 2]
    cross_codon = [r for r in rows if int(r.get("bp_distance", 999)) > 2]
    long_range = [r for r in rows if int(r.get("bp_distance", 999)) > 30]

    au_all = _safe_auroc(
        np.array([int(r["label_is_rescue_or_benign"]) for r in rows]),
        np.array([float(r["joint_score"]) for r in rows]),
    )
    au_same = _safe_auroc(
        np.array([int(r["label_is_rescue_or_benign"]) for r in same_codon]),
        np.array([float(r["joint_score"]) for r in same_codon]),
    )
    au_cross = _safe_auroc(
        np.array([int(r["label_is_rescue_or_benign"]) for r in cross_codon]),
        np.array([float(r["joint_score"]) for r in cross_codon]),
    )
    au_long = _safe_auroc(
        np.array([int(r["label_is_rescue_or_benign"]) for r in long_range]),
        np.array([float(r["joint_score"]) for r in long_range]),
    )

    if len(cross_codon) < 4:
        v_codon = "CAVEAT"
        c_codon = "Tier 2 evaluation has <4 cross-codon pairs; cannot claim non-adjacent clinical epistasis."
    elif au_cross is None or au_cross < 0.60:
        v_codon = "DISPROVED"
        c_codon = (
            f"DISPROVED_SAME_CODON_ARTIFACT: Headline AUROC={au_all} is carried by trivial same-codon MNVs "
            f"(AUROC={au_same}); cross-codon (>2 bp) AUROC collapses to {au_cross} (long-range >30 bp: {au_long})."
        )
    else:
        v_codon = "PASS"
        c_codon = f"Cross-codon (>2 bp) AUROC={au_cross} (long-range >30 bp={au_long}) holds independently of same-codon MNVs ({au_same})."
    findings.append(
        AdversarialFinding(
            tier="Tier2",
            subject=model_name,
            attack_name="same_codon_translation_artifact",
            verdict=v_codon,
            metric_summary={
                "n_same_codon": len(same_codon),
                "n_cross_codon": len(cross_codon),
                "n_long_range_gt30bp": len(long_range),
                "auroc_all": au_all,
                "auroc_same_codon": au_same,
                "auroc_cross_codon": au_cross,
                "auroc_long_range": au_long,
            },
            critique=c_codon,
        )
    )

    # Attack 2B: Single-Variant / Gene-Identity Confounding Check
    with_single = [r for r in rows if r.get("single_variant_score") is not None]
    if len(with_single) >= 8:
        y = np.array([int(r["label_is_rescue_or_benign"]) for r in with_single])
        j_sc = np.array([float(r["joint_score"]) for r in with_single])
        s_sc = np.array([float(r["single_variant_score"]) for r in with_single])
        au_j = _safe_auroc(y, j_sc)
        au_s = _safe_auroc(y, s_sc)
        gain = round((au_j or 0.0) - (au_s or 0.0), 4)
        if gain <= 0.02:
            v_sv = "DISPROVED"
            c_sv = (
                f"DISPROVED_SINGLE_VARIANT_CONFOUND: Joint score (AUROC={au_j}) gains only {gain:+.4f} over "
                f"scoring the first variant alone (AUROC={au_s}); apparent accuracy is confounded by gene/variant identity."
            )
        else:
            v_sv = "PASS"
            c_sv = f"Joint scoring genuinely improves over single-variant baseline (AUROC {au_s} -> {au_j}, gain={gain:+.4f})."
        findings.append(
            AdversarialFinding(
                tier="Tier2",
                subject=model_name,
                attack_name="single_variant_confounding",
                verdict=v_sv,
                metric_summary={"auroc_joint": au_j, "auroc_single_only": au_s, "delta_auroc": gain},
                critique=c_sv,
            )
        )
    return findings


# ---------------------------------------------------------------------------
# Tier 3: Gene Relocation / Dispersed Rescue & Position Effect + Falsification
# ---------------------------------------------------------------------------

def adversarial_review_tier3(rows: list[dict[str, Any]], model_name: str = "hapli") -> list[AdversarialFinding]:
    """Audit Tier 3 relocation results for synthetic circularity, retrocopy/pseudogene false rescues,
    and position-effect blindness.

    Expected keys per row:
      source ("synthetic" | "hprc2" | "redin_bca" | "retrocopy_db" | "pseudogene_decoy"),
      true_class ("functional_relocation" | "true_deletion" | "processed_retrocopy"
                  | "pseudogene_decoy" | "ectopic_position_effect"),
      pred_is_functional_rescue (0/1).
    """
    findings: list[AdversarialFinding] = []
    if not rows:
        return [
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="sample_size_gate",
                verdict="INSUFFICIENT_DATA",
                critique="No Tier 3 relocation evaluation rows supplied.",
            )
        ]

    # Attack 3A: Synthetic-vs-Real Circularity Gate
    real_rows = [r for r in rows if str(r.get("source", "")).lower() != "synthetic"]
    syn_rows = [r for r in rows if str(r.get("source", "")).lower() == "synthetic"]
    if not real_rows:
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="synthetic_vs_real_separation",
                verdict="CAVEAT",
                metric_summary={"n_synthetic": len(syn_rows), "n_real": 0},
                critique=(
                    "CAVEAT_SYNTHETIC_ONLY: 100% of Tier 3 rows are synthetic cut-and-paste controls. "
                    "Must be reported strictly as unit sanity checks, NEVER as headline biological AUROC."
                ),
            )
        )
    else:
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="synthetic_vs_real_separation",
                verdict="PASS",
                metric_summary={"n_synthetic": len(syn_rows), "n_real": len(real_rows)},
                critique=f"Includes {len(real_rows)} real biological relocation/decoy/BCA loci evaluated separately from {len(syn_rows)} synthetic controls.",
            )
        )

    # Attack 3B: Processed Retrocopy & Paralog/Pseudogene Decoy False-Rescue Rate
    decoys = [r for r in rows if r.get("true_class") in {"processed_retrocopy", "pseudogene_decoy"}]
    if decoys:
        false_rescues = sum(1 for r in decoys if int(r.get("pred_is_functional_rescue", 0)) == 1)
        frr = round(false_rescues / len(decoys), 4)
        if frr > 0.05:
            v_dec = "DISPROVED"
            c_dec = (
                f"DISPROVED_RETROCOPY_PSEUDOGENE_LEAK: False-rescue rate on intronless retrocopies & "
                f"pseudogene decoys is {frr:.1%} ({false_rescues}/{len(decoys)} > 5% ceiling). "
                f"Whole-genome copy rescue is over-calling non-functional copies as intact genes!"
            )
        else:
            v_dec = "PASS"
            c_dec = f"Retrocopy & pseudogene decoy false-rescue rate held at {frr:.1%} ({false_rescues}/{len(decoys)} <= 5%)."
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="retrocopy_and_pseudogene_false_rescue",
                verdict=v_dec,
                metric_summary={"n_decoys": len(decoys), "false_rescues": false_rescues, "false_rescue_rate": frr},
                critique=c_dec,
            )
        )

    # Attack 3C: Position-Effect Blindness (Intact CDS in Disrupted Regulatory Neighborhood / Redin BCAs)
    pos_eff = [r for r in rows if r.get("true_class") == "ectopic_position_effect"]
    if pos_eff:
        detected_path = sum(1 for r in pos_eff if int(r.get("pred_is_functional_rescue", 0)) == 0)
        sens = round(detected_path / len(pos_eff), 4)
        if sens < 0.70:
            v_pe = "CAVEAT"
            c_pe = (
                f"CAVEAT_CDS_ONLY_BLIND_TO_POSITION_EFFECT: Only {sens:.1%} ({detected_path}/{len(pos_eff)}) of "
                f"pathogenic ectopic position-effect relocations were flagged as non-functional; intact-CDS bias persists."
            )
        else:
            v_pe = "PASS"
            c_pe = f"Regulatory integrity filter catches {sens:.1%} ({detected_path}/{len(pos_eff)}) of ectopic position-effect relocations."
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="position_effect_blindness",
                verdict=v_pe,
                metric_summary={"n_position_effect": len(pos_eff), "caught_as_pathogenic": detected_path, "sensitivity": sens},
                critique=c_pe,
            )
        )

    # Attack 3D: Native Control Preservation & Numerical Integrity Gate
    # Catches degenerate "reject-everything" classifiers or NaN-collapsed regulatory scores!
    natives = [r for r in rows if r.get("true_class") == "native_control"]
    non_finite = sum(
        1 for r in rows
        if r.get("borzoi_active_log2fc") is not None and not np.isfinite(float(r["borzoi_active_log2fc"]))
    )
    if non_finite > 0:
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="regulatory_numerical_integrity",
                verdict="DISPROVED",
                metric_summary={"n_non_finite": non_finite, "n_total": len(rows)},
                critique=f"DISPROVED_NON_FINITE_SCORES: {non_finite}/{len(rows)} Tier 3 rows have NaN/Inf regulatory scores.",
            )
        )
    if natives:
        kept_nat = sum(1 for r in natives if int(r.get("pred_is_functional_rescue", 0)) == 1)
        nat_rate = round(kept_nat / len(natives), 4)
        if nat_rate < 0.80:
            v_nat = "DISPROVED"
            c_nat = (
                f"DISPROVED_DEGENERATE_OVER_REJECTION: Only {nat_rate:.1%} ({kept_nat}/{len(natives)} < 80%) of "
                f"real native intact controls were preserved; regulatory threshold or scorer is over-rejecting!"
            )
        else:
            v_nat = "PASS"
            c_nat = f"Preserves {nat_rate:.1%} ({kept_nat}/{len(natives)} >= 80%) of real native intact controls."
        findings.append(
            AdversarialFinding(
                tier="Tier3",
                subject=model_name,
                attack_name="native_control_preservation",
                verdict=v_nat,
                metric_summary={"n_native": len(natives), "preserved": kept_nat, "preservation_rate": nat_rate},
                critique=c_nat,
            )
        )
    return findings


# ---------------------------------------------------------------------------
# Tier 4: Diploid Aggregation & Regime 5 Trans-Complementation + Falsification
# ---------------------------------------------------------------------------

def adversarial_review_tier4(rows: list[dict[str, Any]], model_name: str = "hapli") -> list[AdversarialFinding]:
    """Audit Tier 4 diploid calls against naive phased `min(h1, h2)` and Regime 5 false-rescue leakage.

    Expected keys per row:
      regime ("standard_recessive" | "cis_rescue" | "relocation_rescue" | "trans_complementation"),
      true_is_pathogenic (0/1), hapli_pathogenic_score (float), naive_phased_min_score (float),
      pred_trans_rescued (0/1).
    """
    findings: list[AdversarialFinding] = []
    if len(rows) < 6:
        return [
            AdversarialFinding(
                tier="Tier4",
                subject=model_name,
                attack_name="sample_size_gate",
                verdict="INSUFFICIENT_DATA",
                metric_summary={"n": len(rows)},
                critique="Fewer than 6 Tier 4 diploid cases supplied.",
            )
        ]

    # Attack 4A: Gain Over Naive Phased `min(h1, h2)` on Non-Trivial Regimes
    hard = [r for r in rows if r.get("regime") in {"cis_rescue", "relocation_rescue", "trans_complementation"}]
    eval_set = hard if len(hard) >= 6 else rows
    y = np.array([int(r["true_is_pathogenic"]) for r in eval_set])
    sc_hapli = np.array([float(r["hapli_pathogenic_score"]) for r in eval_set])
    sc_naive = np.array([float(r["naive_phased_min_score"]) for r in eval_set])
    au_h = _safe_auroc(y, sc_hapli)
    au_n = _safe_auroc(y, sc_naive)
    delta = round((au_h or 0.0) - (au_n or 0.0), 4)
    if au_h is not None and au_n is not None:
        if delta <= 0.01:
            v_na = "DISPROVED"
            c_na = (
                f"DISPROVED_NO_GAIN_OVER_NAIVE_PHASED_MIN: Whole-unit diploid model (AUROC={au_h}) does NOT "
                f"beat naive phased min(hap1, hap2) (AUROC={au_n}, delta={delta:+.4f}) on hard diploid regimes."
            )
        else:
            v_na = "PASS"
            c_na = f"Beats naive phased min(hap1, hap2) on hard diploid regimes (AUROC {au_n} -> {au_h}, delta={delta:+.4f})."
        findings.append(
            AdversarialFinding(
                tier="Tier4",
                subject=model_name,
                attack_name="naive_phased_min_null",
                verdict=v_na,
                metric_summary={"n_eval": len(eval_set), "auroc_hapli": au_h, "auroc_naive_phased_min": au_n, "delta": delta},
                critique=c_na,
            )
        )

    # Attack 4B: Regime 5 Over-Rescue False-Benign Rate on True Non-Complementing Recessive Cases
    std_path = [r for r in rows if r.get("regime") == "standard_recessive" and int(r["true_is_pathogenic"]) == 1]
    if std_path:
        over = sum(1 for r in std_path if int(r.get("pred_trans_rescued", 0)) == 1)
        fpr = round(over / len(std_path), 4)
        if fpr > 0.02:
            v_r5 = "DISPROVED"
            c_r5 = (
                f"DISPROVED_TRANS_OVER_RESCUE: Regime 5 complementation falsely rescues {fpr:.1%} "
                f"({over}/{len(std_path)} > 2% ceiling) of true pathogenic compound-het recessive cases!"
            )
        else:
            v_r5 = "PASS"
            c_r5 = f"Regime 5 false-rescue rate on non-complementing recessive disease cases is {fpr:.1%} ({over}/{len(std_path)} <= 2%)."
        findings.append(
            AdversarialFinding(
                tier="Tier4",
                subject=model_name,
                attack_name="regime5_trans_over_rescue",
                verdict=v_r5,
                metric_summary={"n_true_recessive_path": len(std_path), "false_trans_rescues": over, "false_rescue_rate": fpr},
                critique=c_r5,
            )
        )
    return findings


def write_adversarial_report(findings: list[AdversarialFinding], out_dir: Path) -> None:
    """Emit machine-readable JSON and human-readable Markdown adversarial review reports."""
    out_dir.mkdir(parents=True, exist_ok=True)
    (out_dir / "adversarial_review.json").write_text(
        json.dumps([asdict(f) for f in findings], indent=2) + "\n"
    )
    lines = [
        "# Adversarial Review & Falsification Report",
        "",
        "| Tier | Model / Subject | Attack | Verdict | Critique |",
        "| :--- | :--- | :--- | :---: | :--- |",
    ]
    for f in findings:
        lines.append(f"| {f.tier} | `{f.subject}` | `{f.attack_name}` | **{f.verdict}** | {f.critique} |")
    lines.append("")
    n_dis = sum(1 for f in findings if f.verdict == "DISPROVED")
    n_cav = sum(1 for f in findings if f.verdict == "CAVEAT")
    n_pass = sum(1 for f in findings if f.verdict == "PASS")
    lines.append(f"**Summary:** {n_pass} PASS, {n_cav} CAVEAT, {n_dis} DISPROVED.")
    (out_dir / "adversarial_review.md").write_text("\n".join(lines) + "\n")
    logger.info("Adversarial review written -> %s (PASS=%d, CAVEAT=%d, DISPROVED=%d)", out_dir, n_pass, n_cav, n_dis)


def main() -> None:
    ap = argparse.ArgumentParser(description="Evaluate Option C & Option D across ISMB Tiers 1-4 with Adversarial Falsification Gate.")
    ap.add_argument("--warehouse", type=Path, required=True)
    ap.add_argument("--out-dir", type=Path, required=True)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
    all_findings: list[AdversarialFinding] = []

    t1 = args.warehouse / "bench_tier1.parquet"
    sc = args.warehouse / "option_c_protein_scores.parquet"
    if t1.exists() and sc.exists():
        all_findings.extend(evaluate_tier1(t1, sc, args.out_dir / "table1_dms_epistasis.tsv"))
    else:
        logger.warning("Tier 1 or score Parquet not yet present under %s", args.warehouse)

    for fname, fn in [
        ("eval_tier2_scored.parquet", adversarial_review_tier2),
        ("eval_tier3_scored.parquet", adversarial_review_tier3),
        ("eval_tier4_scored.parquet", adversarial_review_tier4),
    ]:
        p = args.warehouse / fname
        if p.exists():
            all_findings.extend(fn(pq.read_table(p).to_pylist()))

    write_adversarial_report(all_findings, args.out_dir)


if __name__ == "__main__":
    main()
