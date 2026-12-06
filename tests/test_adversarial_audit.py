"""Unit tests proving that the ISMB adversarial falsification gate actually DISPROVES
confounded, global-epistasis, same-codon, retrocopy-leaking, and naive-min "results"
while passing genuinely mechanistic signals.
"""

from __future__ import annotations

import importlib.util
import sys
from pathlib import Path

import numpy as np


def _load_eval_module():
    path = Path(__file__).resolve().parents[1] / "benchmarks" / "ismb" / "evaluate_all.py"
    spec = importlib.util.spec_from_file_location("evaluate_all", path)
    mod = importlib.util.module_from_spec(spec)
    assert spec and spec.loader
    sys.modules["evaluate_all"] = mod
    spec.loader.exec_module(mod)
    return mod


def test_tier1_global_epistasis_null_disproves_monotone_artifact() -> None:
    ev = _load_eval_module()
    rng = np.random.default_rng(7)
    n = 160
    # True fitness is PURELY a monotone sigmoid of S_add (zero specific pairwise epistasis!)
    s_add = rng.normal(0.0, 2.0, size=n)
    s_ab = np.tanh(s_add) + rng.normal(0.0, 0.05, size=n)
    e_exp = s_ab - s_add
    # Fake "joint" model just applies a noisy monotone warp of s_add
    s_jnt = np.tanh(s_add) + rng.normal(0.0, 0.08, size=n)
    res = s_jnt - s_add

    matched = [
        (
            {
                "assay_id": f"assay_{i % 4}",
                "s_ab_norm": float(s_ab[i]),
                "e_exp": float(e_exp[i]),
                "slice": "cis_rescue" if e_exp[i] > 0.5 else ("cis_synergy" if e_exp[i] < -0.5 else "additive"),
            },
            {
                "s_additive": float(s_add[i]),
                "s_joint": float(s_jnt[i]),
                "residual": float(res[i]),
                "min_cb_distance_angstrom": 12.0 if i % 2 else 5.0,
            },
        )
        for i in range(n)
    ]
    findings = ev.adversarial_review_tier1(matched, "fake_monotone_model", n_boot=100, n_perm=80)
    by_name = {f.attack_name: f for f in findings}
    assert by_name["global_epistasis_monotone_null"].verdict == "DISPROVED"


def test_tier1_genuine_pairwise_epistasis_passes_global_null() -> None:
    ev = _load_eval_module()
    rng = np.random.default_rng(11)
    n = 200
    s_add = rng.normal(0.0, 1.0, size=n)
    # Genuine non-monotone pairwise epistasis orthogonal to s_add!
    true_epi = rng.normal(0.0, 1.2, size=n)
    s_ab = s_add + true_epi + rng.normal(0.0, 0.1, size=n)
    s_jnt = s_add + 0.9 * true_epi + rng.normal(0.0, 0.15, size=n)
    res = s_jnt - s_add

    matched = [
        (
            {
                "assay_id": f"assay_{i % 5}",
                "s_ab_norm": float(s_ab[i]),
                "e_exp": float(true_epi[i]),
                "slice": "cis_rescue" if true_epi[i] > 0.8 else ("cis_synergy" if true_epi[i] < -0.8 else "additive"),
            },
            {
                "s_additive": float(s_add[i]),
                "s_joint": float(s_jnt[i]),
                "residual": float(res[i]),
                "min_cb_distance_angstrom": 14.0 if i % 2 else 6.0,
            },
        )
        for i in range(n)
    ]
    findings = ev.adversarial_review_tier1(matched, "true_epistatic_model", n_boot=100, n_perm=150)
    by_name = {f.attack_name: f for f in findings}
    assert by_name["global_epistasis_monotone_null"].verdict == "PASS"
    assert by_name["allosteric_non_contact_collapse"].verdict == "PASS"
    assert by_name["within_assay_permutation_null"].verdict == "PASS"
    assert by_name["leave_one_assay_out_fragility"].verdict == "PASS"


def test_tier2_same_codon_and_single_variant_confound_disproved() -> None:
    ev = _load_eval_module()
    rows = []
    # 20 same-codon trivial hits (perfect) + 20 cross-codon random noise (AUROC ~0.5)
    # AND single_variant_score equals joint_score (no actual cis-partner gain!)
    for i in range(20):
        y = i % 2
        rows.append({"label_is_rescue_or_benign": y, "bp_distance": 1, "joint_score": float(y), "single_variant_score": float(y)})
    for i in range(20):
        y = i % 2
        rows.append({"label_is_rescue_or_benign": y, "bp_distance": 120, "joint_score": 0.5, "single_variant_score": 0.5})

    findings = ev.adversarial_review_tier2(rows, "confounded_tier2")
    by_name = {f.attack_name: f for f in findings}
    assert by_name["same_codon_translation_artifact"].verdict == "DISPROVED"
    assert by_name["single_variant_confounding"].verdict == "DISPROVED"


def test_tier3_retrocopy_leak_and_synthetic_only_caught() -> None:
    ev = _load_eval_module()
    rows = [
        {"source": "synthetic", "true_class": "processed_retrocopy", "pred_is_functional_rescue": 1},
        {"source": "synthetic", "true_class": "processed_retrocopy", "pred_is_functional_rescue": 1},
        {"source": "synthetic", "true_class": "ectopic_position_effect", "pred_is_functional_rescue": 1},
        {"source": "synthetic", "true_class": "ectopic_position_effect", "pred_is_functional_rescue": 1},
    ]
    findings = ev.adversarial_review_tier3(rows, "naive_cds_reloc")
    by_name = {f.attack_name: f for f in findings}
    assert by_name["synthetic_vs_real_separation"].verdict == "CAVEAT"
    assert by_name["retrocopy_and_pseudogene_false_rescue"].verdict == "DISPROVED"
    assert by_name["position_effect_blindness"].verdict == "CAVEAT"


def test_tier4_naive_min_and_over_rescue_disproved(tmp_path: Path) -> None:
    ev = _load_eval_module()
    rows = []
    # Hard cases where hapli == naive_phased_min (zero gain)
    for i in range(10):
        y = i % 2
        rows.append({
            "regime": "trans_complementation",
            "true_is_pathogenic": y,
            "hapli_pathogenic_score": 0.5,
            "naive_phased_min_score": 0.5,
            "pred_trans_rescued": 0,
        })
    # True recessive pathogenic cases where Regime 5 over-rescues 20% (>2% ceiling!)
    for i in range(10):
        rows.append({
            "regime": "standard_recessive",
            "true_is_pathogenic": 1,
            "hapli_pathogenic_score": 0.9,
            "naive_phased_min_score": 0.9,
            "pred_trans_rescued": 1 if i < 2 else 0,
        })
    findings = ev.adversarial_review_tier4(rows, "over_rescuing_diploid")
    by_name = {f.attack_name: f for f in findings}
    assert by_name["naive_phased_min_null"].verdict == "DISPROVED"
    assert by_name["regime5_trans_over_rescue"].verdict == "DISPROVED"

    ev.write_adversarial_report(findings, tmp_path)
    assert (tmp_path / "adversarial_review.json").exists()
    assert "DISPROVED" in (tmp_path / "adversarial_review.md").read_text()
