"""Mathematical unit tests for symmetric masked-marginal epistasis, PDB distances, & license guards."""

from __future__ import annotations

import numpy as np
import pytest

from hapli.interpretation.epistasis import (
    EpistasisInput,
    classify_epistasis,
    compute_symmetric_masked_epistasis,
)
from hapli.interpretation.regulatory_scorers import (
    AlphaGenomeScorer,
    compute_regulatory_preservation_score,
)
from hapli.interpretation.structural_scorers import (
    AlleleWorkItem,
    min_pairwise_cb_distance,
    pack_length_buckets,
    parse_pdb_cb_coords,
)


class _AdditiveMockScorer:
    """Site-independent mock model: log-odds depends ONLY on (pos, ref, alt), NEVER context."""

    model_name = "mock_additive"

    def masked_log_odds_at_sites(self, context_seq, positions, ref_aas, alt_aas):
        return np.array([-2.0 if p % 2 == 0 else -1.5 for p in positions], dtype=np.float32)


class _CoupledMockScorer:
    """Site-coupled mock model: positive coupling (`+3.0`) rescues two deleterious hits; negative (`-3.0`) synergizes."""

    def __init__(self, coupling: float) -> None:
        self.model_name = f"mock_coupled_{coupling}"
        self.coupling = coupling

    def masked_log_odds_at_sites(self, context_seq, positions, ref_aas, alt_aas):
        # Reference is all 'A'; if another position in context_seq is already mutated (!= 'A'), shift by coupling!
        out = []
        for p, r, a in zip(positions, ref_aas, alt_aas):
            other_mutated = sum(1 for i, ch in enumerate(context_seq, 1) if i != p and ch != "A")
            base = -2.5 if self.coupling > 0 else -0.5
            out.append(base + (self.coupling if other_mutated > 0 else 0.0))
        return np.array(out, dtype=np.float32)


def test_symmetric_masked_epistasis_is_zero_on_additive_model():
    ref = "AAAAAAAAAA"
    hap = "AVAAAVAAAA"
    res = compute_symmetric_masked_epistasis(
        _AdditiveMockScorer(),
        EpistasisInput("T1", 1, ref, hap, [2, 6]),
    )
    assert res.residual == pytest.approx(0.0, abs=1e-6)
    assert res.s_joint == pytest.approx(res.s_additive, abs=1e-6)
    assert res.epistasis_class == "additive"
    assert res.max_seq_separation == 4


def test_symmetric_masked_epistasis_rescue_and_synergy_order_invariant():
    ref = "AAAAAAAAAA"
    hap = "AVAAAAAAVA"  # mutations at 2 and 9 (distant!)

    # Positive epistasis (rescue): each -2.5 alone (sum -5.0), +3.0 boost in mutant context -> residual +3.0
    r_pos_1 = compute_symmetric_masked_epistasis(_CoupledMockScorer(+3.0), EpistasisInput("T1", 1, ref, hap, [2, 9]))
    r_pos_2 = compute_symmetric_masked_epistasis(_CoupledMockScorer(+3.0), EpistasisInput("T1", 1, ref, hap, [9, 2]))
    assert r_pos_1.residual == pytest.approx(r_pos_2.residual, abs=1e-6)
    assert r_pos_1.residual == pytest.approx(+3.0, abs=1e-5)
    assert r_pos_1.epistasis_class == "cis_rescue"

    # Negative epistasis (synergy): each -0.5 alone (sum -1.0), -3.5 drop in mutant context -> residual -3.5
    r_neg = compute_symmetric_masked_epistasis(_CoupledMockScorer(-3.5), EpistasisInput("T1", 1, ref, hap, [2, 9]))
    assert r_neg.residual == pytest.approx(-3.5, abs=1e-5)
    assert r_neg.epistasis_class == "cis_synergy"


def test_pdb_cb_distance_and_bucket_packing():
    pdb = (
        "ATOM      1  CA  ALA A   2       0.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      2  CB  ALA A   2       1.000   0.000   0.000  1.00 90.00           C\n"
        "ATOM      3  CA  GLY A   9       4.000   4.000   0.000  1.00 90.00           C\n"
    ).encode("ascii")
    coords = parse_pdb_cb_coords(pdb)
    assert coords[2] == (1.0, 0.0, 0.0)
    assert coords[9] == (4.0, 4.0, 0.0)  # Gly falls back to CA
    assert min_pairwise_cb_distance(coords, [2, 9]) == pytest.approx(5.0, abs=1e-3)

    items = [
        AlleleWorkItem(f"h{i}", "G", "T", "A" * (100 * (i + 1)), "A" * (100 * (i + 1)), [1, 2])
        for i in range(10)
    ]
    buckets = pack_length_buckets(items, max_tokens_per_batch=1200)
    assert sum(len(b) for b in buckets) == 10
    assert all(len(b) >= 1 for b in buckets)


def test_regulatory_preservation_and_alphagenome_training_guard():
    # Functional relocation: small expression delta, high contact corr
    tad_b, pres, sc = compute_regulatory_preservation_score(expr_log2fc=-0.1, splice_max_delta=0.05, contact_map_corr=0.92)
    assert tad_b is False and pres is True and sc > 0.85

    # Position-effect TAD break: severe expression drop & contact loss
    tad_b2, pres2, sc2 = compute_regulatory_preservation_score(expr_log2fc=-2.8, splice_max_delta=0.1, contact_map_corr=0.15)
    assert tad_b2 is True and pres2 is False and sc2 < 0.3

    # Verify AlphaGenome enforces Option D license boundary!
    ag_stub = object.__new__(AlphaGenomeScorer)
    assert ag_stub.allow_for_training is False
    with pytest.raises(PermissionError, match="BorzoiScorer"):
        ag_stub.export_training_embeddings()
