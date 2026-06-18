"""Tests for hapli/external/indigena_baselines.py."""
from __future__ import annotations

import math
from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).parent.parent
HP_OBO = REPO_ROOT / "resources" / "indigena" / "v2" / "hp.obo"
HAS_HPO = HP_OBO.exists()

pytestmark_hpo = pytest.mark.skipif(
    not HAS_HPO,
    reason=f"hp.obo missing at {HP_OBO}; download from HPO releases."
)


def test_normalize_term_uri_to_compact():
    from hapli.external.indigena_baselines import _normalize_term
    assert _normalize_term("http://purl.obolibrary.org/obo/HP_0001250") == "HP:0001250"


def test_normalize_term_passes_through_compact():
    from hapli.external.indigena_baselines import _normalize_term
    assert _normalize_term("HP:0001250") == "HP:0001250"


def test_jaccard_identical_sets():
    from hapli.external.indigena_baselines import jaccard
    a = ["HP:0001250", "HP:0000252"]
    assert jaccard(a, a) == 1.0


def test_jaccard_disjoint_sets():
    from hapli.external.indigena_baselines import jaccard
    assert jaccard(["HP:0001250"], ["HP:0000252"]) == 0.0


def test_jaccard_partial_overlap():
    from hapli.external.indigena_baselines import jaccard
    a = ["HP:001", "HP:002", "HP:003"]
    b = ["HP:002", "HP:003", "HP:004"]
    assert jaccard(a, b) == pytest.approx(2 / 4)  # |∩|=2, |∪|=4


def test_hpo_dag_synthetic(tmp_path):
    """DAG loading on a tiny hand-built obo: A is_a B is_a C, root=C."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000003\nname: leaf\nis_a: HP:0000002 ! mid\n\n"
        "[Term]\nid: HP:0000002\nname: mid\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
        "[Term]\nid: HP:0000099\nname: obsolete-term\nis_obsolete: true\n"
    )
    from hapli.external.indigena_baselines import HPODAG
    dag = HPODAG.load_obo(p)
    assert dag.parents["HP:0000003"] == {"HP:0000002"}
    assert dag.parents["HP:0000001"] == set()
    assert dag.all_ancestors("HP:0000003") == frozenset({"HP:0000003", "HP:0000002", "HP:0000001"})
    assert dag.all_ancestors("HP:0000001") == frozenset({"HP:0000001"})
    # Obsolete term must be dropped
    assert "HP:0000099" not in dag.parents
    # Names round-trip
    assert dag.name["HP:0000002"] == "mid"


def test_compute_ic_basic(tmp_path):
    """Two diseases, both annotated with HP:0000003 (descends from HP:0000001).
    HP:0000001 should have the LOWEST IC (most general), HP:0000003 the HIGHEST."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000003\nname: leaf\nis_a: HP:0000002 ! mid\n\n"
        "[Term]\nid: HP:0000002\nname: mid\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
    )
    from hapli.external.indigena_baselines import HPODAG, compute_ic_from_disease_phenotypes
    dag = HPODAG.load_obo(p)
    pairs = [
        ("OMIM:111", "HP:0000003"),
        ("OMIM:222", "HP:0000003"),
    ]
    ic = compute_ic_from_disease_phenotypes(pairs, dag)
    # All three ancestors get the same count (2 diseases each), but the ratios
    # are identical so IC is the same for all three terms in this trivial case
    assert ic["HP:0000003"] == pytest.approx(ic["HP:0000001"])
    assert ic["HP:0000003"] == pytest.approx(-math.log(2 / 2))  # = 0


def test_compute_ic_propagation(tmp_path):
    """Disease X annotated with leaf; disease Y annotated with mid only.
    Leaf appears in 1/2 diseases (IC=log 2). Mid appears in 2/2 (IC=0)."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000003\nname: leaf\nis_a: HP:0000002 ! mid\n\n"
        "[Term]\nid: HP:0000002\nname: mid\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
    )
    from hapli.external.indigena_baselines import HPODAG, compute_ic_from_disease_phenotypes
    dag = HPODAG.load_obo(p)
    pairs = [("OMIM:X", "HP:0000003"), ("OMIM:Y", "HP:0000002")]
    ic = compute_ic_from_disease_phenotypes(pairs, dag)
    assert ic["HP:0000003"] == pytest.approx(-math.log(0.5))
    assert ic["HP:0000002"] == pytest.approx(0.0)
    assert ic["HP:0000001"] == pytest.approx(0.0)


def test_resnik_pairwise_returns_mica_ic(tmp_path):
    """sim(leaf, leaf) = IC(leaf). sim(leaf, sibling) = IC(common parent)."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000010\nname: leafA\nis_a: HP:0000005 ! parent\n\n"
        "[Term]\nid: HP:0000020\nname: leafB\nis_a: HP:0000005 ! parent\n\n"
        "[Term]\nid: HP:0000005\nname: parent\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
    )
    from hapli.external.indigena_baselines import HPODAG, resnik_pairwise
    dag = HPODAG.load_obo(p)
    # IC manually constructed: leafA appears in 2 diseases, leafB in 1, total 3 diseases
    ic = {"HP:0000010": 1.5, "HP:0000020": 2.0, "HP:0000005": 0.5, "HP:0000001": 0.0}
    # sim(leafA, leafA) = max IC over its ancestors that are common to both
    # = max IC of {leafA, parent, root} ∩ {leafA, parent, root} = max(IC(leafA))=1.5
    assert resnik_pairwise("HP:0000010", "HP:0000010", dag, ic) == pytest.approx(1.5)
    # sim(leafA, leafB) = max IC of {leafA, parent, root} ∩ {leafB, parent, root}
    # = max IC of {parent, root} = IC(parent) = 0.5
    assert resnik_pairwise("HP:0000010", "HP:0000020", dag, ic) == pytest.approx(0.5)


def test_resnik_pairwise_unknown_term_returns_zero(tmp_path):
    p = tmp_path / "tiny.obo"
    p.write_text("[Term]\nid: HP:0000001\nname: root\n\n")
    from hapli.external.indigena_baselines import HPODAG, resnik_pairwise
    dag = HPODAG.load_obo(p)
    assert resnik_pairwise("HP:9999999", "HP:0000001", dag, {"HP:0000001": 0.0}) == 0.0


def test_resnik_bma_perfect_match(tmp_path):
    """Identical query and gene phenotypes → BMA = max IC of the term itself."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000010\nname: leaf\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
    )
    from hapli.external.indigena_baselines import HPODAG, resnik_bma
    dag = HPODAG.load_obo(p)
    ic = {"HP:0000010": 2.0, "HP:0000001": 0.0}
    assert resnik_bma(["HP:0000010"], ["HP:0000010"], dag, ic) == pytest.approx(2.0)


def test_resnik_bma_empty_inputs():
    from hapli.external.indigena_baselines import resnik_bma, HPODAG
    dag = HPODAG(parents={}, ancestors={}, name={})
    assert resnik_bma([], ["HP:0000010"], dag, {}) == 0.0
    assert resnik_bma(["HP:0000010"], [], dag, {}) == 0.0


def test_rank_genes_resnik_orders_by_score(tmp_path):
    """Two genes; the one with phenotypes matching the query should rank #1."""
    p = tmp_path / "tiny.obo"
    p.write_text(
        "[Term]\nid: HP:0000010\nname: matchT\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000020\nname: missT\nis_a: HP:0000001 ! root\n\n"
        "[Term]\nid: HP:0000001\nname: root\n\n"
    )
    from hapli.external.indigena_baselines import HPODAG, rank_genes_resnik
    dag = HPODAG.load_obo(p)
    ic = {"HP:0000010": 3.0, "HP:0000020": 3.0, "HP:0000001": 0.0}
    gene2pheno = {
        "GeneA": ["HP:0000010"],   # matches query
        "GeneB": ["HP:0000020"],   # doesn't match
    }
    result = rank_genes_resnik(["HP:0000010"], gene2pheno, dag, ic)
    assert result.method == "resnik"
    assert result.scores[0][0] == "GeneA"
    assert result.scores[1][0] == "GeneB"
    # Ranks must be 1-indexed and sequential
    assert result.scores[0][2] == 1 and result.scores[1][2] == 2


# ─────────────────────────────────────────────────────────────────────────
# Integration tests (require the real hp.obo at resources/indigena/v2/hp.obo)
# ─────────────────────────────────────────────────────────────────────────


@pytestmark_hpo
def test_real_hpo_loads_brca1_phenotypes():
    """Load the real HP DAG; check that a few known phenotypes have sensible ancestor closures."""
    from hapli.external.indigena_baselines import HPODAG
    dag = HPODAG.load_obo(HP_OBO)
    # Breast carcinoma — a leaf-ish term — should have ≥3 ancestors
    ancs = dag.all_ancestors("HP:0003002")
    assert "HP:0003002" in ancs
    assert len(ancs) >= 3, f"Breast carcinoma should have multiple ancestors, got {len(ancs)}"
    # Phenotypic abnormality — root-ish — should be in many term's ancestor sets
    in_breast = "HP:0000118" in ancs
    assert in_breast, "Breast carcinoma should be under HP:0000118 Phenotypic abnormality"


@pytestmark_hpo
def test_real_resnik_self_similarity_high():
    """sim(P, P) should equal IC(P) — a specific term's self-similarity is high."""
    import csv
    from hapli.external.indigena_baselines import (
        HPODAG, compute_ic_from_disease_phenotypes, resnik_pairwise
    )
    DP = REPO_ROOT / "resources" / "indigena" / "v2" / "disease_phenotypes.csv"
    if not DP.exists():
        pytest.skip(f"disease_phenotypes.csv missing at {DP}")
    dag = HPODAG.load_obo(HP_OBO)
    pairs = []
    with DP.open() as f:
        r = csv.reader(f); next(r)
        for row in r:
            pairs.append((row[0], row[1]))
    ic = compute_ic_from_disease_phenotypes(pairs, dag)
    # Pick a phenotype with non-trivial IC
    p = "HP:0003002"  # Breast carcinoma
    self_sim = resnik_pairwise(p, p, dag, ic)
    assert self_sim > 1.0, f"Self-similarity of specific term should be > 1 nat, got {self_sim}"
    # vs root
    root_sim = resnik_pairwise(p, "HP:0000001", dag, ic)
    assert root_sim <= self_sim
