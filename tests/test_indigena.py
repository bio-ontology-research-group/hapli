"""Tests for hapli/external/indigena.py.

Two layers:

1. **Pure-logic tests** (always run): validate _compare_vectorized math
   against hand-calculated synthetic embeddings + the HPO ID
   normalization helper.

2. **Live-model smoke tests** (skipped if bundle absent): load the
   actual INDIGENA bundle from `resources/indigena/v1/`, score a
   synthetic patient phenotype set against a small candidate gene
   panel, and assert the scoring shape + a sanity-check ranking.

Bundle is gitignored (~340 MB), distributed via Zenodo. Generate
locally via the indigena training pipeline (see indigena.py docstring).
"""

from __future__ import annotations

from pathlib import Path

import pytest


REPO_ROOT = Path(__file__).parent.parent
BUNDLE_DIR = REPO_ROOT / "resources" / "indigena" / "v1"
HAS_BUNDLE = (BUNDLE_DIR / "entity_embeddings.pt").exists()


# ─────────────────────────────────────────────────────────────────────────
# Layer 1: pure-logic tests (no bundle, no torch dependency check)
# ─────────────────────────────────────────────────────────────────────────


def test_normalize_hpo_id_to_uri():
    from hapli.external.indigena import _normalize_hpo
    assert _normalize_hpo("HP:0001250") == "http://purl.obolibrary.org/obo/HP_0001250"


def test_normalize_hpo_passes_through_uri():
    from hapli.external.indigena import _normalize_hpo
    uri = "http://purl.obolibrary.org/obo/HP_0001263"
    assert _normalize_hpo(uri) == uri


def test_normalize_hpo_passes_through_non_hpo():
    """Gene/disease URIs pass through unchanged."""
    from hapli.external.indigena import _normalize_hpo
    assert _normalize_hpo("MGI:1234567") == "MGI:1234567"


def test_compare_vectorized_bma_perfect_match():
    """Two identical genes with identical phenotype set -> identical scores ~1.0
    when the gene phenotypes are the same as the disease phenotypes (sigmoid of
    a positive dot product saturates near 1)."""
    pytest.importorskip("torch")
    import torch as th
    from hapli.external.indigena import _compare_vectorized

    # Construct embeddings where pheno_a · pheno_a = +5 (sigmoid ~ 0.993)
    # and pheno_a · pheno_b = -5 (sigmoid ~ 0.007). Gene 0 has [pheno_a],
    # gene 1 has [pheno_b]. Disease has [pheno_a].
    pheno_a = th.tensor([1.0, 1.0, 1.0, 1.0, 1.0])
    pheno_b = -pheno_a
    # Pad to (num_genes=2, max_phenos=1, emb_dim=5)
    gene_matrix = th.stack([pheno_a, pheno_b]).unsqueeze(1)
    disease_vec = pheno_a.unsqueeze(0)
    counts = th.tensor([1.0, 1.0])

    scores = _compare_vectorized(gene_matrix, disease_vec, counts, aggregator="BMA")
    assert scores[0] > 0.99, f"identical-phenotype gene should score near 1, got {scores[0]}"
    assert scores[1] < 0.10, f"opposite-phenotype gene should score low, got {scores[1]}"


def test_compare_vectorized_bmm_returns_max():
    """BMM is max(gene-centric, disease-centric); BMA is the mean.
    On a single-phenotype query the two should differ when the gene-vs-disease
    centric scores are asymmetric — BMM can only be ≥ BMA."""
    pytest.importorskip("torch")
    import torch as th
    from hapli.external.indigena import _compare_vectorized

    # Asymmetric setup: gene has 4 phenotypes, only one matches the disease
    # → gene-centric average over 4 is dragged down; disease-centric stays high.
    match = th.tensor([2.0, 2.0, 2.0])
    miss = th.tensor([0.1, 0.1, 0.1])
    gene_matrix = th.stack([match, miss, miss, miss]).unsqueeze(0)  # (1, 4, 3)
    disease_vec = match.unsqueeze(0)
    counts = th.tensor([4.0])

    bma = _compare_vectorized(gene_matrix, disease_vec, counts, aggregator="BMA")
    bmm = _compare_vectorized(gene_matrix, disease_vec, counts, aggregator="BMM")
    assert bmm[0] >= bma[0], f"BMM ({bmm[0]}) should be >= BMA ({bma[0]})"


def test_compare_vectorized_unknown_aggregator_raises():
    pytest.importorskip("torch")
    import torch as th
    from hapli.external.indigena import _compare_vectorized

    g = th.zeros(1, 1, 3)
    d = th.zeros(1, 3)
    c = th.tensor([1.0])
    with pytest.raises(ValueError, match="Unknown aggregator"):
        _compare_vectorized(g, d, c, aggregator="GIC")  # noqa


def test_load_model_missing_bundle_raises(tmp_path):
    """If bundle dir lacks any required file, surface a helpful error."""
    pytest.importorskip("torch")
    from hapli.external.indigena import IndigenaNotAvailable, load_model

    empty = tmp_path / "indigena_empty"
    empty.mkdir()
    with pytest.raises(IndigenaNotAvailable, match="missing files"):
        load_model(empty)


# ─────────────────────────────────────────────────────────────────────────
# Layer 2: live-model smoke tests (skipped if bundle missing)
# ─────────────────────────────────────────────────────────────────────────


pytestmark_live = pytest.mark.skipif(
    not HAS_BUNDLE,
    reason=f"INDIGENA bundle missing at {BUNDLE_DIR}; run training + extraction"
)


@pytestmark_live
def test_score_genes_returns_full_ranking():
    """Score a small synthetic phenotype set against the full mouse gene panel.
    Sanity: every gene gets a rank, scores are bounded [0, 1], top-scoring
    gene is plausible (we don't pin a specific gene since training is
    fold-stochastic)."""
    from hapli.external.indigena import score_genes
    import json

    # Use a real disease's phenotypes as the query: pull the first OMIM disease
    # in the bundle's disease2pheno and use ITS phenotypes. The associated
    # gene(s) for that disease should rank competitively.
    with (BUNDLE_DIR / "disease2pheno.json").open() as f:
        disease2pheno = json.load(f)
    sample_disease, sample_phenos = next(iter(disease2pheno.items()))

    result = score_genes(
        phenotypes=sample_phenos[:20],   # cap at 20 to keep test fast
        model_dir=BUNDLE_DIR,
        aggregator="BMA",
    )
    assert len(result.scores) > 1000, f"expected to score >1000 mouse genes, got {len(result.scores)}"
    assert all(0.0 <= s.score <= 1.0 for s in result.scores)
    # Ranks must be 1..N strictly increasing
    for i, s in enumerate(result.scores, start=1):
        assert s.rank == i
    # Top score > median score (model is non-trivial)
    median = result.scores[len(result.scores) // 2].score
    assert result.scores[0].score > median


@pytestmark_live
def test_score_genes_candidate_panel_restricts():
    """Scoring with a candidate_genes panel must only score those genes."""
    from hapli.external.indigena import score_genes
    import json

    with (BUNDLE_DIR / "gene2pheno.json").open() as f:
        gene2pheno = json.load(f)
    panel = list(gene2pheno.keys())[:50]

    with (BUNDLE_DIR / "disease2pheno.json").open() as f:
        disease2pheno = json.load(f)
    _, phenos = next(iter(disease2pheno.items()))

    result = score_genes(
        phenotypes=phenos[:5],
        model_dir=BUNDLE_DIR,
        candidate_genes=panel,
    )
    assert len(result.scores) == 50
    assert {s.gene_id for s in result.scores} == set(panel)


@pytestmark_live
def test_score_genes_unknown_phenotype_raises():
    from hapli.external.indigena import score_genes

    with pytest.raises(ValueError, match="None of the .* query phenotypes"):
        score_genes(
            phenotypes=["HP:9999999", "HP:9999998"],   # implausible IDs
            model_dir=BUNDLE_DIR,
        )


@pytestmark_live
def test_score_genes_metadata_round_trips():
    """Metadata block exposes the training hyperparams + drop-counts."""
    from hapli.external.indigena import score_genes
    import json

    with (BUNDLE_DIR / "disease2pheno.json").open() as f:
        disease2pheno = json.load(f)
    _, phenos = next(iter(disease2pheno.items()))

    result = score_genes(
        phenotypes=phenos[:10],
        model_dir=BUNDLE_DIR,
    )
    assert "n_genes_scored" in result.metadata
    assert "n_query_pheno_in_ontology" in result.metadata
    # Training-config block should round-trip whatever extract_for_hapli.py wrote
    assert "method" in result.metadata.get("model", {})


# ─────────────────────────────────────────────────────────────────────────
# Layer 3: late-fusion (Model H + Model M via HCOP) — pure logic + live
# ─────────────────────────────────────────────────────────────────────────


def test_load_hcop_parses_tsv(tmp_path):
    """HCOP loader: 4-col TSV → {human_uri: [(mouse_uri, conf), ...]}."""
    from hapli.external.indigena import load_hcop, load_model  # noqa
    p = tmp_path / "hcop.tsv"
    p.write_text(
        "human_ncbi\thuman_symbol\tmgi_id\tmouse_symbol\n"
        "672\tBRCA1\tMGI:104537\tBrca1\n"
        "7157\tTP53\tMGI:98834\tTrp53\n"
        # Multi-row mapping: human gene with two mouse paralogs
        "5925\tRB1\tMGI:97874\tRb1\n"
        "5925\tRB1\tMGI:99072\tRbl1\n"
    )
    # Bypass lru_cache — pass a fresh path
    load_hcop.cache_clear()
    mapping = load_hcop(p)
    assert mapping["http://mowl.borg/NCBIGene_672"] == [("http://mowl.borg/MGI_104537", 1.0)]
    assert len(mapping["http://mowl.borg/NCBIGene_5925"]) == 2
    assert ("http://mowl.borg/MGI_97874", 1.0) in mapping["http://mowl.borg/NCBIGene_5925"]
    assert ("http://mowl.borg/MGI_99072", 1.0) in mapping["http://mowl.borg/NCBIGene_5925"]


def test_load_hcop_missing_file_raises(tmp_path):
    from hapli.external.indigena import load_hcop, IndigenaNotAvailable
    load_hcop.cache_clear()
    with pytest.raises(IndigenaNotAvailable, match="HCOP table missing"):
        load_hcop(tmp_path / "nope.tsv")


def test_load_hcop_skips_blank_columns(tmp_path):
    """Rows with blank human_ncbi or mgi_id must be silently skipped."""
    from hapli.external.indigena import load_hcop
    p = tmp_path / "hcop.tsv"
    p.write_text(
        "human_ncbi\thuman_symbol\tmgi_id\tmouse_symbol\n"
        "672\tBRCA1\tMGI:104537\tBrca1\n"
        "\tBLANK\tMGI:99999\tBlank\n"
        "999\tNoMouse\t\tnone\n"
    )
    load_hcop.cache_clear()
    mapping = load_hcop(p)
    assert "http://mowl.borg/NCBIGene_672" in mapping
    # Both pathological rows should be dropped
    assert len(mapping) == 1


def test_fused_score_alpha_beta_combine_correctly(monkeypatch):
    """Math: fused = α·sh + β·max_i(conf · sm_i). With α=0.7, β=0.3,
    sh=0.6, sm=0.8 → 0.7*0.6 + 0.3*0.8 = 0.66."""
    pytest.importorskip("torch")
    from hapli.external import indigena as ind

    # Stub the per-model scorer so we control sh and sm
    from hapli.external.indigena import IndigenaScore, IndigenaResult

    def fake_score_genes(phenotypes, *, model_dir, candidate_genes=None,
                         aggregator="BMA", logger=None):
        if "human" in str(model_dir):
            return IndigenaResult(
                query_phenotypes=phenotypes, aggregator=aggregator,
                scores=[IndigenaScore("http://mowl.borg/NCBIGene_672", 0.6, 1)],
            )
        return IndigenaResult(
            query_phenotypes=phenotypes, aggregator=aggregator,
            scores=[IndigenaScore("http://mowl.borg/MGI_104537", 0.8, 1)],
        )

    # Stub model loaders so we don't need real bundles
    from hapli.external.indigena import _IndigenaModel
    fake_model_h = _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/NCBIGene_672": ["HP_X"]},
        disease2pheno={}, metadata={},
    )
    fake_model_m = _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/MGI_104537": ["MP_X"]},
        disease2pheno={}, metadata={},
    )

    def fake_load_model(path):
        return fake_model_h if "human" in str(path) else fake_model_m

    fake_hcop = {"http://mowl.borg/NCBIGene_672": [("http://mowl.borg/MGI_104537", 1.0)]}

    monkeypatch.setattr(ind, "load_model", fake_load_model)
    monkeypatch.setattr(ind, "load_hcop", lambda p: fake_hcop)
    monkeypatch.setattr(ind, "score_genes", fake_score_genes)

    result = ind.score_genes_fused(
        phenotypes=["HP:0001250"],
        model_dir_human="/fake/human", model_dir_mouse="/fake/mouse",
        hcop_path="/fake/hcop.tsv",
        alpha=0.7, beta=0.3,
    )
    assert len(result.scores) == 1
    s = result.scores[0]
    assert s.human_gene == "http://mowl.borg/NCBIGene_672"
    assert s.score_human == pytest.approx(0.6)
    assert s.score_mouse_via_ortholog == pytest.approx(0.8)
    assert s.score_fused == pytest.approx(0.7 * 0.6 + 0.3 * 0.8)
    assert s.best_ortholog == "http://mowl.borg/MGI_104537"
    assert s.rank == 1


def test_fused_score_no_ortholog_falls_back_to_human(monkeypatch):
    """A human gene with no mouse ortholog should reduce to α·score_H."""
    pytest.importorskip("torch")
    from hapli.external import indigena as ind
    from hapli.external.indigena import IndigenaScore, IndigenaResult, _IndigenaModel

    def fake_score_genes(phenotypes, *, model_dir, candidate_genes=None,
                         aggregator="BMA", logger=None):
        return IndigenaResult(
            query_phenotypes=phenotypes, aggregator=aggregator,
            scores=[IndigenaScore("http://mowl.borg/NCBIGene_999", 0.5, 1)],
        )

    fake_model = _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/NCBIGene_999": ["HP_X"]},
        disease2pheno={}, metadata={},
    )
    monkeypatch.setattr(ind, "load_model", lambda p: fake_model)
    monkeypatch.setattr(ind, "load_hcop", lambda p: {})  # no orthologs at all
    monkeypatch.setattr(ind, "score_genes", fake_score_genes)

    result = ind.score_genes_fused(
        phenotypes=["HP:0001250"],
        model_dir_human="/fake/h", model_dir_mouse="/fake/m",
        hcop_path="/fake/hcop.tsv",
        candidate_human_genes=["http://mowl.borg/NCBIGene_999"],
        alpha=0.5, beta=0.5,
    )
    s = result.scores[0]
    assert s.score_human == pytest.approx(0.5)
    assert s.score_mouse_via_ortholog == 0.0
    assert s.best_ortholog is None
    assert s.score_fused == pytest.approx(0.5 * 0.5)  # only the human term


def test_fused_score_picks_max_over_paralogs(monkeypatch):
    """When a human gene has multiple mouse orthologs, take max(conf · sm)."""
    pytest.importorskip("torch")
    from hapli.external import indigena as ind
    from hapli.external.indigena import IndigenaScore, IndigenaResult, _IndigenaModel

    def fake_score_genes(phenotypes, *, model_dir, candidate_genes=None,
                         aggregator="BMA", logger=None):
        if "human" in str(model_dir):
            return IndigenaResult(
                query_phenotypes=phenotypes, aggregator=aggregator,
                scores=[IndigenaScore("http://mowl.borg/NCBIGene_5925", 0.4, 1)],
            )
        # Two orthologs with different scores; max should win
        return IndigenaResult(
            query_phenotypes=phenotypes, aggregator=aggregator,
            scores=[
                IndigenaScore("http://mowl.borg/MGI_97874", 0.9, 1),  # winner
                IndigenaScore("http://mowl.borg/MGI_99072", 0.3, 2),
            ],
        )

    monkeypatch.setattr(ind, "load_model", lambda p: _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/NCBIGene_5925": ["HP_X"],
                    "http://mowl.borg/MGI_97874": ["MP_X"],
                    "http://mowl.borg/MGI_99072": ["MP_Y"]},
        disease2pheno={}, metadata={},
    ))
    monkeypatch.setattr(ind, "load_hcop", lambda p: {
        "http://mowl.borg/NCBIGene_5925": [
            ("http://mowl.borg/MGI_97874", 1.0),
            ("http://mowl.borg/MGI_99072", 1.0),
        ]
    })
    monkeypatch.setattr(ind, "score_genes", fake_score_genes)

    result = ind.score_genes_fused(
        phenotypes=["HP:0001250"],
        model_dir_human="/fake/human", model_dir_mouse="/fake/mouse",
        hcop_path="/fake/hcop.tsv",
        alpha=0.5, beta=0.5,
    )
    s = result.scores[0]
    assert s.best_ortholog == "http://mowl.borg/MGI_97874"
    assert s.score_mouse_via_ortholog == pytest.approx(0.9)
    assert s.score_fused == pytest.approx(0.5 * 0.4 + 0.5 * 0.9)


def test_fused_metadata_counts_evidence_sources(monkeypatch):
    """Metadata reports how many of the candidate genes had each evidence type."""
    pytest.importorskip("torch")
    from hapli.external import indigena as ind
    from hapli.external.indigena import IndigenaScore, IndigenaResult, _IndigenaModel

    # gene 1: both. gene 2: human only. gene 3: mouse only.
    def fake_score_genes(phenotypes, *, model_dir, candidate_genes=None,
                         aggregator="BMA", logger=None):
        if "human" in str(model_dir):
            return IndigenaResult(
                query_phenotypes=phenotypes, aggregator=aggregator,
                scores=[
                    IndigenaScore("http://mowl.borg/NCBIGene_1", 0.5, 1),
                    IndigenaScore("http://mowl.borg/NCBIGene_2", 0.4, 2),
                ],
            )
        return IndigenaResult(
            query_phenotypes=phenotypes, aggregator=aggregator,
            scores=[
                IndigenaScore("http://mowl.borg/MGI_1001", 0.8, 1),
                IndigenaScore("http://mowl.borg/MGI_3001", 0.3, 2),
            ],
        )

    fake_h = _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/NCBIGene_1": ["HP"],
                    "http://mowl.borg/NCBIGene_2": ["HP"]},
        disease2pheno={}, metadata={},
    )
    fake_m = _IndigenaModel(
        entity_embeddings=None, entity_to_id={},
        gene2pheno={"http://mowl.borg/MGI_1001": ["MP"],
                    "http://mowl.borg/MGI_3001": ["MP"]},
        disease2pheno={}, metadata={},
    )
    monkeypatch.setattr(ind, "load_model", lambda p: fake_h if "human" in str(p) else fake_m)
    monkeypatch.setattr(ind, "load_hcop", lambda p: {
        "http://mowl.borg/NCBIGene_1": [("http://mowl.borg/MGI_1001", 1.0)],
        # NCBIGene_2 has no ortholog
        "http://mowl.borg/NCBIGene_3": [("http://mowl.borg/MGI_3001", 1.0)],
    })
    monkeypatch.setattr(ind, "score_genes", fake_score_genes)

    result = ind.score_genes_fused(
        phenotypes=["HP:X"],
        model_dir_human="/fake/human", model_dir_mouse="/fake/mouse",
        hcop_path="/fake/hcop.tsv",
    )
    # Candidates: union(H_genes, mouse-ortholog-mappable) = {NCBIGene_1, _2, _3}
    assert result.metadata["n_candidates"] == 3
    assert result.metadata["n_with_human_evidence"] == 2  # _1, _2
    assert result.metadata["n_with_mouse_evidence"] == 2  # _1, _3
    assert result.metadata["n_with_both"] == 1            # _1 only
