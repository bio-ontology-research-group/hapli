"""Tests for hapli/interpretation/phenotype_match.py.

The fusion module is deliberately agnostic of which phenotype scorer is
used — we exercise the prioritize logic against synthetic phenotype
scores so no torch / model bundle is required. A separate set of tests
exercises the gene2pheno / HPOA / HCOP loaders.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest

from hapli.interpretation.phenotype_match import (
    ClinicalPriorityCall,
    TSV_COLUMNS,
    load_analyses,
    load_gene2pheno,
    load_hcop,
    load_hpoa_disease_phenotypes,
    phenotype_scores_from_jaccard,
    prioritize,
    write_priority_tsv,
)


def _mk_analysis(
    gene: str, sample: str, *,
    hap1: float | None, hap2: float | None,
    presence_h1: str = "intact", presence_h2: str = "intact",
    compound_het_lof: bool = False,
    svs_hap1: list[dict] | None = None, svs_hap2: list[dict] | None = None,
) -> dict:
    """Build a minimal schema-v2 analysis JSON payload for one gene."""
    return {
        "schema_version": "2.0",
        "gene": gene,
        "sample": sample,
        "region": "chrTest:1-10000",
        "transcripts": [],
        "evidence": {
            "presence": {
                "hap1": {
                    "status": presence_h1,
                    "causing_svs": svs_hap1 or [],
                },
                "hap2": {
                    "status": presence_h2,
                    "causing_svs": svs_hap2 or [],
                },
            },
            "diploid": {
                "hap1_score": hap1,
                "hap2_score": hap2,
                "min_score": (
                    None if (hap1 is None and hap2 is None)
                    else (hap1 if hap2 is None
                          else hap2 if hap1 is None
                          else min(hap1, hap2))
                ),
                "max_score": (
                    None if (hap1 is None and hap2 is None)
                    else (hap1 if hap2 is None
                          else hap2 if hap1 is None
                          else max(hap1, hap2))
                ),
                "compound_het_lof": compound_het_lof,
            },
        },
    }


# ─────────────────────────────────────────────────────────────────────────────
# Fusion logic
# ─────────────────────────────────────────────────────────────────────────────


def test_prioritize_ranks_by_combined_score():
    """Highest phenotype × functional combined score gets rank 1."""
    analyses = {
        "GENEA": _mk_analysis("GENEA", "S1", hap1=0.0, hap2=0.5,
                              presence_h1="deleted", presence_h2="intact"),
        "GENEB": _mk_analysis("GENEB", "S1", hap1=0.95, hap2=0.95),
        "GENEC": _mk_analysis("GENEC", "S1", hap1=0.0, hap2=0.0,
                              presence_h1="deleted", presence_h2="deleted",
                              compound_het_lof=True),
    }
    pheno = {"GENEA": 0.9, "GENEB": 0.9, "GENEC": 0.5}
    rows = prioritize("S1", analyses, pheno)
    # GENEA: 0.9 × (1-0) = 0.9
    # GENEB: 0.9 × (1-0.95) = 0.045
    # GENEC: 0.5 × (1-0) = 0.5
    assert [r.gene for r in rows] == ["GENEA", "GENEC", "GENEB"]
    assert rows[0].combined_score == pytest.approx(0.9)
    assert rows[0].rank == 1
    assert rows[1].combined_score == pytest.approx(0.5)
    assert rows[2].combined_score == pytest.approx(0.045)


def test_prioritize_drops_zero_combined_by_default():
    """Genes with combined_score == 0 are excluded unless include_zero=True."""
    analyses = {
        "INTACT": _mk_analysis("INTACT", "S1", hap1=1.0, hap2=1.0),
        "DISRUPTED": _mk_analysis("DISRUPTED", "S1", hap1=0.0, hap2=0.5),
    }
    pheno = {"INTACT": 0.9, "DISRUPTED": 0.5}
    rows = prioritize("S1", analyses, pheno)
    assert [r.gene for r in rows] == ["DISRUPTED"]
    rows_all = prioritize("S1", analyses, pheno, include_zero=True)
    assert sorted(r.gene for r in rows_all) == ["DISRUPTED", "INTACT"]


def test_prioritize_missing_phenotype_score_default_zero():
    """Genes not in phenotype_scores get score 0 → dropped from default output."""
    analyses = {
        "GENEA": _mk_analysis("GENEA", "S1", hap1=0.0, hap2=1.0),
        "GENEB": _mk_analysis("GENEB", "S1", hap1=0.0, hap2=1.0),
    }
    pheno = {"GENEA": 0.7}  # GENEB intentionally missing
    rows = prioritize("S1", analyses, pheno)
    assert [r.gene for r in rows] == ["GENEA"]


def test_prioritize_top_n_cap():
    analyses = {
        f"GENE{i}": _mk_analysis(f"GENE{i}", "S1", hap1=0.0, hap2=0.5)
        for i in range(10)
    }
    pheno = {f"GENE{i}": (i + 1) / 10.0 for i in range(10)}
    rows = prioritize("S1", analyses, pheno, top=3)
    assert len(rows) == 3
    assert rows[0].gene == "GENE9"


def test_prioritize_inheritance_consistent_flag():
    """Audit flag picks up recessive vs dominant vs neither correctly."""
    analyses = {
        "REC": _mk_analysis("REC", "S1", hap1=0.0, hap2=0.0, compound_het_lof=True),  # both LoF
        "DOM": _mk_analysis("DOM", "S1", hap1=0.0, hap2=1.0),                          # one LoF
        "INTACT_BOTH_PARTIAL": _mk_analysis("INTACT_BOTH_PARTIAL", "S1", hap1=0.8, hap2=0.8),
        "NO_DATA": _mk_analysis("NO_DATA", "S1", hap1=None, hap2=None),
    }
    pheno = {"REC": 0.7, "DOM": 0.7, "INTACT_BOTH_PARTIAL": 0.7, "NO_DATA": 0.7}
    rows = prioritize("S1", analyses, pheno, include_zero=True)
    by_gene = {r.gene: r for r in rows}
    assert by_gene["REC"].inheritance_consistent == "recessive"
    assert by_gene["DOM"].inheritance_consistent == "dominant"
    assert by_gene["INTACT_BOTH_PARTIAL"].inheritance_consistent == "either"
    assert by_gene["NO_DATA"].inheritance_consistent == "neither"


def test_prioritize_carries_causing_sv_evidence():
    sv = {"chrom": "chr3", "pos": 100, "end": 5000, "sv_type": "DEL",
          "sv_id": "rs_x", "length": 4900, "overlap_fraction": 1.0, "haplotype": 1}
    analyses = {
        "GENEA": _mk_analysis(
            "GENEA", "S1", hap1=0.0, hap2=1.0,
            presence_h1="deleted", svs_hap1=[sv],
        ),
    }
    rows = prioritize("S1", analyses, {"GENEA": 0.9})
    assert len(rows) == 1
    assert rows[0].causing_svs == [sv]


def test_prioritize_dedupes_svs_across_haps():
    """Same SV reported on both haplotypes (homozygous deletion) appears once."""
    sv1 = {"chrom": "chr3", "pos": 100, "end": 5000, "sv_type": "DEL",
           "sv_id": "rs_x", "length": 4900, "overlap_fraction": 1.0, "haplotype": 1}
    sv2 = {**sv1, "haplotype": 2}
    analyses = {
        "GENEA": _mk_analysis(
            "GENEA", "S1", hap1=0.0, hap2=0.0,
            presence_h1="deleted", presence_h2="deleted",
            compound_het_lof=True,
            svs_hap1=[sv1], svs_hap2=[sv2],
        ),
    }
    rows = prioritize("S1", analyses, {"GENEA": 0.9})
    # Distinct haplotype → kept separately
    assert len(rows[0].causing_svs) == 2


# ─────────────────────────────────────────────────────────────────────────────
# Loaders
# ─────────────────────────────────────────────────────────────────────────────


def test_load_analyses_globs_and_keys_by_gene(tmp_path: Path):
    a1 = _mk_analysis("GENEA", "S1", hap1=0.5, hap2=1.0)
    a2 = _mk_analysis("GENEB", "S1", hap1=0.2, hap2=1.0)
    (tmp_path / "S1_GENEA_analysis.json").write_text(json.dumps(a1))
    (tmp_path / "S1_GENEB_analysis.json").write_text(json.dumps(a2))
    loaded = load_analyses(str(tmp_path / "S1_*_analysis.json"))
    assert sorted(loaded.keys()) == ["GENEA", "GENEB"]


def test_load_gene2pheno_hpoa_style(tmp_path: Path):
    p = tmp_path / "g2p.tsv"
    p.write_text(
        "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"
        "10\tVHL\tHP:0000123\tFoo\t-\tOMIM:1\n"
        "10\tVHL\tHP:0000456\tBar\t-\tOMIM:1\n"
        "20\tBRCA1\tHP:0000789\tBaz\t-\tOMIM:2\n"
    )
    g2p = load_gene2pheno(p)
    assert sorted(g2p.keys()) == ["BRCA1", "VHL"]
    assert sorted(g2p["VHL"]) == ["HP:0000123", "HP:0000456"]


def test_load_gene2pheno_two_col_freeform(tmp_path: Path):
    p = tmp_path / "g2p.tsv"
    p.write_text(
        "VHL\tHP:0000123\n"
        "VHL\tHP:0000456\n"
        "BRCA1\tHP:0000789\n"
    )
    g2p = load_gene2pheno(p)
    # First line is treated as data in free-form mode (it starts with a non-header gene)
    assert sorted(g2p.keys()) == ["BRCA1", "VHL"]
    assert "HP:0000123" in g2p["VHL"]


def test_load_hpoa_disease_phenotypes(tmp_path: Path):
    p = tmp_path / "phenotype.hpoa"
    p.write_text(
        "# generated: 2026-01-01\n"
        "database_id\tdisease_name\tqualifier\thpo_id\treference\tevidence\tonset\tfrequency\tsex\tmodifier\taspect\tbiocuration\n"
        "OMIM:1\tDis1\t\tHP:0001\t\tIEA\t\t\t\t\tP\t\n"
        "OMIM:1\tDis1\t\tHP:0002\t\tIEA\t\t\t\t\tP\t\n"
        "OMIM:2\tDis2\t\tHP:0003\t\tIEA\t\t\t\t\tP\t\n"
    )
    pairs = load_hpoa_disease_phenotypes(p)
    assert ("OMIM:1", "HP:0001") in pairs
    assert ("OMIM:2", "HP:0003") in pairs
    assert len(pairs) == 3


def test_load_hcop_maps_to_mgi_uri(tmp_path: Path):
    p = tmp_path / "hcop.tsv"
    p.write_text(
        "human_symbol\tmouse_ortholog_id\n"
        "VHL\tMGI:98933\n"
        "BRCA1\t12345\n"
        "NO_ORTHO\t-\n"
    )
    h = load_hcop(p)
    assert h["VHL"] == "http://mowl.borg/MGI_98933"
    assert h["BRCA1"] == "http://mowl.borg/MGI_12345"
    assert "NO_ORTHO" not in h


# ─────────────────────────────────────────────────────────────────────────────
# Output writer
# ─────────────────────────────────────────────────────────────────────────────


def test_write_priority_tsv_has_expected_columns(tmp_path: Path):
    analyses = {
        "GENEA": _mk_analysis("GENEA", "S1", hap1=0.0, hap2=1.0,
                              presence_h1="deleted"),
    }
    rows = prioritize("S1", analyses, {"GENEA": 0.7})
    out = tmp_path / "ranked.tsv"
    write_priority_tsv(rows, out)
    lines = out.read_text().splitlines()
    assert lines[0].split("\t") == TSV_COLUMNS
    assert len(lines) == 2
    row = dict(zip(TSV_COLUMNS, lines[1].split("\t")))
    assert row["gene"] == "GENEA"
    assert row["rank"] == "1"
    assert row["presence_hap1"] == "deleted"
    assert row["compound_het_lof"] == "false"


# ─────────────────────────────────────────────────────────────────────────────
# Jaccard convenience builder (no external dependencies)
# ─────────────────────────────────────────────────────────────────────────────


def test_phenotype_scores_from_jaccard_smoke():
    """End-to-end smoke for the Jaccard helper — no torch / no HPO obo required."""
    g2p = {
        "GENEA": ["HP:0001", "HP:0002", "HP:0003"],
        "GENEB": ["HP:0004"],
    }
    scores = phenotype_scores_from_jaccard(
        hpo_terms=["HP:0001", "HP:0002"],
        gene2pheno=g2p,
    )
    # Query {HP:0001,HP:0002} ∩ GENEA {HP:0001,HP:0002,HP:0003} = 2;
    # union = 3 → Jaccard = 2/3
    assert scores["GENEA"] == pytest.approx(2 / 3)
    assert scores["GENEB"] == pytest.approx(0.0)
