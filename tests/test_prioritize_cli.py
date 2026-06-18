"""Smoke tests for `hapli prioritize` (the new CLI subcommand).

We invoke the typer app's underlying callback (no subprocess) on a tiny
synthetic AnalysisResult bundle and confirm the TSV output has the right
shape. Avoids needing torch / HPO obo / INDIGENA models in CI — the
test uses the ``jaccard`` scorer.
"""

from __future__ import annotations

import json
from pathlib import Path

import pytest
from typer.testing import CliRunner

from hapli.cli.main import app


def _mk_analysis_json(out_dir: Path, gene: str, sample: str,
                       hap1: float, hap2: float, *,
                       presence_h1: str = "intact", presence_h2: str = "intact") -> Path:
    payload = {
        "schema_version": "2.0",
        "gene": gene,
        "sample": sample,
        "region": "chrTest:1-10000",
        "transcripts": [],
        "evidence": {
            "presence": {
                "hap1": {"status": presence_h1, "causing_svs": []},
                "hap2": {"status": presence_h2, "causing_svs": []},
            },
            "diploid": {
                "hap1_score": hap1,
                "hap2_score": hap2,
                "min_score": min(hap1, hap2),
                "max_score": max(hap1, hap2),
                "compound_het_lof": (hap1 <= 0.5 and hap2 <= 0.5),
            },
        },
    }
    p = out_dir / f"{sample}_{gene}_analysis.json"
    p.write_text(json.dumps(payload))
    return p


def _mk_gene2pheno(path: Path) -> Path:
    path.write_text(
        "ncbi_gene_id\tgene_symbol\thpo_id\thpo_name\tfrequency\tdisease_id\n"
        "1\tGENEA\tHP:0001\tA1\t-\tOMIM:1\n"
        "1\tGENEA\tHP:0002\tA2\t-\tOMIM:1\n"
        "2\tGENEB\tHP:0099\tB1\t-\tOMIM:2\n"
    )
    return path


def test_prioritize_cli_jaccard_end_to_end(tmp_path: Path):
    """Run `hapli prioritize ... --phenotype-scorer jaccard` on two genes;
    the gene whose phenotype profile overlaps the query should outrank the other."""
    results = tmp_path / "results"
    results.mkdir()
    _mk_analysis_json(results, "GENEA", "S1", hap1=0.0, hap2=0.5,
                      presence_h1="deleted")
    _mk_analysis_json(results, "GENEB", "S1", hap1=0.3, hap2=0.7)

    g2p = _mk_gene2pheno(tmp_path / "g2p.tsv")
    out = tmp_path / "ranked.tsv"

    runner = CliRunner()
    res = runner.invoke(app, [
        "prioritize",
        "--sample", "S1",
        "--hpo", "HP:0001,HP:0002",
        "--analyses", str(results / "S1_*_analysis.json"),
        "--phenotype-scorer", "jaccard",
        "--gene2pheno", str(g2p),
        "--output", str(out),
    ])
    assert res.exit_code == 0, f"CLI failed:\nstdout={res.stdout}\nexc={res.exception}"
    assert out.exists()
    lines = out.read_text().splitlines()
    assert lines[0].startswith("sample\tgene\trank")
    rows = [dict(zip(lines[0].split("\t"), l.split("\t"))) for l in lines[1:]]
    # GENEA has 2/2 phenotype overlap, GENEB has 0 — only GENEA should appear
    # (GENEB's combined_score is 0 and is dropped by default)
    assert len(rows) == 1
    assert rows[0]["gene"] == "GENEA"
    assert rows[0]["rank"] == "1"
    assert rows[0]["presence_hap1"] == "deleted"


def test_prioritize_cli_rejects_unknown_scorer(tmp_path: Path):
    results = tmp_path / "results"
    results.mkdir()
    _mk_analysis_json(results, "GENEA", "S1", hap1=0.0, hap2=1.0)
    runner = CliRunner()
    res = runner.invoke(app, [
        "prioritize",
        "--sample", "S1",
        "--hpo", "HP:0001",
        "--analyses", str(results / "S1_*_analysis.json"),
        "--phenotype-scorer", "bogus_scorer",
        "--output", str(tmp_path / "out.tsv"),
    ])
    assert res.exit_code == 1
    assert "unknown --phenotype-scorer" in (res.stdout + (res.stderr or ""))


def test_prioritize_cli_empty_glob_errors(tmp_path: Path):
    runner = CliRunner()
    res = runner.invoke(app, [
        "prioritize",
        "--sample", "S1",
        "--hpo", "HP:0001",
        "--analyses", str(tmp_path / "nothing_matches_*.json"),
        "--phenotype-scorer", "jaccard",
        "--gene2pheno", str(_mk_gene2pheno(tmp_path / "g2p.tsv")),
        "--output", str(tmp_path / "out.tsv"),
    ])
    assert res.exit_code == 1
    assert "matched no analysis JSONs" in (res.stdout + (res.stderr or ""))


def test_prioritize_cli_hpo_from_at_file(tmp_path: Path):
    """`--hpo @file.txt` reads HPO terms from a newline-delimited file."""
    results = tmp_path / "results"
    results.mkdir()
    _mk_analysis_json(results, "GENEA", "S1", hap1=0.0, hap2=1.0)
    _mk_gene2pheno(tmp_path / "g2p.tsv")
    hpo_file = tmp_path / "hpo.txt"
    hpo_file.write_text("HP:0001\nHP:0002\n# a comment\n\n")
    out = tmp_path / "out.tsv"
    runner = CliRunner()
    res = runner.invoke(app, [
        "prioritize",
        "--sample", "S1",
        "--hpo", f"@{hpo_file}",
        "--analyses", str(results / "S1_*_analysis.json"),
        "--phenotype-scorer", "jaccard",
        "--gene2pheno", str(tmp_path / "g2p.tsv"),
        "--output", str(out),
    ])
    assert res.exit_code == 0, f"CLI failed:\nstdout={res.stdout}\nexc={res.exception}"
    assert out.exists()
