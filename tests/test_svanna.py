"""Tests for hapli/external/svanna.py.

The parser is exercised against frozen TSV fixtures (covering the two
column-casing conventions SvAnna has used in v1.0.x). The live-tool
end-to-end test is skipped unless ``svanna-cli`` is on PATH.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from hapli.external.svanna import (
    SvAnnaCall,
    SvAnnaNotAvailable,
    parse_svanna_tsv,
    run_svanna,
)


def _write_tsv(path: Path, header: list[str], rows: list[list[str]]) -> Path:
    with path.open("w") as f:
        f.write("\t".join(header) + "\n")
        for r in rows:
            f.write("\t".join(r) + "\n")
    return path


def test_parse_svanna_tsv_v1_0_4_snake_case(tmp_path: Path):
    """v1.0.4 snake_case columns: contig, start, end, vtype, gene_symbol, impact, psv."""
    tsv = _write_tsv(
        tmp_path / "svanna.SVANNA.tsv",
        header=["vcf_id", "contig", "start", "end", "vtype",
                "gene_symbol", "impact", "psv", "n_phenotype_terms_matched"],
        rows=[[
            "rs_demo_1", "chr3", "10141635", "10153670", "DEL",
            "VHL", "HIGH", "0.92", "3",
        ]],
    )
    calls = list(parse_svanna_tsv(tsv))
    assert len(calls) == 1
    c = calls[0]
    assert c.sv_chrom == "chr3"
    assert c.sv_start == 10141635
    assert c.sv_end == 10153670
    assert c.sv_type == "DEL"
    assert c.gene_symbol == "VHL"
    assert c.impact == "HIGH"
    assert c.svanna_score == pytest.approx(0.92)
    assert c.n_phenotype_matches == 3
    assert c.sv_id == "rs_demo_1"


def test_parse_svanna_tsv_long_form_columns(tmp_path: Path):
    """Long-form column names (svanna_score, variant_type) also parse."""
    tsv = _write_tsv(
        tmp_path / "svanna.SVANNA.tsv",
        header=["id", "chrom", "start", "end", "variant_type",
                "gene_symbol", "max_impact", "svanna_score", "n_pheno"],
        rows=[[
            "SV_001", "chr17", "43000000", "43100000", "INV",
            "BRCA1", "HIGH", "0.78", "1",
        ]],
    )
    calls = list(parse_svanna_tsv(tsv))
    assert len(calls) == 1
    c = calls[0]
    assert c.sv_chrom == "chr17"
    assert c.sv_type == "INV"
    assert c.gene_symbol == "BRCA1"
    assert c.svanna_score == pytest.approx(0.78)


def test_parse_svanna_tsv_multi_gene_rows(tmp_path: Path):
    """One SV touching three genes produces three rows."""
    tsv = _write_tsv(
        tmp_path / "svanna.SVANNA.tsv",
        header=["vcf_id", "contig", "start", "end", "vtype",
                "gene_symbol", "impact", "psv", "n_phenotype_terms_matched"],
        rows=[
            ["SV_A", "chr1", "100000", "500000", "DEL", "GENEA", "HIGH",     "0.91", "2"],
            ["SV_A", "chr1", "100000", "500000", "DEL", "GENEB", "MODERATE", "0.55", "0"],
            ["SV_A", "chr1", "100000", "500000", "DEL", "GENEC", "LOW",      "0.30", "0"],
        ],
    )
    calls = list(parse_svanna_tsv(tsv))
    assert [c.gene_symbol for c in calls] == ["GENEA", "GENEB", "GENEC"]
    assert [c.impact for c in calls] == ["HIGH", "MODERATE", "LOW"]


def test_parse_svanna_tsv_skips_comment_lines(tmp_path: Path):
    """SvAnna sometimes prefixes header with ## comments — parser must skip."""
    p = tmp_path / "svanna.SVANNA.tsv"
    with p.open("w") as f:
        f.write("## SvAnna version: 1.0.4\n")
        f.write("## phenotype.terms: HP:0001250\n")
        f.write("vcf_id\tcontig\tstart\tend\tvtype\tgene_symbol\timpact\tpsv\tn_phenotype_terms_matched\n")
        f.write("SV1\tchr1\t1\t1000\tDEL\tFOO\tHIGH\t0.9\t1\n")
    calls = list(parse_svanna_tsv(p))
    assert len(calls) == 1
    assert calls[0].gene_symbol == "FOO"


def test_parse_svanna_tsv_missing_essential_column_raises(tmp_path: Path):
    tsv = _write_tsv(
        tmp_path / "svanna.SVANNA.tsv",
        header=["foo", "bar"],
        rows=[["1", "2"]],
    )
    with pytest.raises(ValueError, match="missing essential columns"):
        list(parse_svanna_tsv(tsv))


def test_svanna_result_by_gene_groups_calls():
    """Helper: group per-gene then take best score per gene."""
    from hapli.external.svanna import SvAnnaResult
    calls = [
        SvAnnaCall("chr1", 1, 2, "DEL", "X", "GENEA", "HIGH", 0.9, 2),
        SvAnnaCall("chr1", 5, 6, "INV", "Y", "GENEA", "MODERATE", 0.4, 0),
        SvAnnaCall("chr1", 9, 10, "DUP", "Z", "GENEB", "HIGH", 0.7, 1),
    ]
    r = SvAnnaResult(annotated_tsv=Path("/dev/null"), per_sv_calls=calls)
    by_gene = r.by_gene()
    assert sorted(by_gene.keys()) == ["GENEA", "GENEB"]
    assert len(by_gene["GENEA"]) == 2
    best = r.best_score_per_gene()
    assert best == {"GENEA": pytest.approx(0.9), "GENEB": pytest.approx(0.7)}


def test_run_svanna_missing_binary_raises(monkeypatch, tmp_path: Path):
    monkeypatch.setenv("PATH", "")
    with pytest.raises(SvAnnaNotAvailable, match="not on PATH"):
        run_svanna(
            vcf_path=tmp_path / "x.vcf.gz",
            phenotype_terms=["HP:0001250"],
            data_dir=tmp_path / "svanna_data",
        )


def test_run_svanna_missing_data_dir_raises(monkeypatch, tmp_path: Path):
    """Binary on PATH but data dir missing — should raise SvAnnaNotAvailable."""
    fake_bin = tmp_path / "svanna-cli"
    fake_bin.write_text("#!/bin/sh\nexit 0\n")
    fake_bin.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(SvAnnaNotAvailable, match="data dir not found"):
        run_svanna(
            vcf_path=tmp_path / "x.vcf.gz",
            phenotype_terms=["HP:0001250"],
            data_dir=tmp_path / "nonexistent_svanna_data",
        )


@pytest.mark.skipif(
    shutil.which("svanna-cli") is None,
    reason="svanna-cli not on PATH; conda install -c bioconda svanna-cli=1.0.4",
)
def test_run_svanna_smoke_on_paper_case_08(tmp_path: Path):
    """End-to-end live smoke if SvAnna is installed. Skipped in CI."""
    import os
    import subprocess
    import sys

    data_dir = os.environ.get("SVANNA_DATA_DIR")
    if not data_dir or not Path(data_dir).exists():
        pytest.skip(
            "SVANNA_DATA_DIR not set or missing; run "
            "`svanna-cli download -d ~/svanna-data -a hg38` once."
        )

    out = tmp_path / "case08"
    subprocess.run(
        [sys.executable,
         str(Path(__file__).parent.parent / "scripts" / "generate_paper_cases.py"),
         "--case", "08_symbolic_del_whole_gene",
         "--out", str(out),
         "--force"],
        check=True, capture_output=True,
    )
    bundle = out / "08_symbolic_del_whole_gene"
    result = run_svanna(
        vcf_path=bundle / "phased.vcf.gz",
        phenotype_terms=["HP:0001250"],  # arbitrary — paper case has no real phenotype
        data_dir=Path(data_dir),
        out_dir=tmp_path / "svanna_out",
    )
    assert result.per_sv_calls
    assert any(c.gene_symbol == "G1" for c in result.per_sv_calls)
