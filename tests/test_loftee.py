"""Tests for hapli/external/loftee.py.

LOFTEE is a VEP plugin; CI doesn't have VEP installed. The parser is the
core surface and is tested against a recorded VEP+LOFTEE VCF fixture
constructed inline. The live runner is skipped unless ``vep`` is on PATH.
"""

from __future__ import annotations

import shutil
from pathlib import Path

import pytest

from hapli.external.loftee import (
    LofteeNotAvailable,
    LofteeResult,
    parse_loftee_vcf,
    run_loftee,
)


VEP_HEADER_TEMPLATE = (
    "##fileformat=VCFv4.2\n"
    '##INFO=<ID=CSQ,Number=.,Type=String,Description="Consequence annotations from Ensembl VEP. '
    'Format: Allele|Consequence|IMPACT|SYMBOL|Gene|Feature_type|Feature|BIOTYPE|EXON|INTRON|'
    'HGVSc|HGVSp|LoF|LoF_filter|LoF_flags|LoF_info">\n'
    "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
)


def _csq(allele: str, *, conseq: str = "stop_gained", symbol: str = "VHL",
         feature: str = "ENST00000256474", lof: str = "HC",
         lof_filter: str = "", lof_flags: str = "") -> str:
    """Build one CSQ subfield in the order declared in the header."""
    fields = [
        allele, conseq, "HIGH", symbol, "ENSG00000134086", "Transcript", feature,
        "protein_coding", "1/3", "", "c.10C>T", "p.Gln4Ter",
        lof, lof_filter, lof_flags, "",
    ]
    return "|".join(fields)


def _write_vcf(path: Path, records: list[tuple[str, int, str, str, str, str]]) -> Path:
    """Write a VEP-style VCF. Each record is (chrom, pos, id, ref, alt, csq_blob).
    csq_blob is the value of the CSQ= INFO field (comma-separated subfields).
    """
    with path.open("w") as f:
        f.write(VEP_HEADER_TEMPLATE)
        for chrom, pos, vid, ref, alt, csq in records:
            f.write(f"{chrom}\t{pos}\t{vid}\t{ref}\t{alt}\t.\tPASS\tCSQ={csq}\n")
    return path


def test_parse_loftee_vcf_hc_call(tmp_path: Path):
    """A single HC stop-gain — yields one HC LoFCall."""
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr3", 10146000, "rs1", "C", "T", _csq("T", lof="HC")),
    ])
    calls = list(parse_loftee_vcf(vcf))
    assert len(calls) == 1
    c = calls[0]
    assert c.chrom == "chr3"
    assert c.pos == 10146000
    assert c.ref == "C" and c.alt == "T"
    assert c.confidence == "HC"
    assert c.transcript == "ENST00000256474"
    assert c.filter_reasons == []
    assert c.flags == []


def test_parse_loftee_vcf_lc_with_filter_and_flags(tmp_path: Path):
    """LC call with filter reasons and flags — both delimited by & per LOFTEE."""
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr1", 5000, "rs2", "G", "A", _csq(
            "A", lof="LC",
            lof_filter="END_TRUNC&PHYLOCSF_WEAK",
            lof_flags="NAGNAG_SITE",
        )),
    ])
    calls = list(parse_loftee_vcf(vcf))
    assert len(calls) == 1
    c = calls[0]
    assert c.confidence == "LC"
    assert c.filter_reasons == ["END_TRUNC", "PHYLOCSF_WEAK"]
    assert c.flags == ["NAGNAG_SITE"]


def test_parse_loftee_vcf_drops_empty_lof_subfields(tmp_path: Path):
    """A variant with a CSQ subfield where LoF is empty (e.g. missense) is skipped."""
    missense_csq = _csq("A", conseq="missense_variant", lof="")
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr1", 1000, "rs_miss", "C", "A", missense_csq),
    ])
    calls = list(parse_loftee_vcf(vcf))
    assert calls == []


def test_parse_loftee_vcf_os_call_becomes_not_lof(tmp_path: Path):
    """LOFTEE's OS (other splice) call is preserved as a record but the
    confidence is mapped to 'not_lof' per hapli's LoFCall enum."""
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr2", 1, "rs_os", "G", "T", _csq("T", lof="OS", lof_filter="", lof_flags="")),
    ])
    calls = list(parse_loftee_vcf(vcf))
    assert len(calls) == 1
    assert calls[0].confidence == "not_lof"


def test_parse_loftee_vcf_multi_transcript(tmp_path: Path):
    """Two CSQ subfields per record → two LoFCalls (one per transcript)."""
    blob = ",".join([
        _csq("T", feature="ENST00000A", lof="HC"),
        _csq("T", feature="ENST00000B", lof="LC", lof_filter="ANC_ALLELE"),
    ])
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr3", 100, "rs_multi", "C", "T", blob),
    ])
    calls = list(parse_loftee_vcf(vcf))
    assert len(calls) == 2
    assert calls[0].transcript == "ENST00000A"
    assert calls[0].confidence == "HC"
    assert calls[1].transcript == "ENST00000B"
    assert calls[1].confidence == "LC"
    assert calls[1].filter_reasons == ["ANC_ALLELE"]


def test_parse_loftee_vcf_no_csq_header_returns_nothing(tmp_path: Path):
    """A VCF that wasn't VEP-annotated yields no LoF records (graceful)."""
    p = tmp_path / "plain.vcf"
    p.write_text(
        "##fileformat=VCFv4.2\n"
        "#CHROM\tPOS\tID\tREF\tALT\tQUAL\tFILTER\tINFO\n"
        "chr1\t1\t.\tA\tG\t.\tPASS\t.\n"
    )
    assert list(parse_loftee_vcf(p)) == []


def test_loftee_result_by_gene_index(tmp_path: Path):
    """The transcript→gene index correctly groups parsed calls."""
    vcf = _write_vcf(tmp_path / "lof.vcf", [
        ("chr3", 100, "rs1", "C", "T", _csq("T", feature="ENST_VHL", lof="HC")),
        ("chr3", 200, "rs2", "G", "A", _csq("A", feature="ENST_BRCA1", lof="HC")),
    ])
    res = LofteeResult(annotated_vcf=vcf, calls=list(parse_loftee_vcf(vcf)))
    grouped = res.by_gene({"ENST_VHL": "VHL", "ENST_BRCA1": "BRCA1"})
    assert sorted(grouped.keys()) == ["BRCA1", "VHL"]
    assert len(grouped["VHL"]) == 1
    assert len(grouped["BRCA1"]) == 1


def test_run_loftee_missing_vep_raises(monkeypatch, tmp_path: Path):
    monkeypatch.setenv("PATH", "")
    with pytest.raises(LofteeNotAvailable, match="not on PATH"):
        run_loftee(
            vcf_path=tmp_path / "x.vcf",
            out_vcf=tmp_path / "out.vcf",
            vep_cache_dir=tmp_path / "cache",
            loftee_path=tmp_path / "loftee",
        )


def test_run_loftee_missing_plugin_raises(monkeypatch, tmp_path: Path):
    """vep on PATH but LoF.pm absent — clear error."""
    fake_bin = tmp_path / "vep"
    fake_bin.write_text("#!/bin/sh\nexit 0\n")
    fake_bin.chmod(0o755)
    monkeypatch.setenv("PATH", str(tmp_path))
    with pytest.raises(LofteeNotAvailable, match="plugin not found"):
        run_loftee(
            vcf_path=tmp_path / "x.vcf",
            out_vcf=tmp_path / "out.vcf",
            vep_cache_dir=tmp_path / "cache",
            loftee_path=tmp_path / "loftee_clone",  # no LoF.pm inside
        )
