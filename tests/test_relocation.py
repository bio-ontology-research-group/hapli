"""Unit tests for TOGA-style whole-genome relocation, retrocopy, and miniprot rescue."""

from __future__ import annotations

from pathlib import Path

import pysam

from hapli.core.schema import CausingSVRecord
from hapli.external.miniprot import parse_miniprot_gff
from hapli.substrate.relocation import (
    RawCopyCandidate,
    RefGeneMeta,
    classify_unit_copies,
    extract_1mb_window,
    infer_contig_syntenic_map,
)


def _ref_gene() -> RefGeneMeta:
    return RefGeneMeta(
        gene="SHANK3",
        transcript="ENST00000262795",
        chrom="chr22",
        start=50674415,
        end=50733298,
        strand="+",
        exon_count_ref=22,
        ref_protein="M" + ("A" * 99),
    )


def test_case1_relocated_intact_vs_deleted_vs_retrocopy():
    ref = _ref_gene()
    del_sv = [CausingSVRecord(chrom="chr22", pos=50670000, end=50740000, sv_type="DEL", length=70000, overlap_fraction=1.0, haplotype=1)]

    # (a) Pure deletion -> deleted
    deleted = classify_unit_copies(ref, 1, [], canonical_deleted_causing_svs=del_sv)
    assert len(deleted) == 1
    assert deleted[0].copy_type == "deleted"
    assert len(deleted[0].causing_svs) == 1

    # (b) Canonical deleted + intact multi-exon interchromosomal copy -> relocated_intact
    reloc_cand = RawCopyCandidate(
        contig="chr7",
        start=1000000,
        end=1058000,
        strand="+",
        exon_count_obs=22,
        coverage=1.0,
        sequence_identity=0.99,
        orf_intact=True,
        protein_seq=ref.ref_protein,
        source="miniprot_rescue",
    )
    reloc = classify_unit_copies(ref, 1, [reloc_cand], canonical_deleted_causing_svs=del_sv)
    assert len(reloc) == 1
    assert reloc[0].copy_type == "relocated_intact"
    assert reloc[0].relocation_chrom_changed is True
    assert reloc[0].intron_retention_ratio == 1.0
    assert len(reloc[0].causing_svs) == 1  # preserves SV audit chain

    # (c) Canonical deleted + intronless 1-exon copy of 22-exon parent -> processed_retrocopy
    retro_cand = RawCopyCandidate(
        contig="chr3",
        start=2000000,
        end=2000300,
        strand="+",
        exon_count_obs=1,
        coverage=1.0,
        sequence_identity=0.97,
        orf_intact=True,
        protein_seq=ref.ref_protein,
        source="miniprot_rescue",
    )
    retro = classify_unit_copies(ref, 1, [retro_cand], canonical_deleted_causing_svs=del_sv)
    assert retro[0].copy_type == "processed_retrocopy"
    assert retro[0].intron_retention_ratio == 0.0

    # (d) Canonical intact + extra copy on chr7 -> native_intact + dispersed_dup
    native_cand = RawCopyCandidate(
        contig="chr22",
        start=50674415,
        end=50733298,
        strand="+",
        exon_count_obs=22,
        coverage=1.0,
        sequence_identity=1.0,
        orf_intact=True,
        protein_seq=ref.ref_protein,
    )
    both = classify_unit_copies(ref, 1, [native_cand, reloc_cand])
    assert {c.copy_type for c in both} == {"native_intact", "dispersed_dup"}


def test_miniprot_gff_parser():
    gff = """##gff-version 3
chr7\tminiprot\tmRNA\t1000\t5000\t900\t+\t.\tID=MP000001;Rank=1;Identity=0.9850;Positive=0.9900;Frameshift=0;StopCodon=0;Target=SHANK3 1 100
chr7\tminiprot\tCDS\t1000\t1200\t300\t+\t0\tParent=MP000001;Rank=1;Identity=0.9900;Target=SHANK3 1 67
chr7\tminiprot\tCDS\t4800\t4899\t200\t+\t0\tParent=MP000001;Rank=1;Identity=0.9800;Target=SHANK3 68 100
"""
    hits = parse_miniprot_gff(gff, query_lengths={"SHANK3": 100})
    assert len(hits) == 1
    h = hits[0]
    assert h.query_id == "SHANK3"
    assert h.contig == "chr7"
    assert h.exon_count == 2
    assert h.coverage == 1.0
    assert h.frameshifts == 0


def test_extract_1mb_window_exact_padding(tmp_path: Path):
    fa = tmp_path / "mini.fa"
    fa.write_text(">chr7\n" + ("ACGT" * 500) + "\n")
    pysam.faidx(str(fa))
    with pysam.FastaFile(str(fa)) as f:
        key, seq = extract_1mb_window(f, "chr7", tss_1based=100, window_bp=4096)
    assert len(seq) == 4096
    assert len(key) == 64
    assert seq.startswith("N") and seq.endswith("N")


def test_unscaffolded_contig_syntenic_map_native_vs_relocated():
    """Verify unscaffolded HPRC2 contigs (`h1tg*`) classify native genes as native_intact
    while still catching true interchromosomal relocations as relocated_intact."""
    prot = "M" + ("A" * 99)
    ref_genes = {
        "G1": (RefGeneMeta("G1", "T1", "chr1", 10_000_000, 10_010_000, "+", 5, prot), []),
        "G2": (RefGeneMeta("G2", "T2", "chr1", 12_000_000, 12_010_000, "+", 5, prot), []),
        "G3": (RefGeneMeta("G3", "T3", "chr1", 14_000_000, 14_010_000, "+", 5, prot), []),
        "G_RELOC": (RefGeneMeta("G_RELOC", "T4", "chr7", 50_000_000, 50_010_000, "+", 5, prot), []),
    }
    # Contig h1tg0001l is reverse-complement syntenic to chr1 (offset ~ 20_000_000),
    # and ALSO carries G_RELOC from chr7!
    cands = {
        "G1": [RawCopyCandidate("h1tg0001l", 10_000_000, 10_010_000, "-", 5, 1.0, 1.0, True, prot)],
        "G2": [RawCopyCandidate("h1tg0001l", 8_000_000, 8_010_000, "-", 5, 1.0, 1.0, True, prot)],
        "G3": [RawCopyCandidate("h1tg0001l", 6_000_000, 6_010_000, "-", 5, 1.0, 1.0, True, prot)],
        "G_RELOC": [RawCopyCandidate("h1tg0001l", 7_000_000, 7_010_000, "+", 5, 1.0, 0.99, True, prot)],
    }
    syn_map = infer_contig_syntenic_map(cands, ref_genes)
    assert syn_map["h1tg0001l"][0] == "chr1"
    assert syn_map["h1tg0001l"][1] == -1  # reverse-complement contig detected

    g1_out = classify_unit_copies(ref_genes["G1"][0], 1, cands["G1"], contig_syntenic_map=syn_map)
    assert g1_out[0].copy_type == "native_intact"
    assert g1_out[0].is_canonical_locus is True

    rel_out = classify_unit_copies(ref_genes["G_RELOC"][0], 1, cands["G_RELOC"], contig_syntenic_map=syn_map)
    assert rel_out[0].copy_type == "relocated_intact"
    assert rel_out[0].relocation_chrom_changed is True
    assert rel_out[0].is_canonical_locus is False
