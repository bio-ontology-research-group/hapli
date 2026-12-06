"""Tests for Schema v3 whole-genome diploid aggregation (Cases 1–7)."""

from __future__ import annotations

from hapli.core.schema import (
    GeneEvidence,
    RegulatoryIntegrityScore,
    StructuralEpistasisScore,
    UnitCopy,
)
from hapli.interpretation.diploid import build_diploid_report


def test_case1_relocation_rescue_vs_case7_position_effect():
    # Case 1: canonical deleted on hap1, intact relocated copy on chr7 WITH preserved regulatory score
    reloc_copy = UnitCopy(
        copy_id="G1_h1_0", gene="SOX9", transcript="T1", haplotype=1,
        copy_type="relocated_intact", contig="chr7", start=1000, end=6000,
        is_canonical_locus=False, relocation_chrom_changed=True,
        orf_intact=True, sequence_identity=0.99, coverage=1.0, dna_1mb_key="win1",
    )
    native_h2 = UnitCopy(
        copy_id="G1_h2_0", gene="SOX9", transcript="T1", haplotype=2,
        copy_type="native_intact", contig="chr17", start=100, end=5100,
        is_canonical_locus=True, orf_intact=True, sequence_identity=1.0, coverage=1.0,
    )
    reg_ok = RegulatoryIntegrityScore(
        gene="SOX9", haplotype=1, copy_id="G1_h1_0", model_name="alphagenome",
        dna_1mb_key="win1", expr_log2fc=-0.1, splice_max_delta=0.02,
        regulatory_preserved=True, regulatory_score=0.95,
    )
    ev1 = GeneEvidence(gene="SOX9", unit_inventory=[reloc_copy, native_h2], regulatory=[reg_ok])
    rep1 = build_diploid_report(ev1)
    assert rep1.relocation_rescued is True
    assert rep1.position_effect_disrupted is False
    assert rep1.hap1_score > 0.9

    # Case 7: SAME coding-intact relocated copy, but enhancer/TAD severed -> position_effect_disrupted!
    reg_broken = RegulatoryIntegrityScore(
        gene="SOX9", haplotype=1, copy_id="G1_h1_0", model_name="alphagenome",
        dna_1mb_key="win1", expr_log2fc=-3.2, splice_max_delta=0.05,
        tad_boundary_broken=True, regulatory_preserved=False, regulatory_score=0.12,
    )
    ev7 = GeneEvidence(gene="SOX9", unit_inventory=[reloc_copy, native_h2], regulatory=[reg_broken])
    rep7 = build_diploid_report(ev7)
    assert rep7.relocation_rescued is False
    assert rep7.position_effect_disrupted is True
    assert rep7.hap1_score < 0.2


def test_case2_cis_rescue_and_case3_cis_synergy_and_case5_trans_complementation():
    # Case 3: ABCA4 two benign missense in cis -> cis_synergy drops hap1 below LoF threshold
    abca4_h1 = UnitCopy(
        copy_id="A_h1_0", gene="ABCA4", transcript="T_ABCA4", haplotype=1,
        copy_type="native_intact", orf_intact=True, sequence_identity=0.998,
        protein_sha256="sha_abca4_h1", n_substitutions=2,
        mutations_hgvs=["p.Gly863Ala", "p.Asn1868Ile"],
    )
    abca4_h2 = UnitCopy(
        copy_id="A_h2_0", gene="ABCA4", transcript="T_ABCA4", haplotype=2,
        copy_type="broken_orf", orf_intact=False, premature_stop_at=50, protein_length=2273,
    )
    syn_epi = StructuralEpistasisScore(
        transcript="T_ABCA4", haplotype=1, protein_sha256="sha_abca4_h1",
        model_name="thermompnn_d", n_variants=2, s_additive=-0.8, s_joint=-4.5,
        residual=-3.7, dddg_epistasis=+2.2, epistasis_class="cis_synergy",
    )
    rep_syn = build_diploid_report(
        GeneEvidence(gene="ABCA4", unit_inventory=[abca4_h1, abca4_h2], structural_epistasis=[syn_epi])
    )
    assert rep_syn.epistasis_class == "cis_synergy"
    assert rep_syn.hap1_score <= 0.25
    assert rep_syn.compound_het_lof is True  # synergy on hap1 + PTC on hap2 => biallelic LoF!

    # Case 5: ASL homomultimer in-trans intragenic complementation (D87G / Q286R)
    asl_h1 = UnitCopy(
        copy_id="ASL_h1", gene="ASL", transcript="T_ASL", haplotype=1,
        copy_type="native_intact", orf_intact=True, sequence_identity=0.997,
        n_substitutions=1, mutations_hgvs=["p.Asp87Gly"],
    )
    asl_h2 = UnitCopy(
        copy_id="ASL_h2", gene="ASL", transcript="T_ASL", haplotype=2,
        copy_type="native_intact", orf_intact=True, sequence_identity=0.997,
        n_substitutions=1, mutations_hgvs=["p.Gln286Arg"],
    )
    rep_asl = build_diploid_report(GeneEvidence(gene="ASL", unit_inventory=[asl_h1, asl_h2]))
    assert rep_asl.trans_complementation_candidate is True
