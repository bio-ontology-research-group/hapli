"""Unit tests for Minigraph-Cactus (+ bubble rescue) & PGGB shared-node substrates."""

from __future__ import annotations

from Bio.Seq import Seq

from hapli.substrate.pangenome_mc import parse_gfa_text, project_gene_on_mc_gfa
from hapli.substrate.pangenome_pggb import project_gene_on_pggb_gfa
from hapli.substrate.relocation import RefGeneMeta


# Construct a 2-exon coding gene (30 aa total):
# Exon 1 (45 bp = 15 aa) + Intron (30 bp) + Exon 2 (45 bp = 15 aa)
EXON1 = "ATG" + ("GCT" * 14)                 # M + 14*A (45 bp)
INTRON = "GT" + ("C" * 26) + "AG"            # 30 bp intron
EXON2 = ("GGC" * 14) + "TAA"                 # 14*G + * (45 bp)
FLANK_L = "T" * 20
FLANK_R = "C" * 20
REF_PROT = str(Seq(EXON1 + EXON2).translate()).rstrip("*")  # 29 aa: M + 14A + 14G


def _ref_meta() -> RefGeneMeta:
    # 1-based coordinates along GRCh38 chr1 = FLANK_L (1..20), EXON1 (21..65), INTRON (66..95), EXON2 (96..140), FLANK_R (141..160)
    return RefGeneMeta(
        gene="TESTG",
        transcript="ENST_TESTG",
        chrom="chr1",
        start=21,
        end=140,
        strand="+",
        exon_count_ref=2,
        ref_protein=REF_PROT,
    )


def test_mc_gfa_canonical_deletion_rescued_via_interchromosomal_bubble():
    """Case 1 in Minigraph-Cactus: chr1 has deletion bubble; chr7 has unaligned insertion bubble carrying intact gene."""
    gfa_text = "\n".join(
        [
            "H\tVN:Z:1.1",
            # chr1 nodes
            f"S\t1\t{FLANK_L}",
            f"S\t2\t{EXON1}",
            f"S\t3\t{INTRON}",
            f"S\t4\t{EXON2}",
            f"S\t5\t{FLANK_R}",
            # chr7 reference nodes + unaligned novel insertion node 102 carrying the relocated gene!
            f"S\t100\t{'A' * 30}",
            f"S\t101\t{'G' * 30}",
            f"S\t102\t{'A' * 20}{EXON1}{INTRON}{EXON2}{'G' * 20}",
            # Reference walks
            "W\tGRCh38\t0\tchr1\t0\t160\t>1>2>3>4>5",
            "W\tGRCh38\t0\tchr7\t0\t60\t>100>101",
            # Sample S1 hap1: deleted on chr1 (>1>5), relocated intact inside chr7 insertion bubble (>100>102>101)
            "W\tS1\t1\tchr1\t0\t40\t>1>5",
            "W\tS1\t1\tchr7\t0\t220\t>100>102>101",
            # Sample S1 hap2: intact canonical on chr1, normal chr7
            "W\tS1\t2\tchr1\t0\t160\t>1>2>3>4>5",
            "W\tS1\t2\tchr7\t0\t60\t>100>101",
        ]
    )
    gfa = parse_gfa_text(gfa_text)
    ref = _ref_meta()
    exons = [(21, 65), (96, 140)]

    # Without bubble rescue -> hap1 falsely looks deleted!
    res_no_rescue = project_gene_on_mc_gfa(gfa, ref, exons, enable_bubble_rescue=False)
    assert res_no_rescue[("S1", 1)][0].copy_type == "deleted"
    assert res_no_rescue[("S1", 2)][0].copy_type == "native_intact"

    # With GrAPEx-style bubble rescue -> hap1 is recovered as relocated_intact on chr7!
    res_rescued = project_gene_on_mc_gfa(gfa, ref, exons, enable_bubble_rescue=True, min_bubble_bp=100)
    h1_copy = res_rescued[("S1", 1)][0]
    assert h1_copy.copy_type == "relocated_intact"
    assert h1_copy.contig == "chr7"
    assert h1_copy.relocation_chrom_changed is True
    assert h1_copy.exon_count_obs == 2
    assert h1_copy.orf_intact is True


def test_pggb_gfa_shared_node_relocation_and_tandem_cycle():
    """Case 1 & Case 6 in PGGB: chr7 traverses the SAME canonical gene nodes (>2>3>4), and hap2 has tandem cycle."""
    gfa_text = "\n".join(
        [
            "H\tVN:Z:1.1",
            f"S\t1\t{FLANK_L}",
            f"S\t2\t{EXON1}",
            f"S\t3\t{INTRON}",
            f"S\t4\t{EXON2}",
            f"S\t5\t{FLANK_R}",
            f"S\t100\t{'A' * 30}",
            f"S\t101\t{'G' * 30}",
            "W\tGRCh38\t0\tchr1\t0\t160\t>1>2>3>4>5",
            "W\tGRCh38\t0\tchr7\t0\t60\t>100>101",
            # S1 hap1: chr1 skips gene (>1>5), chr7 traverses shared canonical gene nodes (>100>2>3>4>101)!
            "W\tS1\t1\tchr1\t0\t40\t>1>5",
            "W\tS1\t1\tchr7\t0\t180\t>100>2>3>4>101",
            # S1 hap2: tandem duplication cycle (>1>2>3>4>2>3>4>5) on chr1!
            "W\tS1\t2\tchr1\t0\t280\t>1>2>3>4>2>3>4>5",
            "W\tS1\t2\tchr7\t0\t60\t>100>101",
        ]
    )
    gfa = parse_gfa_text(gfa_text)
    ref = _ref_meta()
    exons = [(21, 65), (96, 140)]

    res = project_gene_on_pggb_gfa(gfa, ref, exons)
    # hap1 natively discovered as relocated_intact on chr7 purely from shared graph nodes!
    assert len(res[("S1", 1)]) == 1
    assert res[("S1", 1)][0].copy_type == "relocated_intact"
    assert res[("S1", 1)][0].contig == "chr7"

    # hap2 natively split across the cycle into 2 intact copies!
    assert len(res[("S1", 2)]) == 2
    assert all(c.orf_intact for c in res[("S1", 2)])


def test_mc_gfa_vg_chunk_traced_threads_and_intra_exon_snp_bubble():
    """Verify localized `vg chunk -T` GFAs with `[start-end]` ref offset, intron-spanning
    nodes, intra-exon SNP bubbles, and `P thread_*` walks produce exact amino acid diffs."""
    # Localized chunk starts at 0-based offset 1000 (1-based pos 1001):
    # Node 10: FLANK_L (20 bp) + EXON1[:18] (18 bp)  -> 1-based 1001..1038
    # Node 11 (ref): "G" (pos 1039, 1st base of codon 7 GCT -> Ala)
    # Node 12 (alt): "T" (changes codon 7 GCT -> TCT = Ser -> p.A7S!)
    # Node 13: EXON1[19:] (26 bp) + INTRON (30 bp) + EXON2 (45 bp) + FLANK_R (20 bp) -> 1-based 1040..1160
    # So EXON1 = 1021..1065 (45 bp), EXON2 = 1096..1140 (45 bp)
    gfa_text = "\n".join(
        [
            "H\tVN:Z:1.0",
            f"S\t10\t{FLANK_L}{EXON1[:18]}",
            f"S\t11\t{EXON1[18]}",
            "S\t12\tT",
            f"S\t13\t{EXON1[19:]}{INTRON}{EXON2}{FLANK_R}",
            "P\tGRCh38#0#chr1[1000-1160]\t10+,11+,13+\t*",
            "P\tthread_0\t10+,11+,13+\t*",
            "P\tthread_1\t10+,12+,13+\t*",
        ]
    )
    gfa = parse_gfa_text(gfa_text)
    ref = RefGeneMeta(
        gene="TESTG",
        transcript="ENST_TESTG",
        chrom="chr1",
        start=1021,
        end=1140,
        strand="+",
        exon_count_ref=2,
        ref_protein=REF_PROT,
    )
    exons = [(1021, 1065), (1096, 1140)]
    res = project_gene_on_mc_gfa(gfa, ref, exons, enable_bubble_rescue=False)

    assert ("thread_0", 0) in res
    assert ("thread_1", 0) in res
    c0 = res[("thread_0", 0)][0]
    c1 = res[("thread_1", 0)][0]
    assert c0.copy_type == "native_intact"
    assert c0.n_substitutions == 0
    assert c0.sequence_identity == 1.0
    assert c1.copy_type == "native_intact"
    assert c1.n_substitutions == 1
    assert c1.orf_intact is True
    assert c1.allele_path_sha256 != c0.allele_path_sha256
