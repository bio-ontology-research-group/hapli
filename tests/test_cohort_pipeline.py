"""End-to-end unit tests for cohort reference loading, Tier 3 relocation window builder, & evaluator."""

from __future__ import annotations

from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq
import pysam

from benchmarks.ismb.evaluate_all import evaluate_tier1
from benchmarks.ismb.prepare_tier3_relocation import build_relocation_windows_for_gene
from hapli.core.storage import LMDBBlobStore
from hapli.workflow.cohort import load_reference_coding_genes


def test_load_reference_coding_genes_and_tier3_relocation_builder(tmp_path: Path):
    # Mini 2-chrom genome: chr1 has a 3-exon coding gene, chr2 is safe harbor
    ex1 = "ATG" + ("GCT" * 9)       # 30 bp
    ex2 = "GGC" * 10                # 30 bp
    ex3 = ("AAA" * 9) + "TAA"       # 30 bp
    chr1_seq = ("T" * 100) + ex1 + ("C" * 40) + ex2 + ("C" * 40) + ex3 + ("T" * 100)
    chr2_seq = "A" * 1000

    fa = tmp_path / "ref.fa"
    fa.write_text(f">chr1\n{chr1_seq}\n>chr2\n{chr2_seq}\n")
    pysam.faidx(str(fa))

    gff = tmp_path / "ref.gff3"
    gff.write_text(
        "##gff-version 3\n"
        "chr1\ttest\tgene\t101\t270\t.\t+\t.\tID=G1;gene_name=DEMO1\n"
        "chr1\ttest\ttranscript\t101\t270\t.\t+\t.\tID=T1;Parent=G1\n"
        "chr1\ttest\tCDS\t101\t130\t.\t+\t0\tParent=T1\n"
        "chr1\ttest\tCDS\t171\t200\t.\t+\t0\tParent=T1\n"
        "chr1\ttest\tCDS\t241\t270\t.\t+\t0\tParent=T1\n"
    )

    loaded = load_reference_coding_genes(fa, gff)
    assert "DEMO1" in loaded
    meta, exons = loaded["DEMO1"]
    assert meta.exon_count_ref == 3
    assert len(meta.ref_protein) == 29  # 90bp -> 29 aa + stop
    assert exons == [(101, 130), (171, 200), (241, 270)]

    with pysam.FastaFile(str(fa)) as fobj, LMDBBlobStore(tmp_path / "reg.lmdb", map_size_bytes=8 << 20) as rstore:
        recs = build_relocation_windows_for_gene(
            fobj, "DEMO1", "chr1", 101, 270, "+", exons, "chr2", 500, rstore, flank_bp=40, window_bp=512
        )
        assert len(recs) == 4
        assert {r["scenario"] for r in recs} == {
            "functional_relocation",
            "position_effect_relocation",
            "processed_retrocopy",
            "true_deletion",
        }
        assert rstore.count() == 4  # ref + func + pe + retro windows stored cleanly in 1 LMDB!


def test_evaluate_tier1_stratified_metrics(tmp_path: Path):
    t1_rows = []
    sc_rows = []
    for i in range(24):
        slc = "cis_rescue" if i < 8 else ("cis_synergy" if i < 16 else "additive")
        e_exp = 2.0 if slc == "cis_rescue" else (-2.0 if slc == "cis_synergy" else 0.0)
        sha = f"sha_{i}"
        t1_rows.append(
            {
                "protein_sha256": sha,
                "is_human": True,
                "seq_sep": 20,
                "slice": slc,
                "e_exp": e_exp,
                "s_ab_norm": e_exp,
            }
        )
        sc_rows.append(
            {
                "model_name": "thermompnn_d",
                "protein_sha256": sha,
                "residual": e_exp * 0.9,
                "s_additive": 0.0,
                "s_joint": e_exp * 0.9,
                "min_cb_distance_angstrom": 5.5 if i % 2 == 0 else 12.0,
            }
        )
    t1_pq = tmp_path / "t1.parquet"
    sc_pq = tmp_path / "sc.parquet"
    out_tsv = tmp_path / "table1.tsv"
    pq.write_table(pa.Table.from_pylist(t1_rows), t1_pq)
    pq.write_table(pa.Table.from_pylist(sc_rows), sc_pq)

    evaluate_tier1(t1_pq, sc_pq, out_tsv)
    txt = out_tsv.read_text()
    assert "thermompnn_d" in txt
    assert "contact_3d_lt8A" in txt
    assert "allosteric_3d_ge8A" in txt
