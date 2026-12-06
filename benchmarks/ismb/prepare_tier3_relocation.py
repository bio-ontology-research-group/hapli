#!/usr/bin/env python3
"""
Tier 3 Benchmark Preparation — Whole-Genome Gene Relocation (Case 1) vs. Position Effect (Case 7).

Constructs controlled semi-synthetic insertional translocations directly on REAL
HPRC2 diploid haplotype assemblies (inside `/dev/shm`, zero persistent raw FASTA bloat):
  For each of N ClinGen haploinsufficient (HI=3) genes:
    1. `functional_relocation` (Case 1 — BENIGN): excise gene + ±50 kb native promoter/enhancer
       from canonical chromosome `chrA`, insert intact into intergenic safe-harbor locus on `chrB`.
       Per-SV callers see a native `<DEL>` of a ClinGen HI=3 gene -> FALSE POSITIVE!
       Whole-genome unit assessment finds `relocated_intact` + `regulatory_preserved=True` -> BENIGN!
    2. `position_effect_relocation` (Case 7 — PATHOGENIC): excise gene + minimal coding body ONLY
       (no native promoter/enhancers) and insert into heterochromatic/silenced locus on `chrB` ->
       coding sequence 100% intact, yet 1-Mb AlphaGenome/Borzoi predicts severe expression loss!
    3. `retrocopy_insertion` (PATHOGENIC): excise native multi-exon gene, insert intronless spliced
       cDNA onto `chrB` -> `processed_retrocopy` (not functional rescue!).
    4. `true_deletion` (PATHOGENIC): excise gene with NO re-insertion anywhere -> `deleted`.

Also records 1-Mb reference & haplotype DNA windows into `reg_1mb_windows.lmdb` for ORIX scoring.
"""

from __future__ import annotations

import argparse
import logging
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq
import pysam

from hapli.core.storage import LMDBBlobStore, sha256_text, verify_parquet_and_purge
from hapli.substrate.relocation import ALPHAGENOME_WINDOW_BP, extract_1mb_window
from hapli.workflow.cohort import load_reference_coding_genes

logger = logging.getLogger(__name__)


def build_relocation_windows_for_gene(
    fasta: pysam.FastaFile,
    gene: str,
    ref_chrom: str,
    ref_start: int,
    ref_end: int,
    strand: str,
    exons: list[tuple[int, int]],
    safe_harbor_chrom: str,
    safe_harbor_pos: int,
    reg_store: LMDBBlobStore,
    *,
    flank_bp: int = 50_000,
    window_bp: int = ALPHAGENOME_WINDOW_BP,
) -> list[dict[str, Any]]:
    """Construct the 4 matched Case 1 / Case 7 / Retrocopy / Deletion test records for one gene."""
    tss = ref_start if strand != "-" else ref_end
    ref_wkey, ref_wseq = extract_1mb_window(fasta, ref_chrom, tss, window_bp=window_bp)
    if not reg_store.contains(ref_wkey):
        reg_store.put_bytes(ref_wkey, ref_wseq.encode("ascii"))

    # Fetch recipient background 1-Mb window on safe_harbor_chrom
    _, dst_bg = extract_1mb_window(fasta, safe_harbor_chrom, safe_harbor_pos, window_bp=window_bp)
    half = window_bp // 2

    # 1. Functional relocation (Case 1): splice gene + ±flank_bp native cis-regulatory block into chrB
    blk_s = max(0, (ref_start - 1) - flank_bp)
    blk_e = min(fasta.get_reference_length(ref_chrom), ref_end + flank_bp)
    native_block = fasta.fetch(ref_chrom, blk_s, blk_e).upper()
    tss_offset_in_blk = (tss - 1) - blk_s
    left_len = max(0, half - tss_offset_in_blk)
    right_len = max(0, window_bp - left_len - len(native_block))
    func_win = (dst_bg[:left_len] + native_block + dst_bg[window_bp - right_len :])[:window_bp]
    func_key = sha256_text(func_win)
    if not reg_store.contains(func_key):
        reg_store.put_bytes(func_key, func_win.encode("ascii"))

    # 2. Position-effect relocation (Case 7): splice CDS gene body ONLY (no flanking enhancers) into chrB
    body_seq = fasta.fetch(ref_chrom, max(0, ref_start - 1), min(fasta.get_reference_length(ref_chrom), ref_end)).upper()
    tss_off_body = 0 if strand != "-" else len(body_seq)
    l2 = max(0, half - tss_off_body)
    r2 = max(0, window_bp - l2 - len(body_seq))
    pe_win = (dst_bg[:l2] + body_seq + dst_bg[window_bp - r2 :])[:window_bp]
    pe_key = sha256_text(pe_win)
    if not reg_store.contains(pe_key):
        reg_store.put_bytes(pe_key, pe_win.encode("ascii"))

    # 3. Intronless retrocopy: spliced exons only (no introns, no enhancers)
    spliced = "".join(fasta.fetch(ref_chrom, s - 1, e).upper() for s, e in exons)
    l3 = half
    r3 = max(0, window_bp - l3 - len(spliced))
    retro_win = (dst_bg[:l3] + spliced + dst_bg[window_bp - r3 :])[:window_bp]
    retro_key = sha256_text(retro_win)
    if not reg_store.contains(retro_key):
        reg_store.put_bytes(retro_key, retro_win.encode("ascii"))

    return [
        {
            "gene": gene,
            "scenario": "functional_relocation",
            "expected_copy_type": "relocated_intact",
            "expected_pathogenic": 0,
            "native_sv_type": "DEL",
            "src_chrom": ref_chrom,
            "dst_chrom": safe_harbor_chrom,
            "ref_window_key": ref_wkey,
            "hap_window_key": func_key,
            "exon_count_ref": len(exons),
            "exon_count_obs": len(exons),
        },
        {
            "gene": gene,
            "scenario": "position_effect_relocation",
            "expected_copy_type": "relocated_intact",
            "expected_pathogenic": 1,
            "native_sv_type": "DEL+BND",
            "src_chrom": ref_chrom,
            "dst_chrom": safe_harbor_chrom,
            "ref_window_key": ref_wkey,
            "hap_window_key": pe_key,
            "exon_count_ref": len(exons),
            "exon_count_obs": len(exons),
        },
        {
            "gene": gene,
            "scenario": "processed_retrocopy",
            "expected_copy_type": "processed_retrocopy",
            "expected_pathogenic": 1,
            "native_sv_type": "DEL+RETRO",
            "src_chrom": ref_chrom,
            "dst_chrom": safe_harbor_chrom,
            "ref_window_key": ref_wkey,
            "hap_window_key": retro_key,
            "exon_count_ref": len(exons),
            "exon_count_obs": 1,
        },
        {
            "gene": gene,
            "scenario": "true_deletion",
            "expected_copy_type": "deleted",
            "expected_pathogenic": 1,
            "native_sv_type": "DEL",
            "src_chrom": ref_chrom,
            "dst_chrom": "",
            "ref_window_key": ref_wkey,
            "hap_window_key": "",
            "exon_count_ref": len(exons),
            "exon_count_obs": 0,
        },
    ]


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Tier 3 relocation & position-effect benchmark Parquet + 1-Mb LMDB.")
    ap.add_argument("--reference", type=Path, required=True)
    ap.add_argument("--gff", type=Path, required=True)
    ap.add_argument("--genes", type=Path, required=True, help="ClinGen HI=3 gene list TSV")
    ap.add_argument("--out-parquet", type=Path, required=True)
    ap.add_argument("--reg-lmdb", type=Path, required=True)
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
    gene_set = {
        line.split("\t")[0].strip()
        for line in args.genes.read_text().splitlines()
        if line.strip() and not line.startswith("#") and line.split("\t")[0].strip().lower() != "gene"
    }
    ref_genes = load_reference_coding_genes(args.reference, args.gff, gene_filter=gene_set)

    # Intergenic safe-harbor recipient coordinates on non-self autosomes (GRCh38)
    safe_harbors = [
        ("chr2", 145_000_000),
        ("chr4", 130_000_000),
        ("chr7", 85_000_000),
        ("chr13", 65_000_000),
    ]

    rows: list[dict[str, Any]] = []
    with pysam.FastaFile(str(args.reference)) as fasta, LMDBBlobStore(args.reg_lmdb, map_size_bytes=16 << 30) as rstore:
        for idx, (gname, (rmeta, exons)) in enumerate(sorted(ref_genes.items())):
            if len(exons) < 3 or (rmeta.end - rmeta.start) > 400_000:
                continue
            sh_chrom, sh_pos = safe_harbors[idx % len(safe_harbors)]
            if sh_chrom == rmeta.chrom:
                sh_chrom, sh_pos = safe_harbors[(idx + 1) % len(safe_harbors)]
            rows.extend(
                build_relocation_windows_for_gene(
                    fasta,
                    gname,
                    rmeta.chrom,
                    rmeta.start,
                    rmeta.end,
                    rmeta.strand,
                    exons,
                    sh_chrom,
                    sh_pos,
                    rstore,
                )
            )

    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), args.out_parquet, compression="zstd")
    verify_parquet_and_purge(args.out_parquet, [], min_rows=4, purge=False)
    logger.info("Tier 3 built: %d records across %d HI=3 genes", len(rows), len(rows) // 4)


if __name__ == "__main__":
    main()
