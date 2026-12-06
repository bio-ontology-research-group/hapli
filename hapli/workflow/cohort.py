"""
Single-process whole-genome cohort engine (`hapli assess-genome` / `hapli assess-graph`).

Engineered explicitly for Shaheen III's 1M Lustre inode cap:
  - Parses GENCODE/Ensembl GFF3 **once** in memory (never 20,000 times!).
  - Decompresses `.fa.gz` haplotypes inside node-local `/dev/shm` tmpdir,
    runs `Liftoff -copies -polish` with `cleanup_intermediate=True`,
    runs `miniprot` relocation rescue ONLY for genes absent/broken at their
    canonical locus, diffs all ~19,500 protein-coding genes in one sweep,
    writes **1 ZSTD Parquet file** for the entire sample, and appends unique
    mutated proteins & 1-Mb relocation DNA windows to single-environment LMDBs.
  - Cleans up `/dev/shm` working directory on exit via `finally`.
"""

from __future__ import annotations

import gzip
import logging
import shutil
import tempfile
from collections import defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Sequence

import pysam
from Bio.Seq import Seq

from ..core.protein_diff import diff_proteins
from ..core.schema import UnitCopy
from ..core.storage import (
    LMDBBlobStore,
    sha256_text,
    unit_copy_to_row,
    write_units_parquet,
)
from ..external.liftoff import (
    LiftoffNotAvailable,
    parse_lifted_gff_all_copies,
    run_liftoff,
)
from ..external.miniprot import (
    MiniprotHit,
    MiniprotNotAvailable,
    build_miniprot_index,
    run_miniprot_rescue,
)
from ..substrate.relocation import (
    RawCopyCandidate,
    RefGeneMeta,
    classify_unit_copies,
    extract_1mb_window,
    infer_contig_syntenic_map,
)

logger = logging.getLogger(__name__)


@dataclass
class _TranscriptExons:
    tx_id: str
    gene_id: str
    gene_name: str
    chrom: str
    strand: str
    cds: list[tuple[int, int]] = field(default_factory=list)


def _parse_attrs_fast(raw: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in raw.strip().rstrip(";").split(";"):
        if "=" in item:
            k, v = item.split("=", 1)
            out[k.strip()] = v.strip()
    return out


def load_reference_coding_genes(
    ref_fasta: Path,
    gff_path: Path,
    *,
    gene_filter: set[str] | None = None,
) -> dict[str, tuple[RefGeneMeta, list[tuple[int, int]]]]:
    """Single-pass GFF3 loader extracting principal (longest-CDS) protein per coding gene."""
    gene_info: dict[str, tuple[str, str, int, int, str]] = {}   # gid -> (name, chrom, s, e, strand)
    tx_to_gene: dict[str, str] = {}
    tx_cds: dict[str, list[tuple[int, int]]] = defaultdict(list)
    tx_strand: dict[str, str] = {}
    tx_chrom: dict[str, str] = {}

    opener = gzip.open if str(gff_path).endswith(".gz") else open
    with opener(gff_path, "rt") as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            chrom, _, ftype, s_s, e_s, _, strand, _, attr_s = parts
            if ftype not in ("gene", "transcript", "mRNA", "CDS"):
                continue
            attrs = _parse_attrs_fast(attr_s)
            if ftype == "gene":
                gid = attrs.get("ID", "")
                gname = attrs.get("gene_name") or attrs.get("Name") or gid
                if gene_filter is not None and gname not in gene_filter and gid not in gene_filter:
                    continue
                gene_info[gid] = (gname, chrom, int(s_s), int(e_s), strand)
            elif ftype in ("transcript", "mRNA"):
                parent = attrs.get("Parent", "").split(",")[0]
                if parent not in gene_info:
                    continue
                tid = attrs.get("ID", "")
                tx_to_gene[tid] = parent
                tx_strand[tid] = strand
                tx_chrom[tid] = chrom
            elif ftype == "CDS":
                parent = attrs.get("Parent", "").split(",")[0]
                if parent in tx_to_gene:
                    tx_cds[parent].append((int(s_s), int(e_s)))

    # Pick longest-CDS principal transcript per gene and translate once
    gene_txs: dict[str, list[str]] = defaultdict(list)
    for tid, gid in tx_to_gene.items():
        if tid in tx_cds:
            gene_txs[gid].append(tid)

    fasta = pysam.FastaFile(str(ref_fasta))
    out: dict[str, tuple[RefGeneMeta, list[tuple[int, int]]]] = {}
    try:
        for gid, (gname, chrom, gs, ge, gstrand) in gene_info.items():
            tids = gene_txs.get(gid)
            if not tids:
                continue
            best_tid = max(tids, key=lambda t: sum(e - s + 1 for s, e in tx_cds[t]))
            exons = sorted(tx_cds[best_tid])
            strand = tx_strand[best_tid]
            try:
                cds_dna = "".join(fasta.fetch(chrom, s - 1, e) for s, e in exons).upper()
            except (KeyError, ValueError):
                continue
            if strand == "-":
                cds_dna = str(Seq(cds_dna).reverse_complement())
            trimmed = cds_dna[: (len(cds_dna) // 3) * 3]
            if len(trimmed) < 3:
                continue
            prot = str(Seq(trimmed).translate(table=1)).rstrip("*")
            if "*" in prot:
                prot = prot.split("*", 1)[0]
            meta = RefGeneMeta(
                gene=gname,
                transcript=best_tid,
                chrom=chrom,
                start=gs,
                end=ge,
                strand=strand,
                exon_count_ref=len(exons),
                ref_protein=prot,
            )
            out[gname] = (meta, exons)
    finally:
        fasta.close()
    return out


def _extract_lifted_cds_map(lifted_gff: Path) -> dict[str, list[tuple[str, str, list[tuple[int, int]]]]]:
    """Single-pass parse of lifted GFF3 -> gene_name -> [(lifted_gene_id, strand, sorted_cds_exons)]."""
    gene_by_id: dict[str, tuple[str, str, str]] = {}   # lifted_gid -> (gene_name, contig, strand)
    tx_to_gid: dict[str, str] = {}
    tx_cds: dict[str, list[tuple[int, int]]] = defaultdict(list)

    with lifted_gff.open() as fh:
        for line in fh:
            if not line or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < 9:
                continue
            contig, _, ftype, s_s, e_s, _, strand, _, attr_s = parts
            if ftype not in ("gene", "transcript", "mRNA", "CDS"):
                continue
            attrs = _parse_attrs_fast(attr_s)
            if ftype == "gene":
                lgid = attrs.get("ID", "")
                gname = attrs.get("gene_name") or attrs.get("Name") or lgid
                gene_by_id[lgid] = (gname, contig, strand)
            elif ftype in ("transcript", "mRNA"):
                parent = attrs.get("Parent", "").split(",")[0]
                if parent in gene_by_id:
                    tx_to_gid[attrs.get("ID", "")] = parent
            elif ftype == "CDS":
                parent = attrs.get("Parent", "").split(",")[0]
                if parent in tx_to_gid:
                    tx_cds[parent].append((int(s_s), int(e_s)))

    # Group best transcript CDS per lifted gene copy
    gid_to_txs: dict[str, list[str]] = defaultdict(list)
    for tid, lgid in tx_to_gid.items():
        if tid in tx_cds:
            gid_to_txs[lgid].append(tid)

    by_gene: dict[str, list[tuple[str, str, list[tuple[int, int]]]]] = defaultdict(list)
    for lgid, (gname, contig, strand) in gene_by_id.items():
        tids = gid_to_txs.get(lgid)
        if not tids:
            continue
        best_tid = max(tids, key=lambda t: sum(e - s + 1 for s, e in tx_cds[t]))
        by_gene[gname].append((lgid, contig, sorted(tx_cds[best_tid])))
    return by_gene


def _translate_from_exons(fasta: pysam.FastaFile, contig: str, strand: str, exons: Sequence[tuple[int, int]]) -> str:
    try:
        dna = "".join(fasta.fetch(contig, s - 1, e) for s, e in exons).upper()
    except (KeyError, ValueError):
        return ""
    if strand == "-":
        dna = str(Seq(dna).reverse_complement())
    trimmed = dna[: (len(dna) // 3) * 3]
    if len(trimmed) < 3:
        return ""
    prot = str(Seq(trimmed).translate(table=1))
    stop = prot.find("*")
    return prot[:stop] if stop != -1 else prot


def _stage_fasta_uncompressed(src: Path, work_dir: Path, name: str) -> Path:
    """Decompress `.fa.gz` into node-local `/dev/shm` work_dir and build `.fai`."""
    src = Path(src)
    if str(src).endswith(".gz"):
        dst = work_dir / f"{name}.fa"
        with gzip.open(src, "rb") as fin, dst.open("wb") as fout:
            shutil.copyfileobj(fin, fout, length=1 << 20)
        pysam.faidx(str(dst))
        return dst
    fai = Path(str(src) + ".fai")
    if not fai.exists():
        dst = work_dir / src.name
        shutil.copy2(src, dst)
        pysam.faidx(str(dst))
        return dst
    return src


def assess_genome_sample(
    sample: str,
    hap1_fasta: Path,
    hap2_fasta: Path,
    reference_fasta: Path,
    reference_gff: Path,
    out_parquet: Path,
    *,
    allele_lmdb: Path | None = None,
    reg_lmdb: Path | None = None,
    tmp_root: Path | None = None,
    gene_filter: set[str] | None = None,
    threads: int = 8,
    enable_miniprot_rescue: bool = True,
    extract_reg_windows: bool = True,
    precomputed_ref_genes: dict[str, tuple[RefGeneMeta, list[tuple[int, int]]]] | None = None,
) -> dict[str, Any]:
    """Run whole-genome two-haplotype unit discovery for ONE sample -> ONE Parquet file.

    Zero per-gene JSON/FASTA fan-out. All Liftoff/miniprot intermediates live
    inside `tmp_root` (e.g. `/dev/shm/$SLURM_JOB_ID`) and are deleted on exit.
    """
    ref_genes = (
        precomputed_ref_genes
        if precomputed_ref_genes is not None
        else load_reference_coding_genes(reference_fasta, reference_gff, gene_filter=gene_filter)
    )
    logger.info("Sample %s: assessing %d reference coding genes", sample, len(ref_genes))

    work_dir = Path(tempfile.mkdtemp(prefix=f"hapli_{sample}_", dir=str(tmp_root) if tmp_root else None))
    rows: list[dict[str, Any]] = []
    n_relocated = 0
    n_deleted = 0
    n_unique_alleles_added = 0
    n_reg_windows_added = 0

    allele_store = LMDBBlobStore(allele_lmdb, map_size_bytes=16 << 30, sync=False) if allele_lmdb else None
    reg_store = LMDBBlobStore(reg_lmdb, map_size_bytes=16 << 30, sync=False) if reg_lmdb else None

    try:
        for hap_idx, raw_fa in ((1, Path(hap1_fasta)), (2, Path(hap2_fasta))):
            hap_fa = _stage_fasta_uncompressed(raw_fa, work_dir, f"{sample}_hap{hap_idx}")
            lifted_gff = work_dir / f"{sample}_hap{hap_idx}.lifted.gff3"
            liftoff_res = run_liftoff(
                haplotype_fasta=hap_fa,
                reference_fasta=reference_fasta,
                reference_gff=reference_gff,
                out_gff=lifted_gff,
                intermediate_dir=work_dir / f"liftoff_tmp_h{hap_idx}",
                polish=True,
                copies=True,
                cleanup_intermediate=True,
                extra_args=["-p", str(threads)],
                logger=logger,
            )
            all_copies_map = parse_lifted_gff_all_copies(liftoff_res.lifted_gff)
            cds_map = _extract_lifted_cds_map(liftoff_res.lifted_gff)

            hap_fasta_obj = pysam.FastaFile(str(hap_fa))
            try:
                candidates_by_gene: dict[str, list[RawCopyCandidate]] = {}
                needs_rescue: dict[str, RefGeneMeta] = {}

                for gname, (ref_meta, _) in ref_genes.items():
                    lifted_calls = all_copies_map.get(gname, [])
                    cds_entries = {lgid: (ctg, exs) for lgid, ctg, exs in cds_map.get(gname, [])}
                    cands: list[RawCopyCandidate] = []

                    for pcall in lifted_calls:
                        lgid = pcall.flags.get("lifted_gene_id", "")
                        ctg_exs = cds_entries.get(lgid)
                        if ctg_exs is None:
                            continue
                        contig, exons = ctg_exs
                        strand = pcall.strand or ref_meta.strand
                        prot = _translate_from_exons(hap_fasta_obj, contig, strand, exons)
                        if not prot:
                            continue
                        diff = diff_proteins(ref_meta.transcript, hap_idx, ref_meta.ref_protein, prot)
                        cov = min(1.0, len(prot) / max(1, len(ref_meta.ref_protein)))
                        cands.append(
                            RawCopyCandidate(
                                contig=contig,
                                start=pcall.start or exons[0][0],
                                end=pcall.end or exons[-1][1],
                                strand=strand,
                                exon_count_obs=len(exons),
                                coverage=pcall.coverage if pcall.coverage is not None else cov,
                                sequence_identity=diff.identity,
                                orf_intact=(diff.premature_stop_at is None and cov >= 0.90),
                                protein_seq=prot,
                                premature_stop_at=diff.premature_stop_at,
                                frameshift_restored=bool(
                                    diff.frameshift_region and diff.frameshift_region.get("restored")
                                ),
                                n_substitutions=len(diff.substitutions),
                                mutations_hgvs=[
                                    f"p.{s['ref_aa']}{s['ref_pos']}{s['hap_aa']}"
                                    for s in diff.substitutions
                                    if s.get("ref_aa") and s.get("hap_aa")
                                ],
                                source="liftoff",
                            )
                        )

                    candidates_by_gene[gname] = cands
                    if not any(c.orf_intact and c.coverage >= 0.90 for c in cands):
                        needs_rescue[gname] = ref_meta

                # Whole-genome `miniprot` relocation rescue ONLY for missing/broken genes!
                if enable_miniprot_rescue and needs_rescue:
                    q_fa = work_dir / f"rescue_h{hap_idx}.pep.fa"
                    q_lens: dict[str, int] = {}
                    with q_fa.open("w") as fh:
                        for gname, rm in needs_rescue.items():
                            if rm.ref_protein:
                                fh.write(f">{gname}\n{rm.ref_protein}\n")
                                q_lens[gname] = len(rm.ref_protein)
                    if q_lens:
                        try:
                            mpi = build_miniprot_index(hap_fa, work_dir / f"h{hap_idx}.mpi", threads=threads)
                            mp_hits: list[MiniprotHit] = run_miniprot_rescue(
                                mpi, q_fa, query_lengths=q_lens, threads=threads, logger=logger
                            )
                            mpi.unlink(missing_ok=True)
                        except MiniprotNotAvailable:
                            logger.warning("miniprot not on PATH — skipping genome-wide rescue")
                            mp_hits = []

                        for hit in mp_hits:
                            rm = needs_rescue.get(hit.query_id)
                            if rm is None or not hit.cds_exons:
                                continue
                            # Avoid duplicating a locus already found by Liftoff
                            existing = candidates_by_gene.get(hit.query_id, [])
                            dup_loc = any(
                                e.contig == hit.contig and abs(e.start - hit.start) < 5000
                                for e in existing
                            )
                            if dup_loc:
                                continue
                            prot = _translate_from_exons(hap_fasta_obj, hit.contig, hit.strand, hit.cds_exons)
                            if not prot:
                                continue
                            diff = diff_proteins(rm.transcript, hap_idx, rm.ref_protein, prot)
                            cov = min(1.0, len(prot) / max(1, len(rm.ref_protein)))
                            existing.append(
                                RawCopyCandidate(
                                    contig=hit.contig,
                                    start=hit.start,
                                    end=hit.end,
                                    strand=hit.strand,
                                    exon_count_obs=hit.exon_count,
                                    coverage=max(hit.coverage, cov),
                                    sequence_identity=diff.identity,
                                    orf_intact=(
                                        hit.frameshifts == 0
                                        and hit.stop_codons == 0
                                        and diff.premature_stop_at is None
                                        and cov >= 0.90
                                    ),
                                    protein_seq=prot,
                                    premature_stop_at=diff.premature_stop_at,
                                    frameshift_restored=bool(
                                        diff.frameshift_region and diff.frameshift_region.get("restored")
                                    ),
                                    n_substitutions=len(diff.substitutions),
                                    source="miniprot_rescue",
                                )
                            )

                # Infer syntenic GRCh38 chromosome & coordinate offset per unscaffolded contig
                contig_syn_map = infer_contig_syntenic_map(candidates_by_gene, ref_genes)

                # Classify copies, deduplicate unique mutated alleles, extract 1-Mb windows for relocations
                for gname, (ref_meta, _) in ref_genes.items():
                    cands = candidates_by_gene.get(gname, [])
                    classified: list[UnitCopy] = classify_unit_copies(
                        ref_meta,
                        hap_idx,
                        cands,
                        substrate="assembly",
                        contig_syntenic_map=contig_syn_map,
                    )
                    # Build lookup of candidate protein sequence by copy_id index
                    for idx, ucopy in enumerate(classified):
                        if ucopy.copy_type == "relocated_intact":
                            n_relocated += 1
                        elif ucopy.copy_type == "deleted":
                            n_deleted += 1

                        # Store unique non-reference proteins once in LMDB
                        if allele_store is not None and idx < len(cands) and ucopy.protein_sha256:
                            hap_prot = cands[idx].protein_seq.rstrip("*")
                            if hap_prot != ref_meta.ref_protein and ucopy.n_substitutions >= 1:
                                added = allele_store.put_json_if_absent(
                                    ucopy.protein_sha256,
                                    {
                                        "gene": gname,
                                        "transcript": ref_meta.transcript,
                                        "ref_seq": ref_meta.ref_protein,
                                        "hap_seq": hap_prot,
                                        "n_substitutions": ucopy.n_substitutions,
                                        "mutations_hgvs": ucopy.mutations_hgvs,
                                        "frameshift_restored": ucopy.frameshift_restored,
                                    },
                                )
                                if added:
                                    n_unique_alleles_added += 1

                        # Extract 1-Mb regulatory window ONLY for non-canonical / relocated / retrocopy units
                        if (
                            extract_reg_windows
                            and reg_store is not None
                            and not ucopy.is_canonical_locus
                            and ucopy.contig
                            and ucopy.start is not None
                            and ucopy.end is not None
                        ):
                            tss = ucopy.start if ucopy.strand != "-" else ucopy.end
                            wkey, wseq = extract_1mb_window(hap_fasta_obj, ucopy.contig, tss)
                            ucopy.dna_1mb_key = wkey
                            if not reg_store.contains(wkey):
                                reg_store.put_bytes(wkey, wseq.encode("ascii"))
                                n_reg_windows_added += 1

                        rows.append(unit_copy_to_row(sample, ucopy))
            finally:
                hap_fasta_obj.close()
    finally:
        if allele_store is not None:
            allele_store.close()
        if reg_store is not None:
            reg_store.close()
        shutil.rmtree(work_dir, ignore_errors=True)

    write_units_parquet(rows, out_parquet)
    return {
        "sample": sample,
        "out_parquet": str(out_parquet),
        "n_rows": len(rows),
        "n_genes": len(ref_genes),
        "n_relocated": n_relocated,
        "n_deleted": n_deleted,
        "n_unique_alleles_added": n_unique_alleles_added,
        "n_reg_windows_added": n_reg_windows_added,
    }


__all__ = [
    "assess_genome_sample",
    "load_reference_coding_genes",
]
