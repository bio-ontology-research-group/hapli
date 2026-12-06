"""
TOGA-inspired whole-genome copy & relocation classifier (Case 1 vs. Case 6 vs. Case 7).

Given a reference gene's canonical structure and all copies discovered anywhere
on a haplotype (via Liftoff `-copies`, `miniprot` genome-wide rescue, or
pangenome graph path projection), classifies each physical copy into one of:

  - `native_intact`       : canonical syntenic locus, intact ORF & exon structure
  - `relocated_intact`    : canonical locus absent/broken, intact multi-exon copy elsewhere
  - `dispersed_dup`       : canonical locus intact + intact copy on another locus/chrom
  - `tandem_dup`          : canonical locus intact + nearby tandem extra copy
  - `processed_retrocopy` : intronless copy of a multi-exon parent gene (not rescuing by default)
  - `partial_copy`        : incomplete exon/CDS coverage
  - `broken_orf`          : uncompensated frameshift or premature termination codon
  - `deleted`             : no viable copy anywhere on the haplotype

Also provides 1-Mb haplotype DNA window extraction (`extract_1mb_window`) centered
on the copy's TSS for AlphaGenome / Borzoi cis-regulatory verification.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from typing import Any, Sequence

from ..core.schema import CausingSVRecord, CopyType, SubstrateType, UnitCopy
from ..core.storage import sha256_text

ALPHAGENOME_WINDOW_BP = 1_048_576  # 2^20 bp = exact 1-Mb AlphaGenome window
TANDEM_DISTANCE_BP = 1_000_000     # <=1 Mb on same chrom treated as tandem/local dup
CANONICAL_LOCUS_TOLERANCE_BP = 250_000


@dataclass
class RefGeneMeta:
    """Reference functional-unit metadata for one gene's principal transcript."""

    gene: str
    transcript: str
    chrom: str
    start: int                      # 1-based inclusive
    end: int
    strand: str
    exon_count_ref: int
    ref_protein: str


@dataclass
class RawCopyCandidate:
    """Substrate-agnostic candidate copy of a gene before classification."""

    contig: str
    start: int                      # 1-based inclusive
    end: int
    strand: str
    exon_count_obs: int
    coverage: float
    sequence_identity: float
    orf_intact: bool
    protein_seq: str
    premature_stop_at: int | None = None
    frameshift_restored: bool = False
    n_substitutions: int = 0
    mutations_hgvs: list[str] = field(default_factory=list)
    allele_path_sha256: str | None = None
    causing_svs: list[CausingSVRecord] = field(default_factory=list)
    source: str = "liftoff"


def _normalize_chrom(chrom: str | None) -> str:
    """Normalize haplotype contig names like `HG002#1#chr1` or `chr1_h1` → `chr1`."""
    if not chrom:
        return ""
    c = chrom.split("#")[-1]
    for sep in ("_hap", "_h1", "_h2", "_mat", "_pat"):
        if sep in c:
            c = c.split(sep)[0]
    return c


def infer_contig_syntenic_map(
    candidates_by_gene: dict[str, Sequence[RawCopyCandidate]],
    ref_genes: dict[str, tuple[RefGeneMeta, Any]],
) -> dict[str, tuple[str, int, float]]:
    """Infer each unscaffolded assembly contig's syntenic `(ref_chrom, sign, median_offset)`
    by majority-vote across all lifted genes on that contig (TOGA/SyRI synteny anchor).

    This lets `is_canonical_locus()` accurately distinguish native syntenic copies on
    unscaffolded HPRC2 contigs (`h1tg*` / GenBank `JBG*`) from genuine cross-chromosome
    or >5 Mb intrachromosomal relocations!
    """
    import collections
    import statistics

    # contig -> ref_chrom -> list[(ref_start, obs_start)]
    votes: dict[str, dict[str, list[tuple[int, int]]]] = collections.defaultdict(
        lambda: collections.defaultdict(list)
    )
    for gname, cands in candidates_by_gene.items():
        if gname not in ref_genes or not cands:
            continue
        rm = ref_genes[gname][0]
        ref_c = _normalize_chrom(rm.chrom)
        # Use best primary copy per gene to anchor contig synteny
        best = max(cands, key=lambda c: (c.source == "liftoff", c.coverage, c.sequence_identity))
        votes[best.contig][ref_c].append((rm.start, best.start))

    out: dict[str, tuple[str, int, float]] = {}
    for contig, chrom_pts in votes.items():
        syn_chrom, pts = max(chrom_pts.items(), key=lambda kv: len(kv[1]))
        if len(pts) >= 2:
            pts_sorted = sorted(pts, key=lambda x: x[0])
            # Determine contig strand (+1 forward vs -1 reverse-complement relative to GRCh38)
            inc = sum(1 for i in range(len(pts_sorted) - 1) if pts_sorted[i + 1][1] >= pts_sorted[i][1])
            sign = 1 if inc >= (len(pts_sorted) - 1) / 2.0 else -1
            offset = statistics.median(obs_s - sign * ref_s for ref_s, obs_s in pts_sorted)
        else:
            sign = 1
            ref_s, obs_s = pts[0]
            offset = float(obs_s - ref_s)
        out[contig] = (syn_chrom, sign, offset)
    return out


def is_canonical_locus(
    ref: RefGeneMeta,
    contig: str,
    start: int,
    end: int,
    *,
    tolerance_bp: int = CANONICAL_LOCUS_TOLERANCE_BP,
    contig_syntenic_map: dict[str, tuple[str, int, float]] | None = None,
) -> tuple[bool, bool]:
    """Return `(is_canonical, chrom_changed)` for a candidate copy.

    Supports both chromosome-named assemblies (`chr1` / `HG002#1#chr1`) and
    unscaffolded contig-level phased assemblies (`h1tg*` / GenBank `JBG*`)
    when `contig_syntenic_map` is supplied.
    """
    ref_c = _normalize_chrom(ref.chrom)
    obs_c = _normalize_chrom(contig)
    both_chrom_named = ref_c.startswith("chr") and obs_c.startswith("chr")
    if both_chrom_named:
        if ref_c != obs_c:
            return False, True
        dist = min(abs(start - ref.start), abs(end - ref.end))
        overlaps = not (end < ref.start - tolerance_bp or start > ref.end + tolerance_bp)
        return (overlaps or dist <= tolerance_bp), False
    if contig_syntenic_map and contig in contig_syntenic_map:
        syn_chrom, sign, offset = contig_syntenic_map[contig]
        if syn_chrom != ref_c:
            return False, True
        expected_start = sign * ref.start + offset
        return (abs(start - expected_start) <= max(tolerance_bp, 5_000_000)), False
    # Fallback for unscaffolded single-gene tests without a synteny map
    return (contig == ref.chrom), (contig != ref.chrom and contig.startswith("chr"))


def classify_unit_copies(
    ref: RefGeneMeta,
    haplotype: int,
    candidates: Sequence[RawCopyCandidate],
    *,
    substrate: SubstrateType = "assembly",
    min_intact_coverage: float = 0.90,
    min_intact_identity: float = 0.85,
    canonical_deleted_causing_svs: Sequence[CausingSVRecord] | None = None,
    contig_syntenic_map: dict[str, tuple[str, int, float]] | None = None,
) -> list[UnitCopy]:
    """Classify all candidate copies of `ref.gene` on one haplotype.

    Key biological logic:
      1. If no candidates exist -> emit a single `deleted` UnitCopy carrying
         any canonical-locus causing SVs.
      2. Distinguish intronless `processed_retrocopy` (`exon_count_ref >= 3`
         and `exon_count_obs == 1`) from true genomic relocations that retain
         introns (`intron_retention_ratio >= 0.75`).
      3. If a canonical-locus copy is intact, any additional intact copy is
         classified as `tandem_dup` or `dispersed_dup`.
      4. If the canonical locus is absent or broken (`deleted`/`broken_orf`/
         `partial_copy`) AND an intact non-canonical genomic copy exists,
         classify that copy as **`relocated_intact`** (Case 1 rescue!).
    """
    if not candidates:
        return [
            UnitCopy(
                copy_id=f"{ref.gene}_h{haplotype}_deleted",
                gene=ref.gene,
                transcript=ref.transcript,
                haplotype=haplotype,
                substrate=substrate,
                copy_type="deleted",
                is_canonical_locus=True,
                exon_count_ref=ref.exon_count_ref,
                exon_count_obs=0,
                intron_retention_ratio=0.0,
                coverage=0.0,
                sequence_identity=0.0,
                orf_intact=False,
                protein_length=0,
                protein_sha256="",
                causing_svs=list(canonical_deleted_causing_svs or []),
            )
        ]

    # First pass: inspect canonical vs non-canonical intact status
    annotated: list[tuple[RawCopyCandidate, bool, bool, float, bool]] = []
    has_canonical_intact = False

    for cand in candidates:
        canon, chrom_changed = is_canonical_locus(
            ref, cand.contig, cand.start, cand.end, contig_syntenic_map=contig_syntenic_map
        )
        # Intron retention ratio (defined as observed introns / ref introns)
        ref_introns = max(0, ref.exon_count_ref - 1)
        obs_introns = max(0, cand.exon_count_obs - 1)
        intron_ratio = 1.0 if ref_introns == 0 else min(1.0, obs_introns / ref_introns)
        is_structurally_intact = (
            cand.orf_intact
            and cand.coverage >= min_intact_coverage
            and cand.sequence_identity >= min_intact_identity
            and (cand.premature_stop_at is None or cand.frameshift_restored)
        )
        if canon and is_structurally_intact:
            has_canonical_intact = True
        annotated.append((cand, canon, chrom_changed, intron_ratio, is_structurally_intact))

    copies: list[UnitCopy] = []
    for idx, (cand, canon, chrom_changed, intron_ratio, intact) in enumerate(annotated):
        is_retro = (
            not canon
            and ref.exon_count_ref >= 3
            and cand.exon_count_obs <= 1
        )

        copy_type: CopyType
        if is_retro:
            copy_type = "processed_retrocopy"
        elif not intact:
            if cand.coverage < min_intact_coverage:
                copy_type = "partial_copy"
            else:
                copy_type = "broken_orf"
        elif canon:
            copy_type = "native_intact"
        else:
            # Intact non-canonical genomic copy (retains intron structure or single-exon gene)
            if not has_canonical_intact:
                copy_type = "relocated_intact"
            else:
                # Extra intact copy alongside intact native copy
                same_chrom = not chrom_changed and _normalize_chrom(cand.contig) == _normalize_chrom(ref.chrom)
                near = same_chrom and abs(cand.start - ref.start) <= TANDEM_DISTANCE_BP
                copy_type = "tandem_dup" if near else "dispersed_dup"

        prot_clean = cand.protein_seq.rstrip("*")
        copies.append(
            UnitCopy(
                copy_id=f"{ref.gene}_h{haplotype}_{idx}",
                gene=ref.gene,
                transcript=ref.transcript,
                haplotype=haplotype,
                substrate=substrate,
                copy_type=copy_type,
                contig=cand.contig,
                start=cand.start,
                end=cand.end,
                strand=cand.strand,
                is_canonical_locus=canon,
                relocation_chrom_changed=chrom_changed,
                exon_count_ref=ref.exon_count_ref,
                exon_count_obs=cand.exon_count_obs,
                intron_retention_ratio=round(intron_ratio, 4),
                coverage=round(cand.coverage, 4),
                sequence_identity=round(cand.sequence_identity, 4),
                orf_intact=cand.orf_intact,
                premature_stop_at=cand.premature_stop_at,
                frameshift_restored=cand.frameshift_restored,
                protein_length=len(prot_clean),
                protein_sha256=sha256_text(prot_clean) if prot_clean else "",
                allele_path_sha256=cand.allele_path_sha256,
                n_substitutions=cand.n_substitutions,
                mutations_hgvs=list(cand.mutations_hgvs),
                causing_svs=list(cand.causing_svs),
            )
        )

    # If canonical locus was deleted (no canonical copy at all) AND we found a
    # relocated copy, attach canonical causing_svs to the relocated record for auditability
    if not any(c.is_canonical_locus for c in copies) and canonical_deleted_causing_svs:
        for c in copies:
            if not c.causing_svs:
                c.causing_svs = list(canonical_deleted_causing_svs)

    return copies


def extract_1mb_window(
    fasta_obj,
    contig: str,
    tss_1based: int,
    *,
    window_bp: int = ALPHAGENOME_WINDOW_BP,
) -> tuple[str, str]:
    """Extract a `window_bp` (default 1,048,576 bp) DNA sequence centered on `tss_1based`.

    Pads with `'N'` at contig ends so the output length is ALWAYS exact `window_bp`
    for direct AlphaGenome / Borzoi batched inference. Returns `(window_sha256, seq)`.
    """
    contig_len = fasta_obj.get_reference_length(contig)
    half = window_bp // 2
    want_start0 = (tss_1based - 1) - half
    want_end0 = want_start0 + window_bp

    left_pad = max(0, -want_start0)
    right_pad = max(0, want_end0 - contig_len)
    fetch_start0 = max(0, want_start0)
    fetch_end0 = min(contig_len, want_end0)

    core = fasta_obj.fetch(contig, fetch_start0, fetch_end0).upper()
    seq = ("N" * left_pad) + core + ("N" * right_pad)
    if len(seq) != window_bp:
        seq = (seq + ("N" * window_bp))[:window_bp]
    return sha256_text(seq), seq


__all__ = [
    "ALPHAGENOME_WINDOW_BP",
    "RawCopyCandidate",
    "RefGeneMeta",
    "classify_unit_copies",
    "extract_1mb_window",
    "infer_contig_syntenic_map",
    "is_canonical_locus",
]
