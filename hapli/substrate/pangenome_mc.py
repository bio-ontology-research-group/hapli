"""
Substrate 2A — Minigraph-Cactus pangenome graph unit projector + GrAPEx-style
unaligned-insertion-bubble relocation rescue.

Why the two-part design is necessary (see Marthe et al. 2025/2026 & Hickey 2024):
  1. Per-chromosome Minigraph-Cactus graphs have clean DAG-like syntenic paths,
     making exon/CDS projection fast and allowing O(unique_paths) allele-path
     deduplication via `allele_path_sha256` across 464 HPRC2 haplotypes.
  2. However, because Minigraph-Cactus partitions chromosomes independently,
     an interchromosomal gene relocation (Case 1) appears as a *deletion bubble*
     on the canonical chromosome and an *unaligned novel insertion bubble* on
     the recipient chromosome. We explicitly extract non-reference insertion
     bubbles >= `min_bubble_len` across all chromosomes for any sample carrying
     a canonical deletion, and scan those bubble sequences for intact gene copies!
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Sequence

from Bio.Seq import Seq

from ..core.protein_diff import diff_proteins
from ..core.schema import UnitCopy
from ..core.storage import sha256_text
from .relocation import RawCopyCandidate, RefGeneMeta, classify_unit_copies

logger = logging.getLogger(__name__)


@dataclass
class GFAWalk:
    """One path or walk record in a GFA 1.0/1.1 file."""

    sample: str
    haplotype: int
    contig: str
    steps: list[tuple[str, str]]  # [(node_id, '+'|'-'), ...]
    start_offset: int = 0         # 0-based start coordinate on contig (for localized vg chunks)


@dataclass
class SimpleGFA:
    """In-memory GFA representation for localized gene/chromosome subgraphs."""

    nodes: dict[str, str] = field(default_factory=dict)          # node_id -> DNA seq
    walks: list[GFAWalk] = field(default_factory=list)


def _revcomp(seq: str) -> str:
    return str(Seq(seq).reverse_complement())


def parse_gfa_text(gfa_text: str) -> SimpleGFA:
    """Parse GFA 1.0 (`S`/`P`) and GFA 1.1 (`S`/`W`) lines into a `SimpleGFA`."""
    gfa = SimpleGFA()
    for line in gfa_text.splitlines():
        if not line or line.startswith("#") or line.startswith("H\t"):
            continue
        parts = line.split("\t")
        tag = parts[0]
        if tag == "S" and len(parts) >= 3:
            gfa.nodes[parts[1]] = parts[2].upper()
        elif tag == "P" and len(parts) >= 3:
            pname = parts[1]
            start_off = 0
            # Handle vg chunk subrange suffix e.g. GRCh38#0#chr1[93992334-94121648] or [93992334]
            if "[" in pname and pname.endswith("]"):
                base_p, rng_s = pname[:-1].rsplit("[", 1)
                try:
                    start_off = int(rng_s.split("-", 1)[0])
                except ValueError:
                    start_off = 0
                pname = base_p
            # PanSN naming: SAMPLE#HAP#CONTIG (e.g. HG002#1#chr17) or GRCh38#0#chr17
            p_toks = pname.split("#")
            if len(p_toks) >= 3:
                sample = p_toks[0]
                try:
                    hap = int(p_toks[1])
                except ValueError:
                    hap = 0
                contig = p_toks[2]
            else:
                sample, hap, contig = pname, 0, pname
            steps = [(s[:-1], s[-1]) for s in parts[2].split(",") if len(s) >= 2]
            gfa.walks.append(GFAWalk(sample=sample, haplotype=hap, contig=contig, steps=steps, start_offset=start_off))
        elif tag == "W" and len(parts) >= 7:
            sample = parts[1]
            try:
                hap = int(parts[2])
            except ValueError:
                hap = 0
            contig = parts[3]
            if "[" in contig and contig.endswith("]"):
                contig = contig.rsplit("[", 1)[0]
            try:
                start_off = int(parts[4]) if parts[4] not in ("*", "") else 0
            except ValueError:
                start_off = 0
            walk_str = parts[6]
            steps: list[tuple[str, str]] = []
            i = 0
            n = len(walk_str)
            while i < n:
                ch = walk_str[i]
                if ch in (">", "<"):
                    orient = "+" if ch == ">" else "-"
                    j = i + 1
                    while j < n and walk_str[j] not in (">", "<"):
                        j += 1
                    steps.append((walk_str[i + 1 : j], orient))
                    i = j
                else:
                    i += 1
            gfa.walks.append(GFAWalk(sample=sample, haplotype=hap, contig=contig, steps=steps, start_offset=start_off))
    return gfa


def walk_sequence(gfa: SimpleGFA, steps: Sequence[tuple[str, str]]) -> str:
    """Reconstruct linear DNA along oriented graph steps."""
    chunks: list[str] = []
    for nid, orient in steps:
        s = gfa.nodes.get(nid, "")
        chunks.append(s if orient == "+" else _revcomp(s))
    return "".join(chunks)


def _ref_node_intervals(gfa: SimpleGFA, ref_walk: GFAWalk) -> dict[str, tuple[int, int]]:
    """Map each node_id on the reference walk to its 1-based [start, end] ref span."""
    pos = ref_walk.start_offset + 1
    out: dict[str, tuple[int, int]] = {}
    for nid, _ in ref_walk.steps:
        seq_len = len(gfa.nodes.get(nid, ""))
        if seq_len > 0:
            out[nid] = (pos, pos + seq_len - 1)
            pos += seq_len
    return out


def _translate_cds(dna: str, strand: str) -> str:
    seq = dna if strand == "+" else _revcomp(dna)
    trimmed = seq[: (len(seq) // 3) * 3]
    if not trimmed:
        return ""
    prot = str(Seq(trimmed).translate(table=1))
    stop = prot.find("*")
    return prot[:stop] if stop != -1 else prot


def extract_unaligned_insertion_bubbles(
    gfa: SimpleGFA,
    sample: str,
    haplotype: int,
    *,
    ref_sample: str = "GRCh38",
    min_bubble_bp: int = 300,
) -> list[tuple[str, int, int, str]]:
    """GrAPEx-style extractor: return non-reference insertion bubbles for `(sample, hap)`.

    Returns list of `(contig, approx_start_1based, approx_end_1based, bubble_dna_seq)`.
    """
    ref_nodes = {
        nid
        for w in gfa.walks
        if w.sample == ref_sample
        for nid, _ in w.steps
    }
    bubbles: list[tuple[str, int, int, str]] = []
    for w in gfa.walks:
        if w.sample != sample or w.haplotype != haplotype:
            continue
        cur_pos = 1
        ins_start: int | None = None
        ins_steps: list[tuple[str, str]] = []
        for nid, orient in w.steps:
            slen = len(gfa.nodes.get(nid, ""))
            if nid not in ref_nodes:
                if ins_start is None:
                    ins_start = cur_pos
                ins_steps.append((nid, orient))
            else:
                if ins_steps:
                    seq = walk_sequence(gfa, ins_steps)
                    if len(seq) >= min_bubble_bp:
                        bubbles.append((w.contig, ins_start or cur_pos, cur_pos - 1, seq))
                    ins_steps = []
                    ins_start = None
            cur_pos += slen
        if ins_steps:
            seq = walk_sequence(gfa, ins_steps)
            if len(seq) >= min_bubble_bp:
                bubbles.append((w.contig, ins_start or cur_pos, cur_pos - 1, seq))
    return bubbles


def _rescue_in_bubbles_exact_or_orf(
    ref: RefGeneMeta,
    ref_cds_exons: Sequence[tuple[int, int]],
    ref_dna_exons: Sequence[str],
    bubbles: Sequence[tuple[str, int, int, str]],
    *,
    min_identity: float = 0.85,
) -> list[RawCopyCandidate]:
    """Scan unaligned insertion bubbles for intact relocated gene copies.

    Pure-Python spliced exon/ORF matcher used for unit tests and compact graphs;
    for whole-genome HPRC2 graphs on Shaheen III, callers pass bubbles to
    `run_miniprot_rescue` when `miniprot` is available.
    """
    rescued: list[RawCopyCandidate] = []
    ref_prot = ref.ref_protein.rstrip("*")
    if not ref_prot or not ref_dna_exons:
        return rescued

    for contig, b_start, b_end, b_seq in bubbles:
        for test_strand, hay in (("+", b_seq), ("-", _revcomp(b_seq))):
            # Locate each reference exon (or high-identity match) in order
            cursor = 0
            found_exons = 0
            assembled_cds: list[str] = []
            for ex_dna in ref_dna_exons:
                if not ex_dna:
                    continue
                idx = hay.find(ex_dna, cursor)
                if idx != -1:
                    found_exons += 1
                    assembled_cds.append(ex_dna)
                    cursor = idx + len(ex_dna)
                else:
                    # Try seed anchor (first/last 15 bp) to handle SNVs inside relocated exon
                    seed_len = min(15, len(ex_dna) // 2)
                    if seed_len >= 9:
                        s_idx = hay.find(ex_dna[:seed_len], cursor)
                        if s_idx != -1 and s_idx + len(ex_dna) <= len(hay):
                            sub = hay[s_idx : s_idx + len(ex_dna)]
                            matches = sum(a == b for a, b in zip(sub, ex_dna))
                            if matches / len(ex_dna) >= min_identity:
                                found_exons += 1
                                assembled_cds.append(sub)
                                cursor = s_idx + len(ex_dna)
            if found_exons == 0:
                continue
            cds_dna = "".join(assembled_cds)
            prot = _translate_cds(cds_dna, "+")  # already oriented along test_strand
            if not prot:
                continue
            diff = diff_proteins(ref.transcript, 1, ref_prot, prot)
            cov = min(1.0, len(prot) / max(1, len(ref_prot)))
            if diff.identity >= min_identity and cov >= 0.8:
                rescued.append(
                    RawCopyCandidate(
                        contig=contig,
                        start=b_start,
                        end=b_end,
                        strand=test_strand,
                        exon_count_obs=found_exons,
                        coverage=cov,
                        sequence_identity=diff.identity,
                        orf_intact=(diff.premature_stop_at is None and len(prot) >= int(0.9 * len(ref_prot))),
                        protein_seq=prot,
                        premature_stop_at=diff.premature_stop_at,
                        frameshift_restored=bool(diff.frameshift_region and diff.frameshift_region.get("restored")),
                        n_substitutions=len(diff.substitutions),
                        allele_path_sha256=sha256_text(f"bubble:{contig}:{b_start}:{cds_dna}"),
                        source="pangenome_mc_bubble_rescue",
                    )
                )
    return rescued


def _extract_exon_dna_from_walk(
    gfa: SimpleGFA,
    walk_steps: Sequence[tuple[str, str]],
    node_spans: dict[str, tuple[int, int]],
    ex_s: int,
    ex_e: int,
) -> str:
    """Extract haplotype DNA for reference exon `[ex_s, ex_e]` (1-based inclusive) along a walk.

    Handles real Minigraph-Cactus graphs where:
      - Reference nodes span across exon/intron boundaries (exact bp trimming).
      - Haplotype SNPs/indels inside exons traverse non-reference alternate bubble nodes
        between flanking reference anchor nodes.
      - Reverse-oriented haplotype walks traverse reference nodes in descending order.
    """
    ref_anchors: list[tuple[int, int, int]] = []
    for idx, (nid, _) in enumerate(walk_steps):
        span = node_spans.get(nid)
        if span is not None:
            ref_anchors.append((idx, span[0], span[1]))
    if not ref_anchors:
        return ""

    # Handle reverse-complemented walks relative to GRCh38
    if len(ref_anchors) >= 2 and ref_anchors[0][1] > ref_anchors[-1][1]:
        rev_steps = [(n, "-" if o == "+" else "+") for n, o in reversed(walk_steps)]
        return _extract_exon_dna_from_walk(gfa, rev_steps, node_spans, ex_s, ex_e)

    # Left anchor: last reference node starting at or before ex_s (or first overlapping exon)
    left_a: tuple[int, int, int] | None = None
    for a in ref_anchors:
        if a[1] <= ex_s:
            left_a = a
        elif left_a is None and a[1] <= ex_e:
            left_a = a
            break
        else:
            break

    # Right anchor: first reference node ending at or after ex_e (or last overlapping exon)
    right_a: tuple[int, int, int] | None = None
    for a in ref_anchors:
        if a[2] >= ex_e:
            right_a = a
            break
    if right_a is None:
        for a in reversed(ref_anchors):
            if a[2] >= ex_s:
                right_a = a
                break

    if left_a is None or right_a is None or left_a[0] > right_a[0]:
        return ""

    i_l, ns_l, ne_l = left_a
    i_r, ns_r, ne_r = right_a

    # Whole exon lies inside a single reference node
    if i_l == i_r:
        seq = walk_sequence(gfa, [walk_steps[i_l]])
        trim_l = max(0, ex_s - ns_l)
        trim_r = min(len(seq), ex_e - ns_l + 1)
        return seq[trim_l:trim_r] if trim_l < trim_r else ""

    # Multi-node span: keep all intermediate (reference + alt bubble) nodes intact
    seq_l = walk_sequence(gfa, [walk_steps[i_l]])
    seq_mid = walk_sequence(gfa, walk_steps[i_l + 1 : i_r]) if i_r > i_l + 1 else ""
    seq_r = walk_sequence(gfa, [walk_steps[i_r]])

    # Trim left boundary (intronic prefix on left_a or inside bubble after left_a)
    if ex_s <= ne_l:
        part_l = seq_l[max(0, ex_s - ns_l) :]
    else:
        part_l = ""
        intron_gap_l = ex_s - ne_l - 1
        if intron_gap_l > 0:
            seq_mid = seq_mid[intron_gap_l:] if intron_gap_l < len(seq_mid) else ""

    # Trim right boundary (intronic suffix on right_a or inside bubble before right_a)
    if ex_e >= ns_r:
        part_r = seq_r[: max(0, ex_e - ns_r + 1)]
    else:
        part_r = ""
        intron_gap_r = ns_r - ex_e - 1
        if intron_gap_r > 0:
            seq_mid = seq_mid[:-intron_gap_r] if intron_gap_r < len(seq_mid) else ""

    return part_l + seq_mid + part_r


def project_gene_on_mc_gfa(
    gfa: SimpleGFA,
    ref: RefGeneMeta,
    ref_cds_exons: Sequence[tuple[int, int]],
    *,
    ref_sample: str = "GRCh38",
    enable_bubble_rescue: bool = True,
    min_bubble_bp: int = 300,
) -> dict[tuple[str, int], list[UnitCopy]]:
    """Project `ref` gene across all sample haplotypes in a Minigraph-Cactus GFA.

    Returns `{(sample, haplotype): list[UnitCopy]}` with allele-path hashing
    and optional GrAPEx-style unaligned-bubble relocation rescue.
    """
    ref_walks = [
        w for w in gfa.walks
        if w.sample == ref_sample and w.contig.split("#")[-1] == ref.chrom
    ]
    if not ref_walks:
        raise ValueError(f"Reference walk {ref_sample}/{ref.chrom} not found in GFA.")
    ref_walk = ref_walks[0]
    node_spans = _ref_node_intervals(gfa, ref_walk)

    # Identify reference nodes overlapping each CDS exon + extract canonical exon DNA
    ref_full_seq = walk_sequence(gfa, ref_walk.steps)
    ref_off = ref_walk.start_offset
    sorted_exons = sorted(ref_cds_exons)
    ref_dna_exons = [
        ref_full_seq[max(0, s - 1 - ref_off) : max(0, e - ref_off)]
        for s, e in sorted_exons
    ]

    gene_start = sorted_exons[0][0]
    gene_end = sorted_exons[-1][1]
    gene_anchor_nodes: set[str] = {
        nid for nid, (ns, ne) in node_spans.items()
        if not (ne < gene_start or ns > gene_end)
    }

    # Group non-reference walks by (sample, haplotype) — includes both PanSN `SAMPLE#1#chr`
    # walks AND `vg chunk -T` traced GBWT threads (`thread_0`, `thread_1`, ...).
    sample_haps: set[tuple[str, int]] = set()
    for w in gfa.walks:
        if w.sample == ref_sample:
            continue
        if w.haplotype in (1, 2):
            sample_haps.add((w.sample, w.haplotype))
        elif w.sample.startswith("thread_") or w.sample not in ("CHM13",):
            sample_haps.add((w.sample, w.haplotype))

    # Memoize translation/diff by exact allele_path_sha256 across the cohort!
    path_cache: dict[str, tuple[str, float, int | None, bool, int]] = {}
    out: dict[tuple[str, int], list[UnitCopy]] = {}
    ref_prot = ref.ref_protein.rstrip("*")

    for sample, hap in sorted(sample_haps):
        is_traced_thread = sample.startswith("thread_")
        canon_walks = [
            w for w in gfa.walks
            if w.sample == sample
            and w.haplotype == hap
            and (is_traced_thread or w.contig.split("#")[-1] == ref.chrom)
        ]
        candidates: list[RawCopyCandidate] = []
        for w in canon_walks:
            walk_node_ids = {nid for nid, _ in w.steps}
            if not (walk_node_ids & gene_anchor_nodes):
                continue

            # Extract steps spanning from first gene node to last gene node
            indices = [idx for idx, (nid, _) in enumerate(w.steps) if nid in gene_anchor_nodes]
            # Include one flanking reference step on each side for allele-path hashing
            sub_lo = max(0, indices[0] - 1)
            sub_hi = min(len(w.steps), indices[-1] + 2)
            sub_steps = w.steps[sub_lo:sub_hi]
            allele_hash = sha256_text(",".join(f"{n}{o}" for n, o in sub_steps))

            # Collect boundary-trimmed, bubble-aware exon DNA along this haplotype walk
            exon_seqs: list[str] = []
            exons_hit = 0
            for ex_s, ex_e in sorted_exons:
                ex_dna = _extract_exon_dna_from_walk(gfa, w.steps, node_spans, ex_s, ex_e)
                if ex_dna:
                    exons_hit += 1
                    exon_seqs.append(ex_dna)
            cds_dna = "".join(exon_seqs)

            if allele_hash in path_cache:
                prot, ident, ptc, fs_restored, n_subs = path_cache[allele_hash]
            else:
                prot = _translate_cds(cds_dna, ref.strand)
                if prot and ref_prot:
                    diff = diff_proteins(ref.transcript, hap, ref_prot, prot)
                    ident = diff.identity
                    ptc = diff.premature_stop_at
                    fs_restored = bool(diff.frameshift_region and diff.frameshift_region.get("restored"))
                    n_subs = len(diff.substitutions)
                else:
                    ident, ptc, fs_restored, n_subs = 0.0, None, False, 0
                path_cache[allele_hash] = (prot, ident, ptc, fs_restored, n_subs)

            cov = min(1.0, len(prot) / max(1, len(ref_prot))) if ref_prot else 0.0
            if cov > 0.0:
                candidates.append(
                    RawCopyCandidate(
                        contig=ref.chrom if is_traced_thread else w.contig,
                        start=ref.start,
                        end=ref.end,
                        strand=ref.strand,
                        exon_count_obs=exons_hit,
                        coverage=cov,
                        sequence_identity=ident,
                        orf_intact=(ptc is None and cov >= 0.90),
                        protein_seq=prot,
                        premature_stop_at=ptc,
                        frameshift_restored=fs_restored,
                        n_substitutions=n_subs,
                        allele_path_sha256=allele_hash,
                        source="pangenome_mc",
                    )
                )

        # If canonical locus was deleted/broken, run GrAPEx-style bubble rescue across all chroms!
        if enable_bubble_rescue and not any(c.orf_intact and c.coverage >= 0.9 for c in candidates):
            bubbles = extract_unaligned_insertion_bubbles(
                gfa, sample, hap, ref_sample=ref_sample, min_bubble_bp=min_bubble_bp
            )
            rescued = _rescue_in_bubbles_exact_or_orf(
                ref, ref_cds_exons, ref_dna_exons, bubbles
            )
            candidates.extend(rescued)

        out[(sample, hap)] = classify_unit_copies(
            ref, hap, candidates, substrate="pangenome_mc"
        )
    return out


def vg_extract_region_gfa(
    gbz_path: Path,
    ref_path_name: str,
    start_0based: int,
    end_0based: int,
    out_gfa: Path,
    *,
    context_steps: int = 2,
    vg_path: str = "vg",
) -> Path:
    """Extract a localized gene subgraph with embedded haplotype walks from a `.gbz`
    using `vg chunk -O gfa` (native GBZ support in vg >= 1.50)."""
    if shutil.which(vg_path) is None:
        raise RuntimeError(f"{vg_path!r} not found on PATH.")
    cmd = [
        vg_path, "chunk",
        "-x", str(gbz_path),
        "-p", f"{ref_path_name}:{start_0based}-{end_0based}",
        "-c", str(context_steps),
        "-T",
    ]
    p1 = subprocess.run(cmd, capture_output=True)
    if p1.returncode != 0:
        raise RuntimeError(f"vg chunk failed: {p1.stderr.decode('utf-8', errors='replace')}")
    # `vg chunk -T` emits binary vg/pg with traced haplotype paths; convert cleanly to GFA 1.1 (`-f -W`)
    p2 = subprocess.run([vg_path, "convert", "-f", "-W", "-"], input=p1.stdout, capture_output=True)
    if p2.returncode != 0:
        # Fallback without -W if vg version emits P-lines directly
        p2 = subprocess.run([vg_path, "convert", "-f", "-"], input=p1.stdout, capture_output=True)
    if p2.returncode != 0:
        raise RuntimeError(f"vg convert -f failed: {p2.stderr.decode('utf-8', errors='replace')}")
    out_gfa.write_bytes(p2.stdout)
    return out_gfa


__all__ = [
    "GFAWalk",
    "SimpleGFA",
    "extract_unaligned_insertion_bubbles",
    "parse_gfa_text",
    "project_gene_on_mc_gfa",
    "vg_extract_region_gfa",
    "walk_sequence",
]
