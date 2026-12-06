"""
Substrate 2B — Reference-free PGGB all-vs-all shared-node topology extractor.

In a PGGB all-vs-all graph (`wfmash` + `seqwish` + `smoothxg`), homologous
sequences on different chromosomes collapse onto the *same* graph nodes.
Therefore, Case 1 (a gene deleted from chr1 and inserted intact onto chr7)
appears natively in the graph topology:
  - The sample's chr1 walk skips the canonical gene nodes.
  - The sample's chr7 walk traverses the *same* canonical exon nodes in order!

This module detects every contiguous gene-node traversal across ALL chromosome
walks (handling tandem cycles by splitting whenever a walk revisits the gene's
first exon node), extracts each physical copy's exact haplotype sequence, and
feeds the unified `classify_unit_copies()` classifier.
"""

from __future__ import annotations

import shutil
import subprocess
from pathlib import Path
from typing import Sequence

from ..core.protein_diff import diff_proteins
from ..core.schema import UnitCopy
from ..core.storage import sha256_text
from .pangenome_mc import (
    GFAWalk,
    SimpleGFA,
    _ref_node_intervals,
    _translate_cds,
    walk_sequence,
)
from .relocation import RawCopyCandidate, RefGeneMeta, classify_unit_copies


def _segment_traversals(
    walk: GFAWalk,
    gene_nodes: set[str],
    max_gap_steps: int = 20,
) -> list[tuple[int, int, list[tuple[str, str]]]]:
    """Split a walk into distinct contiguous gene-node traversals (handles tandem cycles).

    Returns `[(first_step_idx, last_step_idx, steps_slice), ...]`.
    """
    hit_indices = [i for i, (nid, _) in enumerate(walk.steps) if nid in gene_nodes]
    if not hit_indices:
        return []

    segments: list[tuple[int, int, list[tuple[str, str]]]] = []
    seg_start = hit_indices[0]
    prev_idx = hit_indices[0]
    seen_in_seg: set[str] = {walk.steps[seg_start][0]}

    for idx in hit_indices[1:]:
        nid = walk.steps[idx][0]
        # Start a new traversal on large non-gene gap OR cyclic revisit of an already-traversed gene node
        if (idx - prev_idx) > max_gap_steps or nid in seen_in_seg:
            segments.append((seg_start, prev_idx, walk.steps[seg_start : prev_idx + 1]))
            seg_start = idx
            seen_in_seg = {nid}
        else:
            seen_in_seg.add(nid)
        prev_idx = idx

    segments.append((seg_start, prev_idx, walk.steps[seg_start : prev_idx + 1]))
    return segments


def _walk_bp_offset(gfa: SimpleGFA, walk: GFAWalk, step_idx: int) -> int:
    return 1 + sum(len(gfa.nodes.get(nid, "")) for nid, _ in walk.steps[:step_idx])


def project_gene_on_pggb_gfa(
    gfa: SimpleGFA,
    ref: RefGeneMeta,
    ref_cds_exons: Sequence[tuple[int, int]],
    *,
    ref_sample: str = "GRCh38",
    max_gap_steps: int = 20,
) -> dict[tuple[str, int], list[UnitCopy]]:
    """Extract all copies of `ref` across ALL chromosomes in a PGGB shared-node GFA.

    Natively discovers interchromosomal relocations (`relocated_intact`) and
    tandem/dispersed duplications purely from shared graph-node traversals.
    """
    ref_walks = [
        w for w in gfa.walks
        if w.sample == ref_sample and w.contig.split("#")[-1] == ref.chrom
    ]
    if not ref_walks:
        raise ValueError(f"Reference walk {ref_sample}/{ref.chrom} not found in PGGB GFA.")
    ref_walk = ref_walks[0]
    node_spans = _ref_node_intervals(gfa, ref_walk)

    exon_node_sets: list[set[str]] = []
    gene_nodes: set[str] = set()
    for ex_s, ex_e in ref_cds_exons:
        nset: set[str] = set()
        for nid, (ns, ne) in node_spans.items():
            if not (ne < ex_s or ns > ex_e):
                nset.add(nid)
                gene_nodes.add(nid)
        exon_node_sets.append(nset)

    sample_haps: set[tuple[str, int]] = {
        (w.sample, w.haplotype) for w in gfa.walks if w.sample != ref_sample and w.haplotype in (1, 2)
    }

    ref_prot = ref.ref_protein.rstrip("*")
    path_cache: dict[str, tuple[str, float, int | None, bool, int]] = {}
    out: dict[tuple[str, int], list[UnitCopy]] = {}

    for sample, hap in sorted(sample_haps):
        # Scan ALL chromosome walks for this (sample, hap) — shared nodes surface relocations!
        hap_walks = [w for w in gfa.walks if w.sample == sample and w.haplotype == hap]
        candidates: list[RawCopyCandidate] = []
        for w in hap_walks:
            for s_idx, e_idx, seg_steps in _segment_traversals(w, gene_nodes, max_gap_steps=max_gap_steps):
                allele_hash = sha256_text(",".join(f"{n}{o}" for n, o in seg_steps))
                exon_seqs: list[str] = []
                exons_hit = 0
                for nset in exon_node_sets:
                    ex_steps = [(n, o) for n, o in seg_steps if n in nset]
                    if ex_steps:
                        exons_hit += 1
                        exon_seqs.append(walk_sequence(gfa, ex_steps))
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
                if cov <= 0.0:
                    continue
                start_bp = _walk_bp_offset(gfa, w, s_idx)
                end_bp = _walk_bp_offset(gfa, w, e_idx) + len(gfa.nodes.get(w.steps[e_idx][0], "")) - 1
                candidates.append(
                    RawCopyCandidate(
                        contig=w.contig,
                        start=start_bp,
                        end=end_bp,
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
                        source="pangenome_pggb",
                    )
                )

        out[(sample, hap)] = classify_unit_copies(
            ref, hap, candidates, substrate="pangenome_pggb"
        )
    return out


def odgi_extract_subgraph_gfa(
    og_path: Path,
    ref_path_name: str,
    start_0based: int,
    end_0based: int,
    out_gfa: Path,
    *,
    odgi_path: str = "odgi",
) -> Path:
    """Extract a gene-locus PGGB subgraph (including all cross-chrom homologous walks) via `odgi`."""
    if shutil.which(odgi_path) is None:
        raise RuntimeError(f"{odgi_path!r} not found on PATH.")
    tmp_og = out_gfa.with_suffix(".og")
    cmd1 = [
        odgi_path, "extract",
        "-i", str(og_path),
        "-r", f"{ref_path_name}:{start_0based}-{end_0based}",
        "-o", str(tmp_og),
        "--full-range",
    ]
    r1 = subprocess.run(cmd1, capture_output=True, text=True)
    if r1.returncode != 0:
        raise RuntimeError(f"odgi extract failed: {r1.stderr}")
    r2 = subprocess.run([odgi_path, "view", "-i", str(tmp_og), "-g"], capture_output=True)
    tmp_og.unlink(missing_ok=True)
    if r2.returncode != 0:
        raise RuntimeError(f"odgi view failed: {r2.stderr.decode('utf-8', errors='replace')}")
    out_gfa.write_bytes(r2.stdout)
    return out_gfa


__all__ = [
    "odgi_extract_subgraph_gfa",
    "project_gene_on_pggb_gfa",
]
