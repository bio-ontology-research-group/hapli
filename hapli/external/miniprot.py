"""
Wrapper around Heng Li's `miniprot` (Bioinformatics 2023) for whole-genome
protein-to-genome relocation and dispersed-copy discovery.

Triggered ONLY for genes flagged as `deleted`, `partial`, or `low_identity`
at their canonical syntenic locus, scanning the entire haplotype assembly
(typically in <5 seconds per haplotype inside node-local `/dev/shm`) to find
intact relocated copies, dispersed duplications, or processed retrocopies.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path

DEFAULT_MINIPROT = "miniprot"


class MiniprotNotAvailable(RuntimeError):
    pass


@dataclass
class MiniprotHit:
    """One spliced protein-to-genome alignment from `miniprot --gff`."""

    query_id: str
    contig: str
    start: int                          # 1-based inclusive
    end: int
    strand: str
    identity: float = 0.0               # residue identity in [0, 1]
    positive: float = 0.0
    coverage: float = 0.0               # fraction of query protein aligned
    exon_count: int = 0
    frameshifts: int = 0
    stop_codons: int = 0
    rank: int = 1
    cds_exons: list[tuple[int, int]] = field(default_factory=list)


def _parse_attrs(attr_str: str) -> dict[str, str]:
    out: dict[str, str] = {}
    for item in attr_str.strip().rstrip(";").split(";"):
        item = item.strip()
        if not item or "=" not in item:
            continue
        k, v = item.split("=", 1)
        out[k.strip()] = v.strip()
    return out


def parse_miniprot_gff(
    gff_text: str,
    query_lengths: dict[str, int] | None = None,
) -> list[MiniprotHit]:
    """Parse `miniprot --gff` output into structured `MiniprotHit` records."""
    hits_by_id: dict[str, MiniprotHit] = {}
    ordered: list[MiniprotHit] = []

    for line in gff_text.splitlines():
        if not line or line.startswith("#"):
            continue
        parts = line.split("\t")
        if len(parts) < 9:
            continue
        contig, _, ftype, s_str, e_str, _, strand, _, attr_str = parts
        attrs = _parse_attrs(attr_str)
        start, end = int(s_str), int(e_str)

        if ftype == "mRNA":
            hit_id = attrs.get("ID", f"{contig}:{start}-{end}")
            target = attrs.get("Target", "")
            t_parts = target.split()
            q_id = t_parts[0] if t_parts else hit_id
            q_start = int(t_parts[1]) if len(t_parts) >= 3 else 1
            q_end = int(t_parts[2]) if len(t_parts) >= 3 else 0
            q_len = (query_lengths or {}).get(q_id, 0)
            if q_len > 0 and q_end >= q_start:
                cov = min(1.0, (q_end - q_start + 1) / q_len)
            else:
                cov = float(attrs.get("Identity", "0")) if q_end == 0 else 1.0

            hit = MiniprotHit(
                query_id=q_id,
                contig=contig,
                start=start,
                end=end,
                strand=strand if strand in ("+", "-") else "+",
                identity=float(attrs.get("Identity", "0.0")),
                positive=float(attrs.get("Positive", "0.0")),
                coverage=cov,
                frameshifts=int(attrs.get("Frameshift", "0")),
                stop_codons=int(attrs.get("StopCodon", "0")),
                rank=int(attrs.get("Rank", "1")),
            )
            hits_by_id[hit_id] = hit
            ordered.append(hit)
        elif ftype == "CDS":
            parent = attrs.get("Parent", "")
            hit = hits_by_id.get(parent)
            if hit is not None:
                hit.cds_exons.append((start, end))
                hit.exon_count = len(hit.cds_exons)

    for hit in ordered:
        hit.cds_exons.sort()
    return ordered


def build_miniprot_index(
    genome_fasta: Path,
    out_mpi: Path,
    *,
    threads: int = 8,
    miniprot_path: str = DEFAULT_MINIPROT,
) -> Path:
    """Build a `.mpi` index for `genome_fasta` (fast inside `/dev/shm`)."""
    if shutil.which(miniprot_path) is None:
        raise MiniprotNotAvailable(f"{miniprot_path!r} not found on PATH.")
    out_mpi = Path(out_mpi)
    out_mpi.parent.mkdir(parents=True, exist_ok=True)
    cmd = [miniprot_path, "-t", str(threads), "-d", str(out_mpi), str(genome_fasta)]
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"miniprot index failed (rc={run.returncode}): {run.stderr}")
    return out_mpi


def run_miniprot_rescue(
    target_genome_or_mpi: Path,
    query_proteins_fa: Path,
    *,
    query_lengths: dict[str, int] | None = None,
    threads: int = 8,
    out_n: int = 5,
    min_identity: float = 0.70,
    miniprot_path: str = DEFAULT_MINIPROT,
    logger: logging.Logger | None = None,
) -> list[MiniprotHit]:
    """Align candidate missing/broken reference proteins genome-wide via `miniprot`."""
    logger = logger or logging.getLogger(__name__)
    if shutil.which(miniprot_path) is None:
        raise MiniprotNotAvailable(f"{miniprot_path!r} not found on PATH.")

    cmd = [
        miniprot_path,
        "--gff",
        "-t", str(threads),
        "-N", str(out_n),
        "--outc", "0.5",
        str(target_genome_or_mpi),
        str(query_proteins_fa),
    ]
    logger.debug("Running miniprot rescue: %s", " ".join(cmd))
    run = subprocess.run(cmd, capture_output=True, text=True)
    if run.returncode != 0:
        raise RuntimeError(f"miniprot failed (rc={run.returncode}): {run.stderr}")

    hits = parse_miniprot_gff(run.stdout, query_lengths=query_lengths)
    return [h for h in hits if h.identity >= min_identity]


__all__ = [
    "MiniprotHit",
    "MiniprotNotAvailable",
    "build_miniprot_index",
    "parse_miniprot_gff",
    "run_miniprot_rescue",
]
