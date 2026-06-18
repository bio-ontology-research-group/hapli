"""
LOFTEE (Karczewski 2020, https://github.com/konradjk/loftee) wrapper.

LOFTEE is a VEP plugin, not a standalone tool — it annotates variants in
the VEP CSQ field with an HC/LC/OS LoF call plus filter/flag reasons.
For hapli's per-variant comparator role we don't need to *run* VEP+LOFTEE
in CI (heavy install: VEP cache + LOFTEE conservation files); we just need
to parse the output VCFs other people have produced and feed the per-
variant calls into the head-to-head.

The optional ``run_loftee`` helper invokes VEP with the LOFTEE plugin if
the binaries + cache are present, for end-to-end smoke testing on cluster.

Output mapping
--------------
LOFTEE writes into the CSQ field; the fields we look up by name:

  - ``LoF`` ∈ {HC, LC, OS, ""}  — confidence call; empty means "not LoF".
  - ``LoF_filter``              — comma-separated filter reasons (e.g.,
                                   "END_TRUNC,PHYLOCSF_WEAK"). LC only.
  - ``LoF_flags``               — comma-separated soft flags
                                   (e.g. "NAGNAG_SITE,SINGLE_EXON").
  - ``LoF_info``                — free-form key=value diagnostic blob.

A "not_lof" record (LoF empty) is still emitted by VEP for missense /
synonymous variants — we discard those at parse time so the consumer
sees only the LoF set.

Mapping to hapli's `LoFCall`
----------------------------
We populate `hapli.core.schema.LoFCall` directly so the comparator output
is schema-compatible with hapli's own evidence bundle and the aggregator
in `hapli/workflow/aggregate.py` can join them on (chrom, pos, ref, alt).
"""

from __future__ import annotations

import gzip
import logging
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import IO, Iterable, Optional

from hapli.core.schema import LoFCall


DEFAULT_VEP = "vep"


class LofteeNotAvailable(RuntimeError):
    """Raised when ``vep`` is not on PATH or the LOFTEE plugin is missing."""


@dataclass
class LofteeResult:
    """Whole-run output: path to the annotated VCF + the parsed LoF calls."""
    annotated_vcf: Path
    calls: list[LoFCall]

    def by_gene(self, gene_index: dict[str, str]) -> dict[str, list[LoFCall]]:
        """Group calls by gene symbol given a transcript→gene index.

        gene_index : ``{transcript_id: gene_symbol}``. Calls whose transcript is
                     not in the index are skipped (with no warning — VEP often
                     annotates auxiliary transcripts that aren't in the panel).
        """
        out: dict[str, list[LoFCall]] = {}
        for c in self.calls:
            gene = gene_index.get(c.transcript)
            if gene is None:
                continue
            out.setdefault(gene, []).append(c)
        return out


def run_loftee(
    vcf_path: Path,
    *,
    out_vcf: Path,
    vep_cache_dir: Path,
    loftee_path: Path,
    species: str = "homo_sapiens",
    assembly: str = "GRCh38",
    extra_args: Optional[list[str]] = None,
    vep_binary: str = DEFAULT_VEP,
    logger: Optional[logging.Logger] = None,
) -> LofteeResult:
    """Run VEP with the LOFTEE plugin and return the parsed result.

    Designed for cluster smoke testing only — CI parses recorded fixtures
    via ``parse_loftee_vcf`` directly and does not shell out.

    Raises
    ------
    LofteeNotAvailable : if ``vep`` isn't on PATH or LOFTEE's plugin file
                         isn't found.
    RuntimeError       : if VEP exits non-zero.
    """
    log = logger or logging.getLogger(__name__)
    if shutil.which(vep_binary) is None:
        raise LofteeNotAvailable(
            f"{vep_binary!r} not on PATH. Install Ensembl VEP "
            f"(https://github.com/Ensembl/ensembl-vep) and the LOFTEE plugin."
        )
    plugin_pm = Path(loftee_path) / "LoF.pm"
    if not plugin_pm.exists():
        raise LofteeNotAvailable(
            f"LOFTEE plugin not found at {plugin_pm!r}. Clone "
            f"https://github.com/konradjk/loftee and pass its directory as "
            f"--loftee-path."
        )
    cmd = [
        vep_binary,
        "-i", str(vcf_path),
        "-o", str(out_vcf),
        "--vcf",
        "--cache", "--offline",
        "--dir_cache", str(vep_cache_dir),
        "--species", species,
        "--assembly", assembly,
        "--force_overwrite",
        "--no_stats",
        "--plugin", f"LoF,loftee_path:{loftee_path}",
    ]
    if extra_args:
        cmd += list(extra_args)
    log.info("Running VEP+LOFTEE: %s", " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"VEP+LOFTEE failed (rc={proc.returncode}):\n"
            f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}"
        )
    calls = list(parse_loftee_vcf(out_vcf))
    log.info("LOFTEE: parsed %d LoF records from %s", len(calls), out_vcf.name)
    return LofteeResult(annotated_vcf=out_vcf, calls=calls)


def _open_vcf(path: Path) -> IO[str]:
    """Open a (possibly gzipped) VCF as text."""
    if str(path).endswith((".gz", ".bgz")):
        return gzip.open(path, "rt")
    return path.open("r")


def _parse_csq_fields(header: list[str]) -> Optional[list[str]]:
    """Extract the CSQ subfield order from the VEP-emitted header lines.

    Returns the ``Format:`` field list, or None if no CSQ INFO line is found.
    """
    for line in header:
        if line.startswith("##INFO=<ID=CSQ"):
            # Format: "##INFO=<ID=CSQ,...,Description="...Format: A|B|C|...">"
            fmt_marker = "Format: "
            idx = line.find(fmt_marker)
            if idx < 0:
                continue
            tail = line[idx + len(fmt_marker):].rstrip()
            # Trim trailing '">' and any whitespace
            tail = tail.rstrip().rstrip(">").rstrip('"').rstrip()
            return [f.strip() for f in tail.split("|")]
    return None


def parse_loftee_vcf(vcf_path: Path) -> Iterable[LoFCall]:
    """Yield one LoFCall per per-transcript record where ``LoF`` is non-empty.

    A single VCF record commonly carries many CSQ subfields (one per
    transcript); we emit one LoFCall per (variant, transcript) pair whose
    ``LoF`` entry is HC, LC, or OS. Empty-LoF subfields (missense, synonymous,
    intergenic) are skipped.

    Haplotype assignment: LOFTEE itself is not phased; we set
    ``haplotype = 0`` to mean "unphased / not applicable". The hapli pipeline
    uses LOFTEE only as a per-variant comparator, so the haplotype field is
    a passthrough placeholder.
    """
    with _open_vcf(vcf_path) as f:
        header_lines: list[str] = []
        body_first: Optional[str] = None
        for line in f:
            if line.startswith("##"):
                header_lines.append(line)
                continue
            if line.startswith("#CHROM"):
                continue
            body_first = line
            break
        csq_format = _parse_csq_fields(header_lines)
        if csq_format is None:
            return  # nothing to parse — not VEP-annotated
        try:
            lof_i = csq_format.index("LoF")
        except ValueError:
            return  # VEP run without LOFTEE plugin

        # Optional fields — tolerate their absence on older LOFTEE versions
        def _maybe(name: str) -> Optional[int]:
            try:
                return csq_format.index(name)
            except ValueError:
                return None

        filter_i = _maybe("LoF_filter")
        flags_i = _maybe("LoF_flags")
        info_i = _maybe("LoF_info")
        tx_i = _maybe("Feature")
        if tx_i is None:
            tx_i = _maybe("Transcript_ID")

        def _emit(line_str: str) -> Iterable[LoFCall]:
            parts = line_str.rstrip("\n").split("\t")
            if len(parts) < 8:
                return
            chrom, pos_s, _id, ref, alt, _qual, _filt, info = parts[:8]
            try:
                pos = int(pos_s)
            except ValueError:
                return
            for kv in info.split(";"):
                if not kv.startswith("CSQ="):
                    continue
                csq_blob = kv[len("CSQ="):]
                for entry in csq_blob.split(","):
                    fields = entry.split("|")
                    if len(fields) <= lof_i:
                        continue
                    lof = fields[lof_i]
                    if not lof or lof not in ("HC", "LC", "OS"):
                        continue
                    transcript = fields[tx_i] if tx_i is not None and tx_i < len(fields) else ""
                    filter_reasons = (
                        [r for r in fields[filter_i].split("&") if r]
                        if (filter_i is not None and filter_i < len(fields) and fields[filter_i])
                        else []
                    )
                    flag_list = (
                        [r for r in fields[flags_i].split("&") if r]
                        if (flags_i is not None and flags_i < len(fields) and fields[flags_i])
                        else []
                    )
                    yield LoFCall(
                        chrom=chrom,
                        pos=pos,
                        ref=ref,
                        alt=alt,
                        haplotype=0,                       # unphased / N/A at LOFTEE layer
                        transcript=transcript,
                        confidence=("HC" if lof == "HC"
                                    else "LC" if lof == "LC"
                                    else "not_lof"),       # OS → "not_lof" per schema
                        filter_reasons=filter_reasons,
                        flags=flag_list,
                    )

        if body_first is not None:
            yield from _emit(body_first)
        for line in f:
            yield from _emit(line)
