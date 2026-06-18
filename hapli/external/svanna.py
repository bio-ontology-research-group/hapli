"""
Wrapper around SvAnna (Danis 2022, https://github.com/TheJacksonLaboratory/SvAnna)
for HPO-aware structural-variant prioritization. SvAnna is the principal
phenotype-aware SV comparator in the `hapli` head-to-head — every per-SV
pathogenicity rank produced here is joined gene-by-gene against hapli's
per-haplotype presence + functional score in `benchmarks/phenopackets/`.

SvAnna is a Java CLI (v1.0.x, JDK ≥ 17). It reads a VCF + a list of HPO
terms (or a phenopacket), and emits per-SV scores plus per-(SV, gene)
impact rows. The TSV output is the machine-readable contract we parse.

Install
-------
    # bioconda recipe is the easiest path
    conda install -c bioconda svanna-cli=1.0.4
    # then download the data bundle once
    svanna-cli download -d ~/svanna-data -a hg38

Output format
-------------
We parse SvAnna's `-{prefix}.SVANNA.tsv` (long-form per-(SV, gene) rows).
Column names are stable across v1.0.x; we tolerate the two casings
SvAnna has used ("svanna_score" vs. "psv") and surface the rest as
``extra`` so reviewer requests for additional columns don't require
a re-run.
"""

from __future__ import annotations

import logging
import shutil
import subprocess
from dataclasses import dataclass, field
from pathlib import Path
from typing import Iterable, Optional


DEFAULT_SVANNA = "svanna-cli"


class SvAnnaNotAvailable(RuntimeError):
    """Raised when the SvAnna binary is not on PATH or the data dir is missing."""


@dataclass
class SvAnnaCall:
    """One row of SvAnna's per-(SV, gene) TSV.

    Field names follow SvAnna v1.0.4 output. Less-used columns are kept
    verbatim in ``extra`` so downstream consumers can opt in without a
    parser change.
    """
    sv_chrom: str
    sv_start: int
    sv_end: int
    sv_type: str                          # DEL / DUP / INV / INS / BND / TRA / CNV
    sv_id: Optional[str]                  # VCF ID column
    gene_symbol: str                      # SvAnna `gene_symbol`
    impact: str                           # HIGH / MODERATE / LOW / MODIFIER (SnpEff-style)
    svanna_score: float                   # pathogenicity (psv) in [0, 1]
    n_phenotype_matches: int              # how many HPO terms matched the gene's profile
    extra: dict[str, str] = field(default_factory=dict)


@dataclass
class SvAnnaResult:
    """Whole-run output: a path to the raw TSV and the parsed call list."""
    annotated_tsv: Path
    per_sv_calls: list[SvAnnaCall]

    def by_gene(self) -> dict[str, list[SvAnnaCall]]:
        """Group calls by gene_symbol. Useful for join-by-gene with hapli output."""
        out: dict[str, list[SvAnnaCall]] = {}
        for c in self.per_sv_calls:
            out.setdefault(c.gene_symbol, []).append(c)
        return out

    def best_score_per_gene(self) -> dict[str, float]:
        """Max SvAnna score per gene — the natural per-gene comparator score."""
        out: dict[str, float] = {}
        for c in self.per_sv_calls:
            if c.gene_symbol and (c.gene_symbol not in out or c.svanna_score > out[c.gene_symbol]):
                out[c.gene_symbol] = c.svanna_score
        return out


def run_svanna(
    vcf_path: Path,
    *,
    phenotype_terms: list[str],
    data_dir: Path,
    out_dir: Optional[Path] = None,
    out_prefix: str = "svanna",
    genome_build: str = "hg38",
    svanna_path: str = DEFAULT_SVANNA,
    extra_args: Optional[list[str]] = None,
    logger: Optional[logging.Logger] = None,
) -> SvAnnaResult:
    """Invoke ``svanna-cli prioritize`` on ``vcf_path`` with HPO terms.

    Parameters
    ----------
    vcf_path : input VCF (bgzipped + tabix-indexed recommended).
    phenotype_terms : list of HPO IDs like ``"HP:0001250"``. Empty list is
                      tolerated but yields uninformative scores.
    data_dir : path passed to ``svanna-cli -d`` (SvAnna's prebuilt data).
    out_dir : where to write outputs. Defaults to ``vcf_path.parent / "svanna_out"``.
    out_prefix : prefix for SvAnna's output files (default ``"svanna"``).
    genome_build : ``hg38`` or ``hg19``; passed only if SvAnna's CLI accepts
                   ``--genome-assembly`` (silently ignored on versions that don't).
    svanna_path : binary name (resolved on PATH).
    extra_args : passed through to the CLI verbatim.

    Returns
    -------
    SvAnnaResult with the parsed TSV.

    Raises
    ------
    SvAnnaNotAvailable : if the binary isn't on PATH or the data dir is missing.
    RuntimeError       : if the invocation exits non-zero.
    """
    log = logger or logging.getLogger(__name__)
    if shutil.which(svanna_path) is None:
        raise SvAnnaNotAvailable(
            f"{svanna_path!r} not on PATH. Install via "
            f"`conda install -c bioconda svanna-cli=1.0.4` or download the JAR "
            f"from https://github.com/TheJacksonLaboratory/SvAnna/releases."
        )
    if not Path(data_dir).exists():
        raise SvAnnaNotAvailable(
            f"SvAnna data dir not found at {data_dir!r}. Download once with "
            f"`{svanna_path} download -d {data_dir} -a {genome_build}`."
        )
    if out_dir is None:
        out_dir = vcf_path.parent / "svanna_out"
    out_dir.mkdir(parents=True, exist_ok=True)

    cmd: list[str] = [
        svanna_path, "prioritize",
        "-d", str(data_dir),
        "--vcf", str(vcf_path),
        "--output-format", "tsv",
        "--out-dir", str(out_dir),
        "--prefix", out_prefix,
    ]
    for term in phenotype_terms:
        cmd += ["--phenotype-term", term]
    if extra_args:
        cmd += list(extra_args)

    log.info("Running SvAnna: %s", " ".join(cmd))
    proc = subprocess.run(cmd, capture_output=True, text=True)
    if proc.returncode != 0:
        raise RuntimeError(
            f"SvAnna failed (rc={proc.returncode}):\n"
            f"stderr:\n{proc.stderr}\nstdout:\n{proc.stdout}"
        )

    # SvAnna v1.0.x writes <prefix>.SVANNA.tsv (uppercased) in --out-dir.
    candidates = [
        out_dir / f"{out_prefix}.SVANNA.tsv",
        out_dir / f"{out_prefix}.svanna.tsv",
        out_dir / f"{out_prefix}.tsv",
    ]
    tsv = next((p for p in candidates if p.exists()), None)
    if tsv is None:
        raise RuntimeError(
            f"SvAnna ran successfully but no TSV output was found at any of "
            f"{[str(c) for c in candidates]}. Check {out_dir} for unexpected names."
        )
    calls = list(parse_svanna_tsv(tsv))
    log.info("SvAnna: parsed %d (SV, gene) rows from %s", len(calls), tsv.name)
    return SvAnnaResult(annotated_tsv=tsv, per_sv_calls=calls)


# Required SvAnna columns we promote to typed fields. The rest stay in `extra`.
# Aliases handle the two casings v1.0.x has shipped with.
_REQUIRED_COLS: dict[str, tuple[str, ...]] = {
    "sv_chrom":              ("contig", "chrom", "chr"),
    "sv_start":              ("start", "pos"),
    "sv_end":                ("end",),
    "sv_type":               ("vtype", "variant_type", "sv_type"),
    "sv_id":                 ("vcf_id", "id"),
    "gene_symbol":           ("gene_symbol", "gene", "symbol"),
    "impact":                ("impact", "max_impact"),
    "svanna_score":          ("svanna_score", "psv", "pathogenicity"),
    "n_phenotype_matches":   ("n_phenotype_terms_matched", "n_pheno", "phenotype_matches"),
}


def parse_svanna_tsv(tsv_path: Path) -> Iterable[SvAnnaCall]:
    """Parse a SvAnna prioritize TSV — yields one SvAnnaCall per row.

    Tolerates the two column-casing conventions SvAnna has used (snake_case
    and the v1.0.4 short forms ``psv``, ``vtype``). Unknown columns go into
    ``extra``. Rows missing essential columns (gene_symbol, sv_chrom)
    short-circuit the whole parse with a ValueError.
    """
    with tsv_path.open() as f:
        # SvAnna sometimes prefixes commented header lines with `##`. Skip them.
        header_line = ""
        for raw in f:
            if raw.startswith("##") or not raw.strip():
                continue
            header_line = raw
            break
        header = header_line.rstrip("\n").split("\t")
        col_idx = {name.strip(): i for i, name in enumerate(header)}

        idx_map: dict[str, Optional[int]] = {}
        for field_name, aliases in _REQUIRED_COLS.items():
            idx_map[field_name] = next(
                (col_idx[a] for a in aliases if a in col_idx), None
            )
        if idx_map["gene_symbol"] is None or idx_map["sv_chrom"] is None:
            raise ValueError(
                f"SvAnna TSV {tsv_path} missing essential columns "
                f"(gene_symbol, contig/chrom). Found: {header[:10]}…"
            )

        alias_pool = {a for aliases in _REQUIRED_COLS.values() for a in aliases}
        for line in f:
            if not line.strip() or line.startswith("##"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) < len(header):
                parts += [""] * (len(header) - len(parts))

            def _g(field: str, default: str = "") -> str:
                i = idx_map[field]
                return parts[i] if i is not None and i < len(parts) else default

            try:
                sv_start = int(_g("sv_start", "0") or "0")
                sv_end = int(_g("sv_end", "0") or "0")
            except ValueError:
                continue

            try:
                svanna_score = float(_g("svanna_score", "0") or "0")
            except ValueError:
                svanna_score = 0.0

            try:
                n_pheno = int(_g("n_phenotype_matches", "0") or "0")
            except ValueError:
                n_pheno = 0

            extra = {
                header[i].strip(): parts[i]
                for i in range(len(header))
                if header[i].strip() not in alias_pool and i < len(parts)
            }
            yield SvAnnaCall(
                sv_chrom=_g("sv_chrom"),
                sv_start=sv_start,
                sv_end=sv_end,
                sv_type=_g("sv_type"),
                sv_id=(_g("sv_id") or None),
                gene_symbol=_g("gene_symbol"),
                impact=_g("impact"),
                svanna_score=svanna_score,
                n_phenotype_matches=n_pheno,
                extra=extra,
            )
