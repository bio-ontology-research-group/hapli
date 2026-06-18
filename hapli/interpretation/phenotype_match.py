"""
Phenotype-aware ranking fusion: combine hapli's per-haplotype protein-impact
score with a phenotype-gene score from any of three pluggable scorers.

Architecture
------------
The module is deliberately *agnostic* about which phenotype scorer is used.
``prioritize`` consumes a pre-computed ``phenotype_scores: dict[str, float]``
keyed by gene symbol. Three convenience builders construct that dict from
the three scorers already implemented in the repo:

    phenotype_scores_from_indigena(hpo_terms, model_dir, gene_to_mgi)
    phenotype_scores_from_resnik(hpo_terms, hpo_obo, hpoa_path, gene2pheno)
    phenotype_scores_from_jaccard(hpo_terms, gene2pheno)

Decoupling the scorer from the fusion lets the test suite exercise
the fusion logic against synthetic phenotype scores without instantiating
INDIGENA's torch dependency or downloading the HPO obo.

Fusion rule
-----------
    functional_score(gene) = 1 − min(hap1_score, hap2_score)
    combined_score(gene)   = phenotype_score(gene) × functional_score(gene)

The ``min`` rule treats the diploid as a recessive-style hit (the more-
disrupted allele drives the functional score). A ``dominant`` mode is
exposed for completeness but the behaviour is identical at this layer —
the diploid-mode interpretation is consumer-side, not scorer-side; see
``inheritance_consistent`` below for the audit flag.

Genes with no functional change (min_score == 1.0) get
``combined_score == 0`` and are excluded from the ranked output unless
``include_zero=True``.
"""

from __future__ import annotations

import glob
import json
import logging
from dataclasses import dataclass, field
from pathlib import Path
from typing import Any, Callable, Iterable, Literal, Optional

from hapli.core.schema import read_evidence


# ─────────────────────────────────────────────────────────────────────────────
# Output record
# ─────────────────────────────────────────────────────────────────────────────


@dataclass
class ClinicalPriorityCall:
    """One ranked row in the prioritize output.

    The components (``phenotype_score``, ``functional_score``) are kept
    separate so a downstream clinician can audit which evidence drove a
    high combined score — protein-level disruption with weak phenotype
    match, or vice versa.
    """
    sample: str
    gene: str
    combined_score: float
    phenotype_score: float
    functional_score: float
    rank: int = 0
    presence_hap1: str = "not_run"
    presence_hap2: str = "not_run"
    hap1_score: Optional[float] = None
    hap2_score: Optional[float] = None
    min_score: Optional[float] = None
    max_score: Optional[float] = None
    compound_het_lof: bool = False
    causing_svs: list[dict] = field(default_factory=list)
    inheritance_consistent: Literal["dominant", "recessive", "either", "neither"] = "either"

    def to_tsv_row(self) -> dict[str, Any]:
        """Flatten to a single-row dict suitable for a `csv.DictWriter`."""
        return {
            "sample": self.sample,
            "gene": self.gene,
            "rank": self.rank,
            "combined_score": f"{self.combined_score:.6f}",
            "phenotype_score": f"{self.phenotype_score:.6f}",
            "functional_score": f"{self.functional_score:.6f}",
            "presence_hap1": self.presence_hap1,
            "presence_hap2": self.presence_hap2,
            "hap1_score": "" if self.hap1_score is None else f"{self.hap1_score:.4f}",
            "hap2_score": "" if self.hap2_score is None else f"{self.hap2_score:.4f}",
            "min_score": "" if self.min_score is None else f"{self.min_score:.4f}",
            "max_score": "" if self.max_score is None else f"{self.max_score:.4f}",
            "compound_het_lof": "true" if self.compound_het_lof else "false",
            "n_causing_svs": len(self.causing_svs),
            "inheritance_consistent": self.inheritance_consistent,
        }


TSV_COLUMNS = [
    "sample", "gene", "rank", "combined_score", "phenotype_score", "functional_score",
    "presence_hap1", "presence_hap2", "hap1_score", "hap2_score",
    "min_score", "max_score", "compound_het_lof", "n_causing_svs",
    "inheritance_consistent",
]


# ─────────────────────────────────────────────────────────────────────────────
# Loading + functional-score derivation
# ─────────────────────────────────────────────────────────────────────────────


def load_analyses(glob_pattern: str) -> dict[str, dict]:
    """Read each hapli analysis JSON matching ``glob_pattern`` into a dict
    keyed by gene symbol. Later loads overwrite earlier ones on key collision
    (the caller is responsible for de-duplicating across modes if mixing).
    """
    out: dict[str, dict] = {}
    for path in sorted(glob.glob(glob_pattern)):
        with open(path) as f:
            data = json.load(f)
        gene = data.get("gene", "")
        if gene:
            out[gene] = data
    return out


def _classify_inheritance(
    hap1: Optional[float], hap2: Optional[float], compound: bool, lof_threshold: float,
) -> Literal["dominant", "recessive", "either", "neither"]:
    """Audit flag — *not* used to filter, only to report what the evidence
    supports under a per-gene mode-of-inheritance.

    - "recessive"  : both haplotypes below threshold (compound-het LoF / hom LoF)
    - "dominant"   : exactly one haplotype below threshold (single allele lost)
    - "either"     : both haplotypes above threshold (no functional change visible)
    - "neither"    : evidence missing (one or both scores are None)
    """
    if hap1 is None or hap2 is None:
        return "neither"
    hap1_lof = hap1 <= lof_threshold
    hap2_lof = hap2 <= lof_threshold
    if hap1_lof and hap2_lof:
        return "recessive"
    if hap1_lof or hap2_lof:
        return "dominant"
    return "either"


def _functional_score(
    hap1: Optional[float],
    hap2: Optional[float],
    inheritance: Literal["any", "dominant", "recessive"],
) -> float:
    """1 − {min(hap) for any/dominant; min(hap) for recessive too, since
    the more-disrupted allele is the conservative signal at this layer}.

    The recessive vs. dominant distinction is **not** encoded in the score —
    it's encoded in ``inheritance_consistent`` for downstream filtering.
    Using ``min`` everywhere keeps the ranking comparable across modes.
    """
    if hap1 is None and hap2 is None:
        return 0.0
    if hap1 is None:
        return max(0.0, 1.0 - (hap2 if hap2 is not None else 1.0))
    if hap2 is None:
        return max(0.0, 1.0 - hap1)
    return max(0.0, 1.0 - min(hap1, hap2))


def _extract_hap_scores(payload: dict) -> tuple[Optional[float], Optional[float]]:
    """Pull the diploid hap1/hap2 scores from a schema-v2 analysis JSON."""
    h1 = read_evidence(payload, "evidence", "diploid", "hap1_score", default=None)
    h2 = read_evidence(payload, "evidence", "diploid", "hap2_score", default=None)
    return (
        float(h1) if isinstance(h1, (int, float)) else None,
        float(h2) if isinstance(h2, (int, float)) else None,
    )


def _extract_presence(payload: dict) -> tuple[str, str]:
    h1 = read_evidence(payload, "evidence", "presence", "hap1", "status", default="not_run")
    h2 = read_evidence(payload, "evidence", "presence", "hap2", "status", default="not_run")
    return str(h1), str(h2)


def _extract_compound_het(payload: dict) -> bool:
    return bool(read_evidence(payload, "evidence", "diploid", "compound_het_lof", default=False))


def _extract_causing_svs(payload: dict) -> list[dict]:
    """Collate SV evidence records across both haplotypes; deduplicate by
    (chrom, pos, end, sv_type, haplotype)."""
    out: list[dict] = []
    seen: set[tuple] = set()
    for hap_key in ("hap1", "hap2"):
        svs = read_evidence(payload, "evidence", "presence", hap_key, "causing_svs", default=[]) or []
        for sv in svs:
            key = (sv.get("chrom", ""), sv.get("pos", 0), sv.get("end", 0),
                   sv.get("sv_type", ""), sv.get("haplotype", 0))
            if key in seen:
                continue
            seen.add(key)
            out.append(sv)
    return out


# ─────────────────────────────────────────────────────────────────────────────
# Core fusion
# ─────────────────────────────────────────────────────────────────────────────


def prioritize(
    sample: str,
    sample_analyses: dict[str, dict],          # {gene_symbol: analysis_json_dict}
    phenotype_scores: dict[str, float],        # {gene_symbol: pheno_score in [0, 1]}
    *,
    inheritance: Literal["any", "dominant", "recessive"] = "any",
    lof_threshold: float = 0.5,
    include_zero: bool = False,
    top: Optional[int] = None,
    missing_phenotype_score: float = 0.0,
) -> list[ClinicalPriorityCall]:
    """Fuse per-haplotype functional scores with a phenotype score and rank.

    Parameters
    ----------
    sample : sample identifier (passthrough into output rows).
    sample_analyses : {gene_symbol: hapli analysis JSON}. Use ``load_analyses``
                      to build this from a glob.
    phenotype_scores : {gene_symbol: score ∈ [0, 1]}. Genes not present in the
                       map get ``missing_phenotype_score`` (default 0). Build
                       via the ``phenotype_scores_from_*`` helpers below.
    inheritance : ``"any"`` (default) | ``"dominant"`` | ``"recessive"``.
                  Currently used only for the audit flag; see module docstring.
    lof_threshold : per-haplotype score at or below which the haplotype is
                    counted as LoF (for the inheritance flag).
    include_zero : if True, include genes whose ``combined_score == 0`` (e.g.
                   intact diploid). Default False — these are the bulk of the
                   ACMG panel and rarely interesting.
    top : if set, return only the top-N ranked rows.
    missing_phenotype_score : phenotype score assigned to genes absent from
                              ``phenotype_scores`` (default 0; INDIGENA's mouse-
                              only genes hit this path).
    """
    rows: list[ClinicalPriorityCall] = []
    for gene, payload in sample_analyses.items():
        hap1, hap2 = _extract_hap_scores(payload)
        presence_h1, presence_h2 = _extract_presence(payload)
        compound = _extract_compound_het(payload)
        svs = _extract_causing_svs(payload)

        functional = _functional_score(hap1, hap2, inheritance)
        pheno = phenotype_scores.get(gene, missing_phenotype_score)
        combined = pheno * functional
        if combined == 0.0 and not include_zero:
            continue

        min_s = (min(hap1, hap2)
                 if hap1 is not None and hap2 is not None
                 else (hap1 if hap1 is not None else hap2))
        max_s = (max(hap1, hap2)
                 if hap1 is not None and hap2 is not None
                 else (hap1 if hap1 is not None else hap2))

        rows.append(ClinicalPriorityCall(
            sample=sample,
            gene=gene,
            combined_score=combined,
            phenotype_score=pheno,
            functional_score=functional,
            presence_hap1=presence_h1,
            presence_hap2=presence_h2,
            hap1_score=hap1,
            hap2_score=hap2,
            min_score=min_s,
            max_score=max_s,
            compound_het_lof=compound,
            causing_svs=svs,
            inheritance_consistent=_classify_inheritance(hap1, hap2, compound, lof_threshold),
        ))

    rows.sort(key=lambda r: (-r.combined_score, r.gene))
    for i, r in enumerate(rows, start=1):
        r.rank = i
    if top is not None:
        rows = rows[:top]
    return rows


def write_priority_tsv(rows: list[ClinicalPriorityCall], path: Path) -> None:
    """Write a prioritize result list as a tab-separated values file."""
    import csv
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=TSV_COLUMNS, delimiter="\t",
                           lineterminator="\n")
        w.writeheader()
        for r in rows:
            w.writerow(r.to_tsv_row())


# ─────────────────────────────────────────────────────────────────────────────
# Convenience builders for phenotype_scores from each scorer
# ─────────────────────────────────────────────────────────────────────────────


def phenotype_scores_from_indigena(
    hpo_terms: list[str],
    model_dir: Path,
    *,
    hgnc_to_mgi: Optional[dict[str, str]] = None,
    candidate_hgnc_genes: Optional[list[str]] = None,
    aggregator: Literal["BMA", "BMM"] = "BMA",
    logger: Optional[logging.Logger] = None,
) -> dict[str, float]:
    """Build a {HGNC_symbol: score} dict from an INDIGENA query.

    INDIGENA scores genes by MGI URI internally; this helper resolves the
    HGNC → MGI mapping (typically loaded from HCOP) and inverts the mapping
    on the way back. Genes without a mouse ortholog are omitted from the
    returned dict (the prioritize fusion will fall back to
    ``missing_phenotype_score`` for them, default 0 → unsurfaced).
    """
    from hapli.external.indigena import score_genes  # local import: torch is heavy

    if hgnc_to_mgi is None:
        raise ValueError(
            "hgnc_to_mgi mapping required for INDIGENA — load HCOP and pass "
            "a {HGNC_symbol: 'http://mowl.borg/MGI_NNNNN'} dict."
        )

    if candidate_hgnc_genes is not None:
        target_mgi = [hgnc_to_mgi[g] for g in candidate_hgnc_genes if g in hgnc_to_mgi]
    else:
        target_mgi = list(hgnc_to_mgi.values())

    result = score_genes(
        phenotypes=hpo_terms,
        model_dir=model_dir,
        candidate_genes=target_mgi or None,
        aggregator=aggregator,
        logger=logger,
    )
    mgi_to_score = {s.gene_id: s.score for s in result.scores}
    return {
        hgnc: mgi_to_score[mgi]
        for hgnc, mgi in hgnc_to_mgi.items()
        if mgi in mgi_to_score
    }


def phenotype_scores_from_resnik(
    hpo_terms: list[str],
    *,
    hpo_obo: Path,
    disease_phenotypes: Iterable[tuple[str, str]],
    gene2pheno: dict[str, list[str]],
    candidate_genes: Optional[list[str]] = None,
    logger: Optional[logging.Logger] = None,
) -> dict[str, float]:
    """Build a {gene_symbol: score} dict via Resnik+BMA semantic similarity.

    ``disease_phenotypes`` : iterable of ``(disease_id, HP_term)`` pairs used
        to compute Information Content. The natural source is HPOA's
        ``phenotype.hpoa`` file parsed to (database_id, hpo_id) tuples.
    ``gene2pheno`` : the gene → [HP_term, ...] map. Keys are returned verbatim
        in the result dict — caller is responsible for keying by HGNC symbol
        if that's what downstream consumers expect.
    """
    from hapli.external.indigena_baselines import (
        HPODAG, compute_ic_from_disease_phenotypes, rank_genes_resnik,
    )
    dag = HPODAG.load_obo(hpo_obo)
    ic = compute_ic_from_disease_phenotypes(disease_phenotypes, dag)
    ranking = rank_genes_resnik(
        query_phenos=hpo_terms,
        gene2pheno=gene2pheno,
        dag=dag,
        ic=ic,
        candidate_genes=candidate_genes,
    )
    return {gene: score for gene, score, _rank in ranking.scores}


def phenotype_scores_from_jaccard(
    hpo_terms: list[str],
    *,
    gene2pheno: dict[str, list[str]],
    candidate_genes: Optional[list[str]] = None,
) -> dict[str, float]:
    """Build a {gene_symbol: score} dict via trivial Jaccard set overlap.

    Sanity floor — if Jaccard outranks INDIGENA / Resnik, the more complex
    scorer is providing negative information on this task.
    """
    from hapli.external.indigena_baselines import rank_genes_jaccard
    ranking = rank_genes_jaccard(
        query_phenos=hpo_terms,
        gene2pheno=gene2pheno,
        candidate_genes=candidate_genes,
    )
    return {gene: score for gene, score, _rank in ranking.scores}


# ─────────────────────────────────────────────────────────────────────────────
# File loaders for the public HPO ecosystem formats
# ─────────────────────────────────────────────────────────────────────────────


def load_gene2pheno(path: Path) -> dict[str, list[str]]:
    """Load a gene→[HP_term] map from a TSV.

    Recognised formats (header-driven):

      1. HPOA `genes_to_phenotype.txt` — columns include ``gene_symbol`` and
         ``hpo_id``. We use those.
      2. Two-column free-form — first column gene, second column HP term.
         Header optional; rows starting with ``#`` skipped.

    Multiple rows per gene are collected; duplicates preserved (callers can
    set-uniq if needed).
    """
    path = Path(path)
    gene2pheno: dict[str, list[str]] = {}
    with path.open() as f:
        first = f.readline()
        # Detect HPOA-style header
        if first.startswith("#"):
            first = first.lstrip("#").strip()
        header_cols = [c.strip() for c in first.rstrip("\n").split("\t")]
        gene_idx: Optional[int] = None
        hpo_idx: Optional[int] = None
        if "gene_symbol" in header_cols and "hpo_id" in header_cols:
            gene_idx = header_cols.index("gene_symbol")
            hpo_idx = header_cols.index("hpo_id")
        elif "ncbi_gene_id" in header_cols and "hpo_id" in header_cols:
            gene_idx = header_cols.index("ncbi_gene_id")
            hpo_idx = header_cols.index("hpo_id")
        else:
            # treat the first line itself as a data row (two-col free-form)
            parts = first.rstrip("\n").split("\t")
            if len(parts) >= 2 and parts[0] and parts[1].startswith("HP:"):
                gene2pheno.setdefault(parts[0], []).append(parts[1])
            gene_idx, hpo_idx = 0, 1

        for line in f:
            if not line.strip() or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(gene_idx, hpo_idx):
                continue
            g = parts[gene_idx].strip()
            p = parts[hpo_idx].strip()
            if g and p.startswith("HP:"):
                gene2pheno.setdefault(g, []).append(p)
    return gene2pheno


def load_hpoa_disease_phenotypes(path: Path) -> list[tuple[str, str]]:
    """Load (disease_id, HP_term) pairs from HPOA's ``phenotype.hpoa`` file.

    Used as input to ``compute_ic_from_disease_phenotypes`` for Resnik IC.
    Lines starting with ``#`` are skipped. Header column ``database_id`` and
    ``hpo_id`` are looked up; falls back to positional cols (0, 3) on the
    legacy layout.
    """
    path = Path(path)
    out: list[tuple[str, str]] = []
    with path.open() as f:
        header_cols: list[str] = []
        for line in f:
            stripped = line.lstrip("#").strip() if line.startswith("#") else line.rstrip("\n")
            if not stripped:
                continue
            parts = stripped.split("\t")
            if not header_cols:
                # First non-empty, non-comment line is taken as header.
                header_cols = [c.strip() for c in parts]
                continue
            if len(parts) < len(header_cols):
                parts += [""] * (len(header_cols) - len(parts))
            if "database_id" in header_cols and "hpo_id" in header_cols:
                d = parts[header_cols.index("database_id")].strip()
                p = parts[header_cols.index("hpo_id")].strip()
            else:
                d = parts[0].strip() if parts else ""
                p = parts[3].strip() if len(parts) > 3 else ""
            if d and p.startswith("HP:"):
                out.append((d, p))
    return out


def load_hcop(path: Path, *, gene_symbol_col: str = "human_symbol",
              mgi_col: str = "mouse_ortholog_id") -> dict[str, str]:
    """Load a {HGNC_symbol: 'http://mowl.borg/MGI_NNNNN'} map from an HCOP TSV.

    HCOP's bulk download has many columns; the natural ones for the INDIGENA
    bridge are ``human_symbol`` and the MGI ortholog ID. Custom column names
    are supported via the keyword args.
    """
    path = Path(path)
    out: dict[str, str] = {}
    with path.open() as f:
        header = f.readline().rstrip("\n").split("\t")
        try:
            g_i = header.index(gene_symbol_col)
            m_i = header.index(mgi_col)
        except ValueError:
            raise ValueError(
                f"HCOP TSV {path} missing required columns ({gene_symbol_col!r}, "
                f"{mgi_col!r}). Found header: {header[:10]}…"
            )
        for line in f:
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= max(g_i, m_i):
                continue
            g = parts[g_i].strip()
            m = parts[m_i].strip()
            if not g or not m or m in ("-", "NA", ""):
                continue
            mgi_id = m.split(":", 1)[1] if m.startswith("MGI:") else m
            out[g] = f"http://mowl.borg/MGI_{mgi_id}"
    return out
