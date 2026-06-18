"""
Non-learned baselines for INDIGENA-style gene ranking.

Two methods:

  - **Resnik BMA**: Best-Match-Average aggregation over Resnik IC-weighted
    pairwise phenotype similarity. The standard semantic-similarity baseline
    in HPO-based phenotype-to-gene tools (Phenomizer, Exomiser).

  - **Jaccard**: Set overlap |query ∩ gene_phenos| / |query ∪ gene_phenos|.
    Trivial; included as a sanity floor — if Jaccard beats KGE, the KGE
    is providing negative information.

Both consume the same `gene2pheno` dict that the trained-model `score_genes`
uses, so they're directly head-to-head with the KGE on identical candidate sets.

Why these baselines exist
-------------------------
HPOA's gene-phenotype edges are *derived* from disease-phenotype curation:
gene G inherits phenotype P via attribution to disease D when
(G, associated_with, D) ∈ OMIM ∧ (D, has_phenotype, P) ∈ HPOA.

A model trained on this data and evaluated on exact-match disease queries
just learns the join. The publishable claim isn't "model achieves H@1=X" —
it's "model degrades less than Resnik baseline under realistic clinical
perturbation" (incomplete penetrance, comorbidity noise, ontology paraphrase).
This module provides the Resnik baseline that the claim is measured against.

Performance notes
-----------------
Resnik MICA computation requires HPO DAG ancestor traversal. We precompute
ancestors per term once (~20K HP terms × ~10 ancestors avg) and cache. For a
typical 5-phenotype query × 10K genes × 5 phenotypes per gene = 1.25M pairwise
comparisons per query — runs in <1 s with hash lookups.
"""
from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path
from typing import Iterable, Optional

logger = logging.getLogger(__name__)


_HP_OBO_PREFIX = "http://purl.obolibrary.org/obo/HP_"


def _normalize_term(t: str) -> str:
    """Convert URI form to compact `HP:NNNNNNN` for DAG lookups."""
    if t.startswith(_HP_OBO_PREFIX):
        return "HP:" + t[len(_HP_OBO_PREFIX):]
    return t


def _denormalize_term(t: str) -> str:
    if t.startswith("HP:"):
        return _HP_OBO_PREFIX + t.split(":", 1)[1]
    return t


@dataclass
class HPODAG:
    """In-memory HPO DAG. Stores parent map + precomputed ancestor sets.

    ancestors[T] includes T itself (so MICA over {A, B} = max-IC(A.ancestors ∩ B.ancestors)
    correctly returns IC(A) when A ⊆ ancestors(B) etc).
    """
    parents: dict[str, set[str]]                # {term: {parent_term, ...}}
    ancestors: dict[str, frozenset[str]]        # {term: {term, ...all ancestors...}}
    name: dict[str, str]                        # {term: human-readable name}

    @classmethod
    def load_obo(cls, obo_path: Path | str) -> "HPODAG":
        """Parse hp.obo into a DAG. Tolerates obsolete/alt_id terms by indexing
        them under their canonical term."""
        obo_path = Path(obo_path)
        if not obo_path.exists():
            raise FileNotFoundError(
                f"HP obo file not found at {obo_path}. Download from "
                f"https://github.com/obophenotype/human-phenotype-ontology/releases/latest/"
                f"download/hp.obo"
            )
        parents: dict[str, set[str]] = {}
        name: dict[str, str] = {}
        alt_to_canonical: dict[str, str] = {}
        cur: Optional[str] = None
        is_obsolete = False
        with obo_path.open() as f:
            for raw in f:
                line = raw.rstrip()
                if line == "[Term]":
                    cur = None; is_obsolete = False
                    continue
                if not line or ":" not in line:
                    continue
                key, _, val = line.partition(": ")
                if key == "id" and val.startswith("HP:"):
                    cur = val
                    parents.setdefault(cur, set())
                elif key == "name" and cur and not is_obsolete:
                    name[cur] = val
                elif key == "is_obsolete" and val.strip() == "true":
                    is_obsolete = True
                    if cur and cur in parents:
                        del parents[cur]
                        name.pop(cur, None)
                elif key == "is_a" and cur and not is_obsolete:
                    # value is "HP:NNNNNNN ! Parent name"
                    parent = val.split(" ", 1)[0]
                    if parent.startswith("HP:"):
                        parents[cur].add(parent)
                elif key == "alt_id" and cur and not is_obsolete:
                    alt_to_canonical[val] = cur

        # Precompute ancestor closure (BFS upward). Include self.
        ancestors: dict[str, frozenset[str]] = {}

        def get_anc(t: str) -> frozenset[str]:
            if t in ancestors:
                return ancestors[t]
            seen = {t}
            stack = list(parents.get(t, ()))
            while stack:
                p = stack.pop()
                if p in seen:
                    continue
                seen.add(p)
                stack.extend(parents.get(p, ()))
            ancestors[t] = frozenset(seen)
            return ancestors[t]

        for t in list(parents.keys()):
            get_anc(t)
        # Fold alt_ids into ancestors map (so a query using an alt id resolves)
        for alt, canon in alt_to_canonical.items():
            if canon in ancestors:
                ancestors[alt] = ancestors[canon]
                parents[alt] = parents.get(canon, set())
                if canon in name:
                    name[alt] = name[canon]

        logger.info("[hpo_dag] loaded %d HP terms, %d alt_ids", len(parents), len(alt_to_canonical))
        return cls(parents=parents, ancestors=ancestors, name=name)

    def all_ancestors(self, term: str) -> frozenset[str]:
        """Return ancestor closure including the term itself. Empty set if unknown."""
        return self.ancestors.get(term, frozenset())

    def parent_at_depth(self, term: str, k: int) -> Optional[str]:
        """Return the k-th ancestor of `term` (1 = direct parent). Picks an
        arbitrary path if multiple exist. Returns None if walked past root."""
        cur = term
        for _ in range(k):
            ps = self.parents.get(cur, set())
            if not ps:
                return None
            cur = next(iter(ps))  # arbitrary parent (DAG can have multiple)
        return cur


def compute_ic_from_disease_phenotypes(
    disease_phenotypes: Iterable[tuple[str, str]],
    dag: HPODAG,
) -> dict[str, float]:
    """Compute Information Content per HP term from disease phenotype frequencies.

    IC(T) = -log( count(diseases mentioning T or any descendant) / total_diseases )

    Phenotypes are normalized from URI to HP:NNNNNNN form. Counts propagate
    *upward* via DAG ancestor closure (a disease annotated with a specific term
    is also evidence for all of its ancestor terms).
    """
    diseases: dict[str, set[str]] = {}
    for d, p in disease_phenotypes:
        p_n = _normalize_term(p)
        ancs = dag.all_ancestors(p_n)
        if not ancs:
            continue   # phenotype absent from current HP DAG (likely obsolete)
        diseases.setdefault(d, set()).update(ancs)
    total = len(diseases)
    if total == 0:
        raise ValueError("No diseases found in disease_phenotypes — empty IC")

    counts: dict[str, int] = {}
    for d_set in diseases.values():
        for t in d_set:
            counts[t] = counts.get(t, 0) + 1

    ic = {t: -math.log(c / total) for t, c in counts.items()}
    logger.info("[ic] computed IC for %d HP terms over %d diseases (max IC=%.2f, min=%.2f)",
                len(ic), total, max(ic.values()), min(ic.values()))
    return ic


def resnik_pairwise(p1: str, p2: str, dag: HPODAG, ic: dict[str, float]) -> float:
    """Resnik similarity = IC of the most informative common ancestor.

    Returns 0.0 if the two terms have no common ancestor in the DAG (or if
    either is absent from the DAG).
    """
    p1n = _normalize_term(p1); p2n = _normalize_term(p2)
    a1 = dag.all_ancestors(p1n); a2 = dag.all_ancestors(p2n)
    common = a1 & a2
    if not common:
        return 0.0
    return max(ic.get(t, 0.0) for t in common)


def resnik_bma(
    query_phenos: list[str],
    gene_phenos: list[str],
    dag: HPODAG,
    ic: dict[str, float],
) -> float:
    """BMA aggregation over Resnik pairwise similarities.

    BMA = mean( gene-centric, query-centric ) where each side is the average
    over its phenotypes of the max-similarity to the other side. Mirrors the
    aggregator used by `_compare_vectorized` in the KGE evaluator so the
    comparison is method-equivalent (only the similarity primitive differs).

    Returns 0.0 for empty input.
    """
    if not query_phenos or not gene_phenos:
        return 0.0
    sim = [[resnik_pairwise(g, q, dag, ic) for q in query_phenos] for g in gene_phenos]
    gene_centric = sum(max(row) for row in sim) / len(sim)
    query_centric = sum(max(sim[g][q] for g in range(len(sim))) for q in range(len(query_phenos))) / len(query_phenos)
    return (gene_centric + query_centric) / 2.0


def jaccard(query_phenos: list[str], gene_phenos: list[str]) -> float:
    """Trivial set-overlap baseline. Phenotypes are matched by exact URI equality."""
    q = set(query_phenos); g = set(gene_phenos)
    if not q and not g:
        return 0.0
    return len(q & g) / len(q | g)


@dataclass
class BaselineRanking:
    """Ranked gene list under one baseline."""
    method: str                             # "resnik" or "jaccard"
    query_phenotypes: list[str]
    scores: list[tuple[str, float, int]]    # (gene_uri, score, rank), sorted desc by score


def rank_genes_resnik(
    query_phenos: list[str],
    gene2pheno: dict[str, list[str]],
    dag: HPODAG,
    ic: dict[str, float],
    candidate_genes: Optional[list[str]] = None,
) -> BaselineRanking:
    """Rank candidate genes by Resnik BMA against the query phenotype set.

    Optimization: precomputes sim(q, p) for each query phenotype × each unique
    gene phenotype across all candidate genes. Per-gene BMA is then a hashtable
    lookup instead of recomputing Resnik MICA per gene. ~5-10× faster on
    realistic gene panels because phenotypes are shared across genes.
    """
    candidates = candidate_genes if candidate_genes is not None else sorted(gene2pheno.keys())
    if not query_phenos:
        return BaselineRanking(method="resnik", query_phenotypes=[],
                               scores=[(g, 0.0, i + 1) for i, g in enumerate(candidates)])

    # 1. Collect unique pool of pheno terms across the candidate gene panel
    pool: set[str] = set()
    for g in candidates:
        pool.update(gene2pheno.get(g, ()))

    # 2. Precompute sim[q][p] for q in query × p in pool
    sim: list[dict[str, float]] = [
        {p: resnik_pairwise(q, p, dag, ic) for p in pool}
        for q in query_phenos
    ]

    # 3. Per-gene BMA via lookups
    scored = []
    for g in candidates:
        gp = gene2pheno.get(g, [])
        if not gp:
            scored.append((g, 0.0)); continue
        # gene-centric: avg over gene phenos of max-over-query sim
        gene_max = [max(sim[qi].get(p, 0.0) for qi in range(len(query_phenos))) for p in gp]
        gene_centric = sum(gene_max) / len(gp)
        # query-centric: avg over query phenos of max-over-gene-phenos sim
        query_max = [max(sim[qi].get(p, 0.0) for p in gp) for qi in range(len(query_phenos))]
        query_centric = sum(query_max) / len(query_phenos)
        scored.append((g, (gene_centric + query_centric) / 2.0))

    scored.sort(key=lambda p: p[1], reverse=True)
    return BaselineRanking(
        method="resnik",
        query_phenotypes=list(query_phenos),
        scores=[(g, s, i + 1) for i, (g, s) in enumerate(scored)],
    )


def rank_genes_jaccard(
    query_phenos: list[str],
    gene2pheno: dict[str, list[str]],
    candidate_genes: Optional[list[str]] = None,
) -> BaselineRanking:
    """Rank candidate genes by Jaccard overlap against the query phenotype set."""
    candidates = candidate_genes if candidate_genes is not None else sorted(gene2pheno.keys())
    scored = []
    for g in candidates:
        s = jaccard(query_phenos, gene2pheno.get(g, []))
        scored.append((g, s))
    scored.sort(key=lambda p: p[1], reverse=True)
    return BaselineRanking(
        method="jaccard",
        query_phenotypes=list(query_phenos),
        scores=[(g, s, i + 1) for i, (g, s) in enumerate(scored)],
    )
