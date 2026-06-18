"""
Perturbation evaluation for INDIGENA gene ranking.

Why this exists
---------------
HPOA's gene-phenotype edges are derived from disease curation
(gene → disease → phenotype propagation), so a model trained on this data
trivially fits exact-match queries. The publishable claim isn't "model fits
the join" — it's "model degrades less than baselines under realistic clinical
perturbation" (incomplete penetrance, comorbidity noise, ontology paraphrase).

This script generates perturbed query phenotype sets per held-out (gene,
disease) pair, ranks the candidate gene panel under multiple methods, and
records the rank of the causal gene per query. Perturbations:

  - **α (subset)**: keep fraction f ∈ {1.0, 0.7, 0.5, 0.3} of textbook
    phenotypes. K samples per fraction. Simulates incomplete penetrance.
  - **β (noise)**: add n ∈ {0, 3, 10} random unrelated HP terms. K samples.
    Simulates clinical comorbidity / noise.
  - **γ (abstraction)**: replace each phenotype with its k-th HP ancestor
    for k ∈ {0, 1, 2, 3}. Deterministic. Simulates clinician-level paraphrase.

Methods compared:

  - **kge_h**: Model H (KGE-trained, leak-strict).
  - **resnik**: Resnik BMA over IC weighted by HPOA disease frequencies.
  - **jaccard**: Set overlap of query and gene phenotypes.

Output
------
TSV at `--out` with columns:
  disease | gene | perturbation_type | perturbation_param | sample_idx |
  query_size | method | rank | score | total_genes_scored

Plus a summary TSV (mean/median rank, H@1/H@10/MRR per method × perturbation
slot) at `--out-summary`.

Cost
----
Resnik dominates compute (~250 pairwise lookups/gene × ~4K genes/query). With
default sampling (50 pairs × ~50 queries/pair = 2500 queries × 3 methods),
runs in ~30 min on CPU. Scale up after pipeline validated.

Usage
-----
    uv run python scripts/indigena_perturbation_eval.py \
        --bundle resources/indigena/v2/human \
        --hpo-obo resources/indigena/v2/hp.obo \
        --disease-phenotypes resources/indigena/v2/disease_phenotypes.csv \
        --test-pairs resources/indigena/v2/human_test_fold0.csv \
        --max-test-pairs 50 --samples-per-perturb 5 \
        --out results/perturb_fold0.tsv \
        --out-summary results/perturb_fold0_summary.tsv
"""
from __future__ import annotations

import argparse
import csv
import json
import logging
import random
import sys
import time
from collections import defaultdict
from pathlib import Path
from statistics import mean, median

logger = logging.getLogger("perturb")
logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(message)s")


# ─────────────────────────────────────────────────────────────────────────
# Perturbation generators
# ─────────────────────────────────────────────────────────────────────────


def perturb_subset(phenos: list[str], fraction: float, rng: random.Random) -> list[str]:
    """α: random subset of `phenos` with size = max(1, round(|phenos|*fraction))."""
    k = max(1, round(len(phenos) * fraction))
    return rng.sample(phenos, min(k, len(phenos)))


def perturb_noise(phenos: list[str], n_noise: int, all_pheno_pool: list[str],
                  rng: random.Random) -> list[str]:
    """β: original + `n_noise` random phenotypes from the global HPO pool, ensuring
    no overlap with the original (would be a no-op augmentation otherwise)."""
    if n_noise == 0:
        return list(phenos)
    available = [p for p in all_pheno_pool if p not in set(phenos)]
    extras = rng.sample(available, min(n_noise, len(available)))
    return list(phenos) + extras


def perturb_abstract(phenos: list[str], depth: int, dag) -> list[str]:
    """γ: replace each phenotype with its k-th HP ancestor (depth>=1).
    depth=0 returns the originals. Skips terms unknown to the DAG."""
    if depth == 0:
        return list(phenos)
    out = []
    for p in phenos:
        from hapli.external.indigena_baselines import _normalize_term, _denormalize_term
        p_n = _normalize_term(p)
        ancestor = dag.parent_at_depth(p_n, depth)
        if ancestor is None:
            # Walked past root; keep original (best effort)
            out.append(p)
        else:
            out.append(_denormalize_term(ancestor))
    return out


# ─────────────────────────────────────────────────────────────────────────
# Per-method ranking — uniform interface
# ─────────────────────────────────────────────────────────────────────────


def rank_via_kge(query: list[str], bundle_dir: Path, candidate_genes: list[str]):
    """Returns dict gene_uri -> (rank, score). Single forward pass."""
    from hapli.external.indigena import score_genes
    try:
        result = score_genes(
            phenotypes=query, model_dir=bundle_dir,
            candidate_genes=candidate_genes, aggregator="BMA",
        )
        return {s.gene_id: (s.rank, s.score) for s in result.scores}
    except ValueError as e:
        logger.warning("KGE rank failed: %s", e)
        return {}


def rank_via_kge_fused(query, bundle_human, bundle_mouse, hcop_path, candidate_genes,
                       alpha=0.5, beta=0.5):
    """Late fusion of Model H and Model M (via mouse ortholog)."""
    from hapli.external.indigena import score_genes_fused
    try:
        result = score_genes_fused(
            phenotypes=query,
            model_dir_human=bundle_human, model_dir_mouse=bundle_mouse,
            hcop_path=hcop_path,
            candidate_human_genes=candidate_genes,
            alpha=alpha, beta=beta, aggregator="BMA",
        )
        return {s.human_gene: (s.rank, s.score_fused) for s in result.scores}
    except ValueError as e:
        logger.warning("KGE-fused rank failed: %s", e)
        return {}


def rank_via_resnik(query, gene2pheno, dag, ic, candidate_genes):
    from hapli.external.indigena_baselines import rank_genes_resnik
    result = rank_genes_resnik(query, gene2pheno, dag, ic, candidate_genes=candidate_genes)
    return {g: (r, s) for g, s, r in result.scores}


def rank_via_jaccard(query, gene2pheno, candidate_genes):
    from hapli.external.indigena_baselines import rank_genes_jaccard
    result = rank_genes_jaccard(query, gene2pheno, candidate_genes=candidate_genes)
    return {g: (r, s) for g, s, r in result.scores}


# ─────────────────────────────────────────────────────────────────────────
# Driver
# ─────────────────────────────────────────────────────────────────────────


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--bundle", required=True, type=Path,
                    help="Path to Model H INDIGENA bundle")
    ap.add_argument("--bundle-mouse", type=Path, default=None,
                    help="Path to Model M bundle (required if 'kge_fused' in --methods)")
    ap.add_argument("--hcop-path", type=Path, default=None,
                    help="Path to HCOP human↔mouse table (required if 'kge_fused' in --methods)")
    ap.add_argument("--alpha", type=float, default=0.5)
    ap.add_argument("--beta", type=float, default=0.5)
    ap.add_argument("--hpo-obo", required=True, type=Path)
    ap.add_argument("--disease-phenotypes", required=True, type=Path,
                    help="CSV with Disease,Phenotype columns; used for IC + test queries")
    ap.add_argument("--test-pairs", required=True, type=Path,
                    help="CSV with Gene,Disease columns (held-out fold)")
    ap.add_argument("--max-test-pairs", type=int, default=50,
                    help="Sample this many test pairs for prototype runs")
    ap.add_argument("--samples-per-perturb", type=int, default=5,
                    help="K random samples per perturbation level for α and β")
    ap.add_argument("--methods", nargs="+", default=["kge_h", "resnik", "jaccard"])
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--out-summary", required=True, type=Path)
    ap.add_argument("--seed", type=int, default=0)
    args = ap.parse_args()

    rng = random.Random(args.seed)
    args.out.parent.mkdir(parents=True, exist_ok=True)
    args.out_summary.parent.mkdir(parents=True, exist_ok=True)

    logger.info("Loading HPO DAG from %s", args.hpo_obo)
    from hapli.external.indigena_baselines import HPODAG, compute_ic_from_disease_phenotypes
    dag = HPODAG.load_obo(args.hpo_obo)

    logger.info("Loading disease phenotypes from %s", args.disease_phenotypes)
    disease2phenos: dict[str, list[str]] = defaultdict(list)
    all_dp_pairs = []
    with args.disease_phenotypes.open() as f:
        r = csv.reader(f); next(r)
        for row in r:
            disease2phenos[row[0]].append(row[1])
            all_dp_pairs.append((row[0], row[1]))
    logger.info("  diseases=%d  rows=%d", len(disease2phenos), len(all_dp_pairs))

    logger.info("Computing IC over disease frequencies")
    ic = compute_ic_from_disease_phenotypes(all_dp_pairs, dag)

    logger.info("Loading bundle gene2pheno from %s", args.bundle)
    with (args.bundle / "gene2pheno.json").open() as f:
        gene2pheno = json.load(f)
    candidate_genes = sorted(gene2pheno.keys())
    logger.info("  candidate genes=%d", len(candidate_genes))

    # Phenotype pool for noise perturbation: union of all gene phenotypes
    pheno_pool = sorted({p for ps in gene2pheno.values() for p in ps})
    logger.info("  noise pool size=%d HP terms", len(pheno_pool))

    # Load test pairs
    test_pairs: list[tuple[str, str]] = []
    with args.test_pairs.open() as f:
        r = csv.reader(f); next(r)
        for row in r:
            test_pairs.append((row[0], row[1]))   # (gene, disease)
    rng.shuffle(test_pairs)
    # Filter to pairs with usable disease phenotypes AND eligible candidate gene
    cg = set(candidate_genes)
    test_pairs = [(g, d) for g, d in test_pairs if d in disease2phenos and g in cg]
    test_pairs = test_pairs[:args.max_test_pairs]
    logger.info("Sampled %d test pairs (after filter for known disease + eligible gene)", len(test_pairs))

    # Perturbation grid
    SUBSET_FRACTIONS = [1.0, 0.7, 0.5, 0.3]
    NOISE_LEVELS = [0, 3, 10]
    ABSTRACT_DEPTHS = [0, 1, 2, 3]

    rows = []
    t0 = time.time()
    for i, (gene, disease) in enumerate(test_pairs, 1):
        textbook = sorted(set(disease2phenos[disease]))
        if not textbook:
            continue
        # Don't use Model H if disease has no phenotypes in the bundle's entity space
        # (we let it fail per-query; logged as warning).

        # Generate all perturbed queries
        queries: list[tuple[str, float | int, int, list[str]]] = []
        # α subset
        for frac in SUBSET_FRACTIONS:
            n_samples = 1 if frac == 1.0 else args.samples_per_perturb
            for k in range(n_samples):
                q = perturb_subset(textbook, frac, rng)
                queries.append(("subset", frac, k, q))
        # β noise
        for n_noise in NOISE_LEVELS:
            n_samples = 1 if n_noise == 0 else args.samples_per_perturb
            for k in range(n_samples):
                q = perturb_noise(textbook, n_noise, pheno_pool, rng)
                queries.append(("noise", n_noise, k, q))
        # γ abstract
        for depth in ABSTRACT_DEPTHS:
            q = perturb_abstract(textbook, depth, dag)
            queries.append(("abstract", depth, 0, q))

        for ptype, pparam, sidx, q in queries:
            for method in args.methods:
                if method == "kge_h":
                    ranks = rank_via_kge(q, args.bundle, candidate_genes)
                elif method == "kge_fused":
                    if args.bundle_mouse is None or args.hcop_path is None:
                        raise ValueError("kge_fused requires --bundle-mouse and --hcop-path")
                    ranks = rank_via_kge_fused(
                        q, args.bundle, args.bundle_mouse, args.hcop_path,
                        candidate_genes, alpha=args.alpha, beta=args.beta,
                    )
                elif method == "resnik":
                    ranks = rank_via_resnik(q, gene2pheno, dag, ic, candidate_genes)
                elif method == "jaccard":
                    ranks = rank_via_jaccard(q, gene2pheno, candidate_genes)
                else:
                    raise ValueError(f"Unknown method {method!r}")
                if gene in ranks:
                    rank, score = ranks[gene]
                else:
                    # Method couldn't score this gene (e.g., kge with no usable query phenos)
                    rank, score = len(candidate_genes) + 1, 0.0
                rows.append({
                    "disease": disease, "gene": gene,
                    "perturbation_type": ptype, "perturbation_param": pparam,
                    "sample_idx": sidx, "query_size": len(q),
                    "method": method, "rank": rank, "score": score,
                    "total_genes_scored": len(candidate_genes),
                })

        if i % 5 == 0 or i == len(test_pairs):
            elapsed = time.time() - t0
            logger.info("  pair %d/%d  elapsed=%.1fs  est_remaining=%.1fs",
                        i, len(test_pairs), elapsed, elapsed * (len(test_pairs) - i) / max(i, 1))

    # Write per-query rows
    with args.out.open("w") as f:
        cols = ["disease", "gene", "perturbation_type", "perturbation_param",
                "sample_idx", "query_size", "method", "rank", "score", "total_genes_scored"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        w.writerows(rows)
    logger.info("Wrote %d per-query rows -> %s", len(rows), args.out)

    # Aggregate
    by_slot: dict[tuple[str, str | float | int, str], list[int]] = defaultdict(list)
    for r in rows:
        by_slot[(r["perturbation_type"], r["perturbation_param"], r["method"])].append(r["rank"])
    summary_rows = []
    for (ptype, pparam, method), ranks in sorted(by_slot.items()):
        n = len(ranks)
        h1 = sum(1 for r in ranks if r == 1) / n
        h10 = sum(1 for r in ranks if r <= 10) / n
        h100 = sum(1 for r in ranks if r <= 100) / n
        mrr = mean(1.0 / r for r in ranks)
        mr = mean(ranks)
        med = median(ranks)
        summary_rows.append({
            "perturbation_type": ptype, "perturbation_param": pparam, "method": method,
            "n_queries": n, "H@1": h1, "H@10": h10, "H@100": h100,
            "MRR": mrr, "MR_mean": mr, "MR_median": med,
        })
    with args.out_summary.open("w") as f:
        cols = ["perturbation_type", "perturbation_param", "method", "n_queries",
                "H@1", "H@10", "H@100", "MRR", "MR_mean", "MR_median"]
        w = csv.DictWriter(f, fieldnames=cols, delimiter="\t")
        w.writeheader()
        for r in summary_rows:
            for k in ("H@1", "H@10", "H@100", "MRR"):
                r[k] = f"{r[k]:.4f}"
            r["MR_mean"] = f"{r['MR_mean']:.2f}"
            r["MR_median"] = f"{r['MR_median']:.2f}"
            w.writerow(r)
    logger.info("Wrote %d summary rows -> %s", len(summary_rows), args.out_summary)

    # Print compact textual summary to stdout
    print("\n=== SUMMARY ===")
    print(f"{'pert':>10} {'param':>6} {'method':>10} {'H@1':>7} {'H@10':>7} {'H@100':>7} {'MRR':>7} {'MR':>7}")
    for r in summary_rows:
        print(f"{r['perturbation_type']:>10} {str(r['perturbation_param']):>6} {r['method']:>10} "
              f"{r['H@1']:>7} {r['H@10']:>7} {r['H@100']:>7} {r['MRR']:>7} {r['MR_mean']:>7}")


if __name__ == "__main__":
    main()
