"""Smoke test for the two-model INDIGENA fusion.

Loads Model H + Model M bundles + HCOP table, then queries with the HPO
phenotype set of three well-known monogenic diseases (BRCA1, RB1, HBB).
For each disease prints:
    - rank of the causal human gene under Model H alone
    - rank of the causal human gene via mouse-ortholog (Model M)
    - rank of the causal human gene under fused score (α=β=0.5)

This is a sanity check, not a benchmark — fold-0 trained models with
limited data may still surface the causal gene in the top-100 for these
classic disease/gene pairs.

Usage:
    uv run python scripts/indigena_smoke_test.py \
        --model-dir-human resources/indigena/v2/human \
        --model-dir-mouse resources/indigena/v2/mouse \
        --hcop-path     resources/indigena/v2/hcop_human_mouse.tsv

If you trained against the unified fold-0 split, you can also point at
HPOA disease_phenotypes.csv to look up an arbitrary OMIM disease's
phenotypes:
    --disease-phenotypes data/disease_phenotypes.csv
"""
from __future__ import annotations

import argparse
import csv
import json
from pathlib import Path

# Three classic monogenic disease/gene pairs. Causal gene is the human NCBI URI.
SMOKE_CASES = [
    {
        "name": "Hereditary breast cancer (OMIM:114480)",
        "disease_uri": "http://mowl.borg/OMIM_114480",
        "causal_gene": "http://mowl.borg/NCBIGene_672",  # BRCA1
        "fallback_phenotypes": [
            "HP:0003002",  # Breast carcinoma
            "HP:0030075",  # Mastitis
            "HP:0100526",  # Neoplasm of the breast
            "HP:0100615",  # Ovarian neoplasm
        ],
    },
    {
        "name": "Retinoblastoma (OMIM:180200)",
        "disease_uri": "http://mowl.borg/OMIM_180200",
        "causal_gene": "http://mowl.borg/NCBIGene_5925",  # RB1
        "fallback_phenotypes": [
            "HP:0009919",  # Retinoblastoma
            "HP:0000505",  # Visual impairment
            "HP:0030763",  # Pinealoma
        ],
    },
    {
        "name": "Sickle cell anemia (OMIM:603903)",
        "disease_uri": "http://mowl.borg/OMIM_603903",
        "causal_gene": "http://mowl.borg/NCBIGene_3043",  # HBB
        "fallback_phenotypes": [
            "HP:0001903",  # Anemia
            "HP:0001923",  # Reticulocytosis
            "HP:0010972",  # Anemia of inadequate production
            "HP:0020084",  # Sickled erythrocytes
        ],
    },
]


def load_disease_phenotypes(path: Path | None) -> dict[str, list[str]]:
    if path is None or not path.exists():
        return {}
    out: dict[str, list[str]] = {}
    with path.open() as f:
        r = csv.reader(f); next(r)
        for row in r:
            out.setdefault(row[0], []).append(row[1])
    return out


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--model-dir-human", required=True, type=Path)
    ap.add_argument("--model-dir-mouse", required=True, type=Path)
    ap.add_argument("--hcop-path", required=True, type=Path)
    ap.add_argument("--disease-phenotypes", type=Path, default=None,
                    help="Optional disease_phenotypes.csv to look up real query phenotypes")
    ap.add_argument("--alpha", type=float, default=0.5)
    ap.add_argument("--beta", type=float, default=0.5)
    args = ap.parse_args()

    from hapli.external.indigena import score_genes, score_genes_fused, load_hcop

    disease_phenos = load_disease_phenotypes(args.disease_phenotypes)
    hcop = load_hcop(args.hcop_path)

    print(f"\n[config] α={args.alpha} β={args.beta}")
    print(f"[config] human bundle: {args.model_dir_human}")
    print(f"[config] mouse bundle: {args.model_dir_mouse}")
    print(f"[config] hcop:         {args.hcop_path}  ({len(hcop)} human genes mapped)\n")

    # Header
    print(f"{'case':<45} {'rank_H':>8} {'rank_M_via_ortho':>17} {'rank_fused':>11} {'sH':>6} {'sM':>6}")
    print("-" * 100)

    for case in SMOKE_CASES:
        # Pick query phenotypes
        if case["disease_uri"] in disease_phenos:
            phenos = disease_phenos[case["disease_uri"]]
            src = "training-set"
        else:
            phenos = case["fallback_phenotypes"]
            src = "fallback"
        causal = case["causal_gene"]
        causal_orthologs = hcop.get(causal, [])
        causal_mouse_uri = causal_orthologs[0][0] if causal_orthologs else None

        # 1. Human-only ranking
        rank_h = "N/A"
        try:
            h_result = score_genes(
                phenotypes=phenos,
                model_dir=args.model_dir_human,
                aggregator="BMA",
            )
            rank_h_val = h_result.rank_of(causal)
            rank_h = str(rank_h_val) if rank_h_val else f">{len(h_result.scores)}"
        except Exception as e:
            rank_h = f"ERR:{type(e).__name__}"

        # 2. Mouse-only ranking via the ortholog
        rank_m = "no-ortho"
        if causal_mouse_uri:
            try:
                m_result = score_genes(
                    phenotypes=phenos,
                    model_dir=args.model_dir_mouse,
                    aggregator="BMA",
                )
                rank_m_val = m_result.rank_of(causal_mouse_uri)
                rank_m = str(rank_m_val) if rank_m_val else f">{len(m_result.scores)}"
            except Exception as e:
                rank_m = f"ERR:{type(e).__name__}"

        # 3. Fused ranking
        rank_f = "N/A"; sh = sm = 0.0
        try:
            f_result = score_genes_fused(
                phenotypes=phenos,
                model_dir_human=args.model_dir_human,
                model_dir_mouse=args.model_dir_mouse,
                hcop_path=args.hcop_path,
                alpha=args.alpha, beta=args.beta,
                aggregator="BMA",
            )
            rank_f_val = f_result.rank_of(causal)
            if rank_f_val:
                rank_f = str(rank_f_val)
                row = f_result.scores[rank_f_val - 1]
                sh, sm = row.score_human, row.score_mouse_via_ortholog
            else:
                rank_f = f">{len(f_result.scores)}"
        except Exception as e:
            rank_f = f"ERR:{type(e).__name__}"

        label = f"{case['name']} [{src} q={len(phenos)}]"
        print(f"{label:<45} {rank_h:>8} {rank_m:>17} {rank_f:>11} {sh:>6.3f} {sm:>6.3f}")

    print("\nDone. Lower rank = better. The causal gene should appear in top-1000")
    print("for any of these classic cases if the trained models work at all.")


if __name__ == "__main__":
    main()
