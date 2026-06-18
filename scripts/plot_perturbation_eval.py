"""Plot perturbation-eval degradation curves.

Reads the summary TSV produced by `indigena_perturbation_eval.py` and renders
a 3-panel figure: one panel per perturbation type (subset, noise, abstract),
showing H@1 (and optionally MRR / H@10) vs. perturbation level for each method.

Each method is a separate line. Methods get distinct colors; perturbation
parameters become x-axis values (with subset reversed so left-to-right is
"more perturbed").

Usage
-----
    uv run python scripts/plot_perturbation_eval.py \
        --summary results/perturb_n100_v2_summary.tsv \
        --out results/figures/perturbation_degradation.png \
        [--metric H@1] [--also-mrr]

The output is a single PNG (and optionally also a side-by-side MRR variant).
Designed to be the figure in the paper draft.
"""
from __future__ import annotations

import argparse
import csv
from collections import defaultdict
from pathlib import Path


METHOD_COLORS = {
    "kge_h": "#1f77b4",          # blue — Model H alone
    "kge_fused": "#d62728",      # red — H + M ortholog fusion
    "resnik": "#2ca02c",         # green — semantic baseline
    "jaccard": "#7f7f7f",        # gray — trivial floor
}

METHOD_LABELS = {
    "kge_h": "INDIGENA Model H (KGE, human, leak-strict)",
    "kge_fused": "Fused Model H + Model M (via mouse ortholog)",
    "resnik": "Resnik BMA (semantic baseline)",
    "jaccard": "Jaccard overlap (trivial floor)",
}

PERT_ORDER = {
    "subset": ["1.0", "0.7", "0.5", "0.3"],     # left-to-right = more perturbed
    "noise": ["0", "3", "10"],                   # left-to-right = more noise
    "abstract": ["0", "1", "2", "3"],            # left-to-right = more abstract
}

PERT_TITLES = {
    "subset": "α: random subset of textbook phenotypes\n(simulates incomplete penetrance)",
    "noise": "β: extra random HP terms added\n(simulates clinical comorbidity / noise)",
    "abstract": "γ: phenotypes replaced by k-th HP ancestor\n(simulates ontology paraphrase)",
}

PERT_XLABELS = {
    "subset": "Subset fraction kept",
    "noise": "Number of unrelated phenotypes added",
    "abstract": "Ancestor depth (0 = exact, 3 = great-grandparent)",
}


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--summary", required=True, type=Path,
                    help="Summary TSV from indigena_perturbation_eval.py")
    ap.add_argument("--out", required=True, type=Path)
    ap.add_argument("--metric", default="H@1",
                    help="Which column to plot (H@1, H@10, MRR, MR_mean, MR_median)")
    ap.add_argument("--also-mrr", action="store_true",
                    help="Render a side-by-side MRR variant alongside H@1")
    args = ap.parse_args()

    import matplotlib.pyplot as plt

    # rows[(pert_type, pert_param, method)] = {col: value}
    rows: dict[tuple[str, str, str], dict[str, str]] = {}
    with args.summary.open() as f:
        r = csv.DictReader(f, delimiter="\t")
        for row in r:
            key = (row["perturbation_type"], row["perturbation_param"], row["method"])
            rows[key] = row

    methods = sorted({k[2] for k in rows.keys()})
    pert_types = ["subset", "noise", "abstract"]

    args.out.parent.mkdir(parents=True, exist_ok=True)

    metrics_to_plot = [args.metric] + (["MRR"] if args.also_mrr else [])
    n_metrics = len(metrics_to_plot)

    fig, axes = plt.subplots(n_metrics, 3, figsize=(15, 4.5 * n_metrics), squeeze=False)

    for mi, metric in enumerate(metrics_to_plot):
        for pi, ptype in enumerate(pert_types):
            ax = axes[mi][pi]
            for method in methods:
                xs = []
                ys = []
                for pparam in PERT_ORDER[ptype]:
                    key = (ptype, pparam, method)
                    if key not in rows:
                        continue
                    xs.append(pparam)
                    val = float(rows[key][metric])
                    ys.append(val)
                if not xs:
                    continue
                ax.plot(xs, ys, marker="o", color=METHOD_COLORS.get(method, "black"),
                        label=METHOD_LABELS.get(method, method), linewidth=2, markersize=7)
            ax.set_title(PERT_TITLES[ptype], fontsize=10)
            ax.set_xlabel(PERT_XLABELS[ptype])
            ax.set_ylabel(metric)
            ax.grid(True, alpha=0.3)
            if pi == 0 and mi == 0:
                ax.legend(loc="best", fontsize=8, framealpha=0.9)
            # For subset, reverse x so "more perturbed" goes right
            if ptype == "subset":
                ax.invert_xaxis()
            # For H@1 / H@10 / MRR, fix y range to [0, 1]
            if metric in ("H@1", "H@10", "H@100", "MRR"):
                ax.set_ylim(-0.02, 1.02)
            # For MR, use log scale
            if metric.startswith("MR"):
                ax.set_yscale("log")

    fig.suptitle(f"Gene-ranking degradation under realistic perturbations (n={rows[next(iter(rows))]['n_queries']} queries/slot)",
                 fontsize=12, y=1.00)
    fig.tight_layout()
    fig.savefig(args.out, dpi=150, bbox_inches="tight")
    print(f"[ok] wrote {args.out}")

    # Also dump a compact text table for the paper supplementary
    txt = args.out.with_suffix(".txt")
    with txt.open("w") as f:
        f.write(f"# Perturbation eval — full summary table\n")
        f.write(f"# Source: {args.summary}\n\n")
        for ptype in pert_types:
            f.write(f"## {ptype}\n")
            cols = ["param"] + methods
            f.write("| " + " | ".join(cols) + " |\n")
            f.write("|" + "|".join(["---"] * len(cols)) + "|\n")
            for pparam in PERT_ORDER[ptype]:
                row = [pparam]
                for m in methods:
                    val = rows.get((ptype, pparam, m), {}).get(args.metric, "-")
                    row.append(val)
                f.write("| " + " | ".join(row) + " |\n")
            f.write("\n")
    print(f"[ok] wrote {txt}")


if __name__ == "__main__":
    main()
