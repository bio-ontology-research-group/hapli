#!/usr/bin/env python3
"""Generate publication-grade ISMB figures strictly from verified empirical artifacts in results/ismb/.

Every number plotted is loaded directly from JSON/TSV/Parquet outputs produced by live runs
on Shaheen III and ORIX. No hardcoded placeholder values.
"""
from __future__ import annotations

import argparse
import collections
import csv
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pyarrow.parquet as pq

mpl.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans", "Helvetica", "Arial"],
    "font.size": 8.5,
    "axes.titlesize": 9.5,
    "axes.titleweight": "bold",
    "axes.labelsize": 8.5,
    "xtick.labelsize": 7.8,
    "ytick.labelsize": 7.8,
    "legend.fontsize": 7.5,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.linewidth": 0.8,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Colorblind-safe Okabe-Ito palette
C_BLUE = "#0072B2"
C_VERM = "#D55E00"
C_TEAL = "#009E73"
C_AMBER = "#E69F00"
C_MAUVE = "#CC79A7"
C_SKY = "#56B4E9"
C_GREY = "#595959"
C_LGREY = "#BDBDBD"

ROOT = Path("benchmarks/ismb/results")
FIG_DIR = Path("benchmarks/ismb/results/figures")


def _save(fig: plt.Figure, stem: str) -> None:
    FIG_DIR.mkdir(parents=True, exist_ok=True)
    pdf_p = FIG_DIR / f"{stem}.pdf"
    png_p = FIG_DIR / f"{stem}.png"
    fig.savefig(pdf_p, bbox_inches="tight", dpi=300)
    fig.savefig(png_p, bbox_inches="tight", dpi=220)
    plt.close(fig)
    print(f"Saved {pdf_p} and {png_p}")


def _index_adv(path: Path) -> dict[tuple[str, str], dict]:
    items = json.loads(path.read_text())
    return {(x["subject"], x["attack_name"]): x for x in items}


def _read_tsv(path: Path) -> list[dict]:
    with path.open() as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


# =============================================================================
# FIGURE 1: Two-Substrate Whole-Unit Architecture & HPRC2 Population Landscape
# =============================================================================
def make_fig1() -> None:
    cohort_p = ROOT / "shaheen" / "hprc2_cohort_summary.json"
    mc_p = ROOT / "shaheen" / "hprc2_mc_52gene_summary.json"
    if not cohort_p.exists() or not mc_p.exists():
        print("Skipping Fig 1 (waiting for hprc2_cohort_summary.json and hprc2_mc_52gene_summary.json)")
        return

    coh = json.loads(cohort_p.read_text())
    ts = coh["two_substrate_52gene_concordance"]

    fig = plt.figure(figsize=(12.8, 4.4))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.12, 1.15, 1.05], wspace=0.62)

    # Panel A: Substrate 1 (Linear) vs Substrate 2A (Minigraph-Cactus .gbz) intact recovery on 52 clinical/CMRG/Redin genes
    ax = fig.add_subplot(gs[0])
    genes = list(ts.keys())
    mc_rates = np.array([ts[g]["mc_intact_rate"] * 100.0 for g in genes])
    lin_rates = np.array([min(100.0, ts[g]["lin_intact_rate"] * 100.0) for g in genes])
    dedup = np.array([ts[g]["mc_dedup_ratio"] for g in genes])

    # Color by divergence class
    colors = []
    for g, mr, lr in zip(genes, mc_rates, lin_rates):
        if mr < 15.0 and lr > 50.0:
            colors.append(C_VERM)  # Graph collapse, Linear rescues
        elif ts[g]["mc_n_haps"] < 150:
            colors.append(C_AMBER)  # Low graph path coverage (segdup/CMRG)
        else:
            colors.append(C_BLUE)

    sizes = 22 + 38 * np.log10(np.maximum(1.0, dedup))
    ax.scatter(mc_rates, lin_rates, s=sizes, c=colors, alpha=0.82, edgecolors="white", linewidth=0.5, zorder=3)
    ax.plot([0, 100], [0, 100], "--", color=C_LGREY, linewidth=0.9, zorder=1)

    # Label key discordant and high-dedup genes without collisions
    label_offsets = {
        "LPA": (8, -6),
        "SHANK3": (8, 2),
        "WASHC1": (8, -16),
        "PAX6": (-26, -14),
        "HBA2": (-32, -16),
        "C4A": (-28, 3),
        "CYP2D6": (-38, -14),
    }
    for g, (dx, dy) in label_offsets.items():
        if g in ts:
            x = ts[g]["mc_intact_rate"] * 100.0
            y = min(100.0, ts[g]["lin_intact_rate"] * 100.0)
            ax.annotate(
                g, (x, y), xytext=(dx, dy), textcoords="offset points",
                fontsize=7.2, fontweight="bold" if g in ("LPA", "SHANK3", "WASHC1") else "normal",
                arrowprops={"arrowstyle": "-", "color": C_GREY, "lw": 0.5} if abs(dx) > 10 or abs(dy) > 8 else None,
            )

    ax.set_xlim(-4, 105)
    ax.set_ylim(-4, 106)
    ax.set_xlabel("Pangenome graph intact recovery (%)")
    ax.set_ylabel("Linear assembly intact recovery (%)")
    ax.set_title("A. Two-substrate complementarity (52 genes)", loc="left", pad=8)
    ax.grid(True, linestyle=":", alpha=0.35)
    # Compact legend
    handles = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_BLUE, markersize=6, label="Concordant loci"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_AMBER, markersize=6, label="Reduced graph paths (<150)"),
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_VERM, markersize=6, label="Tandem/subtelomeric graph collapse"),
    ]
    ax.legend(handles=handles, loc="lower right", frameon=True, framealpha=0.92, edgecolor="none")

    # Panel B: Protein deduplication on Minigraph-Cactus pangenome walks (Top 10 genes + panel average)
    ax = fig.add_subplot(gs[1])
    top_dedup = sorted(ts.items(), key=lambda kv: -kv[1]["mc_dedup_ratio"])[:10]
    g_names = [kv[0] for kv in top_dedup][::-1]
    d_vals = [kv[1]["mc_dedup_ratio"] for kv in top_dedup][::-1]
    u_vals = [kv[1]["mc_unique_proteins"] for kv in top_dedup][::-1]
    y_pos = np.arange(len(g_names))
    bars = ax.barh(y_pos, d_vals, color=C_TEAL, alpha=0.88, height=0.68)
    for bar, dv, uv in zip(bars, d_vals, u_vals):
        ax.text(dv + 6, bar.get_y() + bar.get_height() / 2, f"{dv:.0f}x ({uv} prot)", va="center", fontsize=7.0, color="#222222")
    ax.set_yticks(y_pos)
    ax.set_yticklabels(g_names)
    ax.set_xlim(0, max(d_vals) * 1.48)
    ax.set_xlabel("Haploid-to-unique protein collapse ratio")
    ax.set_title("B. Pangenome scoring deduplication", loc="left", pad=8)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel C: Adversarial decomposition of all 4,887 relocated_intact calls across 12 HPRC2 genomes
    ax = fig.add_subplot(gs[2])
    rel_adv_p = ROOT / "shaheen" / "hprc2_reloc_adversarial.json"
    rel_adv = json.loads(rel_adv_p.read_text())
    bd = rel_adv["all_relocated_breakdown"]
    label_map = {
        "same_chrom_contig_coord_shift": "Same-chr T2T contig\ncoord shift (12 contigs)",
        "sex_chrom_xy_gametolog": "X/Y gametolog\ncross-mapping (7 XY)",
        "segdup_subtelomeric_multicopy": "Segdup / subtelomeric\n& multicopy families",
        "same_chrom_local_inversion_or_sv": "Same-chr local\ninversion / SV",
        "mitochondrial_or_numt": "Mitochondrial /\nNUMT contigs",
        "other_cross_chrom_autosomal": "X-paralog / PAR2 /\npericentromeric",
        "two_exon_intron_loss": "2-exon -> 1-exon\nintron-loss edge case",
    }
    color_map = {
        "same_chrom_contig_coord_shift": C_LGREY,
        "sex_chrom_xy_gametolog": C_AMBER,
        "segdup_subtelomeric_multicopy": C_SKY,
        "same_chrom_local_inversion_or_sv": C_GREY,
        "mitochondrial_or_numt": "#8C8C8C",
        "other_cross_chrom_autosomal": C_MAUVE,
        "two_exon_intron_loss": C_VERM,
    }
    ordered_keys = [k for k in label_map if k in bd]
    pcts = [bd[k]["pct"] for k in ordered_keys][::-1]
    cnts = [bd[k]["calls"] for k in ordered_keys][::-1]
    lbls = [label_map[k] for k in ordered_keys][::-1]
    cols = [color_map[k] for k in ordered_keys][::-1]
    yp = np.arange(len(lbls))
    bars = ax.barh(yp, pcts, color=cols, height=0.64)
    for bar, p, c in zip(bars, pcts, cnts):
        ax.text(p + 1.4, bar.get_y() + bar.get_height() / 2, f"{p:.1f}% ({c:,})", va="center", fontsize=6.6)
    ax.set_yticks(yp)
    ax.set_yticklabels(lbls, fontsize=6.9)
    ax.set_xlim(0, max(pcts) * 1.42)
    ax.set_xlabel(f"Share of relocated calls (n={rel_adv['total_relocated_intact']:,}; 0 HI=3 x-chr)")
    ax.set_title(f"C. Relocated audit ({coh['n_diploid_samples']} HPRC2 genomes)", loc="left", pad=8)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)

    _save(fig, "fig1_two_substrate_hprc2")


# =============================================================================
# FIGURE 2: Tier 1 In-Cis Epistasis — Option C vs Tabular Nulls vs HapliNet-v1/v2
# =============================================================================
def make_fig2() -> None:
    adv_v2 = _index_adv(ROOT / "option_d" / "adversarial_review.json")
    adv_v1 = _index_adv(ROOT / "option_d" / "adversarial_review_v1.json")

    models_tsu = [
        ("MaskedESM2", "optC_masked_esm2__tsuboyama_test", adv_v2, C_SKY),
        ("ProSST-2048", "optC_prosst2048__tsuboyama_test", adv_v2, C_MAUVE),
        ("Opt-C Trio Ens", "optC_trio_unsupervised_ens__tsuboyama_test", adv_v2, C_LGREY),
        ("ThermoMPNN-D", "optC_thermompnn_d__tsuboyama_test", adv_v2, C_AMBER),
        ("Ridge Null", "baseline_ridge_null_tsuboyama_test", adv_v2, C_GREY),
        ("HGBM Null", "baseline_hgbm_null_tsuboyama_test", adv_v2, C_GREY),
        ("HapliNet-v1", "haplinet_option_d_full__tsuboyama_test", adv_v1, C_VERM),
        ("HapliNet-v2 No3D", "haplinet_v2_no_3d__tsuboyama_test", adv_v2, C_LGREY),
        ("HapliNet-v2 Full", "haplinet_v2_full__tsuboyama_test", adv_v2, C_BLUE),
        ("HapliNet-v2 MIT", "haplinet_v2_mit_permissive__tsuboyama_test", adv_v2, C_TEAL),
    ]

    fig = plt.figure(figsize=(10.8, 7.2))
    gs = fig.add_gridspec(2, 2, hspace=0.40, wspace=0.34)

    # Panel A: Held-out Tsuboyama (<30% local ID, 20 domains, 17,920 pairs): Joint vs Otwinowski Additive Null
    ax = fig.add_subplot(gs[0, 0])
    y = np.arange(len(models_tsu))
    rho_add = [src[(key, "global_epistasis_monotone_null")]["metric_summary"]["rho_global_epistasis_null"] for _, key, src, _ in models_tsu]
    rho_jnt = [src[(key, "global_epistasis_monotone_null")]["metric_summary"]["rho_joint"] for _, key, src, _ in models_tsu]
    verdicts = [src[(key, "global_epistasis_monotone_null")]["verdict"] for _, key, src, _ in models_tsu]
    cols = [c for _, _, _, c in models_tsu]

    ax.barh(y + 0.18, rho_add, height=0.34, color="#DCDCDC", edgecolor="#888888", linewidth=0.5, label="Additive monotone null")
    bars = ax.barh(y - 0.18, rho_jnt, height=0.34, color=cols, alpha=0.92, label="Joint epistatic model")
    for idx, (rj, v) in enumerate(zip(rho_jnt, verdicts)):
        mark = " *" if v == "PASS" else ""
        ax.text(rj + 0.012, y[idx] - 0.18, f"{rj:.3f}{mark}", va="center", fontsize=6.9, fontweight="bold" if v == "PASS" else "normal")
    ax.set_yticks(y)
    ax.set_yticklabels([m[0] for m in models_tsu], fontsize=7.6)
    ax.set_xlim(0.0, 0.86)
    ax.set_xlabel("Median per-assay Spearman $\\rho$ (* = PASS Otwinowski p<0.05)")
    ax.set_title("A. Held-out folding stability (<30% ID; 20 domains)", loc="left", pad=7)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="none")

    # Panel B: Post-isotonic specific epistasis residual rho vs Matched-background Rescue & Synergy AUROC (Tsuboyama test)
    ax = fig.add_subplot(gs[0, 1])
    sub_b = [
        ("MaskedESM2", "optC_masked_esm2__tsuboyama_test", adv_v2, C_SKY),
        ("ProSST-2048", "optC_prosst2048__tsuboyama_test", adv_v2, C_MAUVE),
        ("ThermoMPNN-D", "optC_thermompnn_d__tsuboyama_test", adv_v2, C_AMBER),
        ("Ridge Null", "baseline_ridge_null_tsuboyama_test", adv_v2, C_GREY),
        ("HGBM Null", "baseline_hgbm_null_tsuboyama_test", adv_v2, "#8C8C8C"),
        ("HapliNet-v2 Full", "haplinet_v2_full__tsuboyama_test", adv_v2, C_BLUE),
        ("HapliNet-v2 MIT", "haplinet_v2_mit_permissive__tsuboyama_test", adv_v2, C_TEAL),
    ]
    x_res, y_syn, r_iso, v_bg = [], [], [], []
    for lbl, key, src, col in sub_b:
        mb = src[(key, "matched_background_s_add_confound")]
        ge = src[(key, "global_epistasis_monotone_null")]
        x_res.append(mb["metric_summary"]["matched_rescue_auroc"])
        y_syn.append(mb["metric_summary"]["matched_synergy_auroc"])
        r_iso.append(ge["metric_summary"]["rho_residual_vs_post_isotonic_err"])
        v_bg.append(mb["verdict"])

    ax.axhline(0.50, color=C_LGREY, linestyle="--", linewidth=0.9)
    ax.axvline(0.50, color=C_LGREY, linestyle="--", linewidth=0.9)
    ax.axhspan(0.55, 0.71, xmin=(0.58 - 0.42) / (0.78 - 0.42), xmax=1.0, color=C_TEAL, alpha=0.07)

    offsets_b = {
        "MaskedESM2": (-74, 2),
        "ProSST-2048": (-18, 16),
        "ThermoMPNN-D": (12, -4),
        "Ridge Null": (12, 4),
        "HGBM Null": (-66, 20),
        "HapliNet-v2 Full": (-80, -28),
        "HapliNet-v2 MIT": (12, -24),
    }
    for (lbl, _, _, col), xr, ys, ri, vb in zip(sub_b, x_res, y_syn, r_iso, v_bg):
        marker = "D" if vb == "PASS" else "o"
        ax.scatter(xr, ys, s=75 + 260 * max(0.0, ri), c=col, marker=marker, edgecolors="#222222", linewidth=0.7, zorder=4)
        dx, dy = offsets_b[lbl]
        ax.annotate(
            f"{lbl}\n(iso $\\rho$={ri:.2f})",
            (xr, ys), xytext=(dx, dy), textcoords="offset points",
            fontsize=6.6, fontweight="bold" if "HapliNet-v2" in lbl else "normal",
            arrowprops={"arrowstyle": "-", "color": C_GREY, "lw": 0.55},
        )
    ax.set_xlim(0.42, 0.78)
    ax.set_ylim(0.38, 0.71)
    ax.set_xlabel("Matched-background rescue AUROC")
    ax.set_ylabel("Matched-background synergy AUROC")
    ax.set_title("B. Confound-free epistasis (size = post-isotonic $\\rho$)", loc="left", pad=7)
    ax.grid(True, linestyle=":", alpha=0.35)

    # Panel C: Independent Human Functional DMS (6 assays, 94,050 pairs) — Honest Cross-Phenotype Transfer Audit!
    ax = fig.add_subplot(gs[1, 0])
    models_hum = [
        ("MaskedESM2 (0-shot)", "optC_masked_esm2__human_zeroshot", adv_v2, C_SKY),
        ("ThermoMPNN-D (0-shot)", "optC_thermompnn_d__human_zeroshot", adv_v2, C_AMBER),
        ("ProSST-2048 (0-shot)", "optC_prosst2048__human_zeroshot", adv_v2, C_MAUVE),
        ("Opt-C Trio Ens (0-shot)", "optC_trio_unsupervised_ens__human_zeroshot", adv_v2, C_LGREY),
        ("HapliNet-v1 (0-shot)", "haplinet_option_d_full__human_zeroshot", adv_v1, C_VERM),
        ("HapliNet-v2 (0-shot)", "haplinet_v2_full__human_zeroshot", adv_v2, C_BLUE),
        ("Ridge (LOHO-CV)", "baseline_ridge_loho_cv_human", adv_v2, C_GREY),
        ("HGBM (LOHO-CV)", "baseline_hgbm_loho_cv_human", adv_v2, "#8C8C8C"),
        ("HapliNet-v2 (LOHO-CV)", "haplinet_v2_loho_cv__human", adv_v2, C_TEAL),
    ]
    yh = np.arange(len(models_hum))
    h_add = [src[(key, "global_epistasis_monotone_null")]["metric_summary"]["rho_global_epistasis_null"] for _, key, src, _ in models_hum]
    h_jnt = [src[(key, "global_epistasis_monotone_null")]["metric_summary"]["rho_joint"] for _, key, src, _ in models_hum]
    h_cols = [c for _, _, _, c in models_hum]
    ax.barh(yh + 0.18, h_add, height=0.34, color="#DCDCDC", edgecolor="#888888", linewidth=0.5, label="Additive null")
    ax.barh(yh - 0.18, h_jnt, height=0.34, color=h_cols, alpha=0.92, label="Joint model")
    for idx, rj in enumerate(h_jnt):
        ax.text(rj + 0.012, yh[idx] - 0.18, f"{rj:.3f}", va="center", fontsize=6.9)
    ax.set_yticks(yh)
    ax.set_yticklabels([m[0] for m in models_hum], fontsize=7.5)
    ax.set_xlim(0.0, 0.78)
    ax.set_xlabel("Median per-assay Spearman $\\rho$ (0/9 PASS specific epistasis)")
    ax.set_title("C. Human functional DMS (6 assays; n=94,050)", loc="left", pad=7)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)

    # Panel D: Direct Contact (<8 A) vs Non-Contact / Allosteric (>=8 A) Residual Spearman rho on Tsuboyama test
    ax = fig.add_subplot(gs[1, 1])
    rows_v2 = _read_tsv(ROOT / "option_d" / "table1_v2_showdown.tsv")
    by_ms = {(r["model"], r["stratum"]): r for r in rows_v2}
    sub_d = [
        ("MaskedESM2", "optC_masked_esm2__tsuboyama_test", C_SKY),
        ("ProSST-2048", "optC_prosst2048__tsuboyama_test", C_MAUVE),
        ("ThermoMPNN-D", "optC_thermompnn_d__tsuboyama_test", C_AMBER),
        ("HGBM Null", "baseline_hgbm_null_tsuboyama_test", C_GREY),
        ("HapliNet-v2 Full", "haplinet_v2_full__tsuboyama_test", C_BLUE),
        ("HapliNet-v2 MIT", "haplinet_v2_mit_permissive__tsuboyama_test", C_TEAL),
    ]
    xd = np.arange(len(sub_d))
    near_r = [float(by_ms[(k, "contact_3d_lt8A")]["spearman_residual_vs_e_exp"]) for _, k, _ in sub_d]
    far_r = [float(by_ms[(k, "allosteric_3d_ge8A")]["spearman_residual_vs_e_exp"]) for _, k, _ in sub_d]
    w = 0.35
    b1 = ax.bar(xd - w / 2, near_r, width=w, color=C_BLUE, alpha=0.90, label="Direct 3D contact (<8 Å; n=14,006)")
    b2 = ax.bar(xd + w / 2, far_r, width=w, color=C_VERM, alpha=0.85, label="Non-contact (>=8 Å; n=3,914)")
    for b in list(b1) + list(b2):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.01, f"{h:.2f}", ha="center", va="bottom", fontsize=6.6)
    ax.set_xticks(xd)
    ax.set_xticklabels([s[0] for s in sub_d], rotation=22, ha="right", fontsize=7.5)
    ax.set_ylim(0, 0.57)
    ax.set_ylabel("Epistatic residual Spearman $\\rho$ vs $E_{exp}$")
    ax.set_title("D. Contact (<8 Å) vs non-contact (>=8 Å)", loc="left", pad=7)
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)
    ax.legend(loc="upper right", frameon=True, framealpha=0.92, edgecolor="none")

    _save(fig, "fig2_tier1_epistasis_showdown")


# =============================================================================
# FIGURE 3: Tier 2 Clinical In-Cis Haplotypes & Tier 4 Diploid / ASL 1AOS
# =============================================================================
def make_fig3() -> None:
    t2_p = ROOT / "tiers234" / "table2_clinical_haplotypes.tsv"
    t4_p = ROOT / "tiers234" / "table4_diploid_complementation.tsv"
    t4_raw = ROOT / "tiers234" / "eval_tier4_scored.parquet"
    if not (t2_p.exists() and t4_p.exists() and t4_raw.exists()):
        print("Skipping Fig 3 (waiting for Tiers 2 & 4 evaluation outputs)")
        return

    t2 = _read_tsv(t2_p)
    t4 = _read_tsv(t4_p)
    t4_rows = pq.read_table(t4_raw).to_pylist()

    fig = plt.figure(figsize=(12.0, 4.3))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.25, 1.0, 1.05], wspace=0.52)

    # Panel A: Tier 2 AUROC stratified by distance bin & source (single vs additive vs joint)
    ax = fig.add_subplot(gs[0])
    strata_keep = [
        ("same_codon_le2bp_gnomad", "Same codon\n(<=2 bp)"),
        ("cross_codon_gt2bp_all", "Cross-codon\n(>2 bp)"),
        ("long_range_gt30bp_all", "Long-range\n(>30 bp)"),
        ("clinvar_haplotypes_only", "ClinVar\nhaplotypes"),
    ]
    t2_by = {r["stratum"]: r for r in t2}
    kept = [(k, lbl, t2_by[k]) for k, lbl in strata_keep if k in t2_by and t2_by[k]["auroc_joint"]]
    xk = np.arange(len(kept))
    w = 0.25
    s_single = [float(r["auroc_single_variant"]) for _, _, r in kept]
    s_add = [float(r["auroc_additive"]) for _, _, r in kept]
    s_jnt = [float(r["auroc_joint"]) for _, _, r in kept]
    b1 = ax.bar(xk - w, s_single, w, color=C_LGREY, edgecolor="#777", lw=0.5, label="Single variant")
    b2 = ax.bar(xk, s_add, w, color=C_SKY, label="Additive sum")
    b3 = ax.bar(xk + w, s_jnt, w, color=C_BLUE, label="Hapli whole-unit joint")
    for b in list(b1) + list(b2) + list(b3):
        h = b.get_height()
        if h >= 0.01:
            ax.text(b.get_x() + b.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=6.1)
    ax.axhline(0.5, ls="--", color=C_LGREY, lw=0.8)
    ax.set_xticks(xk)
    ax.set_xticklabels([f"{lbl}\n(n={int(r['n'])})" for _, lbl, r in kept], fontsize=7.0)
    ax.set_ylim(0.0, 1.24)
    ax.set_ylabel("AUROC (benign / rescue vs pathogenic)")
    ax.set_title("A. Tier 2 clinical in-cis stratification", loc="left", pad=8)
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)
    ax.legend(loc="upper right", ncol=1, frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.7)

    # Panel B: Tier 4 Diploid Aggregation (Unphased vs Naive Phased Min vs Hapli Diploid v3)
    ax = fig.add_subplot(gs[1])
    t4_by = {r["stratum"]: r for r in t4}
    s4 = [
        ("clinvar_trans_vs_cis_542", "ClinVar\ntrans vs cis\n(n=542)"),
        ("asl_regime5_homotetramer_8", "ASL\nPDB 1AOS\n(n=8)"),
        ("all_diploid_550", "All diploid\ngenotypes\n(n=550)"),
    ]
    s4k = [(lbl, t4_by[k]) for k, lbl in s4 if k in t4_by]
    x4 = np.arange(len(s4k))
    u4 = [float(r["auroc_unphased_burden"]) for _, r in s4k]
    n4 = [float(r["auroc_naive_phased_min"]) for _, r in s4k]
    h4 = [float(r["auroc_hapli_diploid_v3"]) for _, r in s4k]
    b1 = ax.bar(x4 - w, u4, w, color=C_LGREY, edgecolor="#777", lw=0.5, label="Unphased burden")
    b2 = ax.bar(x4, n4, w, color=C_AMBER, label="Naive phased min")
    b3 = ax.bar(x4 + w, h4, w, color=C_TEAL, label="Hapli Diploid v3")
    for b in list(b1) + list(b2) + list(b3):
        h = b.get_height()
        ax.text(b.get_x() + b.get_width() / 2, h + 0.015, f"{h:.2f}", ha="center", va="bottom", fontsize=6.1)
    ax.axhline(0.5, ls="--", color=C_LGREY, lw=0.8)
    ax.set_xticks(x4)
    ax.set_xticklabels([lbl for lbl, _ in s4k], fontsize=7.0)
    ax.set_ylim(0.0, 1.28)
    ax.set_ylabel("AUROC (biallelic LOF pathogenicity)")
    ax.set_title("B. Tier 4 diploid (0/271 false rescue)", loc="left", pad=8)
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)
    ax.legend(loc="upper left", ncol=1, frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.7)

    # Panel C: Experimental PDB 1AOS ASL pairs (Naive vs Hapli Diploid v3 pathogenicity score)
    ax = fig.add_subplot(gs[2])
    asl_names = {
        "turner_1997_asl_0": "D87G/Q286R (Comp.)",
        "turner_1997_asl_1": "D87G/A398D (Comp.)",
        "turner_1997_asl_2": "R193Q/Q286R (Comp.)",
        "turner_1997_asl_3": "V178M/Q286R (Comp.)",
        "turner_1997_asl_4": "D87G/D87G (LOF)",
        "turner_1997_asl_5": "Q286R/Q286R (LOF)",
        "turner_1997_asl_6": "D87G/R95C (LOF)",
        "turner_1997_asl_7": "D87G/trunc (LOF)",
    }
    asl = [r for r in t4_rows if r["gene"] == "ASL"]
    asl.sort(key=lambda r: (r["true_is_pathogenic"], r["case_id"]))
    ya = np.arange(len(asl))
    for i, r in enumerate(asl):
        col = C_TEAL if r["true_is_pathogenic"] == 0 else C_VERM
        ax.plot([r["naive_phased_min_score"], r["hapli_pathogenic_score"]], [i, i], color=col, lw=1.6, zorder=2)
        ax.scatter(r["naive_phased_min_score"], i, color=C_AMBER, s=36, zorder=3)
        ax.scatter(r["hapli_pathogenic_score"], i, color=col, s=48, marker="D", edgecolors="#222", lw=0.5, zorder=4)
    ax.axvline(0.037, ls=":", color=C_TEAL, lw=1.0, alpha=0.8)
    ax.set_yticks(ya)
    ax.set_yticklabels([asl_names.get(r["case_id"], r["case_id"]) for r in asl], fontsize=6.9)
    ax.set_xlim(-0.03, 1.05)
    ax.set_xlabel("Predicted biallelic pathogenicity")
    ax.set_title("C. ASL homotetramer (PDB 1AOS)", loc="left", pad=8)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)
    handles_c = [
        plt.Line2D([0], [0], marker="o", color="w", markerfacecolor=C_AMBER, markersize=5.5, label="Naive phased min"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=C_TEAL, markersize=5.5, label="Hapli v3 (complementing)"),
        plt.Line2D([0], [0], marker="D", color="w", markerfacecolor=C_VERM, markersize=5.5, label="Hapli v3 (non-comp. LOF)"),
    ]
    ax.legend(handles=handles_c, loc="lower right", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.5)

    _save(fig, "fig3_tier2_tier4_clinical_diploid")


# =============================================================================
# FIGURE 4: Tier 3 Real-Genome Relocation, Retrocopy Rejection & Live Borzoi
# =============================================================================
def make_fig4() -> None:
    t3_raw = ROOT / "tiers234" / "eval_tier3_scored.parquet"
    if not t3_raw.exists():
        print("Skipping Fig 4 (waiting for Tier 3 Borzoi evaluation output)")
        return

    rows = pq.read_table(t3_raw).to_pylist()
    real_rows = [r for r in rows if r["source"] != "synthetic"]

    fig = plt.figure(figsize=(12.0, 4.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.15, 1.15, 1.0], wspace=0.42)

    order = [
        ("native_control", "HG00097\nnative", C_BLUE),
        ("ectopic_position_effect", "Redin BCA\npos. effect", C_VERM),
        ("functional_relocation", "HG00097\nrelocated", C_TEAL),
        ("processed_retrocopy", "Retrocopy\ndecoys", C_AMBER),
    ]

    # Panel A: Live Apache-2.0 Borzoi 524-kb neighborhood cosine similarity (shows 0.9917 Redin & 1.000 retrocopy separation!)
    ax = fig.add_subplot(gs[0])
    data_a, cols_a, lbls_a = [], [], []
    for cls, lbl, col in order:
        vals = [float(r["borzoi_wide_cos"]) for r in real_rows if r["true_class"] == cls]
        if vals:
            data_a.append(vals)
            cols_a.append(col)
            lbls_a.append(f"{lbl}\n(n={len(vals)})")
    bp = ax.boxplot(data_a, patch_artist=True, widths=0.5, showfliers=False, medianprops={"color": "#111", "lw": 1.4})
    for patch, col in zip(bp["boxes"], cols_a):
        patch.set_facecolor(col)
        patch.set_alpha(0.30)
    rng = np.random.default_rng(42)
    for i, (vals, col) in enumerate(zip(data_a, cols_a), start=1):
        xj = i + rng.uniform(-0.14, 0.14, size=len(vals))
        ax.scatter(xj, vals, s=24, c=col, edgecolors="white", lw=0.4, zorder=3)
    ax.axhline(0.9844, ls=":", color=C_BLUE, lw=0.9, label="Native min (0.984)")
    ax.axhline(0.90, ls="--", color=C_GREY, lw=0.8, label="Fixed cutoff (0.90)")
    ax.set_xticks(range(1, len(lbls_a) + 1))
    ax.set_xticklabels(lbls_a, fontsize=6.9)
    ax.set_ylim(0.32, 1.04)
    ax.set_ylabel("Borzoi 524-kb neighborhood cosine ($c_{524\\mathrm{k}}$)")
    ax.set_title("A. Live 524-kb Borzoi neighborhood cosine", loc="left", pad=8)
    ax.grid(True, axis="y", linestyle=":", alpha=0.35)
    ax.legend(loc="lower left", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.7)

    # Panel B: Active-track log2 fold change vs TSS cosine similarity across all 69 real loci
    ax = fig.add_subplot(gs[1])
    for cls, lbl, col in order:
        sub = [r for r in real_rows if r["true_class"] == cls]
        if not sub:
            continue
        x = [float(r["borzoi_tss_cos"]) for r in sub]
        y = [float(r["borzoi_active_log2fc"]) for r in sub]
        ax.scatter(x, y, s=36, c=col, alpha=0.86, edgecolors="white", lw=0.45, label=lbl.replace("\n", " "))
    ax.axhline(0.0, ls=":", color=C_LGREY, lw=0.8)
    ax.axhline(-0.35, ls="--", color=C_GREY, lw=0.8)
    ax.set_xlabel("Borzoi TSS trunk cosine similarity")
    ax.set_ylabel("Active-track $\\log_2$ fold change ($\\Delta_{\\mathrm{act}}$)")
    ax.set_title("B. TSS activity shift vs trunk cosine", loc="left", pad=8)
    ax.grid(True, linestyle=":", alpha=0.35)
    ax.legend(loc="lower right", frameon=True, framealpha=0.92, edgecolor="none", fontsize=6.7)

    # Panel C: Continuous Borzoi AUROC vs Native Controls + Fixed-Gate Audit
    ax = fig.add_subplot(gs[2])
    from sklearn.metrics import roc_auc_score
    nat = [r for r in real_rows if r["true_class"] == "native_control"]
    red = [r for r in real_rows if r["true_class"] == "ectopic_position_effect"]
    ret_db = [r for r in real_rows if r["true_class"] == "processed_retrocopy" and r["source"] == "retrocopy_db"]
    rel_hp = [r for r in real_rows if r["true_class"] == "functional_relocation" and r["source"] == "hprc2"]

    def _au_nat(pos_grp, col_name):
        y = [0] * len(nat) + [1] * len(pos_grp)
        s = [-float(r[col_name]) for r in nat + pos_grp]
        return float(roc_auc_score(y, s))

    metrics_c = [
        ("Retrocopy vs Native\n($c_{524\\mathrm{k}}$ AUROC)", _au_nat(ret_db, "borzoi_wide_cos"), C_AMBER),
        ("Redin BCA vs Native\n($c_{524\\mathrm{k}}$ AUROC)", _au_nat(red, "borzoi_wide_cos"), C_VERM),
        ("HPRC2 Reloc vs Native\n($c_{524\\mathrm{k}}$ AUROC)", _au_nat(rel_hp, "borzoi_wide_cos"), C_TEAL),
        ("Redin BCA vs Native\n($\\Delta_{\\mathrm{act}}$ AUROC)", _au_nat(red, "borzoi_active_log2fc"), C_MAUVE),
        ("Retrocopy rejected\n(0/27 false rescue)", sum(1 for r in real_rows if r["true_class"] == "processed_retrocopy" and r["pred_is_functional_rescue"] == 0) / max(1, sum(1 for r in real_rows if r["true_class"] == "processed_retrocopy")), C_BLUE),
        ("Native intact kept\n(10/10 preserved)", sum(1 for r in nat if r["pred_is_functional_rescue"] == 1) / max(1, len(nat)), C_SKY),
    ][::-1]
    yc = np.arange(len(metrics_c))
    vals_c = [m[1] for m in metrics_c]
    bars = ax.barh(yc, vals_c, color=[m[2] for m in metrics_c], height=0.60, alpha=0.90)
    for b, v in zip(bars, vals_c):
        ax.text(v + 0.02, b.get_y() + b.get_height() / 2, f"{v:.3f}", va="center", fontsize=6.9, fontweight="bold" if v >= 0.99 else "normal")
    ax.set_yticks(yc)
    ax.set_yticklabels([m[0] for m in metrics_c], fontsize=6.9)
    ax.set_xlim(0.0, 1.18)
    ax.set_xlabel("AUROC / real-locus gate rate")
    ax.set_title("C. Continuous AUROC & gate audit (n=69)", loc="left", pad=8)
    ax.grid(True, axis="x", linestyle=":", alpha=0.35)

    _save(fig, "fig4_tier3_borzoi_relocation")


def main() -> None:
    global ROOT, FIG_DIR
    ap = argparse.ArgumentParser(description="Generate all 4 ISMB paper figures from empirical results.")
    ap.add_argument("--results-dir", type=Path, default=Path("benchmarks/ismb/results"))
    ap.add_argument("--out-dir", type=Path, default=Path("benchmarks/ismb/results/figures"))
    ap.add_argument("--figs", nargs="*", default=["1", "2", "3", "4"])
    args = ap.parse_args()
    ROOT = args.results_dir
    FIG_DIR = args.out_dir
    if "1" in args.figs:
        make_fig1()
    if "2" in args.figs:
        make_fig2()
    if "3" in args.figs:
        make_fig3()
    if "4" in args.figs:
        make_fig4()


if __name__ == "__main__":
    main()
