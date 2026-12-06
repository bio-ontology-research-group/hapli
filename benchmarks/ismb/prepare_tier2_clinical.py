#!/usr/bin/env python3
"""
Tier 2 Benchmark Preparation — Clinical & Population Complex Alleles, MNV Rescue & ClinVar Haplotypes.

Public sources (zero dbGaP, converted into ONE Parquet `bench_tier2.parquet`, raw dumps purged):
  1. gnomAD v2.1 coding MNVs (`gnomad_mnv_coding.tsv`, 12.7 MB public GCS; Wang et al. 2020):
     - Rescued nonsense MNVs (Case 2b: individual SNV = stop_gained, joint MNV = missense/syn; ~2,035 rows)
     - Gained nonsense MNVs (Case 3b: individual SNVs = non-LoF, joint MNV = stop_gained; ~457 rows)
     - Changed / partially changed missense MNVs (~18k rows)
     Explicitly stores `bp_distance` so the Adversarial Gate stratifies same-codon (<=2 bp) vs cross-codon!
  2. ClinVar `Haplotype` complex alleles (`variation_allele.txt.gz` + `submission_summary.txt.gz`
     + `variant_summary.txt.gz`):
     - Joins `Type == "Haplotype"` VariationIDs to their clinical significance and constituent single
       alleles to identify discordant in-cis rescue & in-cis synergy clinical haplotypes!
  3. Curated literature gold-standard human long-range cis-rescue & cis-synergy cases (strictly held-out):
     - TP53 second-site suppressors (Baroni et al. 2004, PNAS)
     - CFTR F508del revertant rescue (Carrozzo et al. 2025, Mol Ther; R553Q, R555K, R1070W)
     - ABCA4 long-range complex alleles (Zernant et al. 2017, J Med Genet; c.[2588G>C;5603A>T])
"""

from __future__ import annotations

import argparse
import csv
import gzip
import logging
import shutil
import urllib.request
from collections import defaultdict
from pathlib import Path
from typing import Any

import pyarrow as pa
import pyarrow.parquet as pq

from hapli.core.storage import verify_parquet_and_purge

logger = logging.getLogger(__name__)

GNOMAD_MNV_URL = "https://storage.googleapis.com/gcp-public-data--gnomad/release/2.1/mnv/gnomad_mnv_coding.tsv"
CLINVAR_SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
CLINVAR_VAR_ALLELE_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variation_allele.txt.gz"
CLINVAR_SUBMISSION_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/submission_summary.txt.gz"

# Ground-truth curated human long-range cis-rescue & cis-synergy showcase (strictly held-out test!)
CURATED_HUMAN_COMPLEX_ALLELES: list[dict[str, Any]] = [
    {"source": "baroni_2004_tp53", "gene": "TP53", "regime": "cis_rescue", "variants": "p.Val143Ala;p.Asn239Tyr", "bp_distance": 288, "seq_sep": 96, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "Global suppressor N239Y rescues destabilizing hotspot V143A"},
    {"source": "baroni_2004_tp53", "gene": "TP53", "regime": "cis_rescue", "variants": "p.Gly245Ser;p.Asn239Tyr", "bp_distance": 18, "seq_sep": 6, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "N239Y suppresses G245S DNA-binding defect"},
    {"source": "baroni_2004_tp53", "gene": "TP53", "regime": "cis_rescue", "variants": "p.Arg249Ser;p.His168Arg", "bp_distance": 243, "seq_sep": 81, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "H168R rescues L3 loop conformation disrupted by R249S"},
    {"source": "baroni_2004_tp53", "gene": "TP53", "regime": "cis_rescue", "variants": "p.Val143Ala;p.Asn268Asp", "bp_distance": 375, "seq_sep": 125, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "N268D stabilizes beta-sandwich against V143A"},
    {"source": "carrozzo_2025_cftr", "gene": "CFTR", "regime": "cis_rescue", "variants": "p.Phe508del;p.Arg1070Trp", "bp_distance": 1686, "seq_sep": 562, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "R1070W restores NBD1-ICL4 3D interface 562 aa away from F508del"},
    {"source": "carrozzo_2025_cftr", "gene": "CFTR", "regime": "cis_rescue", "variants": "p.Phe508del;p.Arg553Gln", "bp_distance": 135, "seq_sep": 45, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "R553Q cis-revertant rescues F508del folding/trafficking"},
    {"source": "carrozzo_2025_cftr", "gene": "CFTR", "regime": "cis_rescue", "variants": "p.Phe508del;p.Arg555Lys", "bp_distance": 141, "seq_sep": 47, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "R555K cis-revertant restores F508del NBD1 stability"},
    {"source": "carrozzo_2025_cftr", "gene": "CFTR", "regime": "cis_rescue", "variants": "p.Phe508del;p.Gly550Glu", "bp_distance": 126, "seq_sep": 42, "single_label": "pathogenic", "haplotype_label": "benign_rescued", "notes": "G550E cis-suppressor rescues F508del maturation"},
    {"source": "zernant_2017_abca4", "gene": "ABCA4", "regime": "cis_synergy", "variants": "p.Gly863Ala;p.Asn1868Ile", "bp_distance": 3015, "seq_sep": 1005, "single_label": "benign_hypomorphic", "haplotype_label": "pathogenic", "notes": "Iconic >1000 aa complex allele in Stargardt disease (c.[2588G>C;5603A>T])"},
    {"source": "zernant_2017_abca4", "gene": "ABCA4", "regime": "cis_synergy", "variants": "p.Leu541Pro;p.Ala1038Val", "bp_distance": 1491, "seq_sep": 497, "single_label": "benign_hypomorphic", "haplotype_label": "pathogenic", "notes": "Classic ABCA4 complex allele (c.[1622T>C;3113C>T]) with synergistic ATPase loss"},
    {"source": "cftr_complex", "gene": "CFTR", "regime": "cis_synergy", "variants": "p.Arg74Trp;p.Asp1270Asn", "bp_distance": 3588, "seq_sep": 1196, "single_label": "benign_hypomorphic", "haplotype_label": "pathogenic", "notes": "Long-range CFTR complex allele impairing channel biogenesis"},
    {"source": "cftr_complex", "gene": "CFTR", "regime": "cis_synergy", "variants": "p.Arg74Trp;p.Val201Met;p.Asp1270Asn", "bp_distance": 3588, "seq_sep": 1196, "single_label": "benign_hypomorphic", "haplotype_label": "pathogenic", "notes": "Triple-hit CFTR complex allele"},
]


def _download(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    logger.info("Downloading %s -> %s", url, dest)
    req = urllib.request.Request(url, headers={"User-Agent": "hapli-ismb-bench/1.0"})
    with urllib.request.urlopen(req, timeout=180) as r, dest.open("wb") as fh:
        shutil.copyfileobj(r, fh, length=1 << 20)
    return dest


def _snv_bp_distance(snv1: str, snv2: str) -> int:
    try:
        p1 = int(snv1.split("-")[1])
        p2 = int(snv2.split("-")[1])
        return abs(p2 - p1)
    except (IndexError, ValueError):
        return 1


def ingest_gnomad_mnvs(raw_dir: Path) -> list[dict[str, Any]]:
    """Extract rescued-nonsense (Case 2b), gained-nonsense (Case 3b), and changed-missense coding MNVs."""
    tsv = _download(GNOMAD_MNV_URL, raw_dir / "gnomad_mnv_coding.tsv")
    rows: list[dict[str, Any]] = []
    with tsv.open() as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            cat = (r.get("categ") or r.get("category") or "").strip()
            if cat not in ("Rescued nonsense", "Gained nonsense", "Changed missense", "Partially changed missense"):
                continue
            if cat == "Rescued nonsense":
                regime = "cis_rescue_mnv"
                s_lbl, h_lbl = "pathogenic", "benign_rescued"
            elif cat == "Gained nonsense":
                regime = "cis_synergy_mnv"
                s_lbl, h_lbl = "benign", "pathogenic"
            else:
                regime = "changed_missense_mnv"
                s_lbl, h_lbl = "missense", "changed_missense"
            snv1 = r.get("snv1", "")
            snv2 = r.get("snv2", "")
            bp_dist = _snv_bp_distance(snv1, snv2)
            rows.append(
                {
                    "source": "gnomad_v2.1_mnv",
                    "gene": r.get("gene_name") or r.get("gene_id") or "",
                    "regime": regime,
                    "variants": f"{snv1};{snv2}",
                    "bp_distance": bp_dist,
                    "seq_sep": 0 if bp_dist <= 2 else max(1, bp_dist // 3),
                    "single_label": s_lbl,
                    "haplotype_label": h_lbl,
                    "notes": (
                        f"{r.get('snv1_consequence','')}+{r.get('snv2_consequence','')}->"
                        f"{r.get('mnv_consequence','')}; categ={cat}; AC_mnv={r.get('AC_mnv','')}; AF_mnv={r.get('AF_mnv','')}"
                    ),
                }
            )
    logger.info("gnomAD MNVs extracted: %d", len(rows))
    return rows


def ingest_clinvar_haplotypes(raw_dir: Path) -> list[dict[str, Any]]:
    """Join ClinVar `variation_allele.txt.gz` (`Type == Haplotype`) + `submission_summary.txt.gz`
    + `variant_summary.txt.gz` to extract real clinical complex alleles & discordant cis pairs.
    """
    va_gz = _download(CLINVAR_VAR_ALLELE_URL, raw_dir / "variation_allele.txt.gz")
    sub_gz = _download(CLINVAR_SUBMISSION_URL, raw_dir / "submission_summary.txt.gz")
    sum_gz = _download(CLINVAR_SUMMARY_URL, raw_dir / "variant_summary.txt.gz")

    # 1. Collect all Haplotype VariationID -> list[AlleleID]
    hap_alleles: dict[str, list[str]] = defaultdict(list)
    needed_aids: set[str] = set()
    with gzip.open(va_gz, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[1] == "Haplotype":
                hap_alleles[parts[0]].append(parts[2])
                needed_aids.add(parts[2])
    logger.info("ClinVar Haplotype VariationIDs in variation_allele: %d (%d component alleles)", len(hap_alleles), len(needed_aids))

    # 2. Aggregate submission ClinicalSignificance per Haplotype VariationID
    hap_sigs: dict[str, set[str]] = defaultdict(set)
    hap_genes: dict[str, str] = {}
    with gzip.open(sub_gz, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 12 and parts[0] in hap_alleles:
                vid = parts[0]
                sig = parts[1].strip().lower()
                if sig and sig != "not provided":
                    hap_sigs[vid].add(sig)
                if not hap_genes.get(vid) and parts[11] and parts[11] != "-":
                    hap_genes[vid] = parts[11].strip()

    # 3. Look up constituent single-allele ClinSig, Name, GeneSymbol, and GRCh38 position
    allele_info: dict[str, dict[str, Any]] = {}
    with gzip.open(sum_gz, "rt", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            if r.get("Assembly") != "GRCh38":
                continue
            aid = r.get("#AlleleID") or r.get("AlleleID") or ""
            if aid in needed_aids and aid not in allele_info:
                try:
                    pos = int(r.get("Start") or "0")
                except ValueError:
                    pos = 0
                allele_info[aid] = {
                    "gene": r.get("GeneSymbol", ""),
                    "name": r.get("Name", ""),
                    "sig": (r.get("ClinicalSignificance") or "").lower(),
                    "chrom": r.get("Chromosome", ""),
                    "pos": pos,
                }

    rows: list[dict[str, Any]] = []
    for vid, aids in hap_alleles.items():
        sigs = hap_sigs.get(vid, set())
        has_path = any("pathogenic" in s for s in sigs)
        has_ben = any("benign" in s for s in sigs)
        # Skip ambiguous/conflicting haplotypes
        if has_path == has_ben:
            continue
        is_hap_path = has_path and not has_ben
        is_hap_ben = has_ben and not has_path

        comps = [allele_info[a] for a in aids if a in allele_info]
        if len(comps) < 2:
            continue
        comp_sigs = [c["sig"] for c in comps]
        any_comp_path = any("pathogenic" in s and "conflict" not in s for s in comp_sigs)
        all_comp_explicit_benign = all("benign" in s and "pathogenic" not in s and "conflict" not in s for s in comp_sigs)
        all_comp_nonpath = not any("pathogenic" in s for s in comp_sigs)

        if is_hap_path and all_comp_explicit_benign:
            regime = "cis_synergy_strict"
            s_lbl = "benign"
        elif is_hap_path and all_comp_nonpath:
            regime = "cis_synergy_vus_component"
            s_lbl = "vus_or_unclassified"
        elif is_hap_ben and any_comp_path:
            regime = "cis_rescue"
            s_lbl = "pathogenic"
        else:
            regime = "concordant_haplotype"
            s_lbl = "pathogenic" if any_comp_path else "benign_or_vus"

        positions = sorted(c["pos"] for c in comps if c["pos"] > 0)
        bp_dist = (positions[-1] - positions[0]) if len(positions) >= 2 else 0
        gene = hap_genes.get(vid) or next((c["gene"] for c in comps if c["gene"]), "")
        rows.append(
            {
                "source": "clinvar_haplotype",
                "gene": gene,
                "regime": regime,
                "variants": ";".join(c["name"] for c in comps),
                "bp_distance": int(bp_dist),
                "seq_sep": int(bp_dist // 3),
                "single_label": s_lbl,
                "haplotype_label": "pathogenic" if is_hap_path else "benign",
                "notes": f"VariationID={vid}; n_alleles={len(comps)}; hap_sigs={sorted(sigs)}; comp_sigs={comp_sigs}",
            }
        )
    logger.info("ClinVar Haplotype records extracted: %d", len(rows))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Tier 2 clinical/population complex-allele Parquet.")
    ap.add_argument("--raw-dir", type=Path, required=True)
    ap.add_argument("--out-parquet", type=Path, required=True)
    ap.add_argument("--keep-raw", action="store_true")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
    rows = list(CURATED_HUMAN_COMPLEX_ALLELES)
    rows.extend(ingest_gnomad_mnvs(args.raw_dir))
    rows.extend(ingest_clinvar_haplotypes(args.raw_dir))

    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), args.out_parquet, compression="zstd")
    rec = verify_parquet_and_purge(
        args.out_parquet,
        [args.raw_dir],
        min_rows=50,
        manifest_jsonl=args.out_parquet.parent / "manifest.jsonl",
        purge=not args.keep_raw,
    )
    logger.info("Tier 2 complete: %s", rec)


if __name__ == "__main__":
    main()
