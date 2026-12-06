#!/usr/bin/env python3
"""
Tier 4 Benchmark Preparation — Diploid Phase Polarity (Case 4) & Regime 5
Homomultimer Intragenic Complementation (human ASL homotetramer, Turner 1997).

Builds `bench_tier4.parquet` covering:
  1. Real ClinVar `CompoundHeterozygote` clinical diploid pairs (joined from
     `variation_allele.txt.gz` + `submission_summary.txt.gz` + `variant_summary.txt.gz`),
     each emitted with both its true `in_trans` pathogenic phase AND a matched
     `in_cis` healthy-carrier control.
  2. Regime 5 curated human argininosuccinate lyase (`ASL`) homotetramer pairs:
     - Complementing in-trans pairs (e.g., D87G/Q286R, D87G/A398D, R193Q/Q286R)
     - Non-complementing in-trans controls (same active-site cluster or nonsense PTC).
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

CLINVAR_SUMMARY_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variant_summary.txt.gz"
CLINVAR_VAR_ALLELE_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/variation_allele.txt.gz"
CLINVAR_SUBMISSION_URL = "https://ftp.ncbi.nlm.nih.gov/pub/clinvar/tab_delimited/submission_summary.txt.gz"

CURATED_ASL_COMPLEMENTATION: list[dict[str, Any]] = [
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "trans_complementation", "hap1_var": "p.Asp87Gly", "hap2_var": "p.Gln286Arg", "phase": "trans", "expected_biallelic_lof": 0, "notes": "Classic intragenic complementation restoring hybrid active sites across tetramer interface"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "trans_complementation", "hap1_var": "p.Asp87Gly", "hap2_var": "p.Ala398Asp", "phase": "trans", "expected_biallelic_lof": 0, "notes": "Domain 1 (D87G) complements Domain 3 (A398D) across subunit interface"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "trans_complementation", "hap1_var": "p.Arg193Gln", "hap2_var": "p.Gln286Arg", "phase": "trans", "expected_biallelic_lof": 0, "notes": "Cross-domain complementation in ASL homotetramer"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "trans_complementation", "hap1_var": "p.Val178Met", "hap2_var": "p.Gln286Arg", "phase": "trans", "expected_biallelic_lof": 0, "notes": "Complementing trans-missense pair with residual enzymatic activity"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "compound_het_lof", "hap1_var": "p.Asp87Gly", "hap2_var": "p.Asp87Gly", "phase": "trans", "expected_biallelic_lof": 1, "notes": "Homozygous D87G — no WT residue at catalytic site 87"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "compound_het_lof", "hap1_var": "p.Gln286Arg", "hap2_var": "p.Gln286Arg", "phase": "trans", "expected_biallelic_lof": 1, "notes": "Homozygous Q286R — no functional catalytic loop"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "compound_het_lof", "hap1_var": "p.Asp87Gly", "hap2_var": "p.Arg95Cys", "phase": "trans", "expected_biallelic_lof": 1, "notes": "Same Domain 1 active-site pocket (8 aa apart) — fails to complement"},
    {"source": "turner_1997_asl", "gene": "ASL", "regime": "compound_het_lof", "hap1_var": "p.Asp87Gly", "hap2_var": "p.Arg12Ter", "phase": "trans", "expected_biallelic_lof": 1, "notes": "Truncating N-terminal PTC on hap2 cannot form hybrid tetramer"},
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


def ingest_clinvar_compound_hets(raw_dir: Path) -> list[dict[str, Any]]:
    """Extract real pathogenic ClinVar `CompoundHeterozygote` pairs + matched in-cis carrier controls."""
    va_gz = _download(CLINVAR_VAR_ALLELE_URL, raw_dir / "variation_allele.txt.gz")
    sub_gz = _download(CLINVAR_SUBMISSION_URL, raw_dir / "submission_summary.txt.gz")
    sum_gz = _download(CLINVAR_SUMMARY_URL, raw_dir / "variant_summary.txt.gz")

    chet_alleles: dict[str, list[str]] = defaultdict(list)
    needed_aids: set[str] = set()
    with gzip.open(va_gz, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 3 and parts[1] == "CompoundHeterozygote":
                chet_alleles[parts[0]].append(parts[2])
                needed_aids.add(parts[2])

    chet_sigs: dict[str, set[str]] = defaultdict(set)
    chet_genes: dict[str, str] = {}
    with gzip.open(sub_gz, "rt", errors="replace") as fh:
        for line in fh:
            if line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) >= 12 and parts[0] in chet_alleles:
                sig = parts[1].strip().lower()
                if sig and sig != "not provided":
                    chet_sigs[parts[0]].add(sig)
                if not chet_genes.get(parts[0]) and parts[11] and parts[11] != "-":
                    chet_genes[parts[0]] = parts[11].strip()

    allele_info: dict[str, dict[str, str]] = {}
    with gzip.open(sum_gz, "rt", errors="replace") as fh:
        reader = csv.DictReader(fh, delimiter="\t")
        for r in reader:
            if r.get("Assembly") != "GRCh38":
                continue
            aid = r.get("#AlleleID") or r.get("AlleleID") or ""
            if aid in needed_aids and aid not in allele_info:
                allele_info[aid] = {"gene": r.get("GeneSymbol", ""), "name": r.get("Name", "")}

    rows: list[dict[str, Any]] = []
    for vid, aids in chet_alleles.items():
        sigs = chet_sigs.get(vid, set())
        if not (any("pathogenic" in s for s in sigs) and not any("benign" in s for s in sigs)):
            continue
        comps = [allele_info[a] for a in aids if a in allele_info]
        if len(comps) != 2:
            continue
        gene = chet_genes.get(vid) or comps[0]["gene"] or comps[1]["gene"]
        v1, v2 = comps[0]["name"], comps[1]["name"]
        rows.append(
            {
                "source": "clinvar_compound_het",
                "gene": gene,
                "regime": "compound_het_lof",
                "hap1_var": v1,
                "hap2_var": v2,
                "phase": "trans",
                "expected_biallelic_lof": 1,
                "notes": f"VariationID={vid}; real ClinVar pathogenic CompoundHeterozygote",
            }
        )
        rows.append(
            {
                "source": "clinvar_compound_het",
                "gene": gene,
                "regime": "cis_carrier_control",
                "hap1_var": f"{v1};{v2}",
                "hap2_var": "WT",
                "phase": "cis",
                "expected_biallelic_lof": 0,
                "notes": f"VariationID={vid}; matched in-cis carrier negative control",
            }
        )
    logger.info("ClinVar CompoundHeterozygote + cis-control rows extracted: %d", len(rows))
    return rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Tier 4 diploid compound-het & Regime 5 complementation Parquet.")
    ap.add_argument("--raw-dir", type=Path, default=None, help="Optional raw dir to download ClinVar CompoundHeterozygotes")
    ap.add_argument("--out-parquet", type=Path, required=True)
    ap.add_argument("--keep-raw", action="store_true")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
    rows = list(CURATED_ASL_COMPLEMENTATION)
    purge_dirs: list[Path] = []
    if args.raw_dir is not None:
        rows.extend(ingest_clinvar_compound_hets(args.raw_dir))
        if not args.keep_raw:
            purge_dirs.append(args.raw_dir)

    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), args.out_parquet, compression="zstd")
    verify_parquet_and_purge(
        args.out_parquet,
        purge_dirs,
        min_rows=len(CURATED_ASL_COMPLEMENTATION),
        manifest_jsonl=args.out_parquet.parent / "manifest.jsonl",
        purge=bool(purge_dirs),
    )
    logger.info("Tier 4 built: %d records -> %s", len(rows), args.out_parquet)


if __name__ == "__main__":
    main()
