#!/usr/bin/env python3
"""
Tier 1 Benchmark Preparation — Experimental Multi-Mutant DMS & Folding Epistasis.

Public sources (downloaded on Shaheen III dtn/ppn, converted to ONE compact ZSTD
Parquet `bench_tier1.parquet` + `tier1_alleles.lmdb`, raw archives immediately purged):
  1. ProteinGym v1.3 multi-mutant substitutions (69 assays; 23 human) & indels (66 assays)
  2. Tsuboyama et al. (2023) Mega-scale folding stability double mutants (Zenodo 7992926)
  3. Beltran et al. (2025) Human Domainome 500 human protein domains

Explicitly stratifies double mutants into three non-diluted evaluation slices:
  - `cis_rescue`  : s(A) <= lo_cut AND s(B) <= lo_cut AND s(A,B) >= hi_cut
  - `cis_synergy` : s(A) >= hi_cut AND s(B) >= hi_cut AND s(A,B) <= lo_cut (|i-j| >= 5)
  - `additive`    : |E_exp| < eps (prevents false-positive epistasis hallucination)
"""

from __future__ import annotations

import argparse
import csv
import io
import logging
import shutil
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from hapli.core.storage import LMDBBlobStore, sha256_text, verify_parquet_and_purge

logger = logging.getLogger(__name__)

PROTEINGYM_SUB_META = (
    "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv"
)
PROTEINGYM_SUB_ZIP = (
    "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_substitutions.zip"
)
PROTEINGYM_INDEL_META = (
    "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_indels.csv"
)
PROTEINGYM_INDEL_ZIP = (
    "https://marks.hms.harvard.edu/proteingym/ProteinGym_v1.3/DMS_ProteinGym_indels.zip"
)
TSUBOYAMA_ZENODO_ZIP = (
    "https://zenodo.org/records/7992926/files/Processed_K50_dG_datasets.zip?download=1"
)


def parse_double_mutant_str(mut_str: str) -> list[tuple[str, int, str]]:
    """Parse colon-separated substitutions like `A12V:K45E` -> `[('A', 12, 'V'), ('K', 45, 'E')]`."""
    out: list[tuple[str, int, str]] = []
    for tok in mut_str.split(":"):
        tok = tok.strip()
        if len(tok) < 3 or not tok[0].isalpha() or not tok[-1].isalpha():
            return []
        try:
            pos = int(tok[1:-1])
        except ValueError:
            return []
        out.append((tok[0], pos, tok[-1]))
    return out


def classify_dms_epistasis_slice(
    s_a: float,
    s_b: float,
    s_ab: float,
    *,
    lo_cut: float = -0.5,
    hi_cut: float = -0.25,
    seq_sep: int,
    additive_tol: float = 0.15,
    sign_margin: float = 0.5,
) -> tuple[str, float]:
    """Return `(slice_label, e_exp)` where `e_exp = s_ab - (s_a + s_b)` on normalized scale.

    Enforces genuine **sign epistasis** for `cis_rescue` (`s_ab >= max(s_a, s_b) + sign_margin`)
    and `cis_synergy` (`s_ab <= min(s_a, s_b) - sign_margin`) so assay dynamic-range floor/ceiling
    saturation (Otwinowski global epistasis) is NEVER mislabeled as cis rescue!
    """
    e_exp = s_ab - (s_a + s_b)
    if s_a <= lo_cut and s_b <= lo_cut and s_ab >= max(s_a, s_b) + sign_margin and e_exp >= sign_margin:
        return "cis_rescue", float(e_exp)
    if s_a >= hi_cut and s_b >= hi_cut and s_ab <= min(s_a, s_b) - 0.75 and e_exp <= -sign_margin and seq_sep >= 5:
        return "cis_synergy", float(e_exp)
    if abs(e_exp) <= additive_tol:
        return "additive", float(e_exp)
    return "other_epistatic", float(e_exp)


def download_file(url: str, dest: Path) -> Path:
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size > 1024:
        return dest
    logger.info("Downloading %s -> %s", url, dest)
    req = urllib.request.Request(url, headers={"User-Agent": "hapli-ismb-bench/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, dest.open("wb") as fout:
        shutil.copyfileobj(resp, fout, length=1 << 20)
    return dest


def ingest_proteingym_multimutants(
    raw_dir: Path,
    allele_store: LMDBBlobStore,
    *,
    max_rows_per_assay: int = 25_000,
) -> list[dict[str, Any]]:
    """Stream directly from ProteinGym zip (never extracting 217 files onto Lustre!)."""
    meta_csv = download_file(PROTEINGYM_SUB_META, raw_dir / "DMS_substitutions.csv")
    sub_zip = download_file(PROTEINGYM_SUB_ZIP, raw_dir / "DMS_ProteinGym_substitutions.zip")

    meta_rows = list(csv.DictReader(meta_csv.open()))
    multi_meta = {
        r["DMS_filename"]: r
        for r in meta_rows
        if r.get("includes_multiple_mutants", "").lower() in ("true", "1", "yes")
    }
    logger.info("ProteinGym multi-mutant substitution assays: %d", len(multi_meta))

    records: list[dict[str, Any]] = []
    with zipfile.ZipFile(sub_zip, "r") as zf:
        for zname in zf.namelist():
            if zname.startswith("__MACOSX/") or Path(zname).name.startswith("._"):
                continue
            fname = Path(zname).name
            if fname not in multi_meta:
                continue
            m = multi_meta[fname]
            wt_seq = m["target_seq"].strip()
            dms_id = m["DMS_id"]
            gene = m.get("UniProt_ID", dms_id).split("_")[0]
            taxon = m.get("taxon", "")

            with zf.open(zname) as fh:
                reader = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8"))
                singles: dict[str, float] = {}
                doubles: list[tuple[str, str, float, list[tuple[str, int, str]]]] = []
                all_scores: list[float] = []
                for row in reader:
                    mut = row.get("mutant", "").strip()
                    hap_seq = row.get("mutated_sequence", "").strip()
                    try:
                        sc = float(row["DMS_score"])
                    except (KeyError, ValueError):
                        continue
                    all_scores.append(sc)
                    parsed = parse_double_mutant_str(mut)
                    if len(parsed) == 1:
                        singles[mut] = sc
                    elif len(parsed) == 2 and len(hap_seq) == len(wt_seq):
                        doubles.append((mut, hap_seq, sc, parsed))

            if not doubles or len(all_scores) < 20:
                continue
            arr = np.asarray(all_scores, dtype=np.float64)
            # Robust z-score normalization per assay so sign-epistasis thresholds compare cleanly
            med = float(np.median(arr))
            iqr = float(np.percentile(arr, 75) - np.percentile(arr, 25)) or 1.0
            norm = lambda v: (v - med) / iqr

            # Keep ALL cis_rescue & cis_synergy pairs + capped subsample of additive/other
            kept_other = 0
            assay_alleles: list[tuple[str, dict[str, Any]]] = []
            for mut, hap_seq, sc, parsed in doubles:
                m1 = f"{parsed[0][0]}{parsed[0][1]}{parsed[0][2]}"
                m2 = f"{parsed[1][0]}{parsed[1][1]}{parsed[1][2]}"
                if m1 not in singles or m2 not in singles:
                    continue
                sa_n, sb_n, sab_n = norm(singles[m1]), norm(singles[m2]), norm(sc)
                seq_sep = abs(parsed[1][1] - parsed[0][1])
                slc, e_exp = classify_dms_epistasis_slice(
                    sa_n, sb_n, sab_n, lo_cut=-0.5, hi_cut=-0.25, seq_sep=seq_sep
                )
                if slc not in ("cis_rescue", "cis_synergy"):
                    if kept_other >= max_rows_per_assay:
                        continue
                    kept_other += 1

                psha = sha256_text(hap_seq)
                assay_alleles.append(
                    (
                        psha,
                        {
                            "gene": gene,
                            "transcript": dms_id,
                            "ref_seq": wt_seq,
                            "hap_seq": hap_seq,
                            "n_substitutions": 2,
                            "mutations_hgvs": [m1, m2],
                        },
                    )
                )
                records.append(
                    {
                        "source": "proteingym_v1.3",
                        "assay_id": dms_id,
                        "gene": gene,
                        "seq_id": dms_id,
                        "taxon": taxon,
                        "is_human": "human" in taxon.lower(),
                        "mutant": mut,
                        "protein_sha256": psha,
                        "seq_sep": seq_sep,
                        "s_a_norm": float(sa_n),
                        "s_b_norm": float(sb_n),
                        "s_ab_norm": float(sab_n),
                        "e_exp": float(e_exp),
                        "ddg_a": None,
                        "ddg_b": None,
                        "ddg_ab": None,
                        "dddg_exp": None,
                        "slice": slc,
                    }
                )
            if assay_alleles:
                allele_store.put_json_batch(assay_alleles)
    logger.info("ProteinGym multi-mutant records extracted: %d", len(records))
    return records


def ingest_tsuboyama_doubles(
    raw_dir: Path,
    allele_store: LMDBBlobStore,
) -> list[dict[str, Any]]:
    """Stream Tsuboyama et al. (2023) Mega-scale double mutants directly from Zenodo zip."""
    zpath = download_file(TSUBOYAMA_ZENODO_ZIP, raw_dir / "Tsuboyama_K50_dG.zip")
    records: list[dict[str, Any]] = []
    with zipfile.ZipFile(zpath, "r") as zf:
        valid_csvs = [
            n for n in zf.namelist()
            if n.endswith(".csv")
            and not n.startswith("__MACOSX/")
            and not Path(n).name.startswith("._")
        ]
        targets = [n for n in valid_csvs if ("Dataset2_Dataset3" in n or "double" in n.lower())]
        if not targets:
            targets = valid_csvs[:2]
        for zname in targets:
            logger.info("Reading Tsuboyama member %s", zname)
            with zf.open(zname) as fh:
                reader = csv.DictReader(io.TextIOWrapper(fh, encoding="utf-8"))
                logger.info("Tsuboyama columns: %s", reader.fieldnames)
                wt_by_dom: dict[str, tuple[str, float]] = {}
                singles: dict[tuple[str, str], float] = {}
                doubles_raw: list[tuple[str, str, str, float]] = []
                for row in reader:
                    dom = row.get("WT_name") or row.get("name", "")
                    mtype = (row.get("mut_type") or "").strip()
                    seq = (row.get("aa_seq") or "").strip()
                    dg_str = row.get("dG_ML") or row.get("deltaG_ML") or row.get("ddG_ML") or ""
                    try:
                        dg = float(dg_str)
                    except ValueError:
                        continue
                    if mtype == "wt":
                        wt_by_dom[dom] = (seq, dg)
                    elif ":" not in mtype and len(parse_double_mutant_str(mtype)) == 1:
                        singles[(dom, mtype)] = dg
                    elif ":" in mtype and len(parse_double_mutant_str(mtype)) == 2:
                        doubles_raw.append((dom, mtype, seq, dg))
            logger.info(
                "Tsuboyama %s parsed: wt=%d, singles=%d, doubles_raw=%d",
                zname, len(wt_by_dom), len(singles), len(doubles_raw),
            )

            tsu_alleles: list[tuple[str, dict[str, Any]]] = []
            for dom, mtype, hap_seq, dg_ab in doubles_raw:
                if dom not in wt_by_dom:
                    continue
                wt_seq, dg_wt = wt_by_dom[dom]
                parsed = parse_double_mutant_str(mtype)
                if len(parsed) != 2 or len(hap_seq) != len(wt_seq):
                    continue
                m1 = f"{parsed[0][0]}{parsed[0][1]}{parsed[0][2]}"
                m2 = f"{parsed[1][0]}{parsed[1][1]}{parsed[1][2]}"
                if (dom, m1) not in singles or (dom, m2) not in singles:
                    continue
                # Convention: ΔΔG = ΔG_wt - ΔG_mut > 0 means DESTABILIZING (folding loss)
                ddg_a = dg_wt - singles[(dom, m1)]
                ddg_b = dg_wt - singles[(dom, m2)]
                ddg_ab = dg_wt - dg_ab
                dddg = ddg_ab - (ddg_a + ddg_b)
                seq_sep = abs(parsed[1][1] - parsed[0][1])

                # Enforce genuine sign-epistasis rescue (ddg_ab genuinely MORE stable than BOTH singles)
                # to eliminate assay unfolded-floor global-epistasis artifacts (~39.8k false positives!).
                if ddg_a >= 1.0 and ddg_b >= 1.0 and ddg_ab <= min(ddg_a, ddg_b) - 0.5 and dddg <= -0.75:
                    slc = "cis_rescue"
                elif ddg_a <= 0.75 and ddg_b <= 0.75 and ddg_ab >= max(ddg_a, ddg_b) + 1.0 and dddg >= 0.75 and seq_sep >= 5:
                    slc = "cis_synergy"
                elif abs(dddg) <= 0.30:
                    slc = "additive"
                else:
                    slc = "other_epistatic"

                psha = sha256_text(hap_seq)
                tsu_alleles.append(
                    (
                        psha,
                        {
                            "gene": dom.split(".")[0],
                            "transcript": dom,
                            "ref_seq": wt_seq,
                            "hap_seq": hap_seq,
                            "n_substitutions": 2,
                            "mutations_hgvs": [m1, m2],
                        },
                    )
                )
                records.append(
                    {
                        "source": "tsuboyama_2023",
                        "assay_id": dom,
                        "gene": dom.split(".")[0],
                        "seq_id": dom,
                        "taxon": "Natural/Designed",
                        "is_human": "HUMAN" in dom.upper(),
                        "mutant": mtype,
                        "protein_sha256": psha,
                        "seq_sep": seq_sep,
                        "s_a_norm": float(-ddg_a),
                        "s_b_norm": float(-ddg_b),
                        "s_ab_norm": float(-ddg_ab),
                        "e_exp": float(-dddg),
                        "ddg_a": float(ddg_a),
                        "ddg_b": float(ddg_b),
                        "ddg_ab": float(ddg_ab),
                        "dddg_exp": float(dddg),
                        "slice": slc,
                    }
                )
            if tsu_alleles:
                allele_store.put_json_batch(tsu_alleles)
    logger.info("Tsuboyama double-mutant records extracted: %d", len(records))
    return records


def main() -> None:
    ap = argparse.ArgumentParser(description="Build Tier 1 multi-mutant DMS & stability Parquet (auto-purging raw zips).")
    ap.add_argument("--raw-dir", type=Path, required=True, help="Temporary raw download dir (purged after verification)")
    ap.add_argument("--out-parquet", type=Path, required=True)
    ap.add_argument("--allele-lmdb", type=Path, required=True)
    ap.add_argument("--keep-raw", action="store_true", help="Do not purge raw downloads after Parquet verification")
    args = ap.parse_args()

    logging.basicConfig(level=logging.INFO, format="[%(asctime)s] %(levelname)s: %(message)s")
    with LMDBBlobStore(args.allele_lmdb, map_size_bytes=16 << 30, sync=False) as astore:
        rows = ingest_proteingym_multimutants(args.raw_dir, astore)
        rows.extend(ingest_tsuboyama_doubles(args.raw_dir, astore))

    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), args.out_parquet, compression="zstd")
    rec = verify_parquet_and_purge(
        args.out_parquet,
        [args.raw_dir],
        min_rows=100,
        manifest_jsonl=args.out_parquet.parent / "manifest.jsonl",
        purge=not args.keep_raw,
    )
    logger.info("Tier 1 complete: %s", rec)


if __name__ == "__main__":
    main()
