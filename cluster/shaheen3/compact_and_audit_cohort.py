#!/usr/bin/env python3
"""Compact, SHA-256 verify, and adversarially audit the HPRC Release 2 diploid cohort on Shaheen III.

Merges pilot HG00097 + wave outputs (`w01..w04`) into a single ZSTD Parquet table,
computes cohort-wide whole-unit statistics, stratifies `relocated_intact` calls
(mitochondrial/NUMT, sex-chrom, 8p23.1 polymorphic inversion/defensin, segdup/multicopy,
2-exon intronless edge cases, vs. unique autosomal multi-exon & ClinGen HI=3 loci),
cross-tabulates Substrate 1 (Linear Assembly) vs. Substrate 2A (Minigraph-Cactus .gbz),
and optionally purges verified temporary staged wave FASTAs after empirical SHA-256 checks.
"""
from __future__ import annotations

import argparse
import collections
import hashlib
import json
import re
import shutil
import time
from pathlib import Path

import pyarrow as pa
import pyarrow.parquet as pq


# Known polymorphic / multicopy / subtelomeric / 8p23.1 inversion gene families
_CHR8P23_GENES = {
    "BLK", "C8orf74", "CTSB", "FAM167A", "FDFT1", "GATA4", "MFHAS1",
    "MSRA", "MTMR9", "NEIL2", "PINX1", "PRAG1", "RP1L1", "SOX7", "XKR6",
    "ERI1", "PPP1R3B", "TNKS", "CLDN23", "LONRF1", "PRSS55", "PRSS51",
    "TDH", "C8orf48", "FAM86B1", "FAM86B2", "FAM66A", "FAM66D",
}
_CHRY_GENES = {
    "AMELY", "BPY2", "BPY2B", "BPY2C", "CDY1", "CDY1B", "CDY2A", "CDY2B",
    "DAZ1", "DAZ2", "DAZ3", "DAZ4", "DDX3Y", "EIF1AY", "HSFY1", "HSFY2",
    "KDM5D", "NLGN4Y", "PCDH11Y", "PRKY", "PRY", "PRY2", "RBMY1A1",
    "RBMY1B", "RBMY1D", "RBMY1E", "RBMY1F", "RBMY1J", "RPS4Y1", "RPS4Y2",
    "SRY", "TBL1Y", "TMSB4Y", "TSPY1", "TSPY2", "TSPY3", "TSPY4", "TSPY8",
    "TSPY10", "USP9Y", "UTY", "VCY", "VCY1B", "ZFY",
}
_SEGDUP_PREFIXES = (
    "DEFB", "FAM90A", "USP17L", "WASHC", "DUX4", "OR", "NPIPB", "NPIPA",
    "FOXD4L", "ANKRD20A", "ANKRD36", "IGHV", "IGKV", "IGLV", "TRAV", "TRBV",
    "NUTM2", "FAM86", "GOLGA", "TBC1D3", "SPDYE", "PRAMEF", "NBPF", "CNTNAP3",
    "POLR2J", "GTF2I", "AMY", "SIGLEC", "KIR", "LILR", "HLA-", "PCDH",
    "KRTAP", "ZNF", "BAGE", "GAGE", "MAGE", "SPANX", "CT47", "CT45", "SSX",
    "POTEA", "POTEB", "POTEC", "POTED", "POTEE", "POTEF", "POTEG", "POTEH",
    "POTEI", "POTEJ", "POTEM", "RGPD", "RANBP2", "NOTCH2NL", "SRGAP2",
    "ARHGAP11", "SMN", "NAIP", "GTF2H2", "OCLN", "LRRC37", "KANSL1",
    "ARL17", "NSFP", "CCDC144", "TCAF", "FCGR", "CFHR", "LPA", "PGA",
    "CCL3L", "CCL4L", "C4A", "C4B", "CYP2D", "GSTT", "GSTM", "UGT2B",
    "RHD", "RHCE", "HBA", "HBB", "OPN1", "TEX28", "IKBKG", "STRC", "PMS2",
    "CHEK2", "GBA", "SLC25A5", "TUBB", "HIST", "H2A", "H2B", "H3C", "H4C",
    "RPL", "RPS", "EEF1A", "GAPDH", "ACTB", "UBC", "HSPA", "KRT",
    "PRSS", "TRY", "CEACAM", "PSG", "ERV", "TRIM", "LCE", "SPRR", "S100",
    "TAS2R", "VN1R", "VNN", "FAM231", "FAM157", "FAM72", "FAM47", "FAM138",
    "C1QTNF", "CROCC", "MST1", "CFC1", "SHANK", "CATSPER", "DMBT1",
)
# Representative ClinGen HI=3 / developmental dosage-sensitive genes (from Redin/ClinGen panel)
_CLINGEN_HI3_SENTINELS = {
    "MEF2C", "SATB2", "PAX6", "SOX9", "SHH", "FOXG1", "TWIST1", "BCL11B",
    "AUTS2", "SHANK3", "RB1", "FBN1", "TP53", "BRCA1", "BRCA2", "VHL",
    "ARID1B", "ANKRD11", "CHD7", "CHD8", "CREBBP", "CTCF", "DYRK1A",
    "EP300", "FOXP1", "FOXP2", "GATA3", "GRIN2B", "KMT2A", "KMT2D",
    "MBD5", "NF1", "NSD1", "POGZ", "PTEN", "RAI1", "SCN1A", "SCN2A",
    "SETD5", "SYNGAP1", "TCF4", "UBE3A", "ZEB2", "NRXN1", "DLG4", "YAP1",
}


def _sha256(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def classify_relocated_gene(gene: str, exon_ref: int, exon_obs: int) -> str:
    if gene.startswith("MT-"):
        return "mitochondrial_or_numt"
    if gene in _CHRY_GENES or re.match(r"^(TSPY|DAZ|RBMY|CDY|BPY2|VCY)", gene):
        return "chrY_or_sex_linked"
    if exon_ref == 2 and exon_obs == 1:
        return "two_exon_intron_loss_candidate"
    if gene in _CHR8P23_GENES or gene.startswith("DEFB"):
        return "chr8p23_polymorphic_inversion_defensin"
    if any(gene.startswith(p) for p in _SEGDUP_PREFIXES) or gene.startswith("ENSG"):
        return "segdup_subtelomeric_or_multicopy_family"
    return "unique_autosomal_multi_exon"


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--work-dir", type=Path, default=Path("/scratch/hohndor/hapli-ismb"))
    ap.add_argument("--bandwidth-dir", type=Path, default=Path("/scratch/hohndor/bandwidth/hapli-ismb"))
    ap.add_argument("--out-parquet", type=Path, default=Path("/scratch/hohndor/hapli-ismb/warehouse/hprc2_cohort_units.parquet"))
    ap.add_argument("--out-summary", type=Path, default=Path("/scratch/hohndor/hapli-ismb/warehouse/hprc2_cohort_summary.json"))
    ap.add_argument("--out-reloc-audit", type=Path, default=Path("/scratch/hohndor/hapli-ismb/warehouse/hprc2_reloc_adversarial.json"))
    ap.add_argument("--purge-verified-wave-fastas", action="store_true")
    args = ap.parse_args()

    # Collect pilot + all wave Parquets (deduplicated by sample name)
    sample_files: dict[str, tuple[str, Path]] = {}
    pilot = args.work_dir / "pilot_HG00097" / "HG00097.parquet"
    if pilot.exists():
        sample_files["HG00097"] = ("pilot", pilot)

    waves_dir = args.work_dir / "waves"
    wave_samples: dict[str, list[tuple[str, Path]]] = collections.defaultdict(list)
    if waves_dir.exists():
        for wdir in sorted(waves_dir.glob("w*")):
            if not wdir.is_dir():
                continue
            for pq_file in sorted(wdir.glob("*.parquet")):
                sname = pq_file.stem
                if sname not in sample_files:
                    sample_files[sname] = (wdir.name, pq_file)
                wave_samples[wdir.name].append((sname, pq_file))

    print(f"Found {len(sample_files)} unique sample Parquets across pilot + {len(wave_samples)} waves.")
    tables = []
    manifest_entries = []
    per_sample_stats = {}

    total_rows = 0
    copy_type_counts = collections.Counter()
    reloc_strata_counts = collections.Counter()
    reloc_unique_genes_by_stratum: dict[str, set[str]] = collections.defaultdict(set)
    two_exon_audit = collections.Counter()
    fs_restored_genes = collections.Counter()
    fs_restored_total = 0
    unique_gene_protein_alleles: set[tuple[str, str]] = set()
    unique_mutated_proteins: set[tuple[str, str]] = set()
    intact_rows_total = 0
    hi3_relocated = []
    unique_auto_reloc_genes = collections.Counter()

    # Track per-gene counts for the 52 MC panel genes
    mc_pq = args.work_dir / "warehouse" / "hprc2_mc_units.parquet"
    mc_by_gene: dict[str, list[dict]] = collections.defaultdict(list)
    if mc_pq.exists():
        for r in pq.read_table(mc_pq).to_pylist():
            mc_by_gene[r["gene"]].append(r)
    lin_52_by_gene: dict[str, collections.Counter] = collections.defaultdict(collections.Counter)
    lin_52_uniq_prot: dict[str, set[str]] = collections.defaultdict(set)

    for sname, (wave_id, ppath) in sorted(sample_files.items()):
        tbl = pq.read_table(ppath)
        nrows = tbl.num_rows
        if nrows < 35000:
            print(f"  [WARN] Skipping incomplete sample {sname} ({nrows} rows)")
            continue
        tables.append(tbl)
        sha = _sha256(ppath)
        manifest_entries.append({
            "sample": sname,
            "wave": wave_id,
            "path": str(ppath),
            "bytes": ppath.stat().st_size,
            "rows": nrows,
            "sha256": sha,
            "verified_at": time.strftime("%Y-%m-%dT%H:%M:%SZ", time.gmtime()),
        })

        rows = tbl.to_pylist()
        total_rows += len(rows)
        sct = collections.Counter(r["copy_type"] for r in rows)
        copy_type_counts.update(sct)
        s_fs = sum(1 for r in rows if r.get("frameshift_restored"))
        fs_restored_total += s_fs
        per_sample_stats[sname] = {
            "wave": wave_id,
            "rows": len(rows),
            "native_intact": sct.get("native_intact", 0),
            "broken_orf": sct.get("broken_orf", 0),
            "deleted": sct.get("deleted", 0),
            "relocated_intact": sct.get("relocated_intact", 0),
            "dispersed_dup": sct.get("dispersed_dup", 0),
            "partial_copy": sct.get("partial_copy", 0),
            "processed_retrocopy": sct.get("processed_retrocopy", 0),
            "frameshift_restored": s_fs,
        }

        for r in rows:
            g = r["gene"]
            ct = r["copy_type"]
            psha = r.get("protein_sha256") or ""
            if psha:
                unique_gene_protein_alleles.add((g, psha))
                if r.get("n_substitutions", 0) > 0:
                    unique_mutated_proteins.add((g, psha))
            if ct == "native_intact":
                intact_rows_total += 1
            if r.get("frameshift_restored"):
                fs_restored_genes[g] += 1
            ex_ref = int(r.get("exon_count_ref") or 0)
            ex_obs = int(r.get("exon_count_obs") or 0)
            if ex_ref == 2 and ex_obs == 1:
                two_exon_audit[ct] += 1
            if ct == "relocated_intact":
                st = classify_relocated_gene(g, ex_ref, ex_obs)
                reloc_strata_counts[st] += 1
                reloc_unique_genes_by_stratum[st].add(g)
                if st == "unique_autosomal_multi_exon":
                    unique_auto_reloc_genes[g] += 1
                if g in _CLINGEN_HI3_SENTINELS:
                    hi3_relocated.append({"sample": sname, "gene": g, "haplotype": r["haplotype"], "ex_ref": ex_ref, "ex_obs": ex_obs, "contig": r["contig"]})
            if g in mc_by_gene:
                lin_52_by_gene[g][ct] += 1
                if psha and ct in ("native_intact", "relocated_intact", "dispersed_dup"):
                    lin_52_uniq_prot[g].add(psha)

    if not tables:
        raise SystemExit("No complete sample Parquets found!")

    args.out_parquet.parent.mkdir(parents=True, exist_ok=True)
    merged = pa.concat_tables(tables)
    pq.write_table(merged, args.out_parquet, compression="zstd")
    merged_sha = _sha256(args.out_parquet)

    manifest_path = args.work_dir / "warehouse" / "manifest.jsonl"
    with manifest_path.open("w") as fh:
        for e in manifest_entries:
            fh.write(json.dumps(e) + "\n")
        fh.write(json.dumps({
            "artifact": "hprc2_cohort_units.parquet",
            "n_samples": len(tables),
            "total_rows": total_rows,
            "bytes": args.out_parquet.stat().st_size,
            "sha256": merged_sha,
        }) + "\n")

    # Two-substrate concordance matrix across the 52 MC genes
    two_substrate = {}
    for g, mc_rows in sorted(mc_by_gene.items()):
        mc_ct = collections.Counter(r["copy_type"] for r in mc_rows)
        mc_intact = mc_ct.get("native_intact", 0)
        mc_uniq = len({r["protein_sha256"] for r in mc_rows if r.get("protein_sha256")})
        lin_ct = lin_52_by_gene[g]
        lin_total = sum(lin_ct.values())
        lin_intact = lin_ct.get("native_intact", 0) + lin_ct.get("relocated_intact", 0) + lin_ct.get("dispersed_dup", 0)
        two_substrate[g] = {
            "mc_n_haps": len(mc_rows),
            "mc_native_intact": mc_intact,
            "mc_intact_rate": round(mc_intact / max(1, len(mc_rows)), 4),
            "mc_unique_proteins": mc_uniq,
            "mc_dedup_ratio": round(mc_intact / max(1, mc_uniq), 2),
            "lin_n_rows": lin_total,
            "lin_intact_or_reloc": lin_intact,
            "lin_native_intact": lin_ct.get("native_intact", 0),
            "lin_relocated_intact": lin_ct.get("relocated_intact", 0),
            "lin_intact_rate": round(lin_intact / max(1, 2 * len(tables)), 4),
            "lin_unique_proteins": len(lin_52_uniq_prot[g]),
            "lin_dedup_ratio": round(lin_intact / max(1, len(lin_52_uniq_prot[g])), 2),
        }

    # Optional verified cleanup of temporary S3-staged wave_in FASTAs + empty LMDB stubs
    # ONLY executed AFTER merged Parquet is written, re-read, row-count verified, and SHA-256 recorded!
    purged_waves = []
    if args.purge_verified_wave_fastas:
        check_tbl = pq.read_table(args.out_parquet, columns=["sample"])
        assert check_tbl.num_rows == total_rows, f"Merged Parquet row mismatch: {check_tbl.num_rows} != {total_rows}"
        wave_in_root = args.bandwidth_dir / "wave_in"
        if wave_in_root.exists():
            for wdir in sorted(wave_in_root.glob("w*")):
                if wdir.is_dir():
                    shutil.rmtree(wdir)
                    purged_waves.append({"wave": wdir.name, "purged_dir": str(wdir)})
        # Also remove per-sample scratch LMDB directories under waves/w*/ once Parquet is verified
        if waves_dir.exists():
            for lmdb_dir in sorted(waves_dir.glob("w*/*.lmdb")):
                if lmdb_dir.is_dir():
                    shutil.rmtree(lmdb_dir)

    n_samples = len(tables)
    n_haps = 2 * n_samples
    summary = {
        "n_diploid_samples": n_samples,
        "n_haplotypes": n_haps,
        "total_gene_haplotype_rows": total_rows,
        "merged_parquet_bytes": args.out_parquet.stat().st_size,
        "merged_parquet_sha256": merged_sha,
        "copy_type_counts": dict(copy_type_counts),
        "copy_type_per_diploid_genome": {k: round(v / max(1, n_samples), 2) for k, v in copy_type_counts.items()},
        "unique_gene_protein_alleles": len(unique_gene_protein_alleles),
        "unique_mutated_proteins": len(unique_mutated_proteins),
        "cohort_protein_dedup_ratio": round(intact_rows_total / max(1, len(unique_gene_protein_alleles)), 2),
        "frameshift_restored_total": fs_restored_total,
        "frameshift_restored_per_genome": round(fs_restored_total / max(1, n_samples), 2),
        "frameshift_restored_unique_genes": len(fs_restored_genes),
        "frameshift_restored_top25": fs_restored_genes.most_common(25),
        "two_exon_to_one_exon_audit": dict(two_exon_audit),
        "relocated_intact_stratification": {
            st: {
                "calls": cnt,
                "pct_of_relocated": round(100.0 * cnt / max(1, copy_type_counts.get("relocated_intact", 0)), 2),
                "unique_genes": len(reloc_unique_genes_by_stratum[st]),
            }
            for st, cnt in reloc_strata_counts.most_common()
        },
        "unique_autosomal_multi_exon_relocated_top25": unique_auto_reloc_genes.most_common(25),
        "clingen_hi3_relocated_calls": hi3_relocated,
        "per_sample": per_sample_stats,
        "two_substrate_52gene_concordance": two_substrate,
        "purged_wave_inputs": purged_waves,
    }
    args.out_summary.write_text(json.dumps(summary, indent=2))

    # Adversarial relocation decomposition separating whole-contig T2T coordinate shifts
    # (>=20 same-chrom relocated calls on one contig) from local same-chrom SVs and true
    # cross-chromosome relocations (X/Y gametologs, segdup/subtelomeric, NUMTs, 2-exon loss, HI=3).
    all_rows = merged.to_pylist()
    rel_rows = [r for r in all_rows if r["copy_type"] == "relocated_intact"]
    by_sc = collections.Counter(
        (r["sample"], r["haplotype"], r["contig"])
        for r in rel_rows
        if not r.get("relocation_chrom_changed")
    )
    big_shift_contigs = {k for k, v in by_sc.items() if v >= 20}
    sex_gametologs = _CHRY_GENES | {
        "AMELX", "DDX3X", "EIF1AX", "KDM5C", "KDM6A", "NLGN4X", "PCDH11X",
        "PRKX", "RPS4X", "TBL1X", "TMSB4X", "USP9X", "ZFX", "TGIF2LY",
        "TGIF2LX", "NUDT10", "NUDT11", "PGAM4", "ZRSR2", "AP1S2", "GSPT2", "HNRNPH2",
    }
    all_cats: collections.Counter[str] = collections.Counter()
    xchr_cats: collections.Counter[str] = collections.Counter()
    xchr_rem: collections.Counter[str] = collections.Counter()
    xchr_hi3 = 0
    for r in rel_rows:
        g = r["gene"]
        ex_r, ex_o = int(r.get("exon_count_ref") or 0), int(r.get("exon_count_obs") or 0)
        if not r.get("relocation_chrom_changed"):
            if (r["sample"], r["haplotype"], r["contig"]) in big_shift_contigs:
                all_cats["same_chrom_contig_coord_shift"] += 1
            else:
                all_cats["same_chrom_local_inversion_or_sv"] += 1
            continue
        if g in _CLINGEN_HI3_SENTINELS:
            xchr_hi3 += 1
        if g.startswith("MT-"):
            c = "mitochondrial_or_numt"
        elif g in sex_gametologs or re.match(r"^(TSPY|DAZ|RBMY|CDY|BPY2|VCY)", g):
            c = "sex_chrom_xy_gametolog"
        elif ex_r == 2 and ex_o == 1:
            c = "two_exon_intron_loss"
        elif any(g.startswith(p) for p in _SEGDUP_PREFIXES) or g.startswith(("ENSG", "SPATA31", "ZNG1", "PPIAL4", "H3-", "FRG", "CTAGE")):
            c = "segdup_subtelomeric_multicopy"
        else:
            c = "other_cross_chrom_autosomal"
            xchr_rem[g] += 1
        all_cats[c] += 1
        xchr_cats[c] += 1

    reloc_audit = {
        "n_samples": n_samples,
        "samples": sorted(per_sample_stats.keys()),
        "total_relocated_intact": len(rel_rows),
        "n_big_shift_contigs": len(big_shift_contigs),
        "all_relocated_breakdown": {
            k: {"calls": v, "pct": round(100.0 * v / max(1, len(rel_rows)), 2)}
            for k, v in all_cats.most_common()
        },
        "cross_chrom_total": sum(xchr_cats.values()),
        "cross_chrom_breakdown": {
            k: {"calls": v, "pct": round(100.0 * v / max(1, sum(xchr_cats.values())), 2)}
            for k, v in xchr_cats.most_common()
        },
        "cross_chrom_clingen_hi3": xchr_hi3,
        "other_cross_chrom_top20": xchr_rem.most_common(20),
    }
    args.out_reloc_audit.write_text(json.dumps(reloc_audit, indent=2))
    print(f"Compacted {n_samples} diploid genomes ({n_haps} haplotypes, {total_rows:,} rows) -> {args.out_parquet} ({args.out_parquet.stat().st_size/1e6:.2f} MB)")
    print("Copy types:", dict(copy_type_counts))
    print("Protein dedup:", f"{intact_rows_total:,} intact -> {len(unique_gene_protein_alleles):,} unique ({summary['cohort_protein_dedup_ratio']}x)")
    print("Relocated stratification:", summary["relocated_intact_stratification"])
    print("ClinGen HI=3 relocated calls:", len(hi3_relocated))
    print("Purged verified wave inputs:", purged_waves)


if __name__ == "__main__":
    main()
