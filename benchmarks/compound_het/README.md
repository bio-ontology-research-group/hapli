# ClinVar in-trans compound-het benchmark (B1.5)

> **Plan reference:** `docs/bioinformatics_paper_plan.md` §B1.5.
> **Status:** infrastructure pending. Cluster sbatch is staged at
> `cluster/unimatrix01/clinvar_in_trans.sbatch`; the three benchmark
> scripts (`fetch.py`, `prepare.py`, `analyze.py`) need to be written.

## Question

> **Does hapli's Axis-2 `compound_het_lof = True` flag recover real
> pathogenic in-trans variant pairs from ClinVar (precision), and does it
> refrain from firing on the same pairs placed in cis (specificity)?**

This is the Axis-2 sanity check: `compound_het_lof` is the first-class
field no per-variant tool emits, but it needs a positive-control benchmark
beyond the 12 paper cases. ClinVar's curated pathogenic pairs in known
recessive genes provide the smallest-possible real-data test set.

## Design

| Set | Construction | Expected hapli output |
|---|---|---|
| **In-trans** (positive controls; n≈50) | Two ClinVar-pathogenic variants in a known-recessive gene, one on each haplotype | `compound_het_lof = True` |
| **In-cis** (negative controls; n≈50) | Same variant pairs, both placed on hap1, hap2 left wild-type | `compound_het_lof = False` (one allele intact) |

Variants are drawn from the latest ClinVar VCF release; recessive gene
list from `benchmarks/compound_het/recessive_genes.tsv` (TBD — derived
from ClinGen gene-disease validity curations + OMIM mode-of-inheritance).

## What still needs to be written

- **`fetch.py`** — parse ClinVar VCF, select pathogenic pairs in
  recessive genes, emit `manifest.tsv` with columns:
  ```
  case_id  gene  variant1_pos  variant1_alt  variant2_pos  variant2_alt  source
  ```
- **`prepare.py`** — for each manifest row, construct two synthetic
  phased VCFs (one in-trans, one in-cis) keyed by `case_id_trans` and
  `case_id_cis`; emit a second manifest pointing at them.
- **`analyze.py`** — collect each `hapli analyze` output's
  `compound_het_lof` flag, score precision/recall, emit a single TSV:
  ```
  variant_class  n_total  n_positive_calls  precision  recall  f1
  ```
- **`recessive_genes.tsv`** — frozen panel of ~200 known-recessive ACMG / ClinGen genes (one-time curation; commit alongside).

## Metrics

- **Precision** on in-trans set: fraction of `compound_het_lof = True`
  calls that are real (target ≥ 0.95, since the variants are
  pre-curated as pathogenic).
- **Recall** on in-trans set: fraction of in-trans cases hapli flagged
  (target ≥ 0.90, with any miss attributable to a known limitation —
  e.g. non-canonical isoform, single-allele rescue).
- **Specificity** on in-cis set: fraction of in-cis cases NOT flagged
  (target ≥ 0.95 — false positives here would indicate the Axis-2 logic
  is over-firing).

## Why this benchmark is small but load-bearing

- The 12 paper cases include exactly one compound-het case (case 04). A
  100-case synthetic ClinVar benchmark turns that single anecdote into a
  precision/recall statistic.
- It's the cheapest paper experiment — fully synthetic, no real cohort,
  no comparator tool to install. Runs in <1 h on a single unimatrix01
  debug node.
- The result feeds Table 2 of `docs/bioinformatics_paper.md` (Section 3.5).

## Pre-requisites on cluster

```bash
ssh unimatrix01 'mkdir -p /storage/hapli-bench/refs && cd /storage/hapli-bench/refs && \
    wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz && \
    wget https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz.tbi'
```
