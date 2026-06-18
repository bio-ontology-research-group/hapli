# Phenopacket benchmark (B1.4)

> **Plan reference:** `docs/bioinformatics_paper_plan.md` §B1.4 — *primary
> experimental work; headline result for the Bioinformatics paper.*
> **Status:** infrastructure pending. Cluster sbatch is staged at
> `cluster/ibex/phenopackets.sbatch`; per-case build scripts (`fetch.py`,
> `prepare.py`, `run.py`, `analyze.py`) need to be written.

## Question

> **On real-world Mendelian cases (`phenopacket-store`), does `hapli
> prioritize` (per-haplotype protein impact × phenotype-aware ranking)
> outrank SvAnna, AnnotSV[, and Exomiser] on the structural-variant and
> compound-heterozygous slices, where per-variant aggregation is
> fundamentally weakest?**

Stratified head-to-head on a curated subset of `phenopacket-store` (~4,303
cases, ~277 diseases, ~2,872 unique pathogenic alleles — per PhEval 2025
counts), filtered to cases with parseable variant data (target retention
**300-500**).

## Comparator set

| Tool | Variant model | Phenotype model | Implementation |
|---|---|---|---|
| **hapli + INDIGENA** | per-haplotype protein | KGE (inductive) | `hapli/interpretation/phenotype_match.py` + `hapli/external/indigena.py` |
| **hapli + Resnik+BMA** | per-haplotype protein | semantic similarity | `hapli/interpretation/phenotype_match.py` + `hapli/external/indigena_baselines.py` |
| **hapli + Jaccard** | per-haplotype protein | set overlap | sanity floor |
| **SvAnna** | per-SV | per-HPO weight | `hapli/external/svanna.py` |
| **AnnotSV** | per-SV (annotation only) | none | `hapli/external/annotsv.py` |
| **Exomiser** | per-variant (Jannovar+REVEL) | Phenodigm BMA | wrapper TBD, conditional on B2.1 |

## What still needs to be written

The cluster sbatch (`cluster/ibex/phenopackets.sbatch`) calls four
benchmark scripts that don't yet exist:

- **`fetch.py`** — clone `phenopacket-store`, write a JSON cache.
- **`prepare.py`** — filter to cases with parseable variants, classify variant class (`SV` / `compound_het` / `SNV`), construct one synthetic phased VCF per case (causal variant on the right haplotype, gene clear of other variation), emit `manifest.tsv` with columns:
  ```
  case_id  causal_gene  hpo_terms  vcf  variant_class
  ```
- **`run.py`** — drives all comparators per case (the sbatch handles this inline today; could move into `run.py` later for non-cluster reproduction).
- **`analyze.py`** — joins each tool's per-case output with the oracle causal gene, records the rank, writes a per-tool × variant-class summary TSV (median rank, Hits@10/50/100, MRR).

## Stratification & metrics

- **SV cases**: causal variant is SV ≥ 50 bp. Expected ~50-100 — *hapli's hypothesised winning slice.*
- **Compound-het cases**: two pathogenic variants in trans in a recessive gene. Expected ~50-100 — *hapli's second hypothesised winning slice.*
- **Single SNV/indel cases**: bulk of the remainder. Expected ~150-300 — *hapli expected to be parity-with-baselines.*

Metrics per slice: median rank, Hits@10 / Hits@100, MRR, AUROC for binary `gene_is_causal`. Negative control: 100 1000G samples (no diagnosis) under matched HPO queries — controls should not outrank true causal genes.

## Pre-requisites on cluster

Run once on IBEX before the sbatch will pass:

```bash
cd /ibex/scratch/projects/c2014/hapli-bench
git clone https://github.com/monarch-initiative/phenopacket-store.git
conda install -c bioconda svanna-cli=1.0.4 annotsv=3.4
svanna-cli download -d ./svanna_data -a hg38
# (optional) install Exomiser 14.x + hg38 phenotypic/variant DBs (~50 GB)
```

The sbatch's three optional comparators (`hapli + indigena`, SvAnna,
AnnotSV) are individually gated — each is skipped with a warning if its
prerequisites are missing, so the script tolerates partial installs.

## Hypothesis (paper hypothesis, locked)

- hapli + (INDIGENA *or* Resnik+BMA) **wins on SV and compound-het slices**.
- hapli **ties or loses on simple SNV/indel cases**, where per-variant
  predictors are well-tuned.

Honest report either way. Section 3.4 of `docs/bioinformatics_paper.md`
already has the `[PENDING B1.4]` Table 2 frame waiting for these numbers.
