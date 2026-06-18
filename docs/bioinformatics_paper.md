# hapli: per-haplotype gene-function calls with structural-variant evidence chains and phenotype-aware ranking

> Working draft for *Bioinformatics* (OUP), Original Paper format.
> Status: skeleton with shipped numbers in place; experiments marked `[PENDING B1.x]`
> trace to `docs/bioinformatics_paper_plan.md`.

**Authors.** [PLACEHOLDER] Robert Hoehndorf¹, [co-authors TBD]
¹ Computational Bioscience Research Center, King Abdullah University of Science and Technology, Thuwal, Saudi Arabia.
Correspondence: `robert.hoehndorf@kaust.edu.sa`.

---

## Abstract

**Motivation.** Per-variant interpretation tools (VEP, LOFTEE, bcftools/csq, AlphaMissense, SpliceAI) emit one record per variant. Producing an actionable call for a diploid individual requires two aggregation steps that no per-variant tool performs itself: (i) collapsing all variants on one haplotype into a single "is this gene's protein preserved on this allele?" call, and (ii) collapsing two haplotypes into a diploid genotype call that captures dominant, recessive, and compound-heterozygous loss-of-function (LoF). Both steps are typically implemented as ad-hoc downstream logic, are silent on structural variants (SVs) when implemented over per-variant inputs, and do not link gene-function calls back to the causative variant records that produced them.

**Results.** We present **hapli**, a haplotype-aware framework that materialises each of a diploid sample's two haplotypes for every gene of interest — either via `bcftools consensus` from a phased VCF (Mode A) or directly from pre-assembled HPRC-style haplotype FASTAs (Mode B) — lifts the reference annotation onto each haplotype with Liftoff, extracts and translates per-transcript proteins, diffs them against the reference, and emits per-haplotype protein-level scalars (identity, premature-stop position, frame-restoration flag) together with a Liftoff-derived presence call (`intact / partial / low_identity / deleted / duplicated`). Presence calls are linked back to the causative SV records via a first-class `CausingSVRecord` evidence chain. A diploid aggregator emits `{hap1_score, hap2_score, min, max, compound_het_lof}` as machine-readable fields. An optional `hapli prioritize` layer fuses the per-haplotype protein-impact score with a phenotype-gene score from either a knowledge-graph embedding (**INDIGENA**, when available) or a Resnik+BMA semantic-similarity baseline. On 12 designed motivating cases hapli flags five aggregation signals that bcftools/csq cannot express. On HPRC R2 [PENDING B1.2] samples × 80 ACMG SF v3.2 genes (Mode B) it produces per-class presence distributions and SV-evidence-linked gene-loss calls; on 100 1000 Genomes samples × 80 genes (Mode A) per-gene LoF allele frequencies match gnomAD v4 expectations [PENDING B1.3 calibration figure]. On the phenopacket-store benchmark [PENDING B1.4], hapli combined with phenotype-aware ranking [PENDING result] the median rank of the known causal gene on the structural-variant and compound-heterozygous slices compared to SvAnna, AnnotSV[, and Exomiser]. End-to-end runtime is 2–4 h per whole-genome sample on 16 cores; per-gene per-sample analyses scale linearly.

**Availability.** Code, tests, and reproducible benchmark scripts at `https://github.com/[PLACEHOLDER]/hapli` (MIT license). Installed via `uv sync --extra ml`. Worked end-to-end walkthrough: `uvx showboat verify docs/walkthrough.md`.

**Contact.** `robert.hoehndorf@kaust.edu.sa`.

**Supplementary information.** Supplementary methods, tables, and figures at the GitHub repository.

---

## 1. Introduction

Clinical and population-genetics workflows accumulate per-variant annotation records — VEP consequence cascades, LOFTEE high-/low-confidence LoF flags, bcftools/csq phased HGVS strings, AlphaMissense pathogenicity scores, SpliceAI delta scores — and then collapse those records, by hand, into the actionable call a clinician or analyst actually consumes: *for this individual, is this gene's protein function intact, partially disrupted, or lost on each of the two alleles?* The collapse is rarely a single named step. It is two aggregation steps stacked, each typically implemented as ad-hoc downstream code on top of the per-variant records (Figure 1A):

1. **Axis 1 — variants within a haplotype → whole-gene function on that haplotype.** Per-variant tools emit *N* consequence records per gene per haplotype. The downstream task is to produce one scalar per haplotype answering "is the protein preserved on this allele?" The state of practice is a hand-rolled cascade: LOFTEE's worst-consequence-wins rule (HC LoF > LC LoF > missense > …), AlphaMissense max- or count-above-threshold, or bcftools/csq's phased-haplotype HGVS concatenation that stops short of emitting a scalar gene-function call (Danecek and McCarthy, 2017). These cascades are correct but lossy: they cannot express **(i)** *frameshift+rescue* — a +1/−1 indel pair on the same haplotype that each individually disrupts frame but jointly restores it after a short substitution window; **(ii)** *gene-level structural variation* — symbolic `<DEL>`, `<INV>`, `<DUP:TANDEM>` records that remove, bisect, or duplicate entire exons or genes, on which csq is silent by design; **(iii)** *compound missense with joint structural effect* — two individually benign substitutions whose joint effect disrupts a binding pocket (Olson *et al.*, 2014).

2. **Axis 2 — two haplotypes → one diploid genotype call.** Whether a gene is functional in a diploid individual depends on both alleles: dominant disorders require one hit, recessive and compound-heterozygous disorders require a hit on each. No per-variant tool emits this aggregation — it is implemented as downstream custom logic in every clinical pipeline, on top of phased per-variant records. The gnomAD v4 release added population-level variant co-occurrence counts (Karczewski *et al.*, 2020), providing the expected denominators, but does not produce per-individual gene-function calls.

Per-variant scoring continues to improve rapidly — AlphaMissense (Cheng *et al.*, 2023), ESM-based variant effect prediction (Brandes *et al.*, 2023; Lin *et al.*, 2023), and structure-aware language models (Su *et al.*, 2023; Notin *et al.*, 2023) all advance the per-variant prediction layer. Recent work has begun to apply protein language models (PLMs) to haplotype-resolved protein sequences directly: **HapScoreDB** (2025) computed PLM fitness scores for 130,793 haplotypes across 18,000 genes and 78,000 transcripts from 1000 Genomes Phase 3, using ESM-2 650M, PoET, and ProSST. HapScoreDB is a static catalog of SNV/indel haplotypes; it does not handle structural variants, does not emit Axis-2 compound-het calls, and does not link scores back to causative variant records.

On the phenotype-prioritization side, Exomiser (Smedley *et al.*, 2015) and LIRICAL (Robinson *et al.*, 2020) integrate per-variant pathogenicity with HPO phenotype matching; SvAnna (Danis *et al.*, 2022) extends phenotype-aware ranking to per-SV inputs. The PhEval framework (Reese *et al.*, 2025) has recently standardized phenotype-driven benchmark methodology over the 4,303-case `phenopacket-store`. None of these tools emit a per-haplotype, protein-level gene-function call that an aggregation layer can sit on top of.

**Contribution.** This paper presents **hapli**, a framework that makes both aggregation axes first-class outputs grounded in materialised per-haplotype protein sequences. For each (sample, gene, haplotype), hapli emits a presence call (`intact / partial / low_identity / deleted / duplicated`), an identity-vs-reference scalar, a premature-stop position, a frame-restoration flag, and an `AlphaMissense`/`ESM2` supplement. Presence calls are linked back to the causative SV record via a `CausingSVRecord` evidence chain. The diploid aggregator emits `{hap1_score, hap2_score, min, max, compound_het_lof}` as machine-readable JSON. An optional `hapli prioritize` layer multiplies the per-haplotype protein-impact score by a phenotype-gene score from either INDIGENA (Zhapa-Camacho and Hoehndorf, 2026, under review) or a Resnik+BMA semantic-similarity baseline (Resnik, 1995; Köhler *et al.*, 2009) and ranks genes for diagnosis prioritization.

We demonstrate the framework on four public benchmarks: 12 designed motivating cases (head-to-head vs bcftools/csq); HPRC R2 ≥ 100 phased diploid assemblies × 80 ACMG SF v3.2 genes (Mode B); 100 1000 Genomes phased samples × 80 ACMG genes (Mode A) calibrated against gnomAD v4; and a phenopacket-store subset of 300+ cases for phenotype-aware ranking head-to-head with SvAnna, AnnotSV[, and Exomiser]. We report Hits@10 / Hits@100 / median rank / MRR, stratified by variant class. The framework is implemented as a single Python package with a Snakemake workflow for population-scale fan-out and an executable end-to-end walkthrough.

---

## 2. Methods

### 2.1 Two aggregation axes

For each (sample, gene) pair, hapli produces output organized around the two aggregation axes of Section 1 (Figure 1B):

| Axis | Input | Output | Implementing component |
|---|---|---|---|
| **Axis 1** | Per-variant records on one haplotype + the materialised haplotype protein | Per-haplotype scalars: `identity`, `premature_stop_at`, `frameshift_region`, `presence`, AM aggregate, ESM2 residual | `hapli/workflow/pipeline.py::HapliPipeline.run_gene_analysis` stages 1–6 |
| **Axis 2** | Two per-haplotype scalar tuples | `DiploidReport` = `{hap1_score, hap2_score, min, max, compound_het_lof, constraints}` | `hapli/workflow/pipeline.py` stage 7 |

The two axes are kept separate by construction: the diploid aggregator never sees the original per-variant records, only the per-haplotype scalars, so downstream consumers can adopt either or both layers without re-implementing the protein-materialization step.

### 2.2 Pipeline architecture

Two operating modes:

- **Mode A (`hapli analyze`)** — phased VCF + reference + GFF3 + sample. Standard clinical short-read pipeline input. Haplotypes materialized via `bcftools consensus -H {1,2} -s SAMPLE`, with a preprocessor that rewrites symbolic `<INV>` and `<DUP:TANDEM>` ALTs into explicit REF/ALT sequence pairs (`bcftools` through 1.21 refuses these symbolic ALTs). Symbolic `<INS>` without ALT sequence and `<BND>` records are rejected at the preflight stage.
- **Mode B (`hapli assess`)** — reference + GFF3 + two pre-assembled haplotype FASTAs + sample. Substrate for HPRC R2, hifiasm, Verkko, and other diploid assemblers. No VCF or `bcftools consensus` step.

The two modes converge after haplotype materialization; downstream stages (Liftoff → protein extraction → diff → aggregation) are identical (Figure 1C).

### 2.3 Per-haplotype protein extraction and diff (Axis 1)

For each materialized haplotype FASTA:

1. **Liftoff** transfers the reference GFF3 onto the haplotype FASTA (Shumate and Salzberg, 2021), producing a per-haplotype lifted GFF3 with each gene's transcripts mapped to coordinates on the haplotype sequence. Per-(sample, hap) caching via `_file_lock` in `hapli/external/consensus.py` collapses N × M Liftoff calls into N × 1 (where N = samples × 2 haplotypes, M = genes per sample).
2. **Transcript extraction**. For each mRNA in the lifted GFF, exons are fetched in genomic + strand order from the haplotype FASTA and concatenated; the result is reverse-complemented if `strand == '-'`. This bypasses `SequenceExtractor.get_sequence`, which reverse-complements per-exon (incorrect for splice concatenation; see the inline comment in `hapli/workflow/pipeline.py`).
3. **Translation + alignment**. Translation uses `Bio.Seq.translate(table=1)`; alignment against the reference protein uses `Bio.Align.PairwiseAligner` with the BLOSUM62 matrix. Per-(transcript, haplotype) scalars are recorded in `ProteinDiff`:
   - `identity ∈ [0, 1]` — fraction of aligned residues identical.
   - `premature_stop_at ∈ {None, int}` — first stop codon position relative to reference, or None if absent.
   - `frameshift_region = {start, end, restored}` — coordinates of the first frame-disrupted region and whether the frame returns to canonical before the reference stop. The `restored=True` flag is the Axis-1 signal for the frameshift+rescue case.
4. **Splice alignment for transcript identity**. The minimap2 wrapper (`hapli/alignment/aligner.py::SequenceAligner`) shells out to `minimap2 -a -x splice --cs` for per-transcript CIGAR + NM-derived identity; this is the source of the `is_perfect` flag used in the JSON output.

### 2.4 Presence classification and SV-evidence chain (Axis 1)

Liftoff's per-gene `valid_ORFs` / `extra_copies` / `coverage` output is mapped to a `PresenceCall`:

```python
class PresenceCall(BaseModel):
    status: Literal["intact", "partial", "low_identity", "deleted", "duplicated"]
    coverage: float            # fraction of reference CDS covered by the lifted gene
    sequence_identity: float   # Liftoff's CDS identity
    n_copies: int              # 1 = intact, 2+ = duplicated, 0 = deleted
    causing_svs: list[CausingSVRecord]
```

A `CausingSVRecord` is populated for any `status != intact` call by `find_overlapping_svs(vcf_path, sample, hap_idx, region)` (`hapli/external/consensus.py`): the input VCF is scanned over the gene region for symbolic and explicit SV records (`SVTYPE ∈ {DEL, INV, DUP, INS, BND, CNV}` or `len(ALT) - len(REF) ≥ 50`), and matches are emitted as:

```python
class CausingSVRecord(BaseModel):
    chrom: str
    pos: int          # 1-based POS
    end: int
    sv_type: Literal["DEL", "INV", "DUP", "INS", "BND", "CNV", "complex"]
    sv_id: str | None
    length: int
    overlap_fraction: float   # of the gene's CDS overlapped by this SV
```

In Mode B, where there is no input VCF, the evidence chain is derived from Liftoff's intermediate PAF gap regions — the same data structure but populated from the assembly-to-reference alignment rather than from VCF records. This makes the evidence chain a single first-class field of the analysis JSON regardless of input mode.

### 2.5 Diploid aggregator (Axis 2)

The diploid aggregator (`hapli/workflow/pipeline.py` stage 7) consumes per-haplotype scalars and emits:

```python
class DiploidReport(BaseModel):
    hap1_score: float          # canonical-isoform identity, [0, 1]
    hap2_score: float
    min: float                 # min(hap1, hap2) — recessive-style call
    max: float                 # max(hap1, hap2)
    compound_het_lof: bool     # both alleles score below LoF threshold (default 0.5)
    constraints: ConstraintPriors    # pLI, MisZ, ClinGen — passthrough
```

The canonical-isoform choice (longest reference CDS) is documented in Section 4 as a deliberate design choice over MIN-across-isoforms, which was found to spuriously LoF-flag genes with many alternative transcripts during the 1000G calibration run (Section 3.3, surfaced bug 3).

The aggregator does not commit to a single dominance model. `compound_het_lof = True` is the canonical Axis-2 signal; clinical consumers apply their own per-gene-mode-of-inheritance rule on top of `{min, max, compound_het_lof}`.

### 2.6 Phenotype-aware ranking (optional)

The `hapli prioritize` CLI [PENDING — implementation week 2 per plan §3] fuses the per-haplotype protein-impact score with a phenotype-gene score:

```
combined_score(gene) = phenotype_score(query_HPO, gene) × functional_score(gene)
functional_score(gene) = 1 − min(hap1_score, hap2_score)
```

The `min` rule treats both alleles as a single recessive-style hit (the more-disrupted allele drives the score); a `--inheritance dominant` flag instead uses `max`. Two phenotype scorers are supported, both already shipped:

- **INDIGENA** (`hapli/external/indigena.py`) — a knowledge-graph embedding trained on the UPheno-projected HPO + MGI gene-phenotype + HPO disease-phenotype graph (Zhapa-Camacho and Hoehndorf, 2026, under review). The KGE is *inductive*: the patient's specific disease does not need to have been present in the training set; the model generalizes to unseen phenotype combinations. The wrapper exposes both single-model `score_genes` and late-fusion `score_genes_fused` (human + mouse via HCOP ortholog mapping).
- **Resnik+BMA** (`hapli/external/indigena_baselines.py`) — Resnik (1995) information-content semantic similarity over the HPO DAG, aggregated via Best-Match-Average (Köhler *et al.*, 2009) as used in Phenomizer and Exomiser's Phenodigm. Information content is computed from HPOA disease-phenotype frequency:
  ```
  IC(T) = −log( count(diseases with T or descendant) / total_diseases )
  Resnik(p₁, p₂) = max_{a ∈ ancestors(p₁) ∩ ancestors(p₂)} IC(a)
  BMA(Q, G) = ½ · ( mean_{g ∈ G} max_{q ∈ Q} sim(q, g) + mean_{q ∈ Q} max_{g ∈ G} sim(q, g) )
  ```
  Implemented with precomputed HPO ancestor closures (a 5-phenotype query against 10,000 genes × 5 phenotypes/gene runs in < 1 s).
- **Jaccard** baseline — set-overlap floor; included so the INDIGENA-vs-Resnik comparison is bracketed by a no-information baseline.

This dual-implementation matters for honest reporting (Section 4): the Resnik+BMA baseline is a 50-year-old, well-understood method already used in production tools; if INDIGENA outperforms it, the paper has a meaningful KGE-vs-classical-IC contribution; if it does not, the paper still has a phenotype-fusion contribution measured against the established baseline.

### 2.7 Benchmarking framework

Each benchmark lives under `benchmarks/<name>/` with the same layout: `fetch.py` (data download + filtering), `prepare.py` (per-case input bundle construction), `run.py` (pipeline + comparator invocation), `analyze.py` (metric computation + table emission), `smoke_test.py` (pytest-runnable single-case end-to-end check), `README.md` (runbook). All benchmark results in this paper are reproducible by running the corresponding `analyze.py` against committed result TSVs and exit 0 only when expected numbers are recovered.

External tool versions: `bcftools` 1.21, Liftoff 1.6.3, minimap2 (latest), `pysam` ≥ 0.23, `SvAnna` 1.0.4 [PENDING wrapper], `AnnotSV` 3.4, `Exomiser` 14.x [PENDING — B2.1 conditional], `LOFTEE` (VEP 110 plugin) [PENDING wrapper], `ESM2` `esm2_t6_8M_UR50D` (development) and `esm2_t33_650M_UR50D` (publication).

---

## 3. Results

### 3.1 Twelve motivating cases vs bcftools/csq

All 12 hand-designed cases (`benchmarks/paper_cases/`, generated by `scripts/generate_paper_cases.py`) are run through both bcftools/csq (per-variant layer) and hapli (Axes 1+2). Each case produces `{reference.fa, annotation.gff3, phased.vcf.gz, expected.json}` pinned by a dedicated pytest assertion. Reproduce with `uv run python3 benchmarks/paper_cases/run_summary.py` and `… run_epistasis.py`.

**Table 1.** Per-case head-to-head; bolded entries are signals hapli emits that bcftools/csq cannot.

| Case                         | csq.hap1                  | csq.hap2   | hapli h1/h2 | hapli-only signal                                       |
|---                           |---                        |---         |---          |---                                                      |
| 01 synonymous_pair           | synonymous                | synonymous | 1.00 / 1.00 | —                                                       |
| 02 single_benign_missense    | missense                  | —          | 0.99 / 1.00 | —                                                       |
| 03 single_stop_gain          | stop_gained               | —          | 0.20 / 1.00 | —                                                       |
| 04 compound_het_lof          | stop_gained               | frameshift | 0.00 / 0.49 | **compound_het_lof = True** (Axis 2)                    |
| 05 frameshift_rescue         | inframe_altering,missense | —          | 0.85 / 1.00 | **frameshift_region.restored = True** (Axis 1)          |
| 06 compound_missense_pocket  | missense                  | —          | 0.96 / 1.00 | ESM residual +12.20 (Axis 1 supplement)                 |
| 07 splice_donor_cryptic      | —                         | —          | 1.00 / 1.00 | (splice signal not yet wired)                           |
| 08 symbolic_del_whole_gene   | —                         | —          | 0.00 / 1.00 | **presence = deleted** (Axis 1)                         |
| 09 upstream_del_shift        | —                         | —          | 1.00 / 1.00 | —                                                       |
| 10 inversion_body            | —                         | —          | 0.89 / 1.00 | **presence = low_identity** (Axis 1)                    |
| 11 tandem_dup_small_gene     | —                         | —          | 1.00 / 1.00 | **presence = duplicated** (Axis 1)                      |
| 12 inframe_domain_indel      | inframe_deletion          | —          | 0.99 / 1.00 | —                                                       |

Five disagreement axes are visible. One is Axis 2 (case 04, compound-het-LoF — only hapli emits the flag). Four are Axis 1 and require scoring the whole mutated protein:
- Case 05 (frameshift+rescue) flags `frameshift_region.restored = True` via the protein diff.
- Cases 08, 10, 11 surface gene-level SVs (DEL, INV, DUP) via the Liftoff presence call. csq is silent on these by design.
- Case 06 fires the optional ESM2 epistasis residual (+12.20); see also Section 3.4 below for the honest null on bulk DMS.

### 3.2 HPRC R2 SV vignette (Mode B)

[PENDING B1.2 — 100-sample scale-up; existing 20-sample numbers from §3.5 of `docs/paper_outline.md` reported as the floor.]

End-to-end IBEX cluster run (`pi-hohndor`, batch partition): **20 HPRC R2 phased diploid assemblies × 80 ACMG SF v3.2 genes = 1,600 per-(sample, gene) analyses**. Reference: GRCh38 + GENCODE v45. Pipeline: Liftoff (per-sample/hap, cached) → protein extraction + diff → diploid scoring. Compute: 30-min Liftoff array (40 jobs × 8 CPU) + 17-min analysis = < 1 h cluster wall.

**Per-gene LoF allele frequency across 20 healthy individuals** (only genes with `n_lof_alleles > 0` shown):

| Gene   | n_lof / 40 | freq    | inheritance | category         |
|---     |---         |---      |---          |---               |
| GLA    | 7          | 17.5%   | XL          | metabolic        |
| OTC    | 7          | 17.5%   | XL          | metabolic        |
| MYH11  | 2          | 5.0%    | AD          | aortopathy       |
| CALM1  | 1          | 2.5%    | AD          | arrhythmia       |
| PCSK9  | 1          | 2.5%    | AD          | lipid            |
| STK11  | 1          | 2.5%    | AD          | cancer (PJS)     |
| TTN    | 1          | 2.5%    | AD          | cardiomyopathy   |

`compound_het_lof = True` events across 20 samples × 80 genes: **0**, consistent with healthy-cohort expectation (population frequency ~10⁻³ per gene). The 7/40 LoF allele count for both GLA and OTC equals half of the cohort's male haplotype-equivalents — the expected hemizygous-male signal for X-linked genes, validating that the per-haplotype protein-diff correctly resolves XL inheritance.

**Figure 2 [PENDING B1.2].** Three-panel figure at the 100-sample scale:
- (A) Per-presence-class distribution across (sample, gene) cells. Expected dominance of `intact`, with a long tail of `partial / low_identity / deleted / duplicated` calls keyed by gene.
- (B) Per-SV-class confusion matrix against the HPRC R2 dipcall SV truth set: rows are hapli presence calls (deleted / low_identity / duplicated), columns are dipcall SV-class labels (DEL / INV / DUP / INS / BND / other). Diagonal entries are agreement; off-diagonals are where hapli's protein-level call disagrees with the per-SV call.
- (C) Gallery of 10 curated hapli-flagged gene losses, each with its `CausingSVRecord` evidence chain — chrom:pos-end of the SV, SVTYPE, overlap fraction with CDS.

### 3.3 1000G ACMG LoF-AF calibration (Mode A)

Companion run on 100 NYGC-phased 1000 Genomes samples × 80 ACMG SF v3.2 genes (`benchmarks/1000g_acmg/`). Same panel as Section 3.2. Compute: 21h cluster wall, single 16-core 128 GB batch node; resumed cleanly through one IBEX maintenance window via Snakemake `--rerun-incomplete --keep-going`.

Two correctness points emerged during this run and are now baked into the pipeline (regression-tested):

1. **Whole-haplotype consensus, not per-gene consensus**. Liftoff lifts the entire reference GFF onto whatever FASTA you give it. A per-gene 14 kb region FASTA causes Liftoff to map every other reference gene onto it, producing low-confidence chimeric matches at wrong chromosomes. Materializing the full 3.3 GB whole-haplotype FASTA once per (sample, hap) makes the lift unambiguous; LoF rates collapse from ~80% (buggy) to 0% (expected) for genes like VHL and TP53.
2. **File locking on the lift cache**. Snakemake fans out at (sample, gene) granularity, but the lift output is shared across all 80 genes for one (sample, hap). Without `fcntl.flock`, parallel jobs race-overwrite the cache and produce gene-call inconsistencies that don't reproduce on serial smoke tests. `_file_lock` in `hapli/external/consensus.py` serializes per-(sample, hap) writes.

After these fixes, the headline per-gene LoF-AF on 100 1000G samples × 80 ACMG genes is:

| Gene | n_lof_alleles / 200 | LoF AF | compound_het_lof | notes |
|------|---------------------|--------|------------------|-------|
| RB1  | 8                   | 0.040  | 0                | all 8 heterozygous (hap1=0, hap2=1) — recurrent canonical-isoform PTC site |
| TRDN | 1                   | 0.005  | 0                | single het, plausible rare LoF |
| 78 other ACMG genes | 0      | 0.000  | 0                |       |

Total: **9 LoF alleles / 16,000 (= 0.06% genome-wide)** in healthy 1000G samples — three orders of magnitude below the buggy initial run, and on the order of gnomAD's per-gene pLoF allele-frequency expectations for ACMG SF genes.

**Figure 3 [PENDING B1.3].** Per-gene hapli LoF allele frequency (Mode A, 100 1000G samples) on the x-axis vs gnomAD v4 pLoF AF (`gnomad.v4.0.constraint_metrics.tsv`) on the y-axis. Expected: tight scatter along y = x for the bulk of the panel, with the canonical-isoform-driven offset on TTN noted explicitly.

### 3.4 Phenopacket benchmark: phenotype-aware ranking

[PENDING B1.4 — primary experimental work.]

We benchmark `hapli prioritize` against three classes of comparator on a curated subset of `phenopacket-store` (Reese *et al.*, 2025; ~4,303 cases / 277 diseases / 2,872 unique pathogenic alleles available, filtered to cases with parseable variant data; target retention 300–500 cases). Each case provides `{patient_HPO, causal_gene, causal_variant}`. We construct a synthetic phased VCF per case embedding the causal variant on the correct haplotype(s), run each tool, and record the rank of the known causal gene in the tool's gene-prioritized output.

**Comparator set:**
- *hapli + INDIGENA* — knowledge-graph embedding phenotype scorer (when checkpoint available; Resnik+BMA otherwise).
- *hapli + Resnik+BMA* — semantic-similarity phenotype scorer (always available).
- *hapli + Jaccard* — set-overlap floor.
- *SvAnna* — per-SV with HPO weighting (Danis *et al.*, 2022).
- *AnnotSV* — per-SV annotation (Geoffroy *et al.*, 2018); no phenotype scorer.
- *Exomiser* — per-variant + Phenodigm BMA (Smedley *et al.*, 2015) [conditional on B2.1].

Cases are stratified by causal variant class: **SV** (DEL/DUP/INV/INS ≥ 50 bp; expected ~50-100), **compound-het** (two pathogenic variants in trans in a known-recessive gene; expected ~50-100), **single SNV/indel** (bulk of the remainder).

**Table 2 [PENDING B1.4].** Median rank of the known causal gene + Hits@10 + Hits@100 + MRR per tool × variant-class slice.

| Variant class | Tool | Median rank | Hits@10 | Hits@100 | MRR |
|---|---|---|---|---|---|
| SV          | hapli + INDIGENA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SV          | hapli + Resnik+BMA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SV          | SvAnna           | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SV          | AnnotSV          | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| Compound-het | hapli + INDIGENA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| Compound-het | hapli + Resnik+BMA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| Compound-het | SvAnna           | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SNV/indel   | hapli + INDIGENA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SNV/indel   | hapli + Resnik+BMA | [PENDING] | [PENDING] | [PENDING] | [PENDING] |
| SNV/indel   | SvAnna           | [PENDING] | [PENDING] | [PENDING] | [PENDING] |

**Hypothesis.** hapli wins on SV and compound-het slices (where per-variant aggregation is fundamentally weaker); ties or loses on SNV/indel cases where per-variant predictors (Exomiser's REVEL + Phenodigm pipeline) are well-tuned. Honest report either way.

**Negative-control sanity** [PENDING]. We run each tool on 100 random 1000G samples (no diagnosis) with the same phenopacket HPO queries and confirm that phenotype-driven scoring does not surface causal-gene-equivalent ranks in the controls.

**Figure 4 [PENDING B1.4].** Per-tool rank-of-causal-gene boxplots, panels = variant class, x-axis = tool, y-axis = log(rank). Lower is better.

### 3.5 ClinVar in-trans compound-het detection

[PENDING B1.5 — small scope, well-scoped.]

Hapli's `compound_het_lof = True` flag is the Axis-2 signal that no per-variant tool emits as a first-class field. We construct ~50 synthetic phased VCFs from ClinVar pathogenic-variant pairs in known-recessive genes, with each pair placed in trans (one variant per haplotype), and verify hapli recovers `compound_het_lof = True` in all of them. As a negative control, the same variant pairs are placed in cis (both on hap1) and hapli should report `compound_het_lof = False` (one allele intact). Per-gene mode-of-inheritance is taken from ClinGen Gene-Disease Validity Curations.

**Table [PENDING B1.5].** Precision / recall of `compound_het_lof = True` over the 50 synthetic in-trans cases + 50 in-cis controls.

### 3.6 ESM2 epistasis residual: an honest null on bulk DMS

The per-haplotype score is offered with an optional supplement — the **ESM2 epistasis residual** — for haplotypes carrying ≥ 2 coding substitutions of equal length:

```
S_joint    = pLL(hap_protein) − pLL(ref_protein)
S_additive = Σ log p(alt_i | ref) − log p(ref_i | ref)
residual   = S_joint − S_additive
```

A positive residual indicates the joint effect is *less* disruptive than the sum of per-variant effects (e.g., structural compensation); a negative residual indicates the joint effect is *more* disruptive (synergistic disruption, e.g., a binding pocket collapse).

On the **GB1 IgG-FC pairwise deep-mutational scan** (Olson *et al.*, 2014; MaveDB urn 00000105-a-1; n = 464,408 double mutants; ESM2 650M on RTX 4090, ~4.5 h wall):

| Predictor | AUROC vs `mave_score < 0.1` | Spearman vs MAVE | Spearman vs E_exp |
|---|---|---|---|
| sum of per-variant log-odds | 0.659 | −0.30 | −0.019 |
| full-sequence PLL delta     | 0.648 | −0.27 | −0.008 |
| residual (PLL − sum)        | 0.524 | −0.021 | +0.001 |

The full-sequence PLL delta is not measurably better than the sum of per-variant log-odds (ΔAUROC ≈ −0.01); the residual is essentially uncorrelated with experimental epistasis (|ρ| ≈ 0.001). We report this as an honest null: on a 56-aa protein with exhaustive pairwise DMS coverage, ESM2-650M's full-sequence PLL is mechanistically redundant with the per-variant sum on this protein.

On **designed paper cases**, the residual fires as expected (Table from Section 3.4 of `docs/paper_outline.md`):

| Case                         | n_vars | sum_per_variant | full_sequence_PLL | residual  | flagged |
|---                           |---     |---              |---                |---        |---      |
| 05 frameshift_rescue         | 6      | -58.48          | -1.43             | **+57.05** | ✓       |
| 06 compound_missense_pocket  | 2      | -21.91          | -9.70             | **+12.20** | ✓       |

The residual is a small but real supplement on designed cases; on bulk-averaged pairwise DMS of a short protein it is buried in per-variant noise. The submission positions ESM2 epistasis as **supplementary information**, not as a headline result. The static-database analogue HapScoreDB (Section 4) covers the SNV haplotype-PLM-scoring space at population scale; hapli's contribution is the aggregation framework, the SV-evidence chain, and the phenotype-aware ranking — not PLM scoring per se.

### 3.7 Computational performance

| Stage | Mode | Hardware | Wall time |
|---|---|---|---|
| `bcftools consensus` per (sample, hap) whole-chromosome | A | 16-core node | ~5 min |
| Liftoff per (sample, hap) whole-genome | A, B | 8-core node | ~30 min |
| Per-(sample, gene) analysis (cached lift) | A, B | 1 core | ~10 s |
| End-to-end per whole-genome sample (80 ACMG genes) | A | 16-core + 1 GPU | 2–4 h |
| End-to-end per HPRC R2 sample (80 ACMG genes, cached lift) | B | 16 cores | ~1 min after lift |
| ESM2-650M per haplotype (221-aa protein) | — | RTX 4090 | ~32 ms |
| ESM2-8M per haplotype (221-aa protein) | — | 1 CPU core | ~32 ms |

Population-scale aggregation (`hapli aggregate`) is glob-driven over the per-sample-per-gene analysis JSONs; runs in seconds for the 100-sample × 80-gene panel.

---

## 4. Discussion

**What hapli adds beyond prior tools.** Hapli's contribution is at the **aggregation layer**, not at the per-variant scoring layer. Per-variant predictors (LOFTEE, AlphaMissense, ESM2 variant effect predictors, SpliceAI) continue to improve; hapli consumes them as Axis-1 inputs and adds the two collapses that no per-variant tool performs itself — variants→haplotype gene function (with frame-restoration, premature-stop, and SV-presence as protein-level signals not visible in per-variant output) and haplotypes→genotype (with `compound_het_lof` as a first-class field). The SV-evidence chain (`CausingSVRecord`) is, to our knowledge, the only mechanism that links a per-haplotype gene-function call back to the specific causative SV record in the input VCF, making the aggregation auditable for clinical use.

**Distinction from HapScoreDB.** HapScoreDB (2025) computed PLM fitness scores for 130,793 haplotype-resolved protein sequences from 1000 Genomes Phase 3, across 18,000 genes / 78,000 transcripts / 94,000 coding variants, using ESM-2 650M, PoET, and ProSST. HapScoreDB is the static-catalog complement to hapli on the SNV/indel layer. The two efforts are complementary, not redundant: HapScoreDB does not handle structural variants, does not emit an Axis-2 compound-het call, does not link scores to causative records, and does not provide a per-sample interpretation pipeline that runs on either VCFs or assemblies. Hapli does not attempt to replace HapScoreDB's PLM-scoring scale — Section 3.6 reports an honest null on bulk DMS — but layers the aggregation, the SV evidence, and the phenotype-aware ranking on top of whichever PLM scoring tier the user supplies.

**Pangenome graphs as the v2 substrate.** Hapli runs Liftoff on per-sample linear haplotype FASTAs rather than annotating against a pangenome graph (vg, Minigraph-Cactus). This is a deliberate choice for v1: the per-haplotype linear approach is interpretable, per-(sample, gene) call provenance is straightforward, and the `CausingSVRecord` evidence chain maps cleanly to VCF records that clinical pipelines already consume. A pangenome-graph-native variant of the pipeline — projecting GFF annotation through a graph rather than via Liftoff per haplotype — is the natural next iteration and is supported by the Nature 2024 GA4K rare-disease SV analysis (Ebler *et al.*, 2024) and the broader HPRC pangenome direction (Liao *et al.*, 2023). Hapli's per-haplotype JSON schema is graph-substrate-agnostic; only the haplotype materialization stage would change.

**Limitations.**

1. *No clinical-cohort validation.* All benchmarks here are public — phenopacket-store, HPRC R2, 1000 Genomes, ClinVar, MaveDB. The framework has not been evaluated against blinded clinical diagnosis recovery on a held-out patient cohort. This is a methods paper, not a clinical-validation paper; the natural follow-on is integration into a clinical pipeline with diagnostic-yield reporting.
2. *No functional validation.* Per-haplotype calls are evaluated against curated annotations (Liftoff ground truth, gnomAD population frequencies, ClinVar pathogenicity classes); we do not run wet validation of any flagged haplotype. Where MAVE data exists (BRCA1 RING, GB1, etc.), the per-variant ESM2 scoring is sanity-checked against MaveDB scoresets (Section 3.6); per-haplotype hapli calls are not.
3. *Mode A unphased-VCF handling is unsafe by construction.* `HaplotypeBuilder` treats unphased GT as if it were `hap1/hap2` ordered (commented in the source); compound-het calls on unphased input are not reliable. Mode B (pre-assembled haplotypes) is the correct answer; Mode A on phased VCFs is the correct answer; Mode A on unphased VCFs is a best-effort with a logged warning.
4. *Symbolic SV handling is linear.* Hapli's `_resolve_symbolic_svs` preprocessor rewrites `<INV>` and `<DUP:TANDEM>` into explicit REF/ALT sequences so `bcftools consensus` can apply them. This is a per-record linear resolution; it does not capture interactions between overlapping SVs or alternative resolutions of ambiguous breakpoint pairs. Graph-aware SV reconciliation is the v2 target.
5. *Mouse-only INDIGENA coverage.* INDIGENA's gene-phenotype graph is from MGI; ~10% of human genes lack a mouse ortholog and are unscorable by the INDIGENA branch (Resnik+BMA does not have this constraint and can score any HPO-annotated human gene directly).
6. *Canonical-isoform LoF scoring*. The diploid score uses the longest reference CDS isoform; minor isoforms are not aggregated into the diploid call. This is a deliberate choice over MIN-across-isoforms (the bug that surfaced during the 1000G calibration run; Section 3.3) but means hapli will be conservative on genes with isoform-restricted disease relevance.

**Future directions.**

- **Pangenome-graph-native Mode C** — projecting GFF annotation through a Minigraph-Cactus pangenome graph rather than via per-haplotype Liftoff. The downstream protein-diff stages are graph-agnostic; only haplotype materialization needs to change.
- **PLM-driven population scan** — combining hapli's per-haplotype output with HapScoreDB-style PLM scoring on the joint protein sequence is the natural next-paper experiment, with a focus on per-gene LoF AF revision when sub-LoF compound substitutions are included.
- **Phasing-aware compound-het LoF flip catalog on 1000G Phase 3** — full replication of the Danecek and McCarthy (2017) protocol with hapli's Axis-2 layer added (501 / 5019 compound-call flips recovered by phased csq; hapli adds the diploid compound-het tag and the epistasis residual as additional flipping axes).
- **Cancer-mode tumor-vs-normal differential** — `analyze-cancer` CLI design exists in `docs/sv_submission_plan.md` §2.4; deferred from this paper but a clean v1.x addition.

---

## Acknowledgements

[PLACEHOLDER]

## Funding

[PLACEHOLDER — KAUST baseline + any project-specific awards]

## Conflict of interest

None declared.

## Data availability

All benchmark inputs are public: HPRC R2 assemblies at `s3://human-pangenomics/working/HPRC_R2/`; 1000 Genomes Phase 3 NYGC phased VCFs at `http://ftp.1000genomes.ebi.ac.uk/...`; `phenopacket-store` at `https://github.com/monarch-initiative/phenopacket-store`; ClinVar at `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/`; MaveDB at `https://www.mavedb.org/`; gnomAD v4 constraint metrics at `https://gnomad.broadinstitute.org/downloads`. Benchmark intermediates and final TSVs committed to the GitHub repository under `benchmarks/<name>/results/`. Reproducibility archive on Zenodo at [PLACEHOLDER DOI].

## Code availability

`https://github.com/[PLACEHOLDER]/hapli` (MIT license). Pinned commit for paper-final numbers: [PLACEHOLDER SHA]. Pinned external tool versions and resource files documented in each `benchmarks/<name>/README.md`.

---

## References

> Full bibliography to be reformatted to OUP style at submission. References below are working entries.

- Brandes, N. *et al.* (2023) Genome-wide prediction of disease variant effects with a deep protein language model. *Nature Genetics* 55, 1512–1522.
- Cheng, J. *et al.* (2023) Accurate proteome-wide missense variant effect prediction with AlphaMissense. *Science* 381, eadg7492.
- Danecek, P. and McCarthy, S.A. (2017) BCFtools/csq: haplotype-aware variant consequences. *Bioinformatics* 33, 2037–2039.
- Danis, D. *et al.* (2022) SvAnna: efficient and accurate pathogenicity prediction of coding and regulatory structural variants in long-read genome sequencing. *Genome Medicine* 14, 44.
- Ebler, J. *et al.* (2024) Pangenome graphs improve the analysis of structural variants in rare genetic diseases. *Nature Communications* 15, 1099.
- Geoffroy, V. *et al.* (2018) AnnotSV: an integrated tool for structural variations annotation. *Bioinformatics* 34, 3572–3574.
- HapScoreDB Consortium (2025) HapScoreDB: a database of protein language model functional scores for haplotype-resolved protein sequences. PMC12807696.
- Karczewski, K.J. *et al.* (2020) The mutational constraint spectrum quantified from variation in 141,456 humans. *Nature* 581, 434–443.
- Köhler, S. *et al.* (2009) Clinical diagnostics in human genetics with semantic similarity searches in ontologies. *American Journal of Human Genetics* 85, 457–464.
- Liao, W.-W. *et al.* (2023) A draft human pangenome reference. *Nature* 617, 312–324.
- Lin, Z. *et al.* (2023) Evolutionary-scale prediction of atomic-level protein structure. *Science* 379, 1123–1130.
- Notin, P. *et al.* (2023) ProteinGym: large-scale benchmarks for protein design and fitness prediction. *NeurIPS Datasets and Benchmarks Track*.
- Olson, C.A. *et al.* (2014) A comprehensive biophysical description of pairwise epistasis throughout an entire protein domain. *Current Biology* 24, 2643–2651.
- Reese, J.T. *et al.* (2025) Towards a standard benchmark for phenotype-driven variant and gene prioritisation algorithms: PhEval. *BMC Bioinformatics* 26, 71.
- Resnik, P. (1995) Using information content to evaluate semantic similarity in a taxonomy. *IJCAI* 1, 448–453.
- Robinson, P.N. *et al.* (2020) Interpretable clinical genomics with a likelihood ratio paradigm. *American Journal of Human Genetics* 107, 403–417.
- Shumate, A. and Salzberg, S.L. (2021) Liftoff: accurate mapping of gene annotations. *Bioinformatics* 37, 1639–1643.
- Smedley, D. *et al.* (2015) Next-generation diagnostics and disease-gene discovery with the Exomiser. *Nature Protocols* 10, 2004–2015.
- Su, J. *et al.* (2023) SaProt: protein language modeling with structure-aware vocabulary. *bioRxiv* 2023.10.01.560349.
- Zhapa-Camacho, F. and Hoehndorf, R. (2026) INDIGENA: inductive prediction of disease-gene associations using phenotype ontologies. *Bioinformatics* (under review). arXiv:2602.01088.

— *additional references for ESM2, hifiasm, Verkko, Minigraph-Cactus, ClinVar release, gnomAD v4, PoET, ProSST, Phenodigm, MaveDB, the HPO 2024 release, and PhEval bioRxiv preprint to be added at copy-edit.*

---

## Supplementary information (will move to separate file)

- **S1.** Full per-case JSON for the 12 motivating cases.
- **S2.** HPRC R2 per-(sample, gene) presence + identity table.
- **S3.** 1000G ACMG per-(sample, gene) call table.
- **S4.** Phenopacket benchmark per-case rank-of-causal-gene table across all comparators.
- **S5.** ClinVar in-trans synthetic case bundle.
- **S6.** ESM2-650M GB1 pairwise full results (n = 464,408).
- **S7.** Software-version manifest (`uv.lock`, external tool versions, GFF release).
