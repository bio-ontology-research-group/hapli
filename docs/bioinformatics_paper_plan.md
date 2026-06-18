# hapli — *Bioinformatics* (OUP) submission plan

> Target venue: **Bioinformatics** (Oxford University Press) — Original Paper.
> Working draft: `docs/bioinformatics_paper.md`.
> Predecessor plan (Nature Comm SV collection): `docs/sv_submission_plan.md`
> — preserved as v2 reference, not the active plan.

---

## 0. Venue rationale

**Why Bioinformatics, not Nature Comm.**

- No access to clinical cohorts (cancer LR, rare-disease SR/LR), no IRB clearance for derived statistics, no functional validation hooks. The Nature Comm SV-collection plan correctly identified these as paper-floor requirements (R1, R12 in `sv_submission_plan.md`); they will not arrive in time.
- The pure methods/tool story — well-engineered framework, public benchmarks, head-to-head vs prior tools — is *exactly* the brief of Bioinformatics Original Papers. Recent precedents: AnnotSV, SvAnna, Liftoff, hifiasm, MoGAAAP. INDIGENA itself is under review at Bioinformatics.
- Bioinformatics has no collection deadline, so the schedule is flexible. Target submission: **end of summer 2026** (10 weeks experiments + 4 weeks writing + 2 weeks revision pad).

**What we sell.**

The paper-outline framing of two aggregation axes (variants → haplotype gene function; haplotypes → diploid genotype) is the headline contribution, supported by:

1. Per-haplotype protein materialization (`bcftools consensus` + Liftoff + translation + protein-diff) yielding `presence ∈ {intact, partial, low_identity, deleted, duplicated}`, `frameshift_region.restored`, `premature_stop_at`, and identity.
2. A first-class `compound_het_lof` flag from the diploid aggregator.
3. An SV-evidence chain (`CausingSVRecord`) linking presence calls back to causative VCF records.
4. A phenotype-aware ranking layer (`hapli prioritize`) combining the per-haplotype protein-impact score with one of two phenotype scorers — **INDIGENA** (KGE-based, primary) or **Resnik+BMA** (semantic similarity, fallback baseline). Both already implemented (`hapli/external/indigena.py`, `hapli/external/indigena_baselines.py`).
5. Mode A (phased VCF) + Mode B (pre-assembled haplotype FASTAs) parity.

**What we cut (vs. Nature Comm plan).**

- T1.2 cancer LR cohort — out (no data access).
- T2.1 rare-disease SR cohort — out (no data access).
- Cancer mode in pipeline (`analyze-cancer` CLI) — deferred to v2.
- ESM2 epistasis residual on cohorts — supplementary only.
- AlphaMissense aggregator on cohorts — supplementary only.

---

## 1. Tier 1 — locked experiments (cuts trigger non-submission)

| #    | Experiment | Status | Wall-time est. |
|------|---|---|---|
| **B1.1** | **Twelve motivating cases vs bcftools/csq** — already shipped (`benchmarks/paper_cases/run_summary.py`, table in `docs/paper_outline.md` §3.1). Used verbatim as paper Table 1. | DONE | — |
| **B1.2** | **HPRC R2 SV vignette (Mode B), scale to ≥100 samples × 80 ACMG SF genes** — existing 20-sample run extended. Adds the `CausingSVRecord` evidence chain to all presence ≠ intact calls; produces per-class presence distribution + per-gene LoF-AF table. Reproduces the §3.5 numbers at larger N. | EXISTING 20×80; need ≥100×80 scale | 1 cluster day after data download (4-5 days end-to-end with ~80 new HPRC R2 assemblies, ~50 GB each) |
| **B1.3** | **1000G ACMG calibration vs gnomAD v4** (Mode A) — existing 100-sample × 80-gene run; add the LoF-AF-vs-gnomAD scatter (Figure 3). | EXISTING; needs gnomAD join + figure | 1 day |
| **B1.4** | **Phenopacket benchmark vs SvAnna + AnnotSV + Resnik+BMA + INDIGENA (+ Exomiser if install permits)** — pull `phenopacket-store` (4,303 cases), filter to those with parseable variant data (target 300-500), run all tools, report median rank / Hits@10 / Hits@100 / MRR per tool, stratified by variant class (SV / SNV / indel / compound-het). Headline result. See §B1.4 detail below. | NEW — primary experimental work | ~3-4 weeks (curation + comparator installs + runs + analysis) |
| **B1.5** | **Synthetic ClinVar in-trans compound-het detection** — construct ~50 synthetic phased VCFs from ClinVar pathogenic pair annotations in known recessive genes; verify hapli's `compound_het_lof=True` recovers them with no false positives on randomized phasing of the same variants. | NEW — well-scoped | 1 week |
| **B1.6** | **SV-shape coverage** — existing 12 cases / 45 assertions (`benchmarks/sv/`); add 8 cases (tandem-segmental dup, exonic dup-tandem, intronic SV, partial-CDS deletion, in-frame multi-exon deletion, gene-fusion-via-deletion, paired-allele compound SV+SNV, complex inv-del). | EXISTING + 8 to add | 2 days |
| **B1.7** | **LOFTEE head-to-head on 12 cases + 1000G subset** — pre-empt the obvious reviewer ask (`R10` in `sv_submission_plan.md`). Wrap LOFTEE as `hapli/external/loftee.py`; show that its per-variant cascade misses Axis-1 frameshift-rescue (case 05) and Axis-2 compound-het-LoF aggregation (case 04). | NEW — small wrapper | 3 days |

### B1.4 — Phenopacket benchmark detail

**Cases.** Source: [`phenopacket-store`](https://github.com/monarch-initiative/phenopacket-store) (~4,303 cases, 277 diseases, 2,872 unique pathogenic alleles per PhEval 2025). Filter to cases with:
- ≥ 1 HPO term in the phenotypic profile,
- A causal variant in VCF-resolvable form (HGVS with reference allele resolvable, or genomic coordinates with REF/ALT), and
- A known causal gene (HGNC symbol or NCBI Gene ID).

Realistic yield after filtering: 300-500 cases. Stratify by variant class:
- **SV cases**: causal variant is a structural variant (DEL/DUP/INV/INS ≥ 50 bp). Expected ~50-100 cases — *hapli's hypothesised win slice*.
- **Compound-het cases**: two pathogenic variants in trans in a recessive gene. Expected ~50-100 cases — *hapli's second hypothesised win slice*.
- **Single-variant SNV/indel cases**: bulk of the remainder. Expected ~150-300 cases — *hapli is expected to be parity-with-baselines here, not winning.*

For each case, construct an input bundle:
- A synthetic phased VCF embedding the causal variant on hap1 (or hap1/hap2 for compound-het), with the rest of the gene cleared of variation.
- The patient's HPO term list (verbatim from the phenopacket).
- The known causal gene (oracle, for ranking evaluation).

**Comparators** (in priority order — drop from the bottom if install effort blocks):

| Tool | Variant model | Phenotype model | Priority |
|------|---|---|---|
| **hapli + INDIGENA** | per-haplotype protein | KGE (inductive) | P0 — headline |
| **hapli + Resnik+BMA** | per-haplotype protein | semantic similarity (no KGE) | P0 — INDIGENA-fallback story |
| **hapli + Jaccard** | per-haplotype protein | trivial set overlap | P0 — sanity floor |
| **SvAnna** | per-SV | per-HPO weight | P0 — user explicitly requested |
| **AnnotSV** | per-SV (annotation only) | none | P1 — wrapped already |
| **Exomiser** | per-variant (Jannovar+REVEL) | Phenodigm BMA | P1 — gold standard if install permits |
| **LIRICAL** | per-variant | likelihood-ratio HPO | P2 — if Exomiser works |

**Metrics.** Median rank of the known causal gene, Hits@10 / @50 / @100, mean reciprocal rank (MRR). Reported overall and stratified by variant class. Hypothesis: hapli + INDIGENA wins on SV and compound-het; ties or loses on simple SNV. Honest reporting if Exomiser beats us on SNV/indel.

**Negative-control sanity.** Use 100 1000G samples (no diagnosis) as null queries — phenotype-aware ranking should NOT make controls outrank causal genes on the matched phenopacket query.

---

## 2. Tier 2 — nice-to-have

| #    | Experiment | Trigger to drop |
|------|---|---|
| B2.1 | Exomiser + LIRICAL in B1.4 head-to-head | Drop if installs eat > 1 week — fall back to AnnotSV/SvAnna comparator set only |
| B2.2 | gnomAD v4 LoF-AF calibration figure across full HPRC + 1000G | Drop if HPRC scale-up (B1.2) stalls |
| B2.3 | Full HPRC R2 (~200 samples, all R2 release) | Drop if cluster contention; 100 is sufficient floor |
| B2.4 | SaProt (structure-aware) ablation on case 06 + GB1 DMS | Pure supplementary; drop without ceremony |
| B2.5 | Late-fusion human+mouse model for INDIGENA (`score_genes_fused`) | Drop if single-model already wins; keep only as supplementary ablation |

---

## 3. Code / infrastructure to ship

| File | What | Status |
|---|---|---|
| `hapli/external/svanna.py` | SvAnna wrapper, signature mirroring `hapli/external/annotsv.py::run_annotsv`. Java subprocess; `SvAnnaNotAvailable` exception for graceful degradation. | **NEW — week 1** |
| `hapli/external/loftee.py` | LOFTEE wrapper (VEP plugin). Per-variant LoF/HC/LC/OS calls; consumed by Mode A pipeline for per-variant baseline comparator only (does NOT participate in hapli's per-haplotype scoring). | **NEW — week 1** |
| `hapli/external/exomiser.py` | (Optional / B2.1) Exomiser wrapper. Java subprocess; heavy install. | **NEW — week 4 if pursued** |
| `hapli/interpretation/phenotype_match.py` | Layer 2 fusion: `combined_score = phenotype_score × functional_score`. Already designed in `sv_submission_plan.md` §2.8.3; port verbatim, but support both `IndigenaResult` and `BaselineRanking` (Resnik+BMA / Jaccard) as the phenotype side. | **NEW — week 2** |
| `hapli/cli/main.py::prioritize` | `hapli prioritize` CLI subcommand. Takes `--sample`, `--hpo`, `--analyses 'results/*_analysis.json'`, `--phenotype-scorer {indigena,resnik,jaccard}`, `--indigena-model`, `--hpo-obo`, `--inheritance {any,dominant,recessive}`, `--output`, `--top`. Produces a per-patient ranked TSV. | **NEW — week 2** |
| `benchmarks/phenopackets/` | New benchmark directory. `fetch.py` clones phenopacket-store + filters; `prepare.py` constructs per-case synthetic VCFs; `run.py` runs all comparators; `analyze.py` produces the rank-of-causal-gene tables. Mirrors the layout of `benchmarks/1000g_acmg/`. | **NEW — week 3-4** |
| `benchmarks/compound_het/` | Synthetic ClinVar in-trans benchmark. `fetch.py` pulls ClinVar pathogenic-pair annotations for recessive genes; `prepare.py` builds phased VCFs; `run.py` invokes hapli + records `compound_het_lof`. | **NEW — week 5** |
| `benchmarks/hprc/` | Extend `sample_list.tsv` from 20 → 100+ HPRC R2 samples; rerun pipeline; emit per-class presence distribution + per-gene LoF-AF table + SV-evidence chain TSV. | **EXTEND — week 2-3** |
| `tests/test_svanna.py`, `tests/test_loftee.py`, `tests/test_phenotype_match.py`, `tests/test_prioritize_cli.py` | Test scaffolding per new module. Stub fixtures for the external tool outputs (don't shell out in CI). | **NEW — weeks 1-2** |
| `hapli/external/svanna.py` install: bioconda `svanna-cli=1.0.4` or jar | OS: JDK 17 on cluster. SvAnna v1.0.4 from JAX GitHub releases. Cache `svanna --download hg38` once. | **week 1** |
| `hapli/external/loftee.py` install: VEP + LOFTEE plugin | Use Ensembl VEP 110 (cached on IBEX); LOFTEE GitHub. | **week 1** |
| Optional: `hapli/external/exomiser.py` install: Exomiser 14.x + 50 GB hg38 phenotypic + variant databases | Heavy; budget 2 days. | **week 4 if pursued** |

Target test count: 200+ passing (currently 185).

---

## 4. Datasets

### Already in repo / on cluster

- HPRC R2 phased assemblies (20 samples): `s3://human-pangenomics/working/HPRC_R2/...`.
- 1000G NYGC phased VCFs (100 samples × ACMG SF v3.2): `data/1000g_acmg/`.
- GRCh38 + GENCODE v45 GFF3.
- gnomAD v4 constraint: `gnomad.v4.0.constraint_metrics.tsv`.
- ClinGen dosage: `ClinGen_gene_curation_list_GRCh38.tsv`.
- HPO obo (for Resnik+BMA): expected at `resources/indigena/hp.obo`.

### New downloads required

| Dataset | URL / source | Size | Required for |
|---|---|---|---|
| HPRC R2 assemblies, samples 21–100 | `s3://human-pangenomics/working/HPRC_R2/` | ~80 × 50 GB = 4 TB scratch | B1.2 |
| HPRC R2 dipcall SV truth set per sample | `.../dipcall/<sample>.dip.vcf.gz` | ~10 GB total | B1.2 — confusion matrix |
| phenopacket-store | `https://github.com/monarch-initiative/phenopacket-store` | ~200 MB | B1.4 |
| ClinVar VCF (current release) | `https://ftp.ncbi.nlm.nih.gov/pub/clinvar/vcf_GRCh38/clinvar.vcf.gz` | ~2 GB | B1.5 |
| AnnotSV annotation bundle 3.4 | `https://www.lbgi.fr/AnnotSV/...` | ~3 GB | B1.4 |
| SvAnna data files (hg38) | `svanna --download hg38` | ~1 GB | B1.4 |
| HCOP human↔mouse ortholog table | `https://www.genenames.org/tools/hcop/` | ~50 MB | B1.4 (INDIGENA branch) |
| INDIGENA pre-trained bundle (TransD G4 inductive) | from Fernando Zhapa-Camacho or trained locally | ~340 MB | B1.4 (INDIGENA branch) |
| HPO obo (current) | `https://github.com/obophenotype/human-phenotype-ontology/releases/latest/download/hp.obo` | ~50 MB | B1.4 (Resnik+BMA branch) |
| HPOA disease-phenotype annotations | `https://hpo.jax.org/data/annotations` | ~50 MB | B1.4 (IC computation for Resnik) |
| MGI gene-phenotype | `data/MGI_GenePheno.rpt` from INDIGENA repo | ~50 MB | B1.4 (gene2pheno for Resnik+BMA mouse branch, optional) |
| Exomiser data bundle (if B2.1 alive) | `https://github.com/exomiser/Exomiser/releases` | ~50 GB | B2.1 |

All public; no dbGaP.

---

## 5. Compute budget

IBEX `pi-hohndor`, `batch` partition, 16-core × 128 GB nodes.

| Experiment | Samples × jobs | Mode | Est. wall | Cluster days |
|---|---|---|---|---|
| B1.2 HPRC scale 100 | 100 samples × 80 genes | B | ~3-4 h liftoff array + ~1 h analysis | 1 |
| B1.4 phenopacket runs | 300-500 cases × 5-7 tools | A | ~6 h total per tool on a single node | 2-3 |
| B1.5 ClinVar compound-het | 50 synth cases | A | minutes | 0 |
| B1.6 SV-shape benchmark | n/a | n/a | minutes | 0 |
| B1.7 LOFTEE head-to-head | 1000G subset (100 samples) | A | ~2 h | <1 |
| B2.1 Exomiser (if alive) | same as B1.4 | A | ~4 h additional | <1 |
| B2.3 HPRC scale to 200 | extra 100 samples | B | same shape as B1.2 | 1 |

**Total cluster footprint**: ~5-7 cluster-days. Trivial.
**Scratch storage**: ~4 TB for HPRC R2 (~80 new × 50 GB).
**Local storage**: ~5 GB for benchmark intermediates + final TSVs.

---

## 6. Schedule (16 weeks, target submission early October 2026)

> Start: **week of 2026-05-25**. Buffer to deadline: **Mon 2026-10-12** = 20 weeks. Schedule below uses 16 weeks; 4 weeks unallocated as revision-and-life pad.

### Weeks 1-2 (May 25 – Jun 7): Wrappers + CLI scaffolding

- Ship `hapli/external/svanna.py` + tests.
- Ship `hapli/external/loftee.py` + tests.
- Ship `hapli/interpretation/phenotype_match.py` + tests.
- Ship `hapli prioritize` CLI + smoke test.
- Begin downloading HPRC R2 samples 21–100 in background.
- Install SvAnna, LOFTEE on cluster; live-tool smoke tests.

### Weeks 3-4 (Jun 8 – Jun 21): HPRC scale + phenopacket curation kickoff

- Run HPRC scale-up (B1.2) on 100 samples; produce per-presence-class table + SV-evidence chain TSV; figure 2.
- Curate phenopacket-store: filter to ≥ 300 well-typed cases with parseable variants.
- Build `benchmarks/phenopackets/{fetch,prepare,run,analyze}.py`.
- Install Exomiser (start now if pursuing B2.1; it's the long pole).

### Weeks 5-6 (Jun 22 – Jul 5): Phenopacket benchmark runs + ClinVar compound-het

- Run hapli (INDIGENA, Resnik+BMA, Jaccard branches) + SvAnna + AnnotSV on the curated set.
- If Exomiser installed: run it too.
- Run ClinVar in-trans synthetic compound-het (B1.5).
- Land 8 new SV-shape cases (B1.6).

### Weeks 7-8 (Jul 6 – Jul 19): Analysis + figure prep

- Build rank-of-causal-gene tables, stratified by variant class.
- Build per-presence-class HPRC figure.
- Build LoF-AF-vs-gnomAD scatter (B1.3) — figure 3.
- Internal sanity review of all numbers; rerun any with flagged issues.

### Weeks 9-10 (Jul 20 – Aug 2): Lock tables + figures

- Tables 1, 2, 3 final.
- Figures 1 (schema), 2 (HPRC), 3 (1000G calibration), 4 (phenopacket benchmark), [Figure 5 optional: ClinVar compound-het PR curve].
- All paper-final numbers reproducible from `benchmarks/.../analyze.py` invocations pinned to specific commits.

### Weeks 11-12 (Aug 3 – Aug 16): First full draft

- Complete first draft of `docs/bioinformatics_paper.md`.
- Reproducibility checklist; every claim traceable.
- Tag `v1.0.0-rc1`.

### Weeks 13-14 (Aug 17 – Aug 30): Internal review #1 + revisions

- Distribute to internal reviewers (PI + co-authors).
- Address feedback.

### Weeks 15-16 (Aug 31 – Sep 13): Internal review #2 + supplementary

- Final co-author sign-off.
- Lock supplementary methods + tables + figures.
- Zenodo DOI for code + data.
- LaTeX conversion (OUP template).
- Submission package: cover letter, author contributions, COI, suggested reviewers.

### Week 17+ (Sep 14 onwards): Buffer / Submit

- Submit when ready. No collection deadline pressure.

---

## 7. Risk register (reduced from `sv_submission_plan.md`)

| #   | Risk | Probability | Impact | Mitigation |
|-----|---|---|---|---|
| B-R1 | Phenopacket curation yields < 100 well-typed cases with parseable variants | Low | High | Relax stratification (don't require 50% SV); fall back to ClinVar 2-hit set; report on whatever yield supports |
| B-R2 | INDIGENA pre-trained model not released by Fernando + train-ourselves fallback hits a snag | Medium | Medium (not Critical here, was Critical in NC plan) | **Resnik+BMA is already implemented** as a fully self-contained baseline (`hapli/external/indigena_baselines.py`); paper can lead with hapli+Resnik+BMA and treat INDIGENA as an additional comparator if it lands. Reframes the headline as "phenotype-fusion improves ranking on SV/compound-het slices" rather than "INDIGENA improves ranking" |
| B-R3 | Exomiser / LIRICAL install blocks for > 1 week | Medium | Low-Medium | Drop to AnnotSV + SvAnna only. Reviewers may ask for Exomiser in revision; budget a 1-week revision-pad install at that point |
| B-R4 | HPRC R2 dipcall SV truth set is inconsistent across samples 21–100 | Medium | Low | Fall back to a 50-sample subset where dipcall is consistent; report as known limitation |
| B-R5 | SvAnna wrapper brittle (Java, version-pinned data files) | Medium | Medium | Wrapper degrades to `SvAnnaNotAvailable`; keep AnnotSV as the SV-comparator floor |
| B-R6 | HapScoreDB reviewer-objection ("you're downstream of HapScoreDB") | High | Medium | Pre-empt in §4.1 of paper: HapScoreDB scores haplotype proteins for SNVs/indels in 1000G as a static catalog; hapli adds SV-aware presence calls, Axis-2 compound-het, phenotype-aware ranking, and works on either VCF or assemblies. Demarcation paragraph already written into draft. |
| B-R7 | Pangenome-graph reviewer-objection ("why not vg/Minigraph-Cactus annotation transfer?") | High | Medium | Discuss explicitly in §4 with defensible reason (interpretability, per-sample evidence chain, no graph dependency in clinical pipelines). Already in draft. |
| B-R8 | LOFTEE wrapper install issues (VEP version conflicts) | Low | Low | Run LOFTEE comparison on the 12 cases only as a per-variant baseline (no need for it at scale) |
| B-R9 | Phenopacket VCFs harder to construct than expected (e.g. HGVS-only with no reference allele resolvable) | Medium | Medium | Drop the un-resolvable cases up front; report retention rate transparently; do not silently fail |

---

## 8. Submission floor (below which we do not submit)

The paper must contain at least:

1. **Twelve motivating cases vs csq head-to-head** (B1.1, existing).
2. **HPRC R2 ≥ 50-sample SV vignette** with `CausingSVRecord` evidence chain (B1.2 minimum).
3. **1000G ACMG 100-sample LoF-AF table** (B1.3, existing).
4. **Phenopacket benchmark on ≥ 100 cases with ≥ 3 comparators** including SvAnna (B1.4 floor). At minimum: hapli + Resnik+BMA, SvAnna, AnnotSV. If INDIGENA + Exomiser land, both go in; if not, paper still stands.
5. **Synthetic SV-shape benchmark ≥ 12 cases / 45 assertions** (B1.6, existing).
6. **≥ 200 tests passing**, all benchmarks reproducible via committed `analyze.py` scripts.

If items 1, 2, 3, 5 hold but 4 collapses entirely (no phenopacket benchmark possible), the paper becomes an Applications Note (4-page format, no head-to-head ranking story) — substantially weaker but still publishable. **Default plan: pursue Original Paper format with B1.4 as the headline.**

---

## 9. Hard decision points (calendar)

| Date | Owner | Decision |
|---|---|---|
| End week 1 (Jun 1) | Lead | INDIGENA pre-trained model path: Fernando-release vs. train-ourselves vs. **fall back to Resnik+BMA primary** (already viable per B-R2) |
| End week 2 (Jun 7) | Lead | Exomiser pursuit: install or skip |
| End week 4 (Jun 21) | Lead | Phenopacket curation count locked; if < 100, escalate to ClinVar-only |
| End week 6 (Jul 5) | Lead | Comparator scope frozen — no new tools added after this |
| End week 8 (Jul 19) | Lead | Tables freeze |
| End week 10 (Aug 2) | Lead | Figures freeze |
| End week 12 (Aug 16) | All | First draft complete and distributed |
| End week 14 (Aug 30) | PI | Submission go/no-go |

---

## 10. Files a follow-on engineer needs to open

- `hapli/workflow/pipeline.py` — pipeline orchestrator (`HapliPipeline.run_gene_analysis`).
- `hapli/external/indigena.py` — INDIGENA inference + late-fusion (already shipped).
- `hapli/external/indigena_baselines.py` — Resnik+BMA + Jaccard (already shipped).
- `hapli/external/annotsv.py` — AnnotSV wrapper (already shipped).
- `hapli/external/svanna.py` — **TO WRITE** (week 1).
- `hapli/external/loftee.py` — **TO WRITE** (week 1).
- `hapli/interpretation/phenotype_match.py` — **TO WRITE** (week 2).
- `hapli/cli/main.py` — extend with `prioritize` subcommand (week 2).
- `benchmarks/phenopackets/` — **TO CREATE** (week 3-4).
- `benchmarks/compound_het/` — **TO CREATE** (week 5).
- `docs/bioinformatics_paper.md` — paper working draft (lives in repo, iterated from week 1).
