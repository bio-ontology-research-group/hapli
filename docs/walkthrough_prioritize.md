# hapli prioritize: end-to-end walkthrough on paper case 04

*2026-05-21T19:34:43Z by Showboat 0.6.1*
<!-- showboat-id: 03d314a9-5e1e-4096-9013-dc141991323e -->

This walkthrough takes the bundled compound-het LoF paper case (`data/paper_cases/04_compound_het_lof/`), runs the full hapli pipeline on it, then ranks the resulting gene with `hapli prioritize` using a Jaccard phenotype scorer. Verify the doc by running `uvx showboat verify docs/walkthrough_prioritize.md` from the repo root.

## 1. The fixture

Paper case 04 is a deliberately tiny synthetic bundle: one chromosome, one gene (G1), two phased variants chosen so that hap1 carries a stop-gain and hap2 carries a frameshift — the textbook compound-het LoF pattern that no per-variant aggregation rule recovers as a single diploid call.

```bash
ls -1 data/paper_cases/04_compound_het_lof/ | grep -v _db && echo --- && zcat data/paper_cases/04_compound_het_lof/phased.vcf.gz | grep -v '^##'
```

```output
annotation.gff3
expected.json
phased.vcf.gz
phased.vcf.gz.tbi
reference.fa
reference.fa.fai
---
#CHROM	POS	ID	REF	ALT	QUAL	FILTER	INFO	FORMAT	S1
chr1	1010	.	GCT	TAA	.	PASS	.	GT	1|0
chr1	1148	.	G	GA	.	PASS	.	GT	0|1
```

## 2. Run `hapli analyze`

This is the upstream half of the pipeline: materialize hap1/hap2, lift the GFF onto each, diff the proteins, emit the schema-v2 JSON. The output we care about for the prioritize stage is the `evidence.diploid` block — specifically the `compound_het_lof` flag.

```bash
rm -rf /tmp/hapli_wp/analyze_out && uv run hapli analyze --gene G1 --sample S1 --vcf data/paper_cases/04_compound_het_lof/phased.vcf.gz --reference data/paper_cases/04_compound_het_lof/reference.fa --gff data/paper_cases/04_compound_het_lof/annotation.gff3 --output-dir /tmp/hapli_wp/analyze_out 2>&1 | sed -E 's/\[[0-9-]{10} [0-9:]{8}\] //g' | grep -E '(compound_het_lof|protein identity|Analysis saved)' | sed 's|/tmp/hapli_wp|<workdir>|g'
```

```output
INFO: hap1 T1: protein identity=0.9899 subs=1 pts=4 fs_region=no
INFO: hap2 T1: protein identity=0.4900 subs=50 pts=None fs_region=yes
INFO: G1 diploid: hap1=0.000 hap2=0.490 min=0.000 max=0.490 compound_het_lof=True
INFO: Analysis saved to <workdir>/analyze_out/S1_G1_analysis.json
```

The headline at the bottom — `compound_het_lof=True` — is the Axis-2 signal. hap1 carries the stop-gain (identity 0.99 but pts=4: a premature stop at codon 4 drops the per-haplotype score to 0.0); hap2 carries the frameshift (identity 0.49). The diploid call combines both into a single recessive-style LoF.

## 3. Build a tiny gene2pheno fixture

For `hapli prioritize` we need a gene-to-HPO map. The natural source is HPOA's `genes_to_phenotype.txt` (the parser autodetects that header layout); for the walkthrough we write a 3-line fixture that maps G1 to two synthetic HPO terms.

```bash
printf 'gene_symbol\thpo_id\nG1\tHP:0001250\nG1\tHP:0001263\nDECOY\tHP:0099999\n' > /tmp/hapli_wp/gene2pheno.tsv && cat /tmp/hapli_wp/gene2pheno.tsv
```

```output
gene_symbol	hpo_id
G1	HP:0001250
G1	HP:0001263
DECOY	HP:0099999
```

## 4. Run `hapli prioritize`

The new CLI fuses the per-haplotype functional score with a phenotype score from one of {indigena, resnik, jaccard}. We use `jaccard` here because it requires no model bundle or HPO obo — the simplest baseline, suitable as a CI smoke. Production runs would pass `--phenotype-scorer resnik --hpo-obo ... --hpoa ...` or `--phenotype-scorer indigena --indigena-model ... --hcop ...`.

```bash
uv run hapli prioritize --sample S1 --hpo HP:0001250,HP:0001263 --analyses "/tmp/hapli_wp/analyze_out/S1_*_analysis.json" --phenotype-scorer jaccard --gene2pheno /tmp/hapli_wp/gene2pheno.tsv --output /tmp/hapli_wp/ranked.tsv 2>&1 | sed -E 's/\[[0-9-]{10} [0-9:]{8}\] //g' | sed 's|/tmp/hapli_wp|<workdir>|g' && echo --- && cat /tmp/hapli_wp/ranked.tsv
```

```output
Prioritized 1 genes for sample 'S1'; 1 surfaced (combined_score > 0); top write → <workdir>/ranked.tsv
---
sample	gene	rank	combined_score	phenotype_score	functional_score	presence_hap1	presence_hap2	hap1_score	hap2_score	min_score	max_score	compound_het_lof	n_causing_svs	inheritance_consistent
S1	G1	1	1.000000	1.000000	1.000000	uncertain	uncertain	0.0000	0.4900	0.0000	0.4900	true	0	recessive
```

## 5. What the output means

| Column | Value | Interpretation |
|---|---|---|
| `rank` | 1 | Only surfaced gene (DECOY has no phenotype overlap so combined_score=0 and is dropped by default) |
| `combined_score` | 1.000 | phenotype × functional |
| `phenotype_score` | 1.000 | Jaccard({HP:0001250,HP:0001263}, {HP:0001250,HP:0001263}) = 2/2 |
| `functional_score` | 1.000 | 1 − min(hap1, hap2) = 1 − 0 |
| `compound_het_lof` | true | The Axis-2 signal: both alleles independently below LoF threshold |
| `inheritance_consistent` | recessive | Both haps ≤ 0.5 → recessive-style pattern. Audit flag, not used to filter. |

The same CLI swaps the phenotype scorer with one flag — `--phenotype-scorer resnik` adds `--hpo-obo`, `--hpoa`, and `--gene2pheno`; `--phenotype-scorer indigena` adds `--indigena-model` and `--hcop`. The fusion logic is identical.
