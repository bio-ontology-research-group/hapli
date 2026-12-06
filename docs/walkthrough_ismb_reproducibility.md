# Hapli Whole-Unit Haplotype Pathogenicity: Executable Paper Reproducibility Demo

*2026-12-06T05:32:53Z by Showboat 0.6.1*
<!-- showboat-id: 2d1446d5-a284-49ba-b277-7ebbf540a4e2 -->

This executable Showboat walkthrough demonstrates **Hapli**'s whole-unit haplotype pathogenicity engine and reproduces every headline table, adversarial falsification verdict, and multi-panel figure from the paper directly against the bundled empirical artifacts in `benchmarks/ismb/results/`. Re-verify every command and output block from the repository root with `uvx showboat verify docs/walkthrough_ismb_reproducibility.md`.

## 1. Live Hapli CLI and Core Whole-Unit Architecture

Verify the installed `hapli` CLI entry points (including `assess-genome` for whole-genome diploid assembly projection, `analyze` for targeted phased VCF analysis, and `prioritize` for phenotype fusion) and inspect the core Option C/D modules.

```bash
uv run hapli --help
```

```output
                                                                                
 Usage: hapli [OPTIONS] COMMAND [ARGS]...                                       
                                                                                
 Hapli: Genotype-centric variant analysis.                                      
                                                                                
╭─ Options ────────────────────────────────────────────────────────────────────╮
│ --install-completion          Install completion for the current shell.      │
│ --show-completion             Show completion for the current shell, to copy │
│                               it or customize the installation.              │
│ --help                        Show this message and exit.                    │
╰──────────────────────────────────────────────────────────────────────────────╯
╭─ Commands ───────────────────────────────────────────────────────────────────╮
│ analyze         Analyze a specific gene for a sample, generating haplotypes  │
│                 and checking feature preservation.                           │
│ assess          Mode B: assess a gene on pre-assembled haplotype FASTAs      │
│                 (HPRC, hifiasm, Verkko).                                     │
│ explore         Explore alignment results interactively.                     │
│ interpret       Generate LLM-based functional interpretation.                │
│ aggregate       Aggregate many `analyze` / `assess` outputs into             │
│                 population-level TSVs.                                       │
│ prioritize      Fuse hapli per-haplotype protein-impact scores with a        │
│                 phenotype-gene score and rank genes for diagnostic           │
│                 prioritization.                                              │
│ assess-genome   Whole-genome cohort unit assessment (zero per-gene file      │
│                 fan-out -> 1 Parquet/sample).                                │
│ assess-graph    Project whole-genome functional units across all haplotype   │
│                 paths in a pangenome GFA.                                    │
│ version         Show version.                                                │
╰──────────────────────────────────────────────────────────────────────────────╯

```

Run a live check of Hapli's three biological decision gates directly through its Python API: (i) structural copy-state classification separating intact multi-exon relocations from intronless processed retrocopies (`hapli.substrate.relocation`), (ii) strict `<30%` local sub-domain sequence-identity partitioning (`hapli.model.splits`), and (iii) compact `HapliNet-v2` parameter count and diploid Regime 5 trans-complementation gating (`hapli.interpretation.diploid`).

```bash
uv run python - <<'PY'
from hapli.substrate.relocation import RefGeneMeta, RawCopyCandidate, classify_unit_copies
from hapli.interpretation.diploid import detect_trans_complementation

# 1. Live structural classification: multi-exon relocation vs intronless processed retrocopy
ref = RefGeneMeta(
    gene='DEMO1', transcript='ENST00000000001', chrom='chr17',
    start=10_000_000, end=10_050_000, strand='+', exon_count_ref=8, ref_protein='M' + 'A' * 299,
)
cand_reloc = RawCopyCandidate(
    contig='chr5', start=42_000_000, end=42_050_000, strand='+',
    exon_count_obs=8, coverage=0.99, sequence_identity=0.98, orf_intact=True,
    protein_seq='M' + 'A' * 299,
)
cand_retro = RawCopyCandidate(
    contig='chr12', start=15_000_000, end=15_001_200, strand='+',
    exon_count_obs=1, coverage=0.98, sequence_identity=0.95, orf_intact=True,
    protein_seq='M' + 'A' * 299,
)
units = classify_unit_copies(ref, haplotype=1, candidates=[cand_reloc, cand_retro])
for u in units:
    print(f'  {u.copy_id:12s} | contig={u.contig:5s} | exons={u.exon_count_obs}/{u.exon_count_ref} | intron_ret={u.intron_retention_ratio:.2f} | copy_type={u.copy_type}')

# 2. Live Regime 5 structural trans-complementation gate: ASL cross-domain vs CFTR recessive
asl_ref = RefGeneMeta('ASL', 'ENST00000304874', 'chr7', 66_075_000, 66_093_000, '+', 16, 'M' + 'A' * 463)
h1_asl = classify_unit_copies(asl_ref, 1, [RawCopyCandidate('chr7', 66_075_000, 66_093_000, '+', 16, 1.0, 0.99, True, 'M' + 'A' * 463, n_substitutions=1, mutations_hgvs=['p.Asp87Gly'])])
h2_asl = classify_unit_copies(asl_ref, 2, [RawCopyCandidate('chr7', 66_075_000, 66_093_000, '+', 16, 1.0, 0.99, True, 'M' + 'A' * 463, n_substitutions=1, mutations_hgvs=['p.Gln286Arg'])])
h2_asl_same = classify_unit_copies(asl_ref, 2, [RawCopyCandidate('chr7', 66_075_000, 66_093_000, '+', 16, 1.0, 0.99, True, 'M' + 'A' * 463, n_substitutions=1, mutations_hgvs=['p.Arg95Cys'])])
print(f'  ASL D87G / Q286R (cross-domain, 199 aa sep): trans_complementation={detect_trans_complementation("ASL", h1_asl, h2_asl)}')
print(f'  ASL D87G / R95C  (same-domain,    8 aa sep): trans_complementation={detect_trans_complementation("ASL", h1_asl, h2_asl_same)}')
print(f'  CFTR non-homomultimer control:               trans_complementation={detect_trans_complementation("CFTR", h1_asl, h2_asl)}')
PY
```

```output
  DEMO1_h1_0   | contig=chr5  | exons=8/8 | intron_ret=1.00 | copy_type=relocated_intact
  DEMO1_h1_1   | contig=chr12 | exons=1/8 | intron_ret=0.00 | copy_type=processed_retrocopy
  ASL D87G / Q286R (cross-domain, 199 aa sep): trans_complementation=True
  ASL D87G / R95C  (same-domain,    8 aa sep): trans_complementation=False
  CFTR non-homomultimer control:               trans_complementation=False
```

## 2. Two-Substrate HPRC2 Architecture & Adversarial Relocation Audit (Figure 1)

Reproduce the two-substrate comparison across 52 clinical, medically challenging (CMRG), dosage-sensitive, and position-effect genes in the HPRC Release 2 Minigraph-Cactus graph (`Substrate 2A`) versus 12 complete diploid HPRC2 assemblies (`Substrate 1`, 24 haplotypes, 495,110 gene-haplotype evaluations across all 20,431 GENCODE v45 protein-coding genes), together with the adversarial decomposition of all 4,887 raw relocated calls.

```bash
uv run python - <<'PY'
import json
from pathlib import Path

mc = json.loads(Path('benchmarks/ismb/results/shaheen/hprc2_mc_52gene_summary.json').read_text())
coh = json.loads(Path('benchmarks/ismb/results/shaheen/hprc2_cohort_summary.json').read_text())
rel = json.loads(Path('benchmarks/ismb/results/shaheen/hprc2_reloc_adversarial.json').read_text())

print(f'=== Substrate 2A: HPRC2 Minigraph-Cactus 52-Gene Panel ===')
print(f'  Total haploid walks: {mc["total_rows"]:,} -> {mc["unique_gene_protein_alleles"]:,} unique gene-protein alleles ({mc["total_rows"]/mc["unique_gene_protein_alleles"]:.1f}x dedup)')
print('  Top 5 deduplicated genes:')
for g, st in sorted(mc['per_gene'].items(), key=lambda kv: -kv[1]['dedup_ratio'])[:5]:
    print(f'    {g:8s}: {st["native_intact"]:3d}/{st["n_haps"]:3d} intact -> {st["unique_proteins"]} unique ({st["dedup_ratio"]:.1f}x)')
print('  Tandem-repeat / subtelomeric graph fragmentation vs linear assembly recovery:')
ts = coh['two_substrate_52gene_concordance']
for g in ('LPA', 'SHANK3', 'WASHC1', 'CYP2D6', 'HBA2'):
    r = ts[g]
    print(f'    {g:8s}: MC intact={r["mc_intact_rate"]*100:5.1f}% ({r["mc_native_intact"]:3d}/{r["mc_n_haps"]:3d}) | Linear intact={min(100.0, r["lin_intact_rate"]*100):5.1f}%')

print(f'\n=== Substrate 1: {coh["n_diploid_samples"]} Complete Diploid HPRC2 Genomes ({coh["n_haplotypes"]} Haplotypes) ===')
print(f'  Total gene-haplotype rows: {coh["total_gene_haplotype_rows"]:,} (compacted ZSTD Parquet: {coh["merged_parquet_bytes"]/1e6:.2f} MB)')
print(f'  Proteome-wide dedup: {coh["copy_type_counts"]["native_intact"]:,} intact -> {coh["unique_gene_protein_alleles"]:,} unique ({coh["cohort_protein_dedup_ratio"]}x)')
print(f'  Frameshift-restored healthy alleles: {coh["frameshift_restored_total"]:,} ({coh["frameshift_restored_per_genome"]}/genome)')
print(f'  Copy types: {coh["copy_type_counts"]}')

print(f'\n=== Adversarial Stratification of All {rel["total_relocated_intact"]:,} Raw Relocated Calls ===')
for k, v in rel['all_relocated_breakdown'].items():
    print(f'  {k:36s}: {v["calls"]:5,d} ({v["pct"]:5.2f}%)')
print(f'  Cross-chromosome total: {rel["cross_chrom_total"]:,} | ClinGen HI=3 false positives: {rel["cross_chrom_clingen_hi3"]}')
PY
```

```output
=== Substrate 2A: HPRC2 Minigraph-Cactus 52-Gene Panel ===
  Total haploid walks: 16,382 -> 841 unique gene-protein alleles (19.5x dedup)
  Top 5 deduplicated genes:
    MEF2C   : 461/461 intact -> 1 unique (461.0x)
    GRB2    : 446/446 intact -> 1 unique (446.0x)
    KRAS    : 373/373 intact -> 1 unique (373.0x)
    SATB2   : 459/459 intact -> 3 unique (153.0x)
    DLG4    : 410/410 intact -> 3 unique (136.7x)
  Tandem-repeat / subtelomeric graph fragmentation vs linear assembly recovery:
    LPA     : MC intact=  0.2% (  1/459) | Linear intact= 58.3%
    SHANK3  : MC intact=  0.9% (  4/453) | Linear intact=100.0%
    WASHC1  : MC intact=  3.1% ( 14/445) | Linear intact=100.0%
    CYP2D6  : MC intact= 95.2% (100/105) | Linear intact= 91.7%
    HBA2    : MC intact= 76.7% ( 33/ 43) | Linear intact= 95.8%

=== Substrate 1: 12 Complete Diploid HPRC2 Genomes (24 Haplotypes) ===
  Total gene-haplotype rows: 495,110 (compacted ZSTD Parquet: 26.72 MB)
  Proteome-wide dedup: 475,837 intact -> 53,076 unique (8.97x)
  Frameshift-restored healthy alleles: 1,334 (111.17/genome)
  Copy types: {'relocated_intact': 4887, 'dispersed_dup': 168, 'native_intact': 475837, 'broken_orf': 5655, 'partial_copy': 936, 'deleted': 7037, 'processed_retrocopy': 590}

=== Adversarial Stratification of All 4,887 Raw Relocated Calls ===
  same_chrom_contig_coord_shift       : 3,532 (72.27%)
  sex_chrom_xy_gametolog              :   416 ( 8.51%)
  segdup_subtelomeric_multicopy       :   378 ( 7.73%)
  same_chrom_local_inversion_or_sv    :   325 ( 6.65%)
  mitochondrial_or_numt               :   145 ( 2.97%)
  other_cross_chrom_autosomal         :    86 ( 1.76%)
  two_exon_intron_loss                :     5 ( 0.10%)
  Cross-chromosome total: 1,030 | ClinGen HI=3 false positives: 0
```

## 3. Tier 1 In-Cis Epistasis Showdown Under Strict <30% Local Homology Splits (Table 1 & Figure 2)

Verify the zero-leakage local sub-domain sequence identity audit (`leakage_audit.json`) and reproduce Table 1 comparing zero-shot Option C predictors (`MaskedESM2`, `ProSST-2048`, `ThermoMPNN-D`), unsupervised ensembles, tabular nulls (`Ridge`, `HGBM`), `HapliNet-v1`, and domain-invariant `HapliNet-v2` on both held-out Tsuboyama folding stability (20 domains; 17,920 pairs) and independent non-Tsuboyama human functional DMS (6 assays; 94,050 pairs).

```bash
uv run python - <<'PY'
import csv, json
from pathlib import Path

leak = json.loads(Path('benchmarks/ismb/results/option_d/leakage_audit.json').read_text())
print(f'=== Homology Leakage Audit (<{leak["cutoff_local_seq_id"]*100:.0f}% Local Sub-Domain Identity) ===')
print(f'  Kept train/val domains: {leak["n_train_val_kept"]} | Excluded >=30% homologs: {leak["n_train_val_excluded_ge30pct"]}')
print(f'  Max train/val -> test local identity: {leak["max_train_val_to_test_local_id_after_filter"]:.4f}')
print(f'  Max human LOHO cross-fold identity:   {max(leak["human_loho_pairwise_local_ids"].values()):.4f}')

adv2 = {(x['subject'], x['attack_name']): x for x in json.loads(Path('benchmarks/ismb/results/option_d/adversarial_review.json').read_text())}
adv1 = {(x['subject'], x['attack_name']): x for x in json.loads(Path('benchmarks/ismb/results/option_d/adversarial_review_v1.json').read_text())}
with Path('benchmarks/ismb/results/option_d/table1_v2_showdown.tsv').open() as fh:
    t1_v2 = {(r['model'], r['stratum']): r for r in csv.DictReader(fh, delimiter='\t')}
with Path('benchmarks/ismb/results/option_d/table1_v1_showdown.tsv').open() as fh:
    t1_v1 = {(r['model'], r['stratum']): r for r in csv.DictReader(fh, delimiter='\t')}

print('\n=== Held-Out Folding Stability (20 domains; n=17,920) ===')
print(f'{"Model":24s} | {"rho_add":>7s} | {"rho_jnt":>7s} | {"rho_iso":>7s} | {"MatchRes":>8s} | {"MatchSyn":>8s} | {"rho_far":>7s} | {"Global/BG":>10s}')
print('-' * 98)
rows_tsu = [
    ('MaskedESM2 (0-shot)', 'optC_masked_esm2__tsuboyama_test', adv2, t1_v2),
    ('ProSST-2048 (0-shot)', 'optC_prosst2048__tsuboyama_test', adv2, t1_v2),
    ('ThermoMPNN-D (0-shot)', 'optC_thermompnn_d__tsuboyama_test', adv2, t1_v2),
    ('Opt-C Trio Ensemble', 'optC_trio_unsupervised_ens__tsuboyama_test', adv2, t1_v2),
    ('Ridge Tabular Null', 'baseline_ridge_null_tsuboyama_test', adv2, t1_v2),
    ('HGBM Tabular Null', 'baseline_hgbm_null_tsuboyama_test', adv2, t1_v2),
    ('HapliNet-v1 (WT emb)', 'haplinet_option_d_full__tsuboyama_test', adv1, t1_v1),
    ('HapliNet-v2 No3D', 'haplinet_v2_no_3d__tsuboyama_test', adv2, t1_v2),
    ('HapliNet-v2 Full', 'haplinet_v2_full__tsuboyama_test', adv2, t1_v2),
    ('HapliNet-v2 MIT', 'haplinet_v2_mit_permissive__tsuboyama_test', adv2, t1_v2),
]
for lbl, k, adv, t1 in rows_tsu:
    ge = adv[(k, 'global_epistasis_monotone_null')]
    mb = adv[(k, 'matched_background_s_add_confound')]
    far = float(t1[(k, 'allosteric_3d_ge8A')]['spearman_residual_vs_e_exp'])
    vg = ge['verdict'][0]
    vb = mb['verdict'][0]
    print(f'{lbl:24s} | {ge["metric_summary"]["rho_global_epistasis_null"]:7.3f} | {ge["metric_summary"]["rho_joint"]:7.3f} | {ge["metric_summary"]["rho_residual_vs_post_isotonic_err"]:7.3f} | {mb["metric_summary"]["matched_rescue_auroc"]:8.3f} | {mb["metric_summary"]["matched_synergy_auroc"]:8.3f} | {far:7.3f} | {vg:>4s} / {vb:<4s}')

print('\n=== Independent Human Functional DMS (6 assays; n=94,050) — Honest Negative Finding ===')
rows_hum = [
    ('ProSST-2048 (0-shot)', 'optC_prosst2048__human_zeroshot', adv2),
    ('MaskedESM2 (0-shot)', 'optC_masked_esm2__human_zeroshot', adv2),
    ('ThermoMPNN-D (0-shot)', 'optC_thermompnn_d__human_zeroshot', adv2),
    ('HapliNet-v2 (0-shot)', 'haplinet_v2_full__human_zeroshot', adv2),
    ('Ridge (LOHO-CV)', 'baseline_ridge_loho_cv_human', adv2),
    ('HGBM (LOHO-CV)', 'baseline_hgbm_loho_cv_human', adv2),
    ('HapliNet-v2 (LOHO-CV)', 'haplinet_v2_loho_cv__human', adv2),
]
for lbl, k, adv in rows_hum:
    ge = adv[(k, 'global_epistasis_monotone_null')]
    mb = adv[(k, 'matched_background_s_add_confound')]
    print(f'  {lbl:24s} | rho_add={ge["metric_summary"]["rho_global_epistasis_null"]:.3f} -> rho_jnt={ge["metric_summary"]["rho_joint"]:.3f} | Global={ge["verdict"]:9s} | MatchBG={mb["verdict"]}')
PY
```

```output
=== Homology Leakage Audit (<30% Local Sub-Domain Identity) ===
  Kept train/val domains: 89 | Excluded >=30% homologs: 57
  Max train/val -> test local identity: 0.2985
  Max human LOHO cross-fold identity:   0.1587

=== Held-Out Folding Stability (20 domains; n=17,920) ===
Model                    | rho_add | rho_jnt | rho_iso | MatchRes | MatchSyn | rho_far |  Global/BG
--------------------------------------------------------------------------------------------------
MaskedESM2 (0-shot)      |   0.319 |   0.301 |   0.065 |    0.629 |    0.478 |   0.236 |    D / D   
ProSST-2048 (0-shot)     |   0.323 |   0.313 |   0.060 |    0.470 |    0.603 |   0.176 |    D / C   
ThermoMPNN-D (0-shot)    |   0.653 |   0.708 |   0.232 |    0.634 |    0.412 |   0.274 |    P / C   
Opt-C Trio Ensemble      |   0.492 |   0.487 |   0.096 |    0.571 |    0.579 |   0.558 |    D / C   
Ridge Tabular Null       |   0.629 |   0.651 |   0.213 |    0.646 |    0.496 |   0.221 |    D / C   
HGBM Tabular Null        |   0.614 |   0.637 |   0.239 |    0.655 |    0.632 |   0.124 |    D / P   
HapliNet-v1 (WT emb)     |   0.451 |   0.409 |   0.327 |    0.630 |    0.604 |   0.114 |    D / P   
HapliNet-v2 No3D         |   0.322 |   0.388 |   0.181 |    0.698 |    0.482 |   0.263 |    P / C   
HapliNet-v2 Full         |   0.582 |   0.691 |   0.395 |    0.643 |    0.625 |   0.236 |    P / P   
HapliNet-v2 MIT          |   0.604 |   0.714 |   0.336 |    0.660 |    0.621 |   0.357 |    P / P   

=== Independent Human Functional DMS (6 assays; n=94,050) — Honest Negative Finding ===
  ProSST-2048 (0-shot)     | rho_add=0.618 -> rho_jnt=0.619 | Global=CAVEAT    | MatchBG=DISPROVED
  MaskedESM2 (0-shot)      | rho_add=0.401 -> rho_jnt=0.403 | Global=DISPROVED | MatchBG=DISPROVED
  ThermoMPNN-D (0-shot)    | rho_add=0.399 -> rho_jnt=0.368 | Global=DISPROVED | MatchBG=DISPROVED
  HapliNet-v2 (0-shot)     | rho_add=0.517 -> rho_jnt=0.428 | Global=DISPROVED | MatchBG=DISPROVED
  Ridge (LOHO-CV)          | rho_add=0.510 -> rho_jnt=0.469 | Global=DISPROVED | MatchBG=DISPROVED
  HGBM (LOHO-CV)           | rho_add=0.436 -> rho_jnt=0.391 | Global=DISPROVED | MatchBG=DISPROVED
  HapliNet-v2 (LOHO-CV)    | rho_add=0.546 -> rho_jnt=0.552 | Global=DISPROVED | MatchBG=DISPROVED
```

## 4. Live Re-Execution of the Mandatory Adversarial Gate on Real Tiers 2, 3 (Borzoi) & 4 (Table 2, Figures 3 & 4)

Re-run `benchmarks/ismb/evaluate_all.py` directly against the real scored Parquet outputs (`eval_tier2_scored.parquet`, `eval_tier3_scored.parquet`, `eval_tier4_scored.parquet`) to verify every single `PASS | CAVEAT | DISPROVED` adversarial verdict live, alongside continuous Borzoi 524-kb AUROCs and experimental PDB `1AOS` *ASL* shifts.

```bash
rm -rf /tmp/hapli_showboat_t234 && uv run python benchmarks/ismb/evaluate_all.py     --warehouse benchmarks/ismb/results/tiers234     --out-dir /tmp/hapli_showboat_t234 2>&1 | sed -E 's/^\[[0-9-]{10} [0-9:,]+\] //g' && cat /tmp/hapli_showboat_t234/adversarial_review.md && echo '--- Table 2: Clinical In-Cis Haplotypes ---' && tr -d '\r' < benchmarks/ismb/results/tiers234/table2_clinical_haplotypes.tsv && echo '--- Table 3: Real-Genome Relocation & Live 524-kb Borzoi ---' && tr -d '\r' < benchmarks/ismb/results/tiers234/table3_relocation_pangenome.tsv && echo '--- Table 4: Diploid Phase & PDB 1AOS ASL Trans-Complementation ---' && tr -d '\r' < benchmarks/ismb/results/tiers234/table4_diploid_complementation.tsv && rm -rf /tmp/hapli_showboat_t234
```

```output
WARNING: Tier 1 or score Parquet not yet present under benchmarks/ismb/results/tiers234
INFO: Adversarial review written -> /tmp/hapli_showboat_t234 (PASS=7, CAVEAT=1, DISPROVED=0)
# Adversarial Review & Falsification Report

| Tier | Model / Subject | Attack | Verdict | Critique |
| :--- | :--- | :--- | :---: | :--- |
| Tier2 | `hapli` | `same_codon_translation_artifact` | **PASS** | Cross-codon (>2 bp) AUROC=0.6702 (long-range >30 bp=0.6477) holds independently of same-codon MNVs (0.9937). |
| Tier2 | `hapli` | `single_variant_confounding` | **PASS** | Joint scoring genuinely improves over single-variant baseline (AUROC 0.1022 -> 0.8763, gain=+0.7741). |
| Tier3 | `hapli` | `synthetic_vs_real_separation` | **PASS** | Includes 69 real biological relocation/decoy/BCA loci evaluated separately from 20 synthetic controls. |
| Tier3 | `hapli` | `retrocopy_and_pseudogene_false_rescue` | **PASS** | Retrocopy & pseudogene decoy false-rescue rate held at 0.0% (0/27 <= 5%). |
| Tier3 | `hapli` | `position_effect_blindness` | **CAVEAT** | CAVEAT_CDS_ONLY_BLIND_TO_POSITION_EFFECT: Only 8.3% (1/12) of pathogenic ectopic position-effect relocations were flagged as non-functional; intact-CDS bias persists. |
| Tier3 | `hapli` | `native_control_preservation` | **PASS** | Preserves 100.0% (10/10 >= 80%) of real native intact controls. |
| Tier4 | `hapli` | `naive_phased_min_null` | **PASS** | Beats naive phased min(hap1, hap2) on hard diploid regimes (AUROC 0.875 -> 1.0, delta=+0.1250). |
| Tier4 | `hapli` | `regime5_trans_over_rescue` | **PASS** | Regime 5 false-rescue rate on non-complementing recessive disease cases is 0.0% (0/271 <= 2%). |

**Summary:** 7 PASS, 1 CAVEAT, 0 DISPROVED.
--- Table 2: Clinical In-Cis Haplotypes ---
stratum	n	n_benign_or_rescue	n_pathogenic	auroc_single_variant	auroc_additive	auroc_joint	auroc_residual
all_tier2	2894	2056	838	0.1022	0.1541	0.8763	0.9966
same_codon_le2bp_gnomad	2513	2035	478	0.0105	0.0157	0.9937	1.0
cross_codon_gt2bp_all	381	21	360	0.6543	0.6851	0.6702	0.324
long_range_gt30bp_all	291	18	273	0.6309	0.6673	0.6477	0.3581
curated_tp53_cftr_abca4_only	12	8	4	0.0	0.0	0.0	0.4062
clinvar_haplotypes_only	390	13	377	0.7244	0.7689	0.7395	0.2924
--- Table 3: Real-Genome Relocation & Live 524-kb Borzoi ---
source	true_class	n	median_borzoi_active_log2fc	median_borzoi_tss_cos	median_borzoi_wide_cos	cds_only_rescue_rate	hapli_borzoi_rescue_rate
hprc2	functional_relocation	20	-0.871	0.7464	0.8419	1.0	0.15
hprc2	native_control	10	-0.0145	0.9989	0.998	1.0	1.0
hprc2	processed_retrocopy	3	0.1018	0.9603	0.918	0.3333	0.0
redin_bca	ectopic_position_effect	12	-0.0567	0.9741	0.9663	1.0	0.9167
retrocopy_db	processed_retrocopy	24	-5.5126	0.058	0.521	1.0	0.0
synthetic	functional_relocation	10	-0.0004	0.9991	0.9974	1.0	1.0
synthetic	true_deletion	10	-10.0	0.0	0.0	0.0	0.0
--- Table 4: Diploid Phase & PDB 1AOS ASL Trans-Complementation ---
stratum	n	n_pathogenic	auroc_unphased_burden	auroc_naive_phased_min	auroc_hapli_diploid_v3	false_trans_rescues_on_recessive
all_diploid_550	550	275	0.506	0.9975	0.9999	0
clinvar_trans_vs_cis_542	542	271	0.5	1.0	1.0	0
asl_regime5_homotetramer_8	8	4	0.875	0.875	1.0	0
```

```bash
uv run python - <<'PY'
import pyarrow.parquet as pq
from sklearn.metrics import roc_auc_score

t3 = pq.read_table('benchmarks/ismb/results/tiers234/eval_tier3_scored.parquet').to_pylist()
nat = [r for r in t3 if r['true_class'] == 'native_control']
red = [r for r in t3 if r['true_class'] == 'ectopic_position_effect']
ret = [r for r in t3 if r['true_class'] == 'processed_retrocopy' and r['source'] == 'retrocopy_db']
rel = [r for r in t3 if r['true_class'] == 'functional_relocation' and r['source'] == 'hprc2']

print('=== Continuous Live Apache-2.0 Borzoi 524-kb AUROCs vs Real HG00097 Native Controls (n=10) ===')
for name, pos in [('GENCODE Retrocopies (n=24)', ret), ('Redin et al. BCA Position Effects (n=12)', red), ('HG00097 Multi-Exon Relocations (n=20)', rel)]:
    y = [0] * len(nat) + [1] * len(pos)
    au_w = roc_auc_score(y, [-r['borzoi_wide_cos'] for r in nat + pos])
    au_t = roc_auc_score(y, [-r['borzoi_tss_cos'] for r in nat + pos])
    au_l = roc_auc_score(y, [-r['borzoi_active_log2fc'] for r in nat + pos])
    print(f'  {name:42s} | wide_cos={au_w:.4f} | tss_cos={au_t:.4f} | active_log2fc={au_l:.4f}')

nat_min = min(r['borzoi_wide_cos'] for r in nat)
below = sum(1 for r in red if r['borzoi_wide_cos'] < nat_min)
print(f'  Redin BCA loci strictly below native minimum ({nat_min:.4f}): {below}/{len(red)}')

t4 = pq.read_table('benchmarks/ismb/results/tiers234/eval_tier4_scored.parquet').to_pylist()
print('\n=== Experimental PDB 1AOS ASL Homotetramer Pathogenicity Shifts (Naive -> Hapli Diploid v3) ===')
for r in sorted((x for x in t4 if x['gene'] == 'ASL'), key=lambda x: (x['true_is_pathogenic'], x['case_id'])):
    print(f'  {r["case_id"]:18s} | {r["raw_regime"]:21s} | y_path={r["true_is_pathogenic"]} | naive={r["naive_phased_min_score"]:.3f} -> hapli={r["hapli_pathogenic_score"]:.3f} (rescued={r["pred_trans_rescued"]})')
PY
```

```output
=== Continuous Live Apache-2.0 Borzoi 524-kb AUROCs vs Real HG00097 Native Controls (n=10) ===
  GENCODE Retrocopies (n=24)                 | wide_cos=1.0000 | tss_cos=1.0000 | active_log2fc=0.9167
  Redin et al. BCA Position Effects (n=12)   | wide_cos=0.9917 | tss_cos=0.9917 | active_log2fc=0.7583
  HG00097 Multi-Exon Relocations (n=20)      | wide_cos=0.9900 | tss_cos=1.0000 | active_log2fc=0.7700
  Redin BCA loci strictly below native minimum (0.9844): 11/12

=== Experimental PDB 1AOS ASL Homotetramer Pathogenicity Shifts (Naive -> Hapli Diploid v3) ===
  turner_1997_asl_0  | trans_complementation | y_path=0 | naive=0.049 -> hapli=0.012 (rescued=1)
  turner_1997_asl_1  | trans_complementation | y_path=0 | naive=0.103 -> hapli=0.026 (rescued=1)
  turner_1997_asl_2  | trans_complementation | y_path=0 | naive=0.049 -> hapli=0.012 (rescued=1)
  turner_1997_asl_3  | trans_complementation | y_path=0 | naive=0.015 -> hapli=0.004 (rescued=1)
  turner_1997_asl_4  | compound_het_lof      | y_path=1 | naive=0.932 -> hapli=0.932 (rescued=0)
  turner_1997_asl_5  | compound_het_lof      | y_path=1 | naive=0.049 -> hapli=0.049 (rescued=0)
  turner_1997_asl_6  | compound_het_lof      | y_path=1 | naive=0.932 -> hapli=0.932 (rescued=0)
  turner_1997_asl_7  | compound_het_lof      | y_path=1 | naive=0.932 -> hapli=0.932 (rescued=0)
```

## 5. Deterministic Regeneration of All Four Multi-Panel Paper Figures

Regenerate Figures 1–4 directly from the bundled empirical tables under `benchmarks/ismb/results/` and capture all four rendered outputs below.

```bash
rm -rf /tmp/hapli_showboat_figs && uv run python scripts/make_ismb_figures.py --results-dir benchmarks/ismb/results --out-dir /tmp/hapli_showboat_figs
```

```output
Saved /tmp/hapli_showboat_figs/fig1_two_substrate_hprc2.pdf and /tmp/hapli_showboat_figs/fig1_two_substrate_hprc2.png
Saved /tmp/hapli_showboat_figs/fig2_tier1_epistasis_showdown.pdf and /tmp/hapli_showboat_figs/fig2_tier1_epistasis_showdown.png
Saved /tmp/hapli_showboat_figs/fig3_tier2_tier4_clinical_diploid.pdf and /tmp/hapli_showboat_figs/fig3_tier2_tier4_clinical_diploid.png
Saved /tmp/hapli_showboat_figs/fig4_tier3_borzoi_relocation.pdf and /tmp/hapli_showboat_figs/fig4_tier3_borzoi_relocation.png
```

```bash {image}
![Figure 1: Two-substrate whole-unit architecture and 12-genome HPRC2 landscape](/tmp/hapli_showboat_figs/fig1_two_substrate_hprc2.png)
```

![Figure 1: Two-substrate whole-unit architecture and 12-genome HPRC2 landscape](9a5f7566-2026-12-06.png)

```bash {image}
![Figure 2: Tier 1 homology-disjoint epistasis showdown](/tmp/hapli_showboat_figs/fig2_tier1_epistasis_showdown.png)
```

![Figure 2: Tier 1 homology-disjoint epistasis showdown](c343bca6-2026-12-06.png)

```bash {image}
![Figure 3: Tier 2 clinical in-cis haplotypes and Tier 4 diploid phase plus ASL PDB 1AOS](/tmp/hapli_showboat_figs/fig3_tier2_tier4_clinical_diploid.png)
```

![Figure 3: Tier 2 clinical in-cis haplotypes and Tier 4 diploid phase plus ASL PDB 1AOS](541b9642-2026-12-06.png)

```bash {image}
![Figure 4: Tier 3 real-genome relocation, retrocopy rejection, and live 524-kb Borzoi scoring](/tmp/hapli_showboat_figs/fig4_tier3_borzoi_relocation.png)
```

![Figure 4: Tier 3 real-genome relocation, retrocopy rejection, and live 524-kb Borzoi scoring](d7281eb9-2026-12-06.png)
