# Phenotype-perturbation benchmark

> **Plan reference:** `docs/bioinformatics_paper_plan.md` §B1.4 (Layer 2 phenotype-fusion).
> **Status:** Layer-1 perturbation eval **complete** (results below).
> Layer-2 fusion-against-perturbation pending (see *Next steps*).

## Question

INDIGENA-style KGE gene rankers and Resnik+BMA semantic similarity are both
trivially fit to exact-match disease queries (HPOA's gene-phenotype edges are
*derived* from disease curation). The publishable comparison is:

> **Under realistic clinical perturbation of the query phenotype set, which
> method degrades more gracefully?**

Three perturbation axes simulate clinical noise:

| Axis | What it models | Parameters tested |
|---|---|---|
| **α subset** | Incomplete penetrance — clinician sees only some of the textbook phenotypes | f ∈ {1.0, 0.7, 0.5, 0.3} retained |
| **β noise** | Comorbidity — extra unrelated HP terms in the patient profile | +n ∈ {0, 3, 10} random unrelated terms |
| **γ abstract** | Clinician paraphrase — replaces a specific term with a less-specific ancestor | k ∈ {0, 1, 2, 3} HP-ancestor levels up |

Methods scored per query:

- `kge_h` — INDIGENA (human-only model H; KGE-trained, leak-strict).
- `kge_fused` — INDIGENA late-fusion of human + mouse via HCOP orthologs.
- `resnik` — Resnik+BMA over Information Content weighted by HPOA disease frequencies.
- `jaccard` — trivial set overlap, kept as sanity floor.

## How to reproduce

Driver scripts live in `scripts/`. Paper-final numbers (`results/perturb_n100_v2*`) were generated with:

```bash
uv run python3 scripts/indigena_perturbation_eval.py \
    --bundle resources/indigena/v2/human \
    --hpo-obo resources/indigena/v2/hp.obo \
    --disease-phenotypes resources/indigena/v2/disease_phenotypes.csv \
    --test-pairs resources/indigena/v2/human_test_fold0.csv \
    --max-test-pairs 100 \
    --samples-per-perturb 5 \
    --out benchmarks/phenotype_perturbation/results/perturb_n100_v2.tsv \
    --out-summary benchmarks/phenotype_perturbation/results/perturb_n100_v2_summary.tsv

uv run python3 scripts/plot_perturbation_eval.py \
    --summary benchmarks/phenotype_perturbation/results/perturb_n100_v2_summary.tsv \
    --out benchmarks/phenotype_perturbation/results/perturb_n100_v2.png
```

The bundle path resolves to the INDIGENA v2 artifact directory; if you don't
have that, the script falls through to Resnik+Jaccard only with a warning
(the comparison still publishes — see "Layer-2 fusion-against-perturbation"
below).

Smoke test (5-pair × 2-sample sanity, ~30 s):

```bash
uv run python3 scripts/indigena_smoke_test.py \
    --out benchmarks/phenotype_perturbation/results/perturb_smoke.tsv
```

## Headline results (n=100 test pairs)

Source: [`results/perturb_n100_v2_summary.tsv`](results/perturb_n100_v2_summary.tsv).
Figure: [`results/perturb_n100_v2.png`](results/perturb_n100_v2.png) (3-panel degradation curves).

| Slot | jaccard | **kge_h** | kge_fused | **resnik** |
|---|---|---|---|---|
| **Baseline** (no perturbation) | 0.75 | **0.83** | 0.59 | 0.81 |
| **Subset** f=0.7 | 0.66 | 0.79 | 0.52 | 0.77 |
| **Subset** f=0.5 | 0.55 | 0.74 | 0.49 | 0.73 |
| **Subset** f=0.3 | 0.33 | 0.68 | 0.42 | 0.68 |
| **Noise** +3 | 0.77 | 0.83 | 0.55 | 0.77 |
| **Noise** +10 | 0.78 | **0.77** | 0.52 | 0.69 |
| **Abstract** k=1 | 0.54 | 0.75 | 0.46 | 0.70 |
| **Abstract** k=2 | 0.29 | 0.45 | 0.22 | **0.57** |
| **Abstract** k=3 | 0.01 | 0.15 | 0.05 | **0.40** |

(All values are **Hits@1**; n_queries = 100 per cell except multi-sample slots which are 300.)

## Findings

1. **Baseline parity.** INDIGENA edges Resnik by ~2 pp (H@1 0.83 vs 0.81); median rank is 1 for both. Not a meaningful win in isolation.
2. **Noise robustness — INDIGENA wins.** At +10 unrelated HP terms, INDIGENA drops 5 pp (0.83 → 0.77); Resnik drops 12 pp (0.81 → 0.69). The KGE distributional smoothing absorbs comorbidity-style noise that Resnik's IC-weighted MICA cannot.
3. **Abstraction robustness — Resnik wins decisively.** At k=2 ancestors Resnik beats INDIGENA by 12 pp (0.57 vs 0.45); at k=3 by 25 pp (0.40 vs 0.15). Resnik's ancestor-matching prior *is* the abstraction model; INDIGENA has no such prior and collapses.
4. **Subset is a wash.** Both methods degrade in lockstep under incomplete penetrance, tied at f=0.3 (both 0.68). No publishable differentiation on this axis.
5. **Mean-rank long tail.** INDIGENA's mean rank explodes under deep abstraction (k=3: 524 vs Resnik's 42), confirming the same "abstraction kills KGE" story from a different angle.
6. **Late-fusion `kge_fused` is currently broken.** H+M α=β=0.5 fusion drops baseline H@1 from 0.83 → 0.59 and inflates mean rank to ~405 across nearly every slot. Mouse evidence is diluting confident human signal. Needs α/β grid-search before it can publish; treat as "negative result, currently dropped."

## What this means for the paper

The headline is **not** "INDIGENA beats Resnik." It is:

> The two scorers have systematic, complementary failure modes. INDIGENA absorbs noise; Resnik absorbs abstraction. Either is a defensible Layer-2 scorer for `hapli prioritize`, with characterised tradeoffs; the choice depends on what kind of clinical noise dominates the input.

This frames `hapli prioritize`'s pluggable-scorer design (`--phenotype-scorer
{indigena,resnik,jaccard}` in `hapli/cli/main.py`) as a deliberate engineering
choice grounded in the perturbation results, not a hedge.

## Next steps (Layer-2 fusion against perturbation)

The eval above scores **phenotype-only** (gene by HPO terms alone). The
`hapli prioritize` headline figure also needs the **functional-score
multiplier** applied per query, so we measure how the fusion behaves under
perturbation. Roughly 100 LOC:

- For each perturbed query in `scripts/indigena_perturbation_eval.py`, also pull the
  per-haplotype hapli score from a held-out (synthetic or 1000G-derived)
  AnalysisResult bundle keyed by the same (sample, gene) pair.
- Multiply `phenotype_score × functional_score` via
  `hapli.interpretation.phenotype_match.prioritize`.
- Re-emit a stratified summary TSV with one extra column,
  `with_functional_layer ∈ {True, False}`, so the difference between Layer-1
  (phenotype alone) and Layer-2 (phenotype × functional) is readable
  from a single table.

Tracker in `docs/bioinformatics_paper_plan.md` §B1.4; not yet scheduled.

## Files

| Path | Role |
|---|---|
| `scripts/indigena_perturbation_eval.py` | Layer-1 perturbation driver |
| `scripts/plot_perturbation_eval.py` | 3-panel degradation-curve figure renderer |
| `scripts/indigena_smoke_test.py` | 30-second sanity check (5 pairs × 2 samples) |
| `hapli/external/indigena.py` | KGE inference (`score_genes`, `score_genes_fused`) |
| `hapli/external/indigena_baselines.py` | Resnik+BMA + Jaccard baselines |
| `benchmarks/phenotype_perturbation/results/perturb_n100_v2_summary.tsv` | Paper-final headline numbers |
| `benchmarks/phenotype_perturbation/results/perturb_n100_v2.png` | Degradation-curve figure |
