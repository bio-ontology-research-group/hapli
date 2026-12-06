# Whole-Unit Haplotype Pathogenicity — Paper Reproducibility Package

This directory contains the complete benchmark builders, adversarial falsification engine, compact empirical evaluation outputs (`results/`), and cluster execution scripts required to reproduce every table, figure, and statistical claim of the **Hapli whole-unit haplotype pathogenicity** study.

An executable, machine-verifiable walkthrough using these exact results is available at [`docs/walkthrough_ismb_reproducibility.md`](../../docs/walkthrough_ismb_reproducibility.md) and can be verified locally with a single command:

```bash
uvx showboat verify docs/walkthrough_ismb_reproducibility.md
```

---

## 1. Quick Local Verification (No HPC or GPU Required)

All compact empirical outputs (~2.2 MB) are bundled under `benchmarks/ismb/results/` so every table, adversarial falsification verdict, and publication figure can be verified locally in seconds:

```bash
# 1. Install / sync exact Python environment
uv sync

# 2. Run the full unit & adversarial test suite (279 passed)
uv run pytest -q

# 3. Re-execute the automated adversarial falsification audit across real Tiers 2, 3 & 4
uv run python benchmarks/ismb/evaluate_all.py \
    --warehouse benchmarks/ismb/results/tiers234 \
    --out-dir /tmp/hapli_repro_audit

# 4. Regenerate all 4 multi-panel figures directly from benchmarks/ismb/results/
uv run python scripts/make_ismb_figures.py \
    --results-dir benchmarks/ismb/results \
    --out-dir /tmp/hapli_repro_figures

# 5. Re-verify the executable Showboat walkthrough
uvx showboat verify docs/walkthrough_ismb_reproducibility.md
```

---

## 2. Contents of the Reproducibility Package

| Path | Role |
| :--- | :--- |
| `hapli/substrate/` | Substrate 1 linear assembly relocation + contig synteny (`relocation.py`), Substrate 2A Minigraph-Cactus `.gbz` exact walk projection (`pangenome_mc.py`), Substrate 2B PGGB (`pangenome_pggb.py`) |
| `hapli/workflow/cohort.py` | Whole-genome Liftoff + miniprot + reading-frame + LMDB cohort engine (`hapli assess-genome`) |
| `hapli/interpretation/` | Epistasis (`epistasis.py`, `esm_scoring.py`), 3D structural scorers (`structural_scorers.py`), Apache-2.0 Borzoi & AlphaGenome wrappers (`regulatory_scorers.py`), and Diploid v3 structural trans-complementation (`diploid.py`) |
| `hapli/model/` | Strict `<30%` local sub-domain identity splitter (`splits.py`), `HapliNet-v1` / `HapliNet-v2` fusion architectures (`haplinet.py`), and training loop (`train.py`) |
| `benchmarks/ismb/prepare_tier{1..4}_*.py` | Public dataset builders for Tier 1 (Tsuboyama + ProteinGym v1.3), Tier 2 (gnomAD v2.1 MNVs + ClinVar haplotypes + curated *TP53*/*CFTR*/*ABCA4*), Tier 3 (HPRC2 + GENCODE retrocopies + Redin et al. BCAs), and Tier 4 (ClinVar CompoundHet + PDB `1AOS` *ASL*) |
| `benchmarks/ismb/evaluate_all.py` | Mandatory Adversarial Falsification Suite emitting `PASS \| CAVEAT \| DISPROVED` verdicts across Tiers 1–4 |
| `benchmarks/ismb/results/` | Compact empirical artifacts (`tier1/`, `option_d/`, `tiers234/`, `shaheen/`) backing Tables 1–2 and Figures 1–4 |
| `scripts/make_ismb_figures.py` | Deterministic generator for Figures 1–4 (PDF + PNG) |
| `cluster/shaheen3/` | CPU HPC pipeline (SquashFS container, 52-gene Minigraph-Cactus panel, HPRC2 diploid cohort waves, SHA-256 compaction & adversarial relocation stratification) |
| `cluster/orix/` | GPU HPC pipeline (`pixi.toml` + locked `pixi.lock`, ESM-2 650M, ThermoMPNN-D, ProSST-2048, WT PLM bank, Option D `HapliNet-v2`, Tiers 2/4, and Apache-2.0 Borzoi Tier 3) |

---

## 3. Full End-to-End HPC Reproduction From Public Data

All upstream datasets are publicly available (GENCODE v45, GRCh38, HPRC Release 2 assemblies & Minigraph-Cactus `.gbz`, Tsuboyama et al. 2023 Mega-scale folding stability, ProteinGym v1.3, AlphaFold DB, gnomAD v2.1 MNVs, ClinVar, Redin et al. 2017 BCA breakpoints, and RCSB PDB `1AOS`).

### Stage A — CPU Whole-Unit Cohort & Benchmark Bundling (Shaheen III / Slurm)

1. Build single-inode SquashFS runtime image (avoids Lustre inode overhead):
   ```bash
   bash cluster/shaheen3/build_hapli_sqsh.sh
   ```
2. Download public references & build benchmark tables:
   ```bash
   bash cluster/shaheen3/prepare_benchmarks_login.sh
   ```
3. Run 52-gene HPRC2 Minigraph-Cactus `.gbz` projection (Substrate 2A):
   ```bash
   sbatch cluster/shaheen3/pangenome_mc_extract.sbatch
   ```
4. Stage and run HPRC2 diploid assembly waves (Substrate 1; `MAX_PAR=4`, 48 threads/sample on 192-core / 384 GB nodes):
   ```bash
   bash cluster/shaheen3/stage_cohort_waves.sh
   ```
5. Compact verified Parquets, emit `hprc2_cohort_summary.json` + `hprc2_reloc_adversarial.json`, record SHA-256 manifest, and purge temporary staged FASTAs:
   ```bash
   sbatch cluster/shaheen3/compact_cohort.sbatch
   ```
6. Build real-sequence Tiers 2, 3 (524-kb LMDB windows), and 4 evaluation bundle and pack for GPU scoring:
   ```bash
   sbatch cluster/shaheen3/build_tiers234_bundle.sbatch
   bash cluster/shaheen3/pack_orix_bundle.sh
   ```

### Stage B — GPU Scoring, Option D Fusion & Adversarial Evaluation (ORIX / Slurm)

1. Recreate the exact locked GPU environment using `cluster/orix/pixi.toml` and `cluster/orix/pixi.lock`:
   ```bash
   sbatch cluster/orix/install_pixi_cpu.sbatch
   sbatch cluster/orix/setup_extra_models_cpu.sbatch
   ```
2. **Tier 1 unimodal Option C showdown** (`MaskedESM2`, `ThermoMPNN-D`, `ProSST-2048` with verified tied decoder weights):
   ```bash
   sbatch cluster/orix/tier1_esm2_falsification.sbatch
   sbatch cluster/orix/prep_tier1_3d_cpu.sbatch
   sbatch cluster/orix/prep_tmpnn_splits_cpu.sbatch
   sbatch cluster/orix/tier1_thermompnn_d.sbatch
   sbatch cluster/orix/eval_tmpnn_cpu.sbatch
   sbatch cluster/orix/prep_prosst_tokens_cpu.sbatch
   sbatch cluster/orix/tier1_prosst2048.sbatch
   sbatch cluster/orix/eval_prosst_cpu.sbatch
   ```
3. **Option D zero-leakage (`<30%` local ID) fusion (`HapliNet-v2` vs. tabular nulls & `HapliNet-v1`):**
   ```bash
   sbatch cluster/orix/extract_wt_plm_features.sbatch
   sbatch cluster/orix/prep_option_d_dataset_cpu.sbatch
   sbatch cluster/orix/option_d_baselines_cpu.sbatch
   sbatch cluster/orix/option_d_v2_showdown_cpu.sbatch
   ```
4. **Live Tiers 2, 3 (Apache-2.0 Borzoi with reinitialized relative-position buffers), and 4 (ClinVar + PDB `1AOS` *ASL*):**
   ```bash
   j1=$(sbatch --parsable cluster/orix/score_tier2_tier4.sbatch)
   sbatch --dependency=afterok:${j1} cluster/orix/score_tier3_borzoi.sbatch
   ```

### License Boundaries
- **Hapli codebase & benchmarks:** MIT License.
- **Permissive models:** ESM-2 650M (MIT), ThermoMPNN-D (MIT), Borzoi (`johahi/borzoi-replicate-0`, Apache 2.0) — used for `HapliNet-v2 MIT` ($\rho=0.714$ on held-out Tsuboyama folding stability).
- **Non-commercial reference comparators:** ProSST-2048 (CC-BY-NC-ND) evaluated separately (`HapliNet-v2 Full` vs `HapliNet-v2 MIT`); AlphaGenome restricted strictly to zero-shot inference (`allow_for_training = False`).
