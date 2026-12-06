# Hapli Project Context

## Overview
**Hapli** is a genotype-centric variant analysis toolkit designed to move beyond isolated variant analysis. It constructs complete haplotype sequences from phased VCFs and reference genomes, then hierarchically aligns genomic features (Genes -> Transcripts -> Exons) to these haplotypes to assess functional preservation.

## Architecture
The project is a Python-based CLI and library with the following core components:

*   **CLI (`hapli/cli.py`)**: Built with `typer`. Entry point via `main.py`.
*   **Core (`hapli/core/`)**: IO handling (`GFFProcessor`, `SequenceExtractor`) and data models.
*   **Variation (`hapli/variation/`)**: Haplotype generation logic (`HaplotypeGenerator`).
*   **Alignment (`hapli/alignment/`)**: Hierarchical alignment logic (`HierarchicalAligner`) using `minimap2`.
*   **TUI (`hapli/tui.py`)**: Interactive results explorer built with `textual`.

## Build & Dependencies
Managed by `uv` (modern Python package manager).

*   **Python Version**: >=3.10.16
*   **Key Python Dependencies**:
    *   `biopython`: Sequence manipulation.
    *   `pysam`: VCF/BAM handling.
    *   `gffutils`: GFF3 parsing.
    *   `rich`, `textual`: CLI output and TUI.
    *   `snakemake`: Workflow automation.
    *   `typer`: CLI construction.
*   **External Dependencies**:
    *   `minimap2`: Required in `$PATH` for alignment.
    *   `bcftools`/`tabix`: Recommended for VCF operations.

### Installation
```bash
uv sync  # Install dependencies
# OR
pip install .
```

## Key Commands
Run commands via `uv run main.py <command>` or `hapli <command>` if installed.

1.  **Generate Haplotypes**:
    ```bash
    uv run main.py generate --vcf <vcf> --reference <ref> --region <chr:start-end> --sample <name> --output <out.fa>
    ```
2.  **Hierarchical Alignment**:
    ```bash
    uv run main.py align --haplotypes <hap.fa> --gff <features.gff> --reference <ref> --gene <gene_name> --output <res.json>
    ```
3.  **Explore Results (TUI)**:
    ```bash
    uv run main.py explore <results.json>
    ```

## Automated Workflows
Located in `workflows/`.
*   **Engine**: `snakemake`
*   **Execution**:
    ```bash
    uv run snakemake -s workflows/Snakefile --configfile workflows/config.yaml --cores <N>
    ```
    *Note: The Snakefile command definitions may need verification against the current `main.py` CLI interface.*

## Development
*   **Testing**: `uv run pytest`
*   **Conventions**:
    *   Adhere to Python type hinting.
    *   Use `pathlib` for file paths.
    *   `rich` is used for console output.

## Mandatory Adversarial Review & Falsification Policy
For **every** claimed result — empirical benchmark metric, ablation, clinical finding, or infrastructure/engineering benchmark — ALWAYS attach a strong, explicit **Adversarial Review** aimed at disproving the result or exposing hidden confounders before accepting it:
1. **Tier 1 (In-cis epistasis):** Must beat the Otwinowski cross-validated monotone **global-epistasis null** $g(S_{\text{add}})$ (paired group-clustered bootstrap $p < 0.05$), pass within-assay permutation null ($p < 0.01$), check leave-one-assay-out stability, and report non-contact ($d_{C\beta} \ge 8\text{\AA}$) performance separately from direct contacts ($<8\text{\AA}$).
2. **Tier 2 (Clinical in-cis rescue/synergy):** Must stratify `same_codon` ($\le 2\text{ bp}$) vs `cross_codon` ($>2\text{ bp}$) vs `long_range` ($>30\text{ bp}$), and prove paired AUROC gain over scoring the single pathogenic variant alone (ruling out gene/AF confounding).
3. **Tier 3 (Relocation & regulatory integrity):** Hard-separate synthetic controls from real biological loci (HPRC2, retrocopies, Redin BCAs); audit false-rescue rate on intronless retrocopies & paralog/pseudogene decoys (`<= 5%`) and sensitivity on intact-CDS ectopic position effects (`>= 70%`).
4. **Tier 4 (Diploid & Regime 5 trans-complementation):** Must beat naive phased `min(hap1, hap2)` on hard regimes while keeping false trans-rescues on non-complementing compound-het recessive disease cases `<= 2%`.
5. **Engineering / infrastructure claims:** Explicitly distinguish mocked/synthetic verification from real end-to-end data runs (e.g., stubbed unit tests vs. live binaries; synthetic GPU tensors vs. real LMDB I/O batching).
6. Run `benchmarks/ismb/evaluate_all.py` so every evaluation automatically emits `adversarial_review.{json,md}` with `PASS | CAVEAT | DISPROVED` verdicts.
