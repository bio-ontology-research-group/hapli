import typer
import logging
from pathlib import Path
from typing import Optional
from typing_extensions import Annotated
from hapli.workflow.pipeline import HapliPipeline

app = typer.Typer(help="Hapli: Genotype-centric variant analysis.", no_args_is_help=True)

def setup_logging(verbose: bool):
    logging.basicConfig(
        level=logging.DEBUG if verbose else logging.INFO,
        format="[%(asctime)s] %(levelname)s: %(message)s",
        datefmt="%Y-%m-%d %H:%M:%S",
    )

@app.command()
def analyze(
    gene: str = typer.Option(..., help="Target gene name/ID"),
    sample: str = typer.Option(..., help="Sample name in VCF"),
    vcf: Path = typer.Option(..., help="Path to phased VCF"),
    reference: Path = typer.Option(..., help="Path to reference FASTA"),
    gff: Path = typer.Option(..., help="Path to GFF3 annotation"),
    output_dir: Path = typer.Option(..., help="Directory for results"),
    with_esm: bool = typer.Option(
        False, "--with-esm",
        help="Compute the ESM2 epistasis residual (requires the `ml` extra).",
    ),
    esm_model: str = typer.Option(
        "esm2_t6_8M_UR50D",
        help="fair-esm checkpoint name (ignored unless --with-esm).",
    ),
    gnomad_constraint: Optional[Path] = typer.Option(
        None, "--gnomad-constraint",
        help="gnomAD constraint TSV (canonical per-gene pLI / MisZ / o/e).",
    ),
    clingen_dosage: Optional[Path] = typer.Option(
        None, "--clingen-dosage",
        help="ClinGen dosage sensitivity TSV.",
    ),
    alphamissense_table: Optional[Path] = typer.Option(
        None, "--alphamissense-table",
        help="bgzipped+tabix-indexed AlphaMissense TSV (per-variant lookup).",
    ),
    clinvar_vcf: Optional[Path] = typer.Option(
        None, "--clinvar-vcf",
        help="ClinVar VCF (bgzipped+tabix-indexed) — annotates consequences with clnsig.",
    ),
    verbose: bool = False,
):
    """
    Analyze a specific gene for a sample, generating haplotypes and checking feature preservation.
    """
    setup_logging(verbose)

    pipeline = HapliPipeline(
        reference, vcf, gff, output_dir,
        with_esm=with_esm, esm_model=esm_model,
        gnomad_constraint=gnomad_constraint,
        clingen_dosage=clingen_dosage,
        alphamissense_table=alphamissense_table,
        clinvar_vcf=clinvar_vcf,
    )
    try:
        pipeline.run_gene_analysis(gene, sample)
    except ValueError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(code=1) from e

@app.command()
def assess(
    gene: str = typer.Option(..., help="Target gene name/ID"),
    sample: str = typer.Option(..., help="Sample name used in output filenames"),
    hap1: Path = typer.Option(..., help="Pre-assembled haplotype 1 FASTA (indexed or will be indexed)"),
    hap2: Path = typer.Option(..., help="Pre-assembled haplotype 2 FASTA"),
    reference: Path = typer.Option(..., help="Reference FASTA matching the GFF"),
    gff: Path = typer.Option(..., help="Reference GFF3 annotation to lift onto each haplotype"),
    output_dir: Path = typer.Option(..., help="Directory for results"),
    with_esm: bool = typer.Option(
        False, "--with-esm",
        help="Compute the ESM2 epistasis residual (requires the `ml` extra).",
    ),
    esm_model: str = typer.Option(
        "esm2_t6_8M_UR50D",
        help="fair-esm checkpoint name (ignored unless --with-esm).",
    ),
    gnomad_constraint: Optional[Path] = typer.Option(
        None, "--gnomad-constraint",
        help="gnomAD constraint TSV (canonical per-gene pLI / MisZ / o/e).",
    ),
    clingen_dosage: Optional[Path] = typer.Option(
        None, "--clingen-dosage",
        help="ClinGen dosage sensitivity TSV.",
    ),
    alphamissense_table: Optional[Path] = typer.Option(
        None, "--alphamissense-table",
        help="bgzipped+tabix-indexed AlphaMissense TSV (per-variant lookup).",
    ),
    clinvar_vcf: Optional[Path] = typer.Option(
        None, "--clinvar-vcf",
        help="ClinVar VCF (bgzipped+tabix-indexed) — annotates consequences with clnsig.",
    ),
    verbose: bool = False,
):
    """
    Mode B: assess a gene on pre-assembled haplotype FASTAs (HPRC, hifiasm, Verkko).

    Runs Liftoff to transfer the reference GFF3 onto each haplotype, extracts
    and diffs the per-haplotype protein against the reference, optionally
    computes the ESM2 epistasis residual, and emits a schema-v2 analysis JSON
    plus the usual per-haplotype protein / annotation artifacts.

    No VCF is consumed. Variant-equivalent information is recovered from the
    protein diff and the lifted GFF coordinates.
    """
    setup_logging(verbose)
    pipeline = HapliPipeline(
        reference, None, gff, output_dir,
        with_esm=with_esm, esm_model=esm_model,
        gnomad_constraint=gnomad_constraint,
        clingen_dosage=clingen_dosage,
        alphamissense_table=alphamissense_table,
        clinvar_vcf=clinvar_vcf,
    )
    try:
        pipeline.run_gene_assess(gene, sample, hap1, hap2)
    except ValueError as e:
        typer.echo(f"Error: {e}", err=True)
        raise typer.Exit(code=1) from e


@app.command()
def explore(
    result_json: Annotated[Path, typer.Argument(help="JSON alignment result file to explore")]
):
    """Explore alignment results interactively."""
    from hapli.cli.tui import HapliExplorer
    
    if not result_json.exists():
        typer.echo(f"Error: File {result_json} does not exist.", err=True)
        raise typer.Exit(code=1)
        
    tui = HapliExplorer(result_json)
    tui.run()

@app.command()
def interpret(
    result_json: Annotated[Path, typer.Argument(help="JSON alignment result file to interpret")],
    api_key: str = typer.Option(None, envvar="OPENROUTER_API_KEY", help="OpenRouter API Key"),
    model: str = "openai/gpt-3.5-turbo"
):
    """Generate LLM-based functional interpretation."""
    from hapli.interpretation.llm import LLMInterpreter
    import json
    
    if not result_json.exists():
        typer.echo(f"Error: File {result_json} does not exist.", err=True)
        raise typer.Exit(code=1)
        
    with open(result_json) as f:
        data = json.load(f)
        
    interpreter = LLMInterpreter(api_key, model)
    report = interpreter.interpret(data)
    
    typer.echo("--- Interpretation Report ---")
    typer.echo(report)
    typer.echo("-----------------------------")

@app.command()
def aggregate(
    glob_pattern: str = typer.Argument(..., help="Glob over hapli analysis JSONs, e.g. 'results/*_*_analysis.json'"),
    out_per_sample: Path = typer.Option(..., "--per-sample", help="Per-(sample, gene) TSV output"),
    out_per_gene: Path = typer.Option(..., "--per-gene", help="Per-gene population-aggregate TSV"),
    lof_threshold: float = typer.Option(
        0.5, help="Per-haplotype score at or below which the haplotype counts as LoF (default: 0.5)"
    ),
):
    """
    Aggregate many `analyze` / `assess` outputs into population-level TSVs.

    Two outputs:
      - per-sample TSV: one row per (sample, gene) with key signals.
      - per-gene TSV: one row per gene with population aggregates
        (LoF allele frequency, compound-het-LoF count, epistasis-flag rate).

    The natural HPRC-scale consumer of `analyze` outputs.
    """
    from hapli.workflow.aggregate import aggregate_glob, write_per_sample_tsv, write_per_gene_tsv

    rows, aggregates = aggregate_glob(glob_pattern, lof_threshold=lof_threshold)
    write_per_sample_tsv(rows, out_per_sample)
    write_per_gene_tsv(aggregates, out_per_gene)
    typer.echo(
        f"Aggregated {len(rows)} per-(sample,gene) records over {len(aggregates)} genes.\n"
        f"  per-sample → {out_per_sample}\n"
        f"  per-gene   → {out_per_gene}"
    )


@app.command()
def prioritize(
    sample: str = typer.Option(..., help="Sample identifier (passthrough into the output rows)."),
    hpo: str = typer.Option(
        ..., help="Comma-separated HPO terms (e.g. 'HP:0001250,HP:0001263') or path to a "
                  "newline-delimited file of HP IDs (prefixed with '@', e.g. '@hpo.txt')."
    ),
    analyses: str = typer.Option(
        ..., help="Glob over hapli analysis JSONs to consume, e.g. "
                  "'results/HG002_*_analysis.json'."
    ),
    phenotype_scorer: str = typer.Option(
        "resnik", "--phenotype-scorer",
        help="One of: indigena | resnik | jaccard. Default 'resnik' — no model "
             "checkpoint required; the Resnik+BMA baseline is fully self-contained."
    ),
    indigena_model: Optional[Path] = typer.Option(
        None, "--indigena-model",
        help="Path to the INDIGENA artifact bundle (resources/indigena/v1/). "
             "Required when --phenotype-scorer=indigena."
    ),
    hcop: Optional[Path] = typer.Option(
        None, "--hcop",
        help="HCOP human↔mouse ortholog TSV. Required when --phenotype-scorer=indigena."
    ),
    hpo_obo: Optional[Path] = typer.Option(
        None, "--hpo-obo",
        help="HPO obo file. Required when --phenotype-scorer=resnik."
    ),
    hpoa: Optional[Path] = typer.Option(
        None, "--hpoa",
        help="HPOA phenotype.hpoa file used to compute Information Content. "
             "Required when --phenotype-scorer=resnik."
    ),
    gene2pheno: Optional[Path] = typer.Option(
        None, "--gene2pheno",
        help="Gene→[HP term] TSV (HPOA `genes_to_phenotype.txt` or 2-col free-form). "
             "Required when --phenotype-scorer in {resnik, jaccard}."
    ),
    inheritance: str = typer.Option(
        "any", help="any | dominant | recessive — passed to the inheritance audit flag."
    ),
    lof_threshold: float = typer.Option(
        0.5, help="Per-haplotype score at or below which a hap is counted LoF."
    ),
    include_zero: bool = typer.Option(
        False, "--include-zero",
        help="Include genes whose combined_score == 0 (e.g. fully intact diploid)."
    ),
    top: Optional[int] = typer.Option(None, help="Cap output to top-N ranked rows."),
    output: Path = typer.Option(..., help="Output TSV path."),
    verbose: bool = False,
):
    """Fuse hapli per-haplotype protein-impact scores with a phenotype-gene score
    and rank genes for diagnostic prioritization.

    The phenotype scorer is pluggable: ``indigena`` uses a knowledge-graph
    embedding (requires a trained checkpoint), ``resnik`` uses Resnik+BMA
    semantic similarity over the HPO DAG (no model required), ``jaccard``
    is the trivial set-overlap floor.
    """
    setup_logging(verbose)
    from hapli.interpretation.phenotype_match import (
        load_analyses, load_gene2pheno, load_hpoa_disease_phenotypes, load_hcop,
        phenotype_scores_from_indigena, phenotype_scores_from_resnik,
        phenotype_scores_from_jaccard, prioritize as _prioritize, write_priority_tsv,
    )

    # Parse HPO terms — either comma-separated inline or '@file' redirect
    if hpo.startswith("@"):
        hpo_terms = [
            line.strip() for line in Path(hpo[1:]).read_text().splitlines()
            if line.strip() and line.strip().startswith("HP:")
        ]
    else:
        hpo_terms = [t.strip() for t in hpo.split(",") if t.strip()]
    if not hpo_terms:
        typer.echo("Error: no HPO terms parsed from --hpo.", err=True)
        raise typer.Exit(code=1)

    sample_analyses = load_analyses(analyses)
    if not sample_analyses:
        typer.echo(f"Error: glob {analyses!r} matched no analysis JSONs.", err=True)
        raise typer.Exit(code=1)
    candidate_genes = sorted(sample_analyses.keys())

    if phenotype_scorer == "indigena":
        if indigena_model is None or hcop is None:
            typer.echo("Error: --indigena-model and --hcop are required for indigena.", err=True)
            raise typer.Exit(code=1)
        hcop_map = load_hcop(hcop)
        pheno_scores = phenotype_scores_from_indigena(
            hpo_terms=hpo_terms,
            model_dir=indigena_model,
            hgnc_to_mgi={g: hcop_map[g] for g in candidate_genes if g in hcop_map},
            candidate_hgnc_genes=candidate_genes,
        )
    elif phenotype_scorer == "resnik":
        if hpo_obo is None or hpoa is None or gene2pheno is None:
            typer.echo(
                "Error: --hpo-obo, --hpoa, and --gene2pheno are required for resnik.",
                err=True,
            )
            raise typer.Exit(code=1)
        gene_pheno = load_gene2pheno(gene2pheno)
        diseases = load_hpoa_disease_phenotypes(hpoa)
        pheno_scores = phenotype_scores_from_resnik(
            hpo_terms=hpo_terms,
            hpo_obo=hpo_obo,
            disease_phenotypes=diseases,
            gene2pheno=gene_pheno,
            candidate_genes=candidate_genes,
        )
    elif phenotype_scorer == "jaccard":
        if gene2pheno is None:
            typer.echo("Error: --gene2pheno is required for jaccard.", err=True)
            raise typer.Exit(code=1)
        gene_pheno = load_gene2pheno(gene2pheno)
        pheno_scores = phenotype_scores_from_jaccard(
            hpo_terms=hpo_terms,
            gene2pheno=gene_pheno,
            candidate_genes=candidate_genes,
        )
    else:
        typer.echo(
            f"Error: unknown --phenotype-scorer {phenotype_scorer!r} "
            f"(must be indigena | resnik | jaccard).",
            err=True,
        )
        raise typer.Exit(code=1)

    rows = _prioritize(
        sample=sample,
        sample_analyses=sample_analyses,
        phenotype_scores=pheno_scores,
        inheritance=inheritance,  # type: ignore[arg-type]
        lof_threshold=lof_threshold,
        include_zero=include_zero,
        top=top,
    )
    write_priority_tsv(rows, output)
    typer.echo(
        f"Prioritized {len(sample_analyses)} genes for sample {sample!r}; "
        f"{len(rows)} surfaced (combined_score > 0); top write → {output}"
    )


@app.command("assess-genome")
def assess_genome(
    sample: str = typer.Option(..., help="Sample identifier"),
    hap1: Path = typer.Option(..., help="Haplotype 1 assembly FASTA (.fa or .fa.gz)"),
    hap2: Path = typer.Option(..., help="Haplotype 2 assembly FASTA (.fa or .fa.gz)"),
    reference: Path = typer.Option(..., help="Reference genome FASTA (indexed)"),
    gff: Path = typer.Option(..., help="Reference GFF3 (.gff3 or .gff3.gz)"),
    out_parquet: Path = typer.Option(..., "--out-parquet", help="Output Parquet path (1 file/sample)"),
    allele_lmdb: Optional[Path] = typer.Option(
        None, "--allele-lmdb", help="Optional deduplicated unique-allele LMDB store"
    ),
    reg_lmdb: Optional[Path] = typer.Option(
        None, "--reg-lmdb", help="Optional 1-Mb regulatory DNA window LMDB store"
    ),
    tmp_dir: Optional[Path] = typer.Option(
        None, "--tmp-dir", help="Node-local scratch/RAM-disk dir (e.g. /dev/shm/$SLURM_JOB_ID)"
    ),
    genes_file: Optional[Path] = typer.Option(
        None, "--genes", help="Optional gene panel TSV/list (default: all protein-coding genes)"
    ),
    threads: int = typer.Option(8, "--threads", help="CPU threads for Liftoff & miniprot"),
    no_miniprot: bool = typer.Option(False, "--no-miniprot", help="Disable miniprot relocation rescue"),
    verbose: bool = False,
):
    """Whole-genome cohort unit assessment (zero per-gene file fan-out -> 1 Parquet/sample)."""
    import json
    from hapli.workflow.cohort import assess_genome_sample

    setup_logging(verbose)
    gene_filter: set[str] | None = None
    if genes_file is not None:
        gene_filter = {
            line.split("\t")[0].strip()
            for line in genes_file.read_text().splitlines()
            if line.strip() and not line.startswith("#") and line.split("\t")[0].strip().lower() != "gene"
        }
    summary = assess_genome_sample(
        sample=sample,
        hap1_fasta=hap1,
        hap2_fasta=hap2,
        reference_fasta=reference,
        reference_gff=gff,
        out_parquet=out_parquet,
        allele_lmdb=allele_lmdb,
        reg_lmdb=reg_lmdb,
        tmp_root=tmp_dir,
        gene_filter=gene_filter,
        threads=threads,
        enable_miniprot_rescue=not no_miniprot,
    )
    typer.echo(json.dumps(summary, indent=2))


@app.command("assess-graph")
def assess_graph(
    gfa: Path = typer.Option(..., help="Input GFA 1.0/1.1 pangenome graph"),
    mode: str = typer.Option("mc", help="Graph topology mode: mc (Minigraph-Cactus) | pggb"),
    reference: Path = typer.Option(..., help="Reference genome FASTA (indexed)"),
    gff: Path = typer.Option(..., help="Reference GFF3 (.gff3 or .gff3.gz)"),
    out_parquet: Path = typer.Option(..., "--out-parquet", help="Output Parquet path"),
    ref_sample: str = typer.Option("GRCh38", help="Reference path prefix in GFA"),
    genes_file: Optional[Path] = typer.Option(None, "--genes", help="Optional gene list file"),
    verbose: bool = False,
):
    """Project whole-genome functional units across all haplotype paths in a pangenome GFA."""
    import json
    from hapli.core.storage import unit_copy_to_row, write_units_parquet
    from hapli.substrate.pangenome_mc import parse_gfa_text, project_gene_on_mc_gfa
    from hapli.substrate.pangenome_pggb import project_gene_on_pggb_gfa
    from hapli.workflow.cohort import load_reference_coding_genes

    setup_logging(verbose)
    gene_filter: set[str] | None = None
    if genes_file is not None:
        gene_filter = {
            line.split("\t")[0].strip()
            for line in genes_file.read_text().splitlines()
            if line.strip() and not line.startswith("#") and line.split("\t")[0].strip().lower() != "gene"
        }
    ref_genes = load_reference_coding_genes(reference, gff, gene_filter=gene_filter)
    parsed = parse_gfa_text(gfa.read_text())
    rows = []
    for gname, (rmeta, exons) in ref_genes.items():
        try:
            if mode == "mc":
                res = project_gene_on_mc_gfa(parsed, rmeta, exons, ref_sample=ref_sample)
            elif mode == "pggb":
                res = project_gene_on_pggb_gfa(parsed, rmeta, exons, ref_sample=ref_sample)
            else:
                typer.echo(f"Error: unknown mode {mode!r} (expected mc|pggb)", err=True)
                raise typer.Exit(code=1)
        except ValueError:
            continue
        for (sample, _hap), copies in res.items():
            for uc in copies:
                rows.append(unit_copy_to_row(sample, uc))
    write_units_parquet(rows, out_parquet)
    typer.echo(json.dumps({"mode": mode, "n_genes": len(ref_genes), "n_rows": len(rows), "out_parquet": str(out_parquet)}, indent=2))


@app.command()
def version():
    """Show version."""
    try:
        from importlib.metadata import version as _pkg_version
        typer.echo(f"hapli {_pkg_version('hapli')}")
    except Exception:
        typer.echo("hapli (development, uninstalled)")

if __name__ == "__main__":
    app()
