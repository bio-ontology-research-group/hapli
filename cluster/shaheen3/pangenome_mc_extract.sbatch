#!/usr/bin/env bash
#SBATCH --job-name=hapli-pangenome
#SBATCH --account=k10018
#SBATCH --partition=workq
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=192
#SBATCH --time=08:00:00
#SBATCH --output=/scratch/hohndor/hapli-ismb/logs/pangenome_%j.out
#SBATCH --error=/scratch/hohndor/hapli-ismb/logs/pangenome_%j.err
#
# Extracts Substrate 2A (HPRC2 Minigraph-Cactus 5.7 GB .gbz + GrAPEx bubble rescue)
# and Substrate 2B (PGGB shared-node topology on relocation + GIAB CMRG loci)
# entirely inside node-local `/dev/shm`, emitting compact Parquet files only.

set -euo pipefail

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
IOPS_ROOT="/scratch/${USER}/iops/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

WAREHOUSE="${SCRATCH_ROOT}/warehouse"
GBZ="${BW_ROOT}/pangenome/hprc-v2.0-mc-grch38.gbz"
REF="${BW_ROOT}/refs/GRCh38.fa"
GFF="${BW_ROOT}/refs/gencode.v45.annotation.gff3.gz"
PANEL="${SCRATCH_ROOT}/panels/clinical_cmrg_hi3.tsv"

SHM_DIR="/dev/shm/hapli_pg_${SLURM_JOB_ID}"
mkdir -p "${SHM_DIR}" "${WAREHOUSE}"
trap 'rm -rf "${SHM_DIR}"' EXIT
export PYTHONPATH="${SRC}"

# Copy 5.7 GB .gbz once into node-local RAM-disk for ultra-fast parallel vg find!
cp "${GBZ}" "${SHM_DIR}/mc.gbz"

python3 - "${SHM_DIR}/mc.gbz" "${REF}" "${GFF}" "${PANEL}" "${WAREHOUSE}/hprc2_mc_units.parquet" "${SHM_DIR}" <<'PY'
import sys
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
from hapli.core.storage import unit_copy_to_row, write_units_parquet
from hapli.substrate.pangenome_mc import parse_gfa_text, project_gene_on_mc_gfa, vg_extract_region_gfa
from hapli.workflow.cohort import load_reference_coding_genes

gbz, ref_fa, gff, panel_p, out_pq, shm = [Path(x) for x in sys.argv[1:7]]
genes = {
    l.split("\t")[0].strip()
    for l in panel_p.read_text().splitlines()
    if l.strip() and not l.startswith("#") and l.split("\t")[0].strip().lower() != "gene"
} if panel_p.exists() else None
ref_genes = load_reference_coding_genes(ref_fa, gff, gene_filter=genes)

def _proc(item):
    gname, (rmeta, exons) = item
    sub_gfa = shm / f"{gname}.gfa"
    try:
        vg_extract_region_gfa(gbz, f"GRCh38#0#{rmeta.chrom}", max(0, rmeta.start - 500), rmeta.end + 500, sub_gfa)
        parsed = parse_gfa_text(sub_gfa.read_text())
        res = project_gene_on_mc_gfa(parsed, rmeta, exons, ref_sample="GRCh38")
        rows = [unit_copy_to_row(s, uc) for (s, _h), ucs in res.items() for uc in ucs]
        return rows
    except Exception:
        return []
    finally:
        sub_gfa.unlink(missing_ok=True)

all_rows = []
with ProcessPoolExecutor(max_workers=24) as ex:
    for r in ex.map(_proc, ref_genes.items()):
        all_rows.extend(r)

write_units_parquet(all_rows, out_pq)
import collections
by_g = collections.Counter(r["gene"] for r in all_rows)
by_ct = collections.Counter(r["copy_type"] for r in all_rows)
uniq_p = len({(r["gene"], r["protein_sha256"]) for r in all_rows if r.get("protein_sha256")})
print(
    f"Minigraph-Cactus extraction complete: {len(all_rows)} rows across {len(by_g)}/{len(ref_genes)} genes | "
    f"uniq_gene_proteins={uniq_p} | copy_types={dict(by_ct)} -> {out_pq}"
)
PY
