#!/usr/bin/env bash
#SBATCH --job-name=hapli-vg-pilot
#SBATCH --account=k10018
#SBATCH --partition=debug
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=32
#SBATCH --time=00:30:00
#SBATCH --output=/scratch/hohndor/hapli-ismb/logs/vg_pilot_%j.out
#SBATCH --error=/scratch/hohndor/hapli-ismb/logs/vg_pilot_%j.err
#
# Live Shaheen III `vg` smoke test on the real 5.1 GB HPRC Release 2 Minigraph-Cactus graph
# (`hprc-v2.0-mc-grch38.gbz`) across 5 clinical genes (TP53, BRCA1, CFTR, ASL, ABCA4).

set -euo pipefail

SCRATCH_ROOT="/scratch/${USER}/hapli-ismb"
BW_ROOT="/scratch/${USER}/bandwidth/hapli-ismb"
SRC="${SCRATCH_ROOT}/src"
[ -n "${HAPLI_SQSH_MOUNTED:-}" ] || exec "${SRC}/cluster/shaheen3/with-hapli-sqsh" bash "$0" "$@"

export PYTHONPATH="${SRC}"
GBZ="${BW_ROOT}/pangenome/hprc-v2.0-mc-grch38.gbz"
REF="${BW_ROOT}/refs/GRCh38.fa"
GFF="${BW_ROOT}/refs/gencode.v45.annotation.gff3.gz"
SHM_DIR="/dev/shm/hapli_vg_${SLURM_JOB_ID}"
mkdir -p "${SHM_DIR}"
trap 'rm -rf "${SHM_DIR}"' EXIT

echo "[$(date -Is)] node=$(hostname) job=${SLURM_JOB_ID}"
echo "Copying 5.1 GB .gbz into /dev/shm..."
cp "${GBZ}" "${SHM_DIR}/mc.gbz"

echo "=== First 15 GRCh38 reference paths in .gbz ==="
vg paths -L -x "${SHM_DIR}/mc.gbz" | grep -m 15 -i "GRCh38" || true

python3 - "${SHM_DIR}/mc.gbz" "${REF}" "${GFF}" "${SHM_DIR}" <<'PY'
import collections, sys, time
from pathlib import Path
from hapli.substrate.pangenome_mc import parse_gfa_text, project_gene_on_mc_gfa, vg_extract_region_gfa
from hapli.workflow.cohort import load_reference_coding_genes

gbz, ref_fa, gff, shm = [Path(x) for x in sys.argv[1:5]]
panel = {"TP53", "BRCA1", "CFTR", "ASL", "ABCA4"}
t0 = time.time()
ref_genes = load_reference_coding_genes(ref_fa, gff, gene_filter=panel)
print(f"Loaded {len(ref_genes)}/5 clinical genes from GENCODE v45 in {time.time()-t0:.1f}s: {sorted(ref_genes)}")

for gname, (rmeta, exons) in sorted(ref_genes.items()):
    t1 = time.time()
    sub_gfa = shm / f"{gname}.gfa"
    vg_extract_region_gfa(gbz, f"GRCh38#0#{rmeta.chrom}", max(0, rmeta.start - 500), rmeta.end + 500, sub_gfa)
    gfa_txt = sub_gfa.read_text()
    parsed = parse_gfa_text(gfa_txt)
    res = project_gene_on_mc_gfa(parsed, rmeta, exons, ref_sample="GRCh38")
    ct = collections.Counter(uc.copy_type for ucs in res.values() for uc in ucs)
    uniq_sha = len({uc.allele_path_sha256 for ucs in res.values() for uc in ucs if uc.allele_path_sha256})
    uniq_prot = len({uc.protein_sha256 for ucs in res.values() for uc in ucs if uc.protein_sha256})
    n_mut = sum(1 for ucs in res.values() for uc in ucs if uc.n_substitutions > 0)
    print(
        f"  [{gname}] {rmeta.chrom}:{rmeta.start}-{rmeta.end} | gfa={len(gfa_txt)/1e6:.2f} MB | "
        f"nodes={len(parsed.nodes)} | walks={len(parsed.walks)} | haplotypes={len(res)} | "
        f"uniq_paths={uniq_sha} | uniq_prots={uniq_prot} | mut_haps={n_mut} | "
        f"copy_types={dict(ct)} | dt={time.time()-t1:.1f}s"
    )
    sub_gfa.unlink(missing_ok=True)
PY
echo "[$(date -Is)] VG PILOT COMPLETE"
