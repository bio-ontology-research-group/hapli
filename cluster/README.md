# cluster/ — sbatch scripts for the Bioinformatics-paper experiments

Drop-in Slurm scripts for the three experiments that benefit from cluster
fan-out, organised by host. **Nothing here is submitted automatically** —
each script lists the manual `sbatch` invocation in its header.

Mapping back to `docs/bioinformatics_paper_plan.md`:

| Plan id | Script                                              | Host         | Submit when                                                    |
|---------|---|---|---|
| **B1.2** | `cluster/ibex/hprc_scale.sbatch`                  | IBEX         | After `cluster/ibex/download_hprc_assemblies.sh` finishes      |
| **B1.4** | `cluster/ibex/phenopackets.sbatch`                | IBEX         | After phenopacket-store is cloned + filtered                   |
| **B1.5** | `cluster/unimatrix01/clinvar_in_trans.sbatch`     | unimatrix01  | Anytime — small, self-contained                                |
| (data)  | `cluster/ibex/download_hprc_assemblies.sh`        | IBEX (dm02)  | First — populates `/ibex/scratch/projects/c2014/hapli-bench/`  |

## Host conventions

### IBEX (`ilogin.ibex.kaust.edu.sa`)

- Slurm account: `c2014` (`--account=c2014`).
- Scratch root: `/ibex/scratch/projects/c2014/hapli-bench/` — checkpoint
  outputs, lift caches, results land here.
- Reference data: `/ibex/reference/KSL/` if available; else download under
  `/ibex/scratch/projects/c2014/hapli-bench/refs/`.
- Per-job logs: `/ibex/scratch/projects/c2014/hapli-bench/logs/`.
- Data movers (`dm01.kaust.edu.sa`, `dm02.kaust.edu.sa`) for bulk
  transfers — never run analysis there; never run aria2c/wget from a
  login node.
- Long-running setups (Liftoff cache warm-up, full Snakemake run) belong
  on `batch`; smoke checks on `debug` (2 h cap).

### unimatrix01 (`unimatrix01`)

- Default partition: `debug`. Node-local `/scratch` is the right place for
  job I/O; `/storage` for cross-node; `/data` for GlusterFS.
- Slurm `--nodelist=node005` for the 2× RTX 4090 box if you need GPU.
- `/home` is NFS-served — never write bulk benchmark output there.

## Operating procedure (the one you actually want)

```bash
# 1) Stage data (one-shot, run on a data mover — NOT a login node)
ssh hohndor@dm02.kaust.edu.sa 'bash -s' < cluster/ibex/download_hprc_assemblies.sh

# 2) Kick off the HPRC scale (after step 1 reports OK)
ssh ibex 'cd /ibex/scratch/projects/c2014/hapli-bench && sbatch hprc_scale.sbatch'

# 3) Kick off the phenopackets comparator runs (independent of step 2)
ssh ibex 'cd /ibex/scratch/projects/c2014/hapli-bench && sbatch phenopackets.sbatch'

# 4) ClinVar in-trans synthetics (small; unimatrix01 is fine)
ssh unimatrix01 'cd /storage/hapli-bench && sbatch clinvar_in_trans.sbatch'
```

`sbatch` returns a job ID immediately; track with `squeue -u hohndor` or
inspect the `--output=` file. `sacct` on unimatrix01 is currently down
(skill note §8 rule 4) — use `scontrol show job <id>` there.

## Before any submission

The scripts assume a layout the user has not yet created on either
cluster. The bootstrap once-per-cluster:

```bash
# IBEX
ssh ibex 'mkdir -p /ibex/scratch/projects/c2014/hapli-bench/{logs,refs,assemblies,benchmarks,results} \
          && cd /ibex/scratch/projects/c2014/hapli-bench \
          && git clone https://github.com/<user>/hapli.git src \
          && cd src && uv sync --extra ml \
          && uv tool install git+https://github.com/agshumate/Liftoff'

# unimatrix01
ssh unimatrix01 'mkdir -p /storage/hapli-bench/{logs,results} \
                 && cd /storage/hapli-bench \
                 && git clone https://github.com/<user>/hapli.git src \
                 && cd src && uv sync'
```
