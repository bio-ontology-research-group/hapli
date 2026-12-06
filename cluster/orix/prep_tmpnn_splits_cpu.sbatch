#!/usr/bin/env bash
#SBATCH --job-name=hapli-tmpnn-prep
#SBATCH --partition=cpu-only
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --mem=16G
#SBATCH --time=00:15:00
#SBATCH --output=/mnt/data/u/hohndor/hapli-ismb/logs/tmpnn_prep_%j.out
#SBATCH --error=/mnt/data/u/hohndor/hapli-ismb/logs/tmpnn_prep_%j.err
#
# Stages ThermoMPNN's official `mega_splits.pkl` (preventing train/test leakage!)
# and maps human ProteinGym multi-mutant assays to UniProt accessions for AFDB v6 PDB lookup.

set -euo pipefail

export PATH="$HOME/.pixi/bin:$PATH"
WORK="/mnt/data/u/${USER}/hapli-ismb"
SRC="${WORK}/src"
BUNDLE="${WORK}/bundle"
mkdir -p "${BUNDLE}" "${WORK}/logs"

curl -fsSL "https://raw.githubusercontent.com/Kuhlman-Lab/ThermoMPNN/main/dataset_splits/mega_splits.pkl" \
    -o "${BUNDLE}/mega_splits.pkl"

TMP_CSV="/tmp/pg_sub_${SLURM_JOB_ID}.csv"
trap 'rm -f "${TMP_CSV}"' EXIT
curl -fsSL "https://raw.githubusercontent.com/OATML-Markslab/ProteinGym/main/reference_files/DMS_substitutions.csv" \
    -o "${TMP_CSV}"

PYTHONPATH="${SRC}" pixi run --frozen --manifest-path "${SRC}/cluster/orix/pixi.toml" python3 - \
    "${TMP_CSV}" "${BUNDLE}/pg_human_uniprot.json" "${BUNDLE}/afdb_human_v4.lmdb" <<'PY'
import csv, json, sys, urllib.request
from pathlib import Path
from hapli.core.storage import LMDBBlobStore

csv_p, out_json, afdb_p = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
rows = [
    r for r in csv.DictReader(csv_p.open())
    if r.get("includes_multiple_mutants", "").lower() == "true"
    and "human" in r.get("taxon", "").lower()
]
out = {}
with LMDBBlobStore(afdb_p, readonly=True) as afdb:
    for r in rows:
        uid = r["UniProt_ID"].strip()
        dms_id = r["DMS_id"].strip()
        try:
            url = f"https://rest.uniprot.org/uniprotkb/search?query=id:{uid}&fields=accession&format=json"
            data = json.loads(urllib.request.urlopen(url, timeout=20).read().decode())
            res = data.get("results", [])
            if res:
                acc = res[0]["primaryAccession"]
                if afdb.contains(acc):
                    out[dms_id] = acc
                else:
                    print(f"  [MISS IN AFDB] {dms_id} ({uid} -> {acc})")
        except Exception as exc:
            print(f"  [WARN] {dms_id} ({uid}): {exc}")

out_json.write_text(json.dumps(out, indent=2) + "\n")
print(f"Mapped {len(out)}/{len(rows)} human multi-mutant ProteinGym assays to AFDB v6 PDBs -> {out_json}")
PY
