"""
Zero-leakage cluster-based & gene-disjoint train/val/test splitting for Option D (HapliNet).

Guarantees ISMB reviewer-proof evaluation:
  1. Hard-reserved clinical & DMS test genes (`RESERVED_TEST_GENES`) NEVER enter
     `train` or `val` regardless of dataset source.
  2. Proteins across Tsuboyama Mega-scale, Beltran Domainome, ProteinGym,
     ClinVar, PharmVar, and HPRC2 are clustered at <=30% sequence identity
     (`mmseqs easy-cluster --min-seq-id 0.30 -c 0.5` on Shaheen III; deterministic
     k-mer fallback for unit tests). Every cluster is assigned atomically to a
     single split.
  3. `assert_no_leakage()` verifies zero shared clusters and zero shared genes
     across `{train, val, test}`.
"""

from __future__ import annotations

import hashlib
import shutil
import subprocess
import tempfile
from collections import defaultdict
from pathlib import Path
from typing import Any, Sequence

RESERVED_TEST_GENES: frozenset[str] = frozenset(
    {
        # Iconic human complex-allele, cis-rescue, multi-mutant & homomultimer test genes
        "ABCA4",
        "CFTR",
        "TP53",
        "KRAS",
        "GRB2",
        "DLG4",      # PSD95
        "CYP2D6",
        "BRCA1",
        "ASL",       # Regime 5 homomultimer intragenic complementation
        "SOX9",      # Case 7 position effect
        "PAX6",      # Case 7 position effect
        "SHANK3",    # Case 1 ClinGen HI=3 relocation showcase
    }
)


def cluster_proteins_mmseqs2(
    sequences: dict[str, str],
    *,
    min_seq_id: float = 0.30,
    coverage: float = 0.50,
    threads: int = 8,
    mmseqs_path: str = "mmseqs",
) -> dict[str, str]:
    """Cluster protein sequences at <=30% identity using MMseqs2. Returns `seq_id -> cluster_rep`."""
    if shutil.which(mmseqs_path) is None:
        return cluster_proteins_kmer_fallback(sequences)

    with tempfile.TemporaryDirectory(prefix="hapli_mmseqs_") as td:
        tmp = Path(td)
        fa = tmp / "seqs.fa"
        with fa.open("w") as fh:
            for sid, seq in sequences.items():
                clean = "".join(c for c in seq.upper() if c.isalpha())
                if clean:
                    fh.write(f">{sid}\n{clean}\n")
        prefix = tmp / "clu"
        work = tmp / "work"
        work.mkdir()
        cmd = [
            mmseqs_path, "easy-cluster",
            str(fa), str(prefix), str(work),
            "--min-seq-id", str(min_seq_id),
            "-c", str(coverage),
            "--cov-mode", "0",
            "--threads", str(threads),
        ]
        res = subprocess.run(cmd, capture_output=True, text=True)
        if res.returncode != 0:
            raise RuntimeError(f"mmseqs easy-cluster failed: {res.stderr}")
        tsv = Path(f"{prefix}_cluster.tsv")
        out: dict[str, str] = {}
        for line in tsv.read_text().splitlines():
            if not line.strip():
                continue
            rep, member = line.split("\t")[:2]
            out[member] = rep
        return out


def cluster_proteins_kmer_fallback(
    sequences: dict[str, str],
    *,
    k: int = 5,
    jaccard_threshold: float = 0.20,
) -> dict[str, str]:
    """Deterministic pure-Python k-mer clustering fallback for local tests when MMseqs2 is absent."""
    kmers: dict[str, set[str]] = {}
    for sid, seq in sequences.items():
        s = seq.upper()
        kmers[sid] = {s[i : i + k] for i in range(max(0, len(s) - k + 1))} if len(s) >= k else {s}

    parent = {sid: sid for sid in sequences}

    def find(x: str) -> str:
        while parent[x] != x:
            parent[x] = parent[parent[x]]
            x = parent[x]
        return x

    def union(a: str, b: str) -> None:
        ra, rb = find(a), find(b)
        if ra != rb:
            if ra < rb:
                parent[rb] = ra
            else:
                parent[ra] = rb

    inv: dict[str, list[str]] = defaultdict(list)
    for sid, kset in kmers.items():
        for km in kset:
            inv[km].append(sid)

    checked: set[tuple[str, str]] = set()
    for bucket in inv.values():
        if len(bucket) < 2 or len(bucket) > 500:
            continue
        for i in range(len(bucket)):
            for j in range(i + 1, len(bucket)):
                a, b = (bucket[i], bucket[j]) if bucket[i] < bucket[j] else (bucket[j], bucket[i])
                if (a, b) in checked:
                    continue
                checked.add((a, b))
                ka, kb = kmers[a], kmers[b]
                inter = len(ka & kb)
                union_sz = len(ka | kb)
                if union_sz > 0 and (inter / union_sz) >= jaccard_threshold:
                    union(a, b)

    return {sid: find(sid) for sid in sequences}


def assign_disjoint_splits(
    records: Sequence[dict[str, Any]],
    cluster_map: dict[str, str],
    *,
    reserved_test_genes: frozenset[str] = RESERVED_TEST_GENES,
    val_fraction: float = 0.10,
    test_fraction: float = 0.20,
    seed: str = "hapli-ismb-2026",
) -> list[dict[str, Any]]:
    """Assign each record a `split ∈ {train, val, test}` with zero gene/cluster leakage.

    Any cluster containing a gene in `reserved_test_genes` is forced into `test`.
    Remaining clusters are deterministically hashed into `train`/`val`/`test`.
    """
    # Link genes and sequence clusters into connected components so neither gene nor cluster ever splits
    gene_to_clusters: dict[str, set[str]] = defaultdict(set)
    cluster_to_genes: dict[str, set[str]] = defaultdict(set)

    for rec in records:
        g = str(rec.get("gene") or "").upper()
        sid = str(rec.get("seq_id") or g)
        clu = cluster_map.get(sid, sid)
        if g:
            gene_to_clusters[g].add(clu)
            cluster_to_genes[clu].add(g)

    # Union-find over clusters sharing any gene
    c_parent: dict[str, str] = {}

    def cfind(c: str) -> str:
        c_parent.setdefault(c, c)
        while c_parent[c] != c:
            c_parent[c] = c_parent[c_parent[c]]
            c = c_parent[c]
        return c

    def cunion(a: str, b: str) -> None:
        ra, rb = cfind(a), cfind(b)
        if ra != rb:
            if ra < rb:
                c_parent[rb] = ra
            else:
                c_parent[ra] = rb

    for clus in gene_to_clusters.values():
        clist = sorted(clus)
        for c in clist[1:]:
            cunion(clist[0], c)

    comp_genes: dict[str, set[str]] = defaultdict(set)
    for clu, gs in cluster_to_genes.items():
        comp_genes[cfind(clu)].update(gs)

    comp_split: dict[str, str] = {}
    for comp, gs in comp_genes.items():
        if gs & reserved_test_genes:
            comp_split[comp] = "test"
        else:
            h = int(hashlib.sha256(f"{seed}:{comp}".encode("utf-8")).hexdigest()[:8], 16) / 0xFFFFFFFF
            if h < test_fraction:
                comp_split[comp] = "test"
            elif h < test_fraction + val_fraction:
                comp_split[comp] = "val"
            else:
                comp_split[comp] = "train"

    out: list[dict[str, Any]] = []
    for rec in records:
        g = str(rec.get("gene") or "").upper()
        sid = str(rec.get("seq_id") or g)
        clu = cluster_map.get(sid, sid)
        comp = cfind(clu)
        if comp not in comp_split:
            h = int(hashlib.sha256(f"{seed}:{comp}".encode("utf-8")).hexdigest()[:8], 16) / 0xFFFFFFFF
            comp_split[comp] = "test" if h < test_fraction else ("val" if h < test_fraction + val_fraction else "train")
        row = dict(rec)
        row["cluster_id"] = comp
        row["split"] = comp_split[comp]
        out.append(row)

    assert_no_leakage(out, reserved_test_genes=reserved_test_genes)
    return out


def assert_no_leakage(
    rows: Sequence[dict[str, Any]],
    *,
    reserved_test_genes: frozenset[str] = RESERVED_TEST_GENES,
) -> None:
    """Verify strict train/val/test cluster & gene disjointness and reserved-gene isolation."""
    clusters_by_split: dict[str, set[str]] = defaultdict(set)
    genes_by_split: dict[str, set[str]] = defaultdict(set)
    for r in rows:
        sp = r["split"]
        clusters_by_split[sp].add(str(r["cluster_id"]))
        g = str(r.get("gene") or "").upper()
        if g:
            genes_by_split[sp].add(g)

    for a, b in (("train", "val"), ("train", "test"), ("val", "test")):
        shared_c = clusters_by_split[a] & clusters_by_split[b]
        if shared_c:
            raise AssertionError(f"Cluster leakage between {a} and {b}: {list(shared_c)[:5]}")
        shared_g = genes_by_split[a] & genes_by_split[b]
        if shared_g:
            raise AssertionError(f"Gene leakage between {a} and {b}: {list(shared_g)[:5]}")

    leaked_reserved = (genes_by_split["train"] | genes_by_split["val"]) & reserved_test_genes
    if leaked_reserved:
        raise AssertionError(f"Reserved clinical test genes leaked into train/val: {sorted(leaked_reserved)}")


__all__ = [
    "RESERVED_TEST_GENES",
    "assert_no_leakage",
    "assign_disjoint_splits",
    "cluster_proteins_kmer_fallback",
    "cluster_proteins_mmseqs2",
]
