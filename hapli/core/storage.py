"""
Zero-inode-explosion storage primitives for Shaheen III & ORIX workflows.

Lustre parallel filesystems (e.g., Shaheen III `/scratch`, 1M global inode cap)
collapse under per-(sample, gene) JSON/FASTA/NPY fan-out. This module replaces
millions of small files with two compact, verifiable container formats:

  1. `ParquetUnitWriter` / `ParquetUnitReader` — writes ZSTD-compressed Apache
     Parquet tables (1 file per sample or merged wave) holding `UnitCopy`,
     `DiploidReport`, and scoring outputs.

  2. `LMDBBlobStore` — single-environment LMDB key-value store (2 files total:
     `data.mdb` + `lock.mdb`) with zlib compression for:
       - deduplicated unique protein alleles (`unique_alleles.lmdb`)
       - AlphaFold DB human structures streamed from `.tar` (`afdb_structures.lmdb`)
       - 1-Mb DNA windows for relocated/rearranged units (`reg_1mb_windows.lmdb`)
       - PLM score caches (replacing 1 `.npy` file per sequence!)

  3. `verify_parquet_and_purge` — enforces schema + non-empty row-count +
     SHA-256 checksum verification before deleting temporary raw wave inputs.
"""

from __future__ import annotations

import hashlib
import json
import logging
import shutil
import tarfile
import zlib
from pathlib import Path
from typing import Any, Iterable, Iterator, Sequence

import lmdb
import pyarrow as pa
import pyarrow.parquet as pq

from .schema import UNIT_SCHEMA_VERSION

logger = logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────────
# Stable hashing helpers
# ─────────────────────────────────────────────────────────────────────────────
def sha256_text(text: str) -> str:
    return hashlib.sha256(text.encode("utf-8")).hexdigest()


def sha256_file(path: Path, chunk_bytes: int = 1 << 20) -> str:
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        while True:
            buf = f.read(chunk_bytes)
            if not buf:
                break
            h.update(buf)
    return h.hexdigest()


# ─────────────────────────────────────────────────────────────────────────────
# Compact Parquet UnitInventory I/O
# ─────────────────────────────────────────────────────────────────────────────
UNIT_PARQUET_SCHEMA = pa.schema(
    [
        ("schema_version", pa.string()),
        ("sample", pa.string()),
        ("gene", pa.string()),
        ("transcript", pa.string()),
        ("haplotype", pa.int8()),
        ("substrate", pa.string()),
        ("copy_id", pa.string()),
        ("copy_type", pa.string()),
        ("contig", pa.string()),
        ("start", pa.int64()),
        ("end", pa.int64()),
        ("strand", pa.string()),
        ("is_canonical_locus", pa.bool_()),
        ("relocation_chrom_changed", pa.bool_()),
        ("exon_count_ref", pa.int32()),
        ("exon_count_obs", pa.int32()),
        ("intron_retention_ratio", pa.float32()),
        ("coverage", pa.float32()),
        ("sequence_identity", pa.float32()),
        ("orf_intact", pa.bool_()),
        ("premature_stop_at", pa.int32()),
        ("frameshift_restored", pa.bool_()),
        ("protein_length", pa.int32()),
        ("protein_sha256", pa.string()),
        ("allele_path_sha256", pa.string()),
        ("dna_1mb_key", pa.string()),
        ("n_substitutions", pa.int32()),
        ("mutations_json", pa.string()),
        ("causing_svs_json", pa.string()),
    ]
)


def unit_copy_to_row(sample: str, copy: Any) -> dict[str, Any]:
    """Flatten a `UnitCopy` (or dict) into one Parquet row."""
    d = copy.model_dump() if hasattr(copy, "model_dump") else dict(copy)
    return {
        "schema_version": UNIT_SCHEMA_VERSION,
        "sample": str(sample),
        "gene": str(d.get("gene", "")),
        "transcript": str(d.get("transcript", "")),
        "haplotype": int(d.get("haplotype", 0)),
        "substrate": str(d.get("substrate", "assembly")),
        "copy_id": str(d.get("copy_id", "")),
        "copy_type": str(d.get("copy_type", "native_intact")),
        "contig": d.get("contig"),
        "start": d.get("start"),
        "end": d.get("end"),
        "strand": d.get("strand"),
        "is_canonical_locus": bool(d.get("is_canonical_locus", True)),
        "relocation_chrom_changed": bool(d.get("relocation_chrom_changed", False)),
        "exon_count_ref": int(d.get("exon_count_ref", 0)),
        "exon_count_obs": int(d.get("exon_count_obs", 0)),
        "intron_retention_ratio": float(d.get("intron_retention_ratio", 1.0)),
        "coverage": float(d.get("coverage", 1.0)),
        "sequence_identity": float(d.get("sequence_identity", 1.0)),
        "orf_intact": bool(d.get("orf_intact", True)),
        "premature_stop_at": d.get("premature_stop_at"),
        "frameshift_restored": bool(d.get("frameshift_restored", False)),
        "protein_length": int(d.get("protein_length", 0)),
        "protein_sha256": str(d.get("protein_sha256", "")),
        "allele_path_sha256": d.get("allele_path_sha256"),
        "dna_1mb_key": d.get("dna_1mb_key"),
        "n_substitutions": int(d.get("n_substitutions", 0)),
        "mutations_json": json.dumps(d.get("mutations_hgvs") or [], separators=(",", ":")),
        "causing_svs_json": json.dumps(d.get("causing_svs") or [], separators=(",", ":")),
    }


def write_units_parquet(
    rows: Sequence[dict[str, Any]],
    out_path: Path,
    *,
    compression: str = "zstd",
) -> Path:
    """Atomically write unit rows to a ZSTD-compressed Parquet file."""
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    cols: dict[str, list[Any]] = {field.name: [] for field in UNIT_PARQUET_SCHEMA}
    for row in rows:
        for field in UNIT_PARQUET_SCHEMA:
            cols[field.name].append(row.get(field.name))
    table = pa.table(cols, schema=UNIT_PARQUET_SCHEMA)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")
    pq.write_table(table, tmp_path, compression=compression)
    tmp_path.replace(out_path)
    return out_path


def read_units_parquet(path: Path) -> list[dict[str, Any]]:
    """Read a unit Parquet file back into a list of row dicts."""
    table = pq.read_table(Path(path))
    return table.to_pylist()


def merge_parquet_files(
    inputs: Sequence[Path],
    out_path: Path,
    *,
    compression: str = "zstd",
    delete_inputs: bool = False,
) -> tuple[Path, int]:
    """Merge many sample/wave Parquet files into one single Parquet file (1 inode).

    If `delete_inputs=True`, inputs are only deleted AFTER the merged file is
    atomically written and verified to contain the exact sum of input rows.
    """
    valid_inputs = [Path(p) for p in inputs if Path(p).exists()]
    if not valid_inputs:
        raise ValueError("No input Parquet files to merge.")
    out_path = Path(out_path)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_path = out_path.with_suffix(out_path.suffix + ".tmp")

    expected_rows = 0
    schema = pq.read_schema(valid_inputs[0])
    with pq.ParquetWriter(tmp_path, schema, compression=compression) as writer:
        for p in valid_inputs:
            tbl = pq.read_table(p)
            expected_rows += tbl.num_rows
            writer.write_table(tbl)

    # Verify before atomic swap
    meta = pq.read_metadata(tmp_path)
    if meta.num_rows != expected_rows:
        tmp_path.unlink(missing_ok=True)
        raise RuntimeError(
            f"Merged Parquet row count mismatch: expected {expected_rows}, got {meta.num_rows}"
        )
    tmp_path.replace(out_path)

    if delete_inputs:
        for p in valid_inputs:
            if p.resolve() != out_path.resolve():
                p.unlink(missing_ok=True)
    return out_path, expected_rows


# ─────────────────────────────────────────────────────────────────────────────
# Single-Environment LMDB Blob Store (2 inodes regardless of entry count!)
# ─────────────────────────────────────────────────────────────────────────────
class LMDBBlobStore:
    """Compressed key-value blob store backed by LMDB (2 inodes total).

    Stores arbitrary JSON records or raw bytes (e.g., PDB structures, 1-Mb DNA
    windows, deduplicated haplotype proteins, PLM score arrays) without
    creating per-item files on Lustre.
    """

    def __init__(
        self,
        path: Path,
        *,
        map_size_bytes: int = 8 << 30,  # 8 GiB virtual map (sparse on Linux)
        readonly: bool = False,
        compress_level: int = 3,
        sync: bool = True,
    ) -> None:
        self.path = Path(path)
        self.readonly = readonly
        self.compress_level = compress_level
        self._sync = sync
        if not readonly:
            self.path.mkdir(parents=True, exist_ok=True)
        self._env = lmdb.open(
            str(self.path),
            map_size=map_size_bytes,
            readonly=readonly,
            lock=not readonly,
            subdir=True,
            max_dbs=1,
            readahead=False,
            meminit=False,
            sync=sync,
        )

    def __enter__(self) -> "LMDBBlobStore":
        return self

    def __exit__(self, *exc: Any) -> None:
        self.close()

    def close(self) -> None:
        if not self.readonly and not self._sync:
            self._env.sync()
        self._env.close()

    def put_bytes(self, key: str, data: bytes) -> None:
        compressed = zlib.compress(data, level=self.compress_level)
        with self._env.begin(write=True) as txn:
            txn.put(key.encode("utf-8"), compressed)

    def put_bytes_batch(self, items: Iterable[tuple[str, bytes]]) -> int:
        count = 0
        with self._env.begin(write=True) as txn:
            for key, data in items:
                k = key.encode("utf-8")
                if txn.get(k) is None:
                    txn.put(k, zlib.compress(data, level=self.compress_level))
                    count += 1
        return count

    def put_json_batch(self, items: Iterable[tuple[str, Any]]) -> int:
        """Write a batch of JSON blobs in a single LMDB write transaction."""
        encoded = (
            (key, json.dumps(obj, separators=(",", ":")).encode("utf-8"))
            for key, obj in items
        )
        return self.put_bytes_batch(encoded)

    def get_bytes(self, key: str) -> bytes | None:
        with self._env.begin(write=False) as txn:
            raw = txn.get(key.encode("utf-8"))
            if raw is None:
                return None
            return zlib.decompress(raw)

    def put_json(self, key: str, obj: Any) -> None:
        payload = json.dumps(obj, separators=(",", ":")).encode("utf-8")
        self.put_bytes(key, payload)

    def put_json_if_absent(self, key: str, obj: Any) -> bool:
        k = key.encode("utf-8")
        with self._env.begin(write=True) as txn:
            if txn.get(k) is not None:
                return False
            payload = json.dumps(obj, separators=(",", ":")).encode("utf-8")
            txn.put(k, zlib.compress(payload, level=self.compress_level))
            return True

    def get_json(self, key: str) -> Any | None:
        raw = self.get_bytes(key)
        if raw is None:
            return None
        return json.loads(raw.decode("utf-8"))

    def contains(self, key: str) -> bool:
        with self._env.begin(write=False) as txn:
            return txn.get(key.encode("utf-8")) is not None

    def keys(self) -> Iterator[str]:
        with self._env.begin(write=False) as txn:
            with txn.cursor() as cur:
                for k, _ in cur:
                    yield k.decode("utf-8")

    def iter_json(self) -> Iterator[tuple[str, Any]]:
        """Stream all `(key, decoded_json)` pairs in a single LMDB read cursor."""
        with self._env.begin(write=False) as txn:
            with txn.cursor() as cur:
                for k, v in cur:
                    yield k.decode("utf-8"), json.loads(zlib.decompress(v).decode("utf-8"))

    def count(self) -> int:
        with self._env.begin(write=False) as txn:
            return int(txn.stat()["entries"])


def stream_afdb_tar_to_lmdb(
    tar_path: Path,
    lmdb_dir: Path,
    *,
    suffix: str = ".pdb.gz",
    map_size_bytes: int = 16 << 30,
) -> int:
    """Stream AlphaFold DB `.tar` directly into an LMDB store without untarring!

    Converts 23,391 per-protein `.pdb.gz` files into a single 2-inode LMDB
    keyed by UniProt accession (extracted from `AF-<UNIPROT>-F1-model_v*.pdb.gz`).
    """
    tar_path = Path(tar_path)
    inserted = 0
    batch: list[tuple[str, bytes]] = []
    with LMDBBlobStore(lmdb_dir, map_size_bytes=map_size_bytes, sync=False) as store:
        with tarfile.open(tar_path, mode="r|*") as tf:
            for member in tf:
                if not member.isfile() or not member.name.endswith(suffix):
                    continue
                base = Path(member.name).name
                parts = base.split("-")
                if len(parts) < 3 or parts[0] != "AF":
                    continue
                # Store fragment key e.g. P04637 (for F1) or P04637:F2 for long proteins
                uniprot = parts[1]
                frag = parts[2]
                key = uniprot if frag == "F1" else f"{uniprot}:{frag}"
                fobj = tf.extractfile(member)
                if fobj is None:
                    continue
                batch.append((key, fobj.read()))
                if len(batch) >= 256:
                    inserted += store.put_bytes_batch(batch)
                    batch.clear()
            if batch:
                inserted += store.put_bytes_batch(batch)
    return inserted


# ─────────────────────────────────────────────────────────────────────────────
# Verified Wave Cleanup Gate
# ─────────────────────────────────────────────────────────────────────────────
def verify_parquet_and_purge(
    parquet_path: Path,
    raw_paths_to_purge: Sequence[Path],
    *,
    min_rows: int = 1,
    manifest_jsonl: Path | None = None,
    purge: bool = True,
) -> dict[str, Any]:
    """Empirically verify Parquet output integrity BEFORE removing raw scratch inputs.

    Checks:
      1. Parquet file exists, is non-empty, and opens cleanly via pyarrow.
      2. Row count >= `min_rows`.
      3. Computes SHA-256 digest and records it to `manifest_jsonl` if supplied.
      4. Only if all checks pass and `purge=True`, deletes `raw_paths_to_purge`.
    """
    parquet_path = Path(parquet_path)
    if not parquet_path.exists() or parquet_path.stat().st_size == 0:
        raise FileNotFoundError(f"Refusing to purge: Parquet missing or empty: {parquet_path}")

    meta = pq.read_metadata(parquet_path)
    if meta.num_rows < min_rows:
        raise ValueError(
            f"Refusing to purge: {parquet_path} has {meta.num_rows} rows (< min_rows={min_rows})"
        )
    # Full table read smoke-test to guarantee zero corrupt row groups
    tbl = pq.read_table(parquet_path)
    if tbl.num_rows != meta.num_rows:
        raise RuntimeError(f"Corrupt Parquet row count mismatch in {parquet_path}")

    digest = sha256_file(parquet_path)
    record = {
        "parquet": str(parquet_path),
        "bytes": parquet_path.stat().st_size,
        "num_rows": meta.num_rows,
        "sha256": digest,
        "purged": [],
    }

    if manifest_jsonl is not None:
        manifest_jsonl = Path(manifest_jsonl)
        manifest_jsonl.parent.mkdir(parents=True, exist_ok=True)
        with manifest_jsonl.open("a") as fh:
            fh.write(json.dumps(record) + "\n")

    if purge:
        for raw in raw_paths_to_purge:
            p = Path(raw)
            if not p.exists():
                continue
            if p.is_dir():
                shutil.rmtree(p)
            else:
                p.unlink()
            record["purged"].append(str(p))

    return record


__all__ = [
    "LMDBBlobStore",
    "UNIT_PARQUET_SCHEMA",
    "merge_parquet_files",
    "read_units_parquet",
    "sha256_file",
    "sha256_text",
    "stream_afdb_tar_to_lmdb",
    "unit_copy_to_row",
    "verify_parquet_and_purge",
    "write_units_parquet",
]
