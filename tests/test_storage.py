"""Unit tests for zero-inode Parquet & LMDB storage + verified wave purge gate."""

from __future__ import annotations

import io
import tarfile
from pathlib import Path

import pytest

from hapli.core.schema import UnitCopy
from hapli.core.storage import (
    LMDBBlobStore,
    merge_parquet_files,
    read_units_parquet,
    sha256_text,
    stream_afdb_tar_to_lmdb,
    unit_copy_to_row,
    verify_parquet_and_purge,
    write_units_parquet,
)


def test_parquet_roundtrip_and_merge(tmp_path: Path):
    c1 = UnitCopy(
        copy_id="BRCA1_h1_0",
        gene="BRCA1",
        transcript="ENST00000357654",
        haplotype=1,
        substrate="assembly",
        copy_type="relocated_intact",
        contig="chr7",
        start=1000,
        end=5000,
        strand="+",
        is_canonical_locus=False,
        relocation_chrom_changed=True,
        exon_count_ref=22,
        exon_count_obs=22,
        intron_retention_ratio=1.0,
        orf_intact=True,
        protein_length=1863,
        protein_sha256=sha256_text("MDLSALRVEE"),
    )
    c2 = UnitCopy(
        copy_id="TP53_h2_0",
        gene="TP53",
        transcript="ENST00000269305",
        haplotype=2,
        substrate="pangenome_mc",
        copy_type="native_intact",
        contig="chr17",
        start=7668402,
        end=7687538,
        strand="-",
        exon_count_ref=11,
        exon_count_obs=11,
        protein_length=393,
        protein_sha256=sha256_text("MEEPQSDPSV"),
    )

    p1 = write_units_parquet([unit_copy_to_row("HG002", c1)], tmp_path / "s1.parquet")
    p2 = write_units_parquet([unit_copy_to_row("HG003", c2)], tmp_path / "s2.parquet")

    rows1 = read_units_parquet(p1)
    assert len(rows1) == 1
    assert rows1[0]["copy_type"] == "relocated_intact"
    assert rows1[0]["relocation_chrom_changed"] is True

    merged, total = merge_parquet_files([p1, p2], tmp_path / "merged.parquet", delete_inputs=True)
    assert total == 2
    assert not p1.exists() and not p2.exists()
    merged_rows = read_units_parquet(merged)
    assert {r["sample"] for r in merged_rows} == {"HG002", "HG003"}


def test_lmdb_blob_store_dedup_and_afdb_tar_stream(tmp_path: Path):
    db_path = tmp_path / "alleles.lmdb"
    with LMDBBlobStore(db_path, map_size_bytes=16 << 20) as store:
        assert store.put_json_if_absent("k1", {"seq": "ACDEF", "gene": "TP53"}) is True
        assert store.put_json_if_absent("k1", {"seq": "DIFFERENT"}) is False
        assert store.get_json("k1") == {"seq": "ACDEF", "gene": "TP53"}
        assert store.count() == 1
        assert list(store.keys()) == ["k1"]

    # Verify only 2 files (data.mdb + lock.mdb) exist inside the LMDB directory
    assert len(list(db_path.iterdir())) == 2

    # Build a tiny mock AlphaFold tar archive and stream into LMDB without untarring
    tar_path = tmp_path / "afdb_mock.tar"
    with tarfile.open(tar_path, "w") as tf:
        for name, payload in [
            ("AF-P04637-F1-model_v4.pdb.gz", b"MOCK_TP53_PDB"),
            ("AF-P38398-F2-model_v4.pdb.gz", b"MOCK_BRCA1_F2"),
            ("README.txt", b"ignored"),
        ]:
            info = tarfile.TarInfo(name=name)
            info.size = len(payload)
            tf.addfile(info, io.BytesIO(payload))

    afdb_lmdb = tmp_path / "afdb.lmdb"
    n = stream_afdb_tar_to_lmdb(tar_path, afdb_lmdb, map_size_bytes=16 << 20)
    assert n == 2
    with LMDBBlobStore(afdb_lmdb, readonly=True) as store:
        assert store.get_bytes("P04637") == b"MOCK_TP53_PDB"
        assert store.get_bytes("P38398:F2") == b"MOCK_BRCA1_F2"


def test_verify_parquet_and_purge_safety(tmp_path: Path):
    raw_dir = tmp_path / "wave_in"
    raw_dir.mkdir()
    raw_file = raw_dir / "sample.fa.gz"
    raw_file.write_bytes(b"fake fasta bytes")

    # Empty parquet must REFUSE to purge
    empty_pq = write_units_parquet([], tmp_path / "empty.parquet")
    with pytest.raises(ValueError, match="Refusing to purge"):
        verify_parquet_and_purge(empty_pq, [raw_dir], min_rows=1, purge=True)
    assert raw_file.exists()

    # Valid parquet verifies SHA-256, writes manifest, and purges raw_dir cleanly
    valid_pq = write_units_parquet(
        [unit_copy_to_row("HG002", UnitCopy(gene="TP53", haplotype=1))],
        tmp_path / "valid.parquet",
    )
    manifest = tmp_path / "manifest.jsonl"
    rec = verify_parquet_and_purge(
        valid_pq, [raw_dir], min_rows=1, manifest_jsonl=manifest, purge=True
    )
    assert rec["num_rows"] == 1
    assert len(rec["sha256"]) == 64
    assert not raw_dir.exists()
    assert manifest.exists()
