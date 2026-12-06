"""Unit tests for Option D (HapliNet) zero-leakage splits, architecture, and checkpoint resume."""

from __future__ import annotations

from pathlib import Path

import pytest
import torch

from hapli.model.haplinet import HapliNet, HapliNetConfig, compute_multitask_loss
from hapli.model.splits import (
    RESERVED_TEST_GENES,
    assert_no_leakage,
    assign_disjoint_splits,
    cluster_proteins_kmer_fallback,
)
from hapli.model.train import TrainConfig, train_haplinet


def test_disjoint_splits_enforce_reserved_genes_and_homolog_clusters():
    seqs = {
        "ABCA4_seq": "MGFVRQIQLLLWKNWTLRKRQKIRFVVELVWPLSLFLVLIWLRNANPLYSHHECHFPNKAMP",
        "ABCA4_homolog": "MGFVRQIQLLLWKNWTLRKRQKIRFVVELVWPLSLFLVLIWLRNANPLYSHHECHFPNKAMQ",  # near-identical!
        "GENE_A": "MCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCCC",
        "GENE_B": "MDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDDD",
        "GENE_C": "MEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEEE",
        "GENE_D": "MFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFFF",
    }
    clu = cluster_proteins_kmer_fallback(seqs)
    assert clu["ABCA4_seq"] == clu["ABCA4_homolog"]

    records = [
        {"gene": "ABCA4", "seq_id": "ABCA4_seq", "y": 1},
        {"gene": "ABCA4_LIKE", "seq_id": "ABCA4_homolog", "y": 1},
        {"gene": "GENE_A", "seq_id": "GENE_A", "y": 0},
        {"gene": "GENE_B", "seq_id": "GENE_B", "y": 0},
        {"gene": "GENE_C", "seq_id": "GENE_C", "y": 1},
        {"gene": "GENE_D", "seq_id": "GENE_D", "y": 0},
    ]
    split_rows = assign_disjoint_splits(records, clu)
    assert_no_leakage(split_rows)

    by_gene = {r["gene"]: r["split"] for r in split_rows}
    # Both ABCA4 AND its homolog clustered with it must be forced into `test`!
    assert by_gene["ABCA4"] == "test"
    assert by_gene["ABCA4_LIKE"] == "test"

    # Leakage detector must catch corrupted splits
    bad = list(split_rows)
    bad[0] = dict(bad[0], split="train")
    with pytest.raises(AssertionError):
        assert_no_leakage(bad, reserved_test_genes=RESERVED_TEST_GENES)


def test_haplinet_forward_backward_and_resume(tmp_path: Path):
    cfg = HapliNetConfig(d_plm=32, d_struct_scalars=10, d_borzoi=16, d_reg_scalars=4, d_unit_topo=18, d_hidden=32, n_heads=4)

    def _make_batch(n: int) -> dict[str, torch.Tensor]:
        s = torch.randn(n, cfg.d_struct_scalars)
        s[:, -1] = torch.tensor([1.0 if i % 2 == 0 else 2.0 for i in range(n)])
        r = torch.randn(n, cfg.d_reg_scalars)
        r[:, -1] = torch.tensor([0.0 if i % 2 == 0 else 1.0 for i in range(n)])
        return {
            "plm_emb": torch.randn(n, cfg.d_plm),
            "struct_scalars": s,
            "borzoi_emb": torch.randn(n, cfg.d_borzoi),
            "reg_scalars": r,
            "unit_topo": torch.randn(n, cfg.d_unit_topo),
            "ddg_target": torch.randn(n),
            "ddg_mask": torch.ones(n),
            "dddg_target": torch.randn(n) * 1.5,
            "dddg_mask": (s[:, -1] >= 2.0).float(),
            "fitness_target": torch.randn(n),
            "fitness_mask": torch.ones(n),
            "path_target": torch.randint(0, 2, (n,)).float(),
            "path_mask": torch.ones(n),
        }

    tr = _make_batch(32)
    va = _make_batch(16)

    # Single-variant rows must emit exact 0.0 epistasis_delta & dddg_pred
    model = HapliNet(cfg)
    out = model(tr["plm_emb"], tr["struct_scalars"], tr["borzoi_emb"], tr["reg_scalars"], tr["unit_topo"])
    single_mask = tr["struct_scalars"][:, -1] < 2.0
    assert torch.allclose(out["epistasis_delta"][single_mask], torch.zeros_like(out["epistasis_delta"][single_mask]))
    loss, logs = compute_multitask_loss(out, tr)
    loss.backward()
    assert logs["loss_total"] > 0.0

    # Train 2 epochs, then resume for 2 more -> verify only 2 checkpoint files exist (no inode bloat!)
    res1 = train_haplinet(tr, va, tmp_path / "run", model_cfg=cfg, train_cfg=TrainConfig(epochs=2, batch_size=16, num_workers=0), device_str="cpu")
    assert res1["epochs_completed"] == 2
    res2 = train_haplinet(tr, va, tmp_path / "run", model_cfg=cfg, train_cfg=TrainConfig(epochs=4, batch_size=16, num_workers=0), device_str="cpu")
    assert res2["epochs_completed"] == 4
    ckpt_files = list((tmp_path / "run").glob("*.pt"))
    assert len(ckpt_files) == 2


def test_haplinet_strict_additive_epistasis_isolation():
    """Verify additive_feature_indices mathematically isolates coding_additive from 3D/epistatic features."""
    cfg = HapliNetConfig(
        d_plm=16,
        d_struct_scalars=10,
        d_borzoi=8,
        d_reg_scalars=4,
        d_unit_topo=18,
        d_hidden=32,
        n_heads=4,
        additive_feature_indices=(0, 1, 2),
        strict_decomposition=True,
    )
    model = HapliNet(cfg).eval()
    plm = torch.randn(8, 16)
    sc1 = torch.randn(8, 10)
    sc1[:, -1] = 2.0
    sc2 = sc1.clone()
    sc2[:, 3:9] = torch.randn(8, 6) * 5.0  # perturb non-additive joint/residual/3D columns ONLY!
    bz = torch.zeros(8, 8)
    rg = torch.zeros(8, 4)
    tp = torch.zeros(8, 18)

    with torch.no_grad():
        o1 = model(plm, sc1, bz, rg, tp)
        o2 = model(plm, sc2, bz, rg, tp)

    assert torch.allclose(o1["coding_additive"], o2["coding_additive"], atol=1e-6)
    assert not torch.allclose(o1["epistasis_delta"], o2["epistasis_delta"])
    assert torch.allclose(o1["fitness_pred"], o1["coding_additive"] + o1["epistasis_delta"], atol=1e-6)
