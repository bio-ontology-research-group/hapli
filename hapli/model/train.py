"""
ORIX GPU training engine for Option D (`HapliNet`).

Engineered for ORIX compliance & zero inode bloat:
  - Pure GPU-saturated batched training (`bf16` AMP, multi-worker prefetching,
    `pin_memory=True`) over pre-packed Parquet/LMDB shards built on Shaheen III.
  - Preemption-safe (`SIGUSR1` / `SIGTERM` handler for ORIX `freecycle-*`
    `--requeue --signal=B:USR1@90`): writes ONLY 2 checkpoint files total
    (`checkpoint_latest.pt` overwritten in-place + `best_model.pt`) — zero
    per-epoch checkpoint bloat!
  - Enforces `assert_no_leakage()` before epoch 0 so no test gene/cluster can
    ever enter training.
"""

from __future__ import annotations

import json
import logging
import signal
import time
from dataclasses import asdict, dataclass
from pathlib import Path
from typing import Any

import numpy as np
import pyarrow.parquet as pq
import torch
from sklearn.metrics import roc_auc_score
from torch.utils.data import DataLoader, Dataset

from .haplinet import HapliNet, HapliNetConfig, compute_multitask_loss
from .splits import assert_no_leakage

logger = logging.getLogger(__name__)


@dataclass
class TrainConfig:
    epochs: int = 30
    batch_size: int = 512
    lr: float = 3e-4
    weight_decay: float = 1e-2
    num_workers: int = 8
    grad_clip: float = 1.0
    seed: int = 42
    use_bf16: bool = True


class InMemoryWholeUnitDataset(Dataset):
    """Pre-loaded tensor dataset for >=75% sustained GPU utilization on ORIX."""

    def __init__(self, tensors: dict[str, torch.Tensor]) -> None:
        self.tensors = tensors
        self._n = tensors["plm_emb"].shape[0]

    def __len__(self) -> int:
        return self._n

    def __getitem__(self, idx: int) -> dict[str, torch.Tensor]:
        return {k: v[idx] for k, v in self.tensors.items()}


def load_split_tensors_from_parquet(
    parquet_path: Path,
    cfg: HapliNetConfig,
    *,
    split: str,
    verify_splits: bool = True,
) -> dict[str, torch.Tensor]:
    """Load pre-packed feature tensors for `split ∈ {train, val, test}`."""
    tbl = pq.read_table(parquet_path)
    rows = tbl.to_pylist()
    if verify_splits and rows and "cluster_id" in rows[0]:
        assert_no_leakage(rows)
    sub = [r for r in rows if r.get("split") == split]
    if not sub:
        raise ValueError(f"No rows found for split={split!r} in {parquet_path}")

    def _mat(col: str, dim: int) -> torch.Tensor:
        arr = np.zeros((len(sub), dim), dtype=np.float32)
        for i, r in enumerate(sub):
            v = r.get(col)
            if v is not None:
                v_arr = np.asarray(v, dtype=np.float32).ravel()
                arr[i, : min(dim, len(v_arr))] = v_arr[:dim]
        return torch.from_numpy(arr)

    def _vec(col: str, default: float = 0.0) -> torch.Tensor:
        return torch.tensor(
            [float(default if r.get(col) is None else r[col]) for r in sub],
            dtype=torch.float32,
        )

    def _mask(col: str) -> torch.Tensor:
        return torch.tensor([1.0 if r.get(col) is not None else 0.0 for r in sub], dtype=torch.float32)

    return {
        "plm_emb": _mat("plm_emb", cfg.d_plm),
        "struct_scalars": _mat("struct_scalars", cfg.d_struct_scalars),
        "borzoi_emb": _mat("borzoi_emb", cfg.d_borzoi),
        "reg_scalars": _mat("reg_scalars", cfg.d_reg_scalars),
        "unit_topo": _mat("unit_topo", cfg.d_unit_topo),
        "ddg_target": _vec("ddg_target"),
        "ddg_mask": _mask("ddg_target"),
        "dddg_target": _vec("dddg_target"),
        "dddg_mask": _mask("dddg_target"),
        "fitness_target": _vec("fitness_target"),
        "fitness_mask": _mask("fitness_target"),
        "path_target": _vec("path_target"),
        "path_mask": _mask("path_target"),
    }


def _evaluate_loader(
    model: HapliNet,
    loader: DataLoader,
    device: torch.device,
    use_bf16: bool,
) -> dict[str, float]:
    model.eval()
    losses: list[float] = []
    path_y: list[np.ndarray] = []
    path_p: list[np.ndarray] = []
    dddg_y: list[np.ndarray] = []
    dddg_p: list[np.ndarray] = []

    with torch.no_grad():
        for batch in loader:
            batch = {k: v.to(device, non_blocking=True) for k, v in batch.items()}
            with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16 and device.type == "cuda"):
                out = model(
                    batch["plm_emb"],
                    batch["struct_scalars"],
                    batch["borzoi_emb"],
                    batch["reg_scalars"],
                    batch["unit_topo"],
                )
                loss, _ = compute_multitask_loss(out, batch)
            losses.append(float(loss.item()))
            if batch["path_mask"].any():
                m = batch["path_mask"].bool()
                path_y.append(batch["path_target"][m].float().cpu().numpy())
                path_p.append(torch.sigmoid(out["pathogenicity_logit"][m]).float().cpu().numpy())
            if batch["dddg_mask"].any():
                m = batch["dddg_mask"].bool()
                dddg_y.append(batch["dddg_target"][m].float().cpu().numpy())
                dddg_p.append(out["dddg_pred"][m].float().cpu().numpy())

    metrics: dict[str, float] = {"val_loss": float(np.mean(losses)) if losses else 0.0}
    if path_y:
        yt = np.concatenate(path_y)
        yp = np.concatenate(path_p)
        if len(np.unique(yt)) >= 2:
            metrics["val_path_auroc"] = float(roc_auc_score(yt, yp))
    if dddg_y:
        yt = np.concatenate(dddg_y)
        yp = np.concatenate(dddg_p)
        if np.std(yt) > 1e-6 and np.std(yp) > 1e-6:
            metrics["val_dddg_pearson"] = float(np.corrcoef(yt, yp)[0, 1])
    return metrics


def train_haplinet(
    train_tensors: dict[str, torch.Tensor],
    val_tensors: dict[str, torch.Tensor],
    out_dir: Path,
    *,
    model_cfg: HapliNetConfig | None = None,
    train_cfg: TrainConfig | None = None,
    device_str: str = "",
) -> dict[str, Any]:
    """Train HapliNet with preemption-safe rolling in-place checkpointing (max 2 ckpt files)."""
    mcfg = model_cfg or HapliNetConfig()
    tcfg = train_cfg or TrainConfig()
    out_dir = Path(out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)

    torch.manual_seed(tcfg.seed)
    device = torch.device(device_str or ("cuda" if torch.cuda.is_available() else "cpu"))

    model = HapliNet(mcfg).to(device)
    optimizer = torch.optim.AdamW(model.parameters(), lr=tcfg.lr, weight_decay=tcfg.weight_decay)
    scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(optimizer, T_max=max(1, tcfg.epochs))

    latest_ckpt = out_dir / "checkpoint_latest.pt"
    best_ckpt = out_dir / "best_model.pt"
    start_epoch = 0
    best_val_loss = float("inf")
    history: list[dict[str, Any]] = []

    if latest_ckpt.exists():
        state = torch.load(latest_ckpt, map_location=device, weights_only=False)
        model.load_state_dict(state["model"])
        optimizer.load_state_dict(state["optimizer"])
        scheduler.load_state_dict(state["scheduler"])
        start_epoch = int(state["epoch"]) + 1
        best_val_loss = float(state.get("best_val_loss", float("inf")))
        history = list(state.get("history", []))
        logger.info("Resumed HapliNet training from epoch %d (best_val_loss=%.4f)", start_epoch, best_val_loss)

    preempted = {"flag": False}

    def _handle_preempt(signum: int, _frame: Any) -> None:
        logger.warning("Received signal %d — saving rolling checkpoint cleanly.", signum)
        preempted["flag"] = True

    prev_usr1 = signal.getsignal(signal.SIGUSR1)
    prev_term = signal.getsignal(signal.SIGTERM)
    signal.signal(signal.SIGUSR1, _handle_preempt)
    signal.signal(signal.SIGTERM, _handle_preempt)

    pin = device.type == "cuda"
    nw = tcfg.num_workers if pin else 0
    train_loader = DataLoader(
        InMemoryWholeUnitDataset(train_tensors),
        batch_size=tcfg.batch_size,
        shuffle=True,
        num_workers=nw,
        pin_memory=pin,
        persistent_workers=nw > 0,
    )
    val_loader = DataLoader(
        InMemoryWholeUnitDataset(val_tensors),
        batch_size=tcfg.batch_size,
        shuffle=False,
        num_workers=nw,
        pin_memory=pin,
        persistent_workers=nw > 0,
    )

    def _save_atomic(path: Path, payload: dict[str, Any]) -> None:
        tmp = path.with_suffix(".pt.tmp")
        torch.save(payload, tmp)
        tmp.replace(path)

    try:
        for epoch in range(start_epoch, tcfg.epochs):
            t0 = time.time()
            model.train()
            tr_losses: list[float] = []
            for batch in train_loader:
                batch = {k: v.to(device, non_blocking=True) for k, v in batch.items()}
                optimizer.zero_grad(set_to_none=True)
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=tcfg.use_bf16 and device.type == "cuda"):
                    out = model(
                        batch["plm_emb"],
                        batch["struct_scalars"],
                        batch["borzoi_emb"],
                        batch["reg_scalars"],
                        batch["unit_topo"],
                    )
                    loss, _ = compute_multitask_loss(out, batch)
                loss.backward()
                torch.nn.utils.clip_grad_norm_(model.parameters(), tcfg.grad_clip)
                optimizer.step()
                tr_losses.append(float(loss.item()))

            scheduler.step()
            val_metrics = _evaluate_loader(model, val_loader, device, tcfg.use_bf16)
            rec = {
                "epoch": epoch,
                "train_loss": float(np.mean(tr_losses)) if tr_losses else 0.0,
                **val_metrics,
                "elapsed_s": round(time.time() - t0, 2),
            }
            history.append(rec)

            # Always overwrite single rolling checkpoint in-place (1 inode!)
            ckpt_payload = {
                "epoch": epoch,
                "model_cfg": asdict(mcfg),
                "model": model.state_dict(),
                "optimizer": optimizer.state_dict(),
                "scheduler": scheduler.state_dict(),
                "best_val_loss": min(best_val_loss, val_metrics["val_loss"]),
                "history": history,
            }
            _save_atomic(latest_ckpt, ckpt_payload)

            if val_metrics["val_loss"] < best_val_loss:
                best_val_loss = val_metrics["val_loss"]
                _save_atomic(
                    best_ckpt,
                    {
                        "epoch": epoch,
                        "model_cfg": asdict(mcfg),
                        "model": model.state_dict(),
                        "val_metrics": val_metrics,
                    },
                )

            if preempted["flag"]:
                break
    finally:
        signal.signal(signal.SIGUSR1, prev_usr1)
        signal.signal(signal.SIGTERM, prev_term)

    (out_dir / "eval_history.json").write_text(json.dumps(history, indent=2))
    return {
        "best_val_loss": best_val_loss,
        "epochs_completed": len(history),
        "best_model": str(best_ckpt),
        "latest_checkpoint": str(latest_ckpt),
        "preempted": preempted["flag"],
    }


__all__ = [
    "InMemoryWholeUnitDataset",
    "TrainConfig",
    "load_split_tensors_from_parquet",
    "train_haplinet",
]
