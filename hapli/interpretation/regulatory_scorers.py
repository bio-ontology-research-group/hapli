"""
Option C Stage 2.3 — 1-Mb Cis-Regulatory Integrity Scorers (Case 1 vs. Case 7).

Separates a truly functional gene relocation (Case 1: intact coding unit +
preserved promoter/enhancer/TAD expression context) from a pathogenic position
effect (Case 7: intact coding unit severed from its enhancers/TAD boundary).

License enforcement (per approved plan):
  - `AlphaGenomeScorer` (`allow_for_training = False`): used strictly for
    zero-shot inference in Option C benchmarking; raises `PermissionError` if
    invoked to export training features for Option D (`HapliNet`).
  - `BorzoiScorer` (`allow_for_training = True`, Apache 2.0): used for BOTH
    Option C inference AND Option D (`HapliNet`) regulatory feature training!
"""

from __future__ import annotations

import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from ..core.schema import RegulatoryIntegrityScore
from ..core.storage import LMDBBlobStore

logger = logging.getLogger(__name__)


def dna_to_onehot(seq: str) -> np.ndarray:
    """Convert ACGTN DNA string to `(L, 4)` float32 one-hot tensor."""
    mapping = np.zeros((256, 4), dtype=np.float32)
    mapping[ord("A"), 0] = 1.0
    mapping[ord("C"), 1] = 1.0
    mapping[ord("G"), 2] = 1.0
    mapping[ord("T"), 3] = 1.0
    arr = np.frombuffer(seq.upper().encode("ascii", errors="replace"), dtype=np.uint8)
    return mapping[arr]


def compute_regulatory_preservation_score(
    expr_log2fc: float,
    splice_max_delta: float,
    contact_map_corr: float | None = None,
    *,
    expr_loss_log2fc_cutoff: float = -1.5,
    splice_disrupt_cutoff: float = 0.5,
    contact_corr_cutoff: float = 0.5,
) -> tuple[bool, bool, float]:
    """Combine expression, splicing, and 3D contact deltas into `(tad_broken, preserved, score∈[0,1])`.

    - `expr_log2fc <= -1.5` (~65% expression loss at the relocated/rearranged TSS)
      or `splice_max_delta >= 0.5` or `contact_map_corr < 0.5` flags position-effect disruption.
    """
    tad_broken = contact_map_corr is not None and contact_map_corr < contact_corr_cutoff
    # Smooth logistic-like preservation penalty in [0, 1]
    expr_factor = 1.0 if expr_log2fc >= -0.3 else math.exp(0.6 * (expr_log2fc + 0.3))
    splice_factor = max(0.0, 1.0 - max(0.0, splice_max_delta - 0.1) / 0.9)
    contact_factor = 1.0 if contact_map_corr is None else max(0.0, min(1.0, (contact_map_corr + 0.2) / 1.0))
    reg_score = float(max(0.0, min(1.0, expr_factor * splice_factor * (0.5 + 0.5 * contact_factor))))
    preserved = (
        expr_log2fc > expr_loss_log2fc_cutoff
        and splice_max_delta < splice_disrupt_cutoff
        and not (tad_broken and expr_log2fc < -0.75)
    )
    return tad_broken, preserved, round(reg_score, 4)


@dataclass
class RegulatoryWindowPair:
    gene: str
    haplotype: int
    copy_id: str
    ref_window_key: str
    hap_window_key: str


class AlphaGenomeScorer:
    """Zero-shot 1-Mb AlphaGenome scorer (`gtca/alphagenome_pytorch`). Option C inference ONLY."""

    allow_for_training: bool = False
    model_name: str = "alphagenome"

    def __init__(self, weights_path: Path, device: str = "cuda") -> None:
        try:
            import torch
            from alphagenome_pytorch import AlphaGenome  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ImportError(
                "alphagenome-pytorch not installed. Install in ORIX Pixi env for Option C inference."
            ) from exc
        self._torch = torch
        self.device = device
        self._model = AlphaGenome.from_pretrained(str(weights_path)).to(device).eval()

    def export_training_embeddings(self, *args: Any, **kwargs: Any) -> None:
        raise PermissionError(
            "AlphaGenome outputs are strictly restricted to Option C zero-shot inference "
            "and must NOT be exported to train Option D (HapliNet). Use BorzoiScorer (Apache 2.0)."
        )

    def _predict_tracks(self, dna_1mb: str) -> dict[str, np.ndarray]:
        torch = self._torch
        x = torch.from_numpy(dna_to_onehot(dna_1mb)).unsqueeze(0).to(self.device)
        with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=self.device.startswith("cuda")):
            preds = self._model.predict(x, organism_index=0)
        return {k: v.float().cpu().numpy()[0] for k, v in preds.items()}

    def score_pair(
        self,
        pair: RegulatoryWindowPair,
        ref_dna: str,
        hap_dna: str,
    ) -> RegulatoryIntegrityScore:
        ref_p = self._predict_tracks(ref_dna)
        hap_p = self._predict_tracks(hap_dna)

        # Center TSS expression window (middle 4 kb of 1-Mb prediction)
        ref_rna = ref_p.get("rna_seq", ref_p.get("cage"))
        hap_rna = hap_p.get("rna_seq", hap_p.get("cage"))
        if ref_rna is not None and hap_rna is not None:
            mid = ref_rna.shape[0] // 2
            span = max(1, ref_rna.shape[0] // 256)
            r_mean = float(np.mean(ref_rna[mid - span : mid + span])) + 1e-4
            h_mean = float(np.mean(hap_rna[mid - span : mid + span])) + 1e-4
            expr_log2fc = float(math.log2(h_mean / r_mean))
        else:
            expr_log2fc = 0.0

        ref_sp = ref_p.get("splice_sites")
        hap_sp = hap_p.get("splice_sites")
        splice_delta = float(np.max(np.abs(hap_sp - ref_sp))) if (ref_sp is not None and hap_sp is not None) else 0.0

        ref_cm = ref_p.get("contact_maps")
        hap_cm = hap_p.get("contact_maps")
        contact_corr: float | None = None
        if ref_cm is not None and hap_cm is not None:
            a, b = ref_cm.ravel(), hap_cm.ravel()
            if np.std(a) > 1e-6 and np.std(b) > 1e-6:
                contact_corr = float(np.corrcoef(a, b)[0, 1])

        tad_broken, preserved, reg_score = compute_regulatory_preservation_score(
            expr_log2fc, splice_delta, contact_corr
        )
        return RegulatoryIntegrityScore(
            gene=pair.gene,
            haplotype=pair.haplotype,
            copy_id=pair.copy_id,
            model_name=self.model_name,
            dna_1mb_key=pair.hap_window_key,
            expr_log2fc=round(expr_log2fc, 4),
            splice_max_delta=round(splice_delta, 4),
            contact_map_corr=round(contact_corr, 4) if contact_corr is not None else None,
            tad_boundary_broken=tad_broken,
            regulatory_preserved=preserved,
            regulatory_score=reg_score,
        )


class BorzoiScorer:
    """524-kb Borzoi scorer (Apache 2.0) — approved for BOTH Option C inference AND Option D training."""

    allow_for_training: bool = True
    model_name: str = "borzoi"
    window_bp: int = 524_288

    def __init__(self, model_name: str = "johahi/borzoi-replicate-0", device: str = "cuda") -> None:
        try:
            import torch
            from borzoi_pytorch import Borzoi  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ImportError(
                "borzoi-pytorch not installed. Install in ORIX Pixi env."
            ) from exc
        self._torch = torch
        self.device = device
        if not hasattr(Borzoi, "all_tied_weights_keys"):
            Borzoi.all_tied_weights_keys = {}
        self._model = Borzoi.from_pretrained(model_name).to(device).eval()
        # Recompute non-persistent relative positional encoding buffers (transformers >= 5 meta-init safety)
        try:
            from borzoi_pytorch.pytorch_borzoi_transformer import Attention, get_positional_embed  # type: ignore

            for mod in self._model.modules():
                if isinstance(mod, Attention) and hasattr(mod, "positions"):
                    pos = get_positional_embed(4096, mod.num_rel_pos_features, mod.positions.device)
                    mod.positions.copy_(pos.to(dtype=mod.positions.dtype))
        except Exception:
            pass

    def _center_crop(self, dna_1mb: str) -> str:
        n = len(dna_1mb)
        if n == self.window_bp:
            return dna_1mb
        if n > self.window_bp:
            off = (n - self.window_bp) // 2
            return dna_1mb[off : off + self.window_bp]
        pad = self.window_bp - n
        return ("N" * (pad // 2)) + dna_1mb + ("N" * (pad - pad // 2))

    def predict_tracks_and_embedding(self, dna_1mb: str) -> tuple[np.ndarray, np.ndarray]:
        """Return `(rna_tracks, pooled_trunk_embedding)` for Option C scoring & Option D training."""
        torch = self._torch
        seq = self._center_crop(dna_1mb)
        # Borzoi PyTorch expects (B, 4, L)
        x = torch.from_numpy(dna_to_onehot(seq).T).unsqueeze(0).to(self.device)
        with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=self.device.startswith("cuda")):
            emb = self._model.get_embs_after_crop(x)
            if hasattr(self._model, "final_joined_convs"):
                emb = self._model.final_joined_convs(emb)
            pred = self._model.human_head(emb.float())
            if hasattr(self._model, "final_softplus"):
                pred = self._model.final_softplus(pred)
        # Mean-pool center 16 bins of trunk embedding for compact Option D feature vector
        e_np = emb.float().cpu().numpy()[0]  # (C, bins)
        mid = e_np.shape[-1] // 2
        pooled = e_np[:, max(0, mid - 8) : mid + 8].mean(axis=-1)
        return pred.float().cpu().numpy()[0], pooled

    def score_pair(
        self,
        pair: RegulatoryWindowPair,
        ref_dna: str,
        hap_dna: str,
    ) -> tuple[RegulatoryIntegrityScore, np.ndarray]:
        ref_t, ref_emb = self.predict_tracks_and_embedding(ref_dna)
        hap_t, hap_emb = self.predict_tracks_and_embedding(hap_dna)

        mid = ref_t.shape[-1] // 2
        span = max(1, ref_t.shape[-1] // 64)
        r_mean = float(np.mean(ref_t[..., mid - span : mid + span])) + 1e-4
        h_mean = float(np.mean(hap_t[..., mid - span : mid + span])) + 1e-4
        expr_log2fc = float(math.log2(h_mean / r_mean))
        # Local coverage-profile shape delta as splice/exon-usage proxy
        r_prof = ref_t[..., mid - span : mid + span]
        h_prof = hap_t[..., mid - span : mid + span]
        r_norm = r_prof / (np.sum(r_prof) + 1e-6)
        h_norm = h_prof / (np.sum(h_prof) + 1e-6)
        splice_delta = float(np.clip(np.sum(np.abs(h_norm - r_norm)) * 0.5, 0.0, 1.0))

        tad_broken, preserved, reg_score = compute_regulatory_preservation_score(
            expr_log2fc, splice_delta, contact_map_corr=None
        )
        score = RegulatoryIntegrityScore(
            gene=pair.gene,
            haplotype=pair.haplotype,
            copy_id=pair.copy_id,
            model_name=self.model_name,
            dna_1mb_key=pair.hap_window_key,
            expr_log2fc=round(expr_log2fc, 4),
            splice_max_delta=round(splice_delta, 4),
            contact_map_corr=None,
            tad_boundary_broken=tad_broken,
            regulatory_preserved=preserved,
            regulatory_score=reg_score,
        )
        delta_emb = (hap_emb - ref_emb).astype(np.float32)
        return score, delta_emb


def score_regulatory_lmdb_to_parquet(
    scorer: AlphaGenomeScorer | BorzoiScorer,
    pairs: Sequence[RegulatoryWindowPair],
    reg_lmdb: Path,
    out_parquet: Path,
    *,
    out_embedding_lmdb: Path | None = None,
) -> Path:
    """Batch-score all relocated/SV regulatory window pairs -> compact Parquet."""
    if out_embedding_lmdb is not None and not scorer.allow_for_training:
        raise PermissionError(
            f"{scorer.model_name} cannot export training embeddings (license boundary)."
        )
    rows: list[dict[str, Any]] = []
    emb_store = LMDBBlobStore(out_embedding_lmdb) if out_embedding_lmdb else None
    try:
        with LMDBBlobStore(reg_lmdb, readonly=True) as store:
            for pair in pairs:
                r_b = store.get_bytes(pair.ref_window_key)
                h_b = store.get_bytes(pair.hap_window_key)
                if not r_b or not h_b:
                    continue
                r_dna, h_dna = r_b.decode("ascii"), h_b.decode("ascii")
                if isinstance(scorer, BorzoiScorer):
                    sc, emb = scorer.score_pair(pair, r_dna, h_dna)
                    if emb_store is not None:
                        emb_store.put_bytes(pair.hap_window_key, emb.tobytes())
                else:
                    sc = scorer.score_pair(pair, r_dna, h_dna)
                rows.append(sc.model_dump())
    finally:
        if emb_store is not None:
            emb_store.close()

    out_parquet = Path(out_parquet)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    pq.write_table(pa.Table.from_pylist(rows), out_parquet, compression="zstd")
    return out_parquet


__all__ = [
    "AlphaGenomeScorer",
    "BorzoiScorer",
    "RegulatoryWindowPair",
    "compute_regulatory_preservation_score",
    "dna_to_onehot",
    "score_regulatory_lmdb_to_parquet",
]
