"""
Option C Stage 2 — Multi-modal Sequence & 3D Structural Epistasis Scorers (ORIX GPU).

Provides unified, length-bucketed GPU scoring interfaces over deduplicated
`unique_alleles.lmdb` + `afdb_structures.lmdb` (zero per-sequence disk I/O):

  1. `MaskedESM2Scorer`  — fixed symmetric masked-marginal conditional epistasis
  2. `PoETScorer`        — autoregressive sequence-of-sequences exact log P(H)-log P(R)
                           (handles both multi-SNVs AND length-changing indels!)
  3. `ThermoMPNNDScorer` — explicit 3D double-mutant ΔΔG_AB & epistasis ΔΔΔG on AFDB PDBs
  4. `ProSSTScorer`      — quantized 3D structure-tokenized PLM (`AI4Protein/ProSST-2048`)
  5. `ESMMSRScorer`      — LoRA-adapted ESM3/ESMC dual-context multi-mutant stability ranker

Plus PDB Cβ 3D contact distance extraction directly from compressed PDB bytes
in `afdb_structures.lmdb` (never untarring 23,391 PDB files onto Lustre!).
"""

from __future__ import annotations

import gzip
import logging
import math
from dataclasses import dataclass
from pathlib import Path
from typing import Any, Protocol, Sequence

import numpy as np
import pyarrow as pa
import pyarrow.parquet as pq

from ..core.schema import StructuralEpistasisScore
from ..core.storage import LMDBBlobStore
from .epistasis import EpistasisInput, classify_epistasis, compute_symmetric_masked_epistasis

logger = logging.getLogger(__name__)


# ─────────────────────────────────────────────────────────────────────────────
# In-memory PDB Cβ coordinate extraction (reads straight from AFDB LMDB bytes!)
# ─────────────────────────────────────────────────────────────────────────────
def parse_pdb_cb_coords(pdb_bytes: bytes) -> dict[int, tuple[float, float, float]]:
    """Parse 1-based residue -> (x, y, z) for Cβ (or Cα for Gly) from raw/gzipped PDB bytes."""
    if pdb_bytes[:2] == b"\x1f\x8b":
        text = gzip.decompress(pdb_bytes).decode("utf-8", errors="replace")
    else:
        text = pdb_bytes.decode("utf-8", errors="replace")

    ca_fallback: dict[int, tuple[float, float, float]] = {}
    cb_coords: dict[int, tuple[float, float, float]] = {}

    for line in text.splitlines():
        if not line.startswith("ATOM  ") or len(line) < 54:
            continue
        atom = line[12:16].strip()
        if atom not in ("CB", "CA"):
            continue
        try:
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
        except ValueError:
            continue
        if atom == "CB":
            cb_coords[resseq] = (x, y, z)
        elif resseq not in ca_fallback:
            ca_fallback[resseq] = (x, y, z)

    for r, xyz in ca_fallback.items():
        if r not in cb_coords:
            cb_coords[r] = xyz
    return cb_coords


def min_pairwise_cb_distance(
    cb_coords: dict[int, tuple[float, float, float]],
    positions_1based: Sequence[int],
) -> float | None:
    """Minimum 3D Euclidean distance (Å) across all distinct pairs in `positions_1based`."""
    pts = [cb_coords[p] for p in positions_1based if p in cb_coords]
    if len(pts) < 2:
        return None
    best = float("inf")
    for i in range(len(pts)):
        x1, y1, z1 = pts[i]
        for j in range(i + 1, len(pts)):
            x2, y2, z2 = pts[j]
            d = math.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2 + (z1 - z2) ** 2)
            if d < best:
                best = d
    return round(best, 3) if best < float("inf") else None


# ─────────────────────────────────────────────────────────────────────────────
# Unified Scorer Protocol & Length-Bucketed GPU Batching
# ─────────────────────────────────────────────────────────────────────────────
@dataclass
class AlleleWorkItem:
    protein_sha256: str
    gene: str
    transcript: str
    ref_seq: str
    hap_seq: str
    positions_1based: list[int]
    uniprot_id: str | None = None
    haplotype: int = 1


class MultiMutantScorer(Protocol):
    model_name: str

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]: ...


def pack_length_buckets(
    items: Sequence[AlleleWorkItem],
    *,
    max_tokens_per_batch: int = 32_768,
    max_items_per_batch: int = 64,
) -> list[list[AlleleWorkItem]]:
    """Sort by protein length and pack fixed-token batches to hold >=75% GPU utilization on ORIX."""
    ordered = sorted(items, key=lambda x: max(len(x.ref_seq), len(x.hap_seq)))
    batches: list[list[AlleleWorkItem]] = []
    cur: list[AlleleWorkItem] = []
    cur_max_len = 0

    for item in ordered:
        seq_len = max(len(item.ref_seq), len(item.hap_seq), 1)
        new_max = max(cur_max_len, seq_len)
        if cur and (new_max * (len(cur) + 1) > max_tokens_per_batch or len(cur) >= max_items_per_batch):
            batches.append(cur)
            cur = [item]
            cur_max_len = seq_len
        else:
            cur.append(item)
            cur_max_len = new_max
    if cur:
        batches.append(cur)
    return batches


# ─────────────────────────────────────────────────────────────────────────────
# Concrete Scorer 1: Fixed Symmetric Masked ESM-2
# ─────────────────────────────────────────────────────────────────────────────
class MaskedESM2Scorer:
    """High-throughput batched symmetric masked-marginal epistasis scorer backed by ESM-2.

    Caches wild-type masked log-probs per `(ref_seq, pos_1based)` (turning ~650k WT passes
    into ~15k across 326k double mutants!) and packs all uncached WT + mutant-context masked
    queries into GPU-gathered `bf16` batches to sustain >=80% H200 GPU utilization.
    """

    def __init__(
        self,
        model_name: str = "esm2_t33_650M_UR50D",
        device: str = "",
        max_tokens_per_forward: int = 49_152,
    ) -> None:
        from .esm_scoring import ESM2Scorer
        self.model_name = f"masked_{model_name}"
        self._inner = ESM2Scorer(model_name=model_name, device=device)
        self.max_tokens_per_forward = max_tokens_per_forward
        self._wt_lp_cache: dict[tuple[str, int], np.ndarray] = {}
        self._cb_cache: dict[str, dict[int, tuple[float, float, float]]] = {}

    def _run_chunked_masked(
        self,
        queries: Sequence[tuple[str, int]],
    ) -> np.ndarray:
        if not queries:
            return np.zeros((0, 0), dtype=np.float32)
        out_chunks: list[np.ndarray] = []
        i = 0
        n = len(queries)
        while i < n:
            max_l = 1
            j = i
            while j < n:
                sl = max(len(queries[j][0]), 1)
                cand_max = max(max_l, sl)
                if j > i and (cand_max * (j - i + 1) > self.max_tokens_per_forward or (j - i) >= 512):
                    break
                max_l = cand_max
                j += 1
            seqs = [q[0] for q in queries[i:j]]
            poss = [q[1] for q in queries[i:j]]
            out_chunks.append(self._inner.forward_log_probs_at_masked_sites(seqs, poss))
            i = j
        return np.concatenate(out_chunks, axis=0)

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]:
        # 1. Identify valid equal-length multi-variant items vs trivial/indel items
        valid_indices: list[int] = []
        wt_missing: dict[tuple[str, int], None] = {}
        mut_queries: list[tuple[str, int]] = []
        mut_spans: list[tuple[int, int]] = []

        for idx, it in enumerate(items):
            if len(it.ref_seq) != len(it.hap_seq) or len(it.positions_1based) < 2:
                continue
            valid_indices.append(idx)
            start = len(mut_queries)
            for p in it.positions_1based:
                wk = (it.ref_seq, p)
                if wk not in self._wt_lp_cache:
                    wt_missing[wk] = None
                mut_queries.append((it.hap_seq, p))
            mut_spans.append((start, len(mut_queries)))

        # 2. Populate any uncached WT masked log-probs in large GPU batches
        if wt_missing:
            wt_keys = sorted(wt_missing.keys(), key=lambda kv: len(kv[0]))
            wt_lps = self._run_chunked_masked(wt_keys)
            for k_idx, wk in enumerate(wt_keys):
                self._wt_lp_cache[wk] = wt_lps[k_idx]

        # 3. Compute all mutant-context masked log-probs across the batch in large GPU chunks
        mut_lps = self._run_chunked_masked(mut_queries) if mut_queries else np.zeros((0, 0), dtype=np.float32)

        # 4. Assemble exact symmetric midpoint epistasis scores
        tok_idx = self._inner._token_idx
        valid_lookup = {idx: span for idx, span in zip(valid_indices, mut_spans)}
        results: list[StructuralEpistasisScore] = []
        for idx, it in enumerate(items):
            if idx not in valid_lookup:
                results.append(
                    StructuralEpistasisScore(
                        transcript=it.transcript,
                        haplotype=it.haplotype,
                        protein_sha256=it.protein_sha256,
                        model_name=self.model_name,
                        n_variants=len(it.positions_1based),
                        epistasis_class="none",
                    )
                )
                continue

            span_start, _ = valid_lookup[idx]
            s_add = 0.0
            s_mut_ctx = 0.0
            for k, p in enumerate(it.positions_1based):
                ref_i = tok_idx(it.ref_seq[p - 1])
                alt_i = tok_idx(it.hap_seq[p - 1])
                wt_lp = self._wt_lp_cache[(it.ref_seq, p)]
                mut_lp = mut_lps[span_start + k]
                s_add += float(wt_lp[alt_i] - wt_lp[ref_i])
                s_mut_ctx += float(mut_lp[alt_i] - mut_lp[ref_i])

            s_joint = 0.5 * (s_add + s_mut_ctx)
            residual = s_joint - s_add
            max_sep = max(it.positions_1based) - min(it.positions_1based)

            min_cb = None
            if afdb_store is not None and it.uniprot_id and len(it.positions_1based) >= 2:
                cb = self._cb_cache.get(it.uniprot_id)
                if cb is None:
                    pdb = afdb_store.get_bytes(it.uniprot_id)
                    cb = parse_pdb_cb_coords(pdb) if pdb else {}
                    self._cb_cache[it.uniprot_id] = cb
                if cb:
                    min_cb = min_pairwise_cb_distance(cb, it.positions_1based)

            results.append(
                StructuralEpistasisScore(
                    transcript=it.transcript,
                    haplotype=it.haplotype,
                    protein_sha256=it.protein_sha256,
                    model_name=self.model_name,
                    n_variants=len(it.positions_1based),
                    s_additive=round(s_add, 6),
                    s_joint=round(s_joint, 6),
                    residual=round(residual, 6),
                    min_cb_distance_angstrom=min_cb,
                    max_seq_separation=max_sep,
                    epistasis_class=classify_epistasis(s_add, s_joint, residual),
                )
            )
        return results


# ─────────────────────────────────────────────────────────────────────────────
# Concrete Scorer 2: ProSST-2048 (3D Quantized Structure + Disentangled Attn)
# ─────────────────────────────────────────────────────────────────────────────
class ProSSTScorer:
    """Structure-aware PLM (`AI4Protein/ProSST-2048`, NeurIPS 2024) via HuggingFace."""

    def __init__(
        self,
        model_id: str = "AI4Protein/ProSST-2048",
        device: str = "cuda",
        cache_dir: Path | None = None,
    ) -> None:
        import torch
        from transformers import AutoModelForMaskedLM, AutoTokenizer

        self.model_name = model_id.split("/")[-1]
        self.device = device
        self._torch = torch
        self._tokenizer = AutoTokenizer.from_pretrained(
            model_id, trust_remote_code=True, cache_dir=str(cache_dir) if cache_dir else None
        )
        self._model = AutoModelForMaskedLM.from_pretrained(
            model_id, trust_remote_code=True, cache_dir=str(cache_dir) if cache_dir else None
        ).to(device).eval()

    def _masked_log_odds_with_struct(
        self,
        seq: str,
        struct_tokens: list[int] | None,
        positions_1based: Sequence[int],
        ref_aas: Sequence[str],
        alt_aas: Sequence[str],
    ) -> np.ndarray:
        torch = self._torch
        tok = self._tokenizer
        n = len(positions_1based)
        out = np.zeros(n, dtype=np.float32)
        base_ids = tok(seq, return_tensors="pt")["input_ids"][0]  # [BOS, aa_1..aa_L, EOS]
        mask_id = tok.mask_token_id
        batch_ids = base_ids.unsqueeze(0).repeat(n, 1)
        for idx, p in enumerate(positions_1based):
            batch_ids[idx, p] = mask_id
        batch_ids = batch_ids.to(self.device)
        kwargs: dict[str, Any] = {"input_ids": batch_ids}
        if struct_tokens is not None and len(struct_tokens) == len(seq):
            ss = torch.tensor([1] + list(struct_tokens) + [2], dtype=torch.long, device=self.device)
            kwargs["ss_input_ids"] = ss.unsqueeze(0).repeat(n, 1)
        with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=self.device.startswith("cuda")):
            logits = self._model(**kwargs).logits.float()
        log_probs = torch.log_softmax(logits, dim=-1).cpu().numpy()
        for idx, p in enumerate(positions_1based):
            alt_id = tok.convert_tokens_to_ids(alt_aas[idx])
            ref_id = tok.convert_tokens_to_ids(ref_aas[idx])
            out[idx] = float(log_probs[idx, p, alt_id] - log_probs[idx, p, ref_id])
        return out

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
        struct_tokens_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]:
        results: list[StructuralEpistasisScore] = []
        for it in items:
            if len(it.ref_seq) != len(it.hap_seq) or len(it.positions_1based) < 2:
                results.append(
                    StructuralEpistasisScore(
                        transcript=it.transcript,
                        haplotype=it.haplotype,
                        protein_sha256=it.protein_sha256,
                        model_name=self.model_name,
                        n_variants=len(it.positions_1based),
                        epistasis_class="none",
                    )
                )
                continue
            stoks = struct_tokens_store.get_json(it.uniprot_id) if (struct_tokens_store and it.uniprot_id) else None
            ref_aas = [it.ref_seq[p - 1] for p in it.positions_1based]
            alt_aas = [it.hap_seq[p - 1] for p in it.positions_1based]
            d_ref = self._masked_log_odds_with_struct(it.ref_seq, stoks, it.positions_1based, ref_aas, alt_aas)
            d_hap = self._masked_log_odds_with_struct(it.hap_seq, stoks, it.positions_1based, ref_aas, alt_aas)
            s_add = float(np.sum(d_ref))
            s_joint = float(0.5 * np.sum(d_ref + d_hap))
            res = float(s_joint - s_add)
            cb_dist = None
            if afdb_store and it.uniprot_id:
                pdb = afdb_store.get_bytes(it.uniprot_id)
                if pdb:
                    cb_dist = min_pairwise_cb_distance(parse_pdb_cb_coords(pdb), it.positions_1based)
            results.append(
                StructuralEpistasisScore(
                    transcript=it.transcript,
                    haplotype=it.haplotype,
                    protein_sha256=it.protein_sha256,
                    model_name=self.model_name,
                    n_variants=len(it.positions_1based),
                    s_additive=s_add,
                    s_joint=s_joint,
                    residual=res,
                    min_cb_distance_angstrom=cb_dist,
                    max_seq_separation=max(it.positions_1based) - min(it.positions_1based),
                    epistasis_class=classify_epistasis(s_add, s_joint, res),
                )
            )
        return results


# ─────────────────────────────────────────────────────────────────────────────
# Concrete Scorer 3: ThermoMPNN-D (Explicit 3D Double-Mutant ΔΔG & ΔΔΔG)
# ─────────────────────────────────────────────────────────────────────────────
class ThermoMPNNDScorer:
    """Wrapper for `Kuhlman-Lab/ThermoMPNN-D` (Protein Science 2024/2025).

    Reads PDB bytes straight from `afdb_structures.lmdb` (staged into `/dev/shm`
    per protein and immediately unlinked) to compute single ΔΔG_A, ΔΔG_B,
    joint double-mutant ΔΔG_AB, and explicit 3D epistasis ΔΔΔG = ΔΔG_AB - (ΔΔG_A + ΔΔG_B).
    """

    def __init__(self, checkpoint_path: Path, device: str = "cuda") -> None:
        self.model_name = "thermompnn_d"
        self.checkpoint_path = Path(checkpoint_path)
        self.device = device
        # Lazy import of ThermoMPNN-D package installed in ORIX Pixi env
        try:
            import torch
            from thermompnn.model.v2_model import TransferModelv2  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ImportError(
                "ThermoMPNN-D not installed. Install Kuhlman-Lab/ThermoMPNN-D in the ORIX Pixi env."
            ) from exc
        self._torch = torch
        self._model = TransferModelv2.load_from_checkpoint(str(self.checkpoint_path)).to(device).eval()

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]:
        """Group items by `uniprot_id` so each PDB is parsed once per batch."""
        import tempfile
        from thermompnn.datasets.v2_datasets import alt_parse_PDB  # type: ignore

        by_prot: dict[str, list[AlleleWorkItem]] = {}
        for it in items:
            by_prot.setdefault(it.uniprot_id or "", []).append(it)

        results_map: dict[str, StructuralEpistasisScore] = {}
        for uid, group in by_prot.items():
            pdb_bytes = afdb_store.get_bytes(uid) if (afdb_store and uid) else None
            if not pdb_bytes:
                for it in group:
                    results_map[it.protein_sha256] = StructuralEpistasisScore(
                        transcript=it.transcript,
                        haplotype=it.haplotype,
                        protein_sha256=it.protein_sha256,
                        model_name=self.model_name,
                        n_variants=len(it.positions_1based),
                        epistasis_class="none",
                    )
                continue

            cb_coords = parse_pdb_cb_coords(pdb_bytes)
            raw_pdb = gzip.decompress(pdb_bytes) if pdb_bytes[:2] == b"\x1f\x8b" else pdb_bytes
            with tempfile.NamedTemporaryFile(suffix=".pdb", dir="/dev/shm" if Path("/dev/shm").exists() else None) as tf:
                tf.write(raw_pdb)
                tf.flush()
                parsed_pdb = alt_parse_PDB(tf.name, ["A"])

            for it in group:
                if len(it.ref_seq) != len(it.hap_seq) or len(it.positions_1based) != 2:
                    results_map[it.protein_sha256] = StructuralEpistasisScore(
                        transcript=it.transcript,
                        haplotype=it.haplotype,
                        protein_sha256=it.protein_sha256,
                        model_name=self.model_name,
                        n_variants=len(it.positions_1based),
                        min_cb_distance_angstrom=min_pairwise_cb_distance(cb_coords, it.positions_1based),
                        epistasis_class="none",
                    )
                    continue
                p1, p2 = it.positions_1based
                mut1 = f"{it.ref_seq[p1 - 1]}{p1}{it.hap_seq[p1 - 1]}"
                mut2 = f"{it.ref_seq[p2 - 1]}{p2}{it.hap_seq[p2 - 1]}"
                with self._torch.no_grad():
                    ddg_a = float(self._model.predict_single(parsed_pdb, mut1))
                    ddg_b = float(self._model.predict_single(parsed_pdb, mut2))
                    ddg_ab = float(self._model.predict_double(parsed_pdb, mut1, mut2))
                dddg = ddg_ab - (ddg_a + ddg_b)
                # Flip sign for fitness-convention residual: negative ΔΔG = stabilizing (positive fitness)
                s_add = -(ddg_a + ddg_b)
                s_joint = -ddg_ab
                res = -dddg
                results_map[it.protein_sha256] = StructuralEpistasisScore(
                    transcript=it.transcript,
                    haplotype=it.haplotype,
                    protein_sha256=it.protein_sha256,
                    model_name=self.model_name,
                    n_variants=2,
                    s_additive=s_add,
                    s_joint=s_joint,
                    residual=res,
                    ddg_a=ddg_a,
                    ddg_b=ddg_b,
                    ddg_ab=ddg_ab,
                    dddg_epistasis=dddg,
                    min_cb_distance_angstrom=min_pairwise_cb_distance(cb_coords, [p1, p2]),
                    max_seq_separation=abs(p2 - p1),
                    epistasis_class=classify_epistasis(s_add, s_joint, res, dddg_epistasis=dddg),
                )
        return [results_map[it.protein_sha256] for it in items]


# ─────────────────────────────────────────────────────────────────────────────
# Concrete Scorer 4: PoET (Autoregressive Exact Full-Sequence Log-Likelihood)
# ─────────────────────────────────────────────────────────────────────────────
class PoETScorer:
    """Wrapper for `OpenProteinAI/PoET` (exact autoregressive log P(H) - log P(R)).

    Unlike masked MLMs, PoET scores arbitrary multi-mutants AND length-changing
    indels / frameshift-rescue haplotypes under an exact joint probability.
    """

    def __init__(self, checkpoint_path: Path, device: str = "cuda") -> None:
        self.model_name = "poet"
        self.checkpoint_path = Path(checkpoint_path)
        self.device = device
        try:
            import torch
            from poet.models.poet import PoET  # type: ignore
            from poet.alphabets import Uniprot21  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ImportError(
                "PoET not installed. Install OpenProteinAI/PoET in the ORIX Pixi env."
            ) from exc
        self._torch = torch
        self._alphabet = Uniprot21()
        ckpt = torch.load(str(self.checkpoint_path), map_location=device)
        self._model = PoET(**ckpt["hyper_parameters"]).to(device).eval()
        self._model.load_state_dict(ckpt["state_dict"])

    def _seq_ll(self, seq: str) -> float:
        torch = self._torch
        arr = self._alphabet.encode(seq.encode("ascii"))
        x = torch.tensor(arr, dtype=torch.long, device=self.device).unsqueeze(0)
        with torch.no_grad(), torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=self.device.startswith("cuda")):
            logits = self._model(x).float()
            log_p = torch.log_softmax(logits[:, :-1, :], dim=-1)
            ll = log_p.gather(-1, x[:, 1:].unsqueeze(-1)).squeeze(-1).sum()
        return float(ll.item())

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]:
        out: list[StructuralEpistasisScore] = []
        ref_ll_cache: dict[str, float] = {}
        for it in items:
            ll_ref = ref_ll_cache.get(it.ref_seq)
            if ll_ref is None:
                ll_ref = self._seq_ll(it.ref_seq)
                ref_ll_cache[it.ref_seq] = ll_ref
            ll_hap = self._seq_ll(it.hap_seq)
            s_joint = ll_hap - ll_ref
            # Compute additive baseline for equal-length substitutions via single-mutant forward passes
            if len(it.ref_seq) == len(it.hap_seq) and len(it.positions_1based) >= 2:
                s_add = 0.0
                for p in it.positions_1based:
                    single = it.ref_seq[: p - 1] + it.hap_seq[p - 1] + it.ref_seq[p:]
                    s_add += self._seq_ll(single) - ll_ref
                res = s_joint - s_add
                epi_cls = classify_epistasis(s_add, s_joint, res)
                max_sep = max(it.positions_1based) - min(it.positions_1based)
            else:
                # Length-changing indel / frameshift-rescue haplotype: joint score directly!
                s_add = s_joint
                res = 0.0
                epi_cls = "additive"
                max_sep = None
            out.append(
                StructuralEpistasisScore(
                    transcript=it.transcript,
                    haplotype=it.haplotype,
                    protein_sha256=it.protein_sha256,
                    model_name=self.model_name,
                    n_variants=len(it.positions_1based),
                    s_additive=s_add,
                    s_joint=s_joint,
                    residual=res,
                    max_seq_separation=max_sep,
                    epistasis_class=epi_cls,
                )
            )
        return out


# ─────────────────────────────────────────────────────────────────────────────
# Concrete Scorer 5: ESM-MSR (2026 LoRA Fine-Tuned ESM3/ESMC Multi-Mutant Ranker)
# ─────────────────────────────────────────────────────────────────────────────
class ESMMSRScorer:
    """Wrapper for `SKTeamLab/esm-msr` (Reeves & Kalyaanamoorthy 2026) dual-context ranker."""

    def __init__(self, adapter_repo: str = "SKTeamLab/esm-msr", device: str = "cuda") -> None:
        self.model_name = "esm_msr"
        self.adapter_repo = adapter_repo
        self.device = device
        try:
            from esm_msr import ESMMSRModel  # type: ignore
        except ImportError as exc:  # pragma: no cover
            raise ImportError(
                "esm-msr not installed. Install SKTeamLab/esm-msr in the ORIX Pixi env."
            ) from exc
        self._model = ESMMSRModel.from_pretrained(adapter_repo).to(device).eval()

    def score_batch(
        self,
        items: Sequence[AlleleWorkItem],
        afdb_store: LMDBBlobStore | None = None,
    ) -> list[StructuralEpistasisScore]:
        out: list[StructuralEpistasisScore] = []
        for it in items:
            if len(it.ref_seq) != len(it.hap_seq) or len(it.positions_1based) < 2:
                out.append(
                    StructuralEpistasisScore(
                        transcript=it.transcript,
                        haplotype=it.haplotype,
                        protein_sha256=it.protein_sha256,
                        model_name=self.model_name,
                        n_variants=len(it.positions_1based),
                        epistasis_class="none",
                    )
                )
                continue
            muts = [f"{it.ref_seq[p - 1]}{p}{it.hap_seq[p - 1]}" for p in it.positions_1based]
            pred = self._model.score_multimutant(it.ref_seq, muts)
            s_add = float(pred["s_additive"])
            s_joint = float(pred["s_joint"])
            res = float(s_joint - s_add)
            out.append(
                StructuralEpistasisScore(
                    transcript=it.transcript,
                    haplotype=it.haplotype,
                    protein_sha256=it.protein_sha256,
                    model_name=self.model_name,
                    n_variants=len(muts),
                    s_additive=s_add,
                    s_joint=s_joint,
                    residual=res,
                    max_seq_separation=max(it.positions_1based) - min(it.positions_1based),
                    epistasis_class=classify_epistasis(s_add, s_joint, res),
                )
            )
        return out


# ─────────────────────────────────────────────────────────────────────────────
# Batch Parquet Driver for ORIX GPU Jobs
# ─────────────────────────────────────────────────────────────────────────────
def score_allele_lmdb_to_parquet(
    scorer: MultiMutantScorer,
    allele_lmdb: Path,
    out_parquet: Path,
    *,
    afdb_lmdb: Path | None = None,
    uniprot_map: dict[str, str] | None = None,
    max_tokens_per_batch: int = 32_768,
    max_items_per_batch: int = 256,
    limit_keys: set[str] | None = None,
) -> Path:
    """Score every unique multi-variant allele in `allele_lmdb` once -> single Parquet."""
    import time

    t_load = time.time()
    items: list[AlleleWorkItem] = []
    with LMDBBlobStore(allele_lmdb, readonly=True) as store:
        for key, rec in store.iter_json():
            if limit_keys is not None and key not in limit_keys:
                continue
            if not rec:
                continue
            ref_s = rec["ref_seq"].rstrip("*")
            hap_s = rec["hap_seq"].rstrip("*")
            pos = (
                [i + 1 for i, (a, b) in enumerate(zip(ref_s, hap_s)) if a != b]
                if len(ref_s) == len(hap_s)
                else []
            )
            items.append(
                AlleleWorkItem(
                    protein_sha256=key,
                    gene=rec["gene"],
                    transcript=rec["transcript"],
                    ref_seq=ref_s,
                    hap_seq=hap_s,
                    positions_1based=pos,
                    uniprot_id=(uniprot_map or {}).get(rec["gene"]),
                )
            )
    logger.info("Loaded %d unique alleles from %s in %.1fs", len(items), allele_lmdb, time.time() - t_load)

    afdb = LMDBBlobStore(afdb_lmdb, readonly=True) if afdb_lmdb else None
    all_rows: list[dict[str, Any]] = []
    batches = pack_length_buckets(
        items,
        max_tokens_per_batch=max_tokens_per_batch,
        max_items_per_batch=max_items_per_batch,
    )
    t0 = time.time()
    try:
        for b_idx, batch in enumerate(batches, 1):
            scores = scorer.score_batch(batch, afdb_store=afdb)
            for sc in scores:
                all_rows.append(sc.model_dump())
            if b_idx % 50 == 0 or b_idx == len(batches):
                dt = max(time.time() - t0, 1e-6)
                logger.info(
                    "[%s] batch %d/%d | scored %d/%d alleles (%.1f alleles/s)",
                    scorer.model_name, b_idx, len(batches), len(all_rows), len(items), len(all_rows) / dt,
                )
    finally:
        if afdb is not None:
            afdb.close()

    out_parquet = Path(out_parquet)
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    tmp_pq = out_parquet.with_suffix(".parquet.tmp")
    tbl = pa.Table.from_pylist(all_rows)
    pq.write_table(tbl, tmp_pq, compression="zstd")
    tmp_pq.replace(out_parquet)
    return out_parquet


__all__ = [
    "AlleleWorkItem",
    "ESMMSRScorer",
    "MaskedESM2Scorer",
    "MultiMutantScorer",
    "PoETScorer",
    "ProSSTScorer",
    "ThermoMPNNDScorer",
    "min_pairwise_cb_distance",
    "pack_length_buckets",
    "parse_pdb_cb_coords",
    "score_allele_lmdb_to_parquet",
]
