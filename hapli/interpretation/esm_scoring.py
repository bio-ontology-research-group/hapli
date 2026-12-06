"""
ESM2 scoring primitives for the epistasis-residual computation.

Exposes two operations over protein sequences:

  * `per_position_log_probs(seq)` — return (len_seq,) numpy array where entry i
    is log p(seq[i] | seq_{≠i}), computed by feeding the unmasked sequence to
    the forward pass and reading the log-softmax at position i for the token
    that was actually there. This is the "wildtype-marginals" pseudo-
    log-likelihood per residue used by Meier 2021 (ESM-1v) and the subsequent
    ESM2 variant-effect literature.

  * `alt_log_probs(ref_seq, positions, alt_residues)` — for each (pos, alt)
    pair, return log p(alt | ref_seq_{≠pos}). Used to score a variant in a
    *reference* context (the additive baseline in the epistasis residual).

Results are cached on disk under $HAPLI_CACHE_DIR/esm (or ~/.cache/hapli/esm)
keyed by (model name, sha256(sequence)). The cache is fast to hit and tiny
(one .npy per sequence), so a population scan over haplotypes that share
most of their proteome is essentially free after the first pass.

Torch and fair-esm are *optional* dependencies (the `ml` extra). If they are
not importable, `ESM2Scorer` cannot be constructed and callers must handle
`EsmNotAvailable`.
"""

from __future__ import annotations

import hashlib
import logging
import os
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable, Sequence

import numpy as np


class EsmNotAvailable(ImportError):
    """Raised when the `ml` extra (torch + fair-esm) is not installed."""


def _default_cache_dir() -> Path:
    root = os.environ.get("HAPLI_CACHE_DIR") or str(Path.home() / ".cache" / "hapli")
    return Path(root) / "esm"


def _sha256(s: str) -> str:
    return hashlib.sha256(s.encode("ascii", errors="replace")).hexdigest()


@dataclass
class ESM2Scorer:
    """Per-position log-probability scorer backed by a fair-esm ESM2 model.

    Parameters
    ----------
    model_name : one of the fair-esm pretrained names. Defaults to the tiny
                 `esm2_t6_8M_UR50D` (7.5M params, ~30 MB checkpoint) which is
                 small enough to run unit tests on CPU. For real benchmarks
                 use `esm2_t33_650M_UR50D` or larger with GPU.
    device     : 'cpu' or 'cuda'. Defaults to cuda if available.
    cache_dir  : directory for per-sequence log-probability tensors.
    """

    model_name: str = "esm2_t6_8M_UR50D"
    device: str = ""                                  # auto-detected if empty
    cache_dir: Path = Path()                          # auto-defaulted if empty

    def __post_init__(self) -> None:
        self._logger = logging.getLogger(__name__)
        if not self.cache_dir or self.cache_dir == Path():
            self.cache_dir = _default_cache_dir()
        self.cache_dir.mkdir(parents=True, exist_ok=True)
        try:
            import torch
        except ImportError as exc:                    # pragma: no cover
            raise EsmNotAvailable(
                "`torch` is required for ESM2 scoring. Install the `ml` extra: "
                "`uv sync --extra ml` or `pip install hapli[ml]`."
            ) from exc
        try:
            import esm
        except ImportError as exc:                    # pragma: no cover
            raise EsmNotAvailable(
                "`fair-esm` is required. Install the `ml` extra."
            ) from exc

        self._torch = torch
        self._esm = esm

        if not self.device:
            self.device = "cuda" if torch.cuda.is_available() else "cpu"

        loader = getattr(esm.pretrained, self.model_name, None)
        if loader is None:
            raise ValueError(f"unknown ESM model {self.model_name!r}")
        model, alphabet = loader()
        model.eval()
        model = model.to(self.device)
        self._model = model
        self._alphabet = alphabet
        self._batch_converter = alphabet.get_batch_converter()
        self._logger.info(
            "ESM2 model %s loaded on %s (%.1f M params)",
            self.model_name, self.device,
            sum(p.numel() for p in model.parameters()) / 1e6,
        )

    # ─────────────────────────────────────────────────────────────────────
    # Internal helpers
    # ─────────────────────────────────────────────────────────────────────
    def _token_idx(self, aa: str) -> int:
        idx = self._alphabet.get_idx(aa)
        if idx == self._alphabet.unk_idx:
            raise ValueError(f"unknown residue {aa!r}")
        return idx

    def _cache_path(self, key: str, kind: str = "lp") -> Path:
        return self.cache_dir / f"{self.model_name}.{kind}.{key}.npy"

    # ─────────────────────────────────────────────────────────────────────
    # Public API
    # ─────────────────────────────────────────────────────────────────────
    def per_position_log_probs(self, seq: str) -> np.ndarray:
        """Return shape (len(seq),) of log p(seq[i] | seq) via a full-sequence
        forward pass. Results are cached by (model, sha256(seq)).
        """
        if not seq:
            return np.zeros(0, dtype=np.float32)

        cache_key = _sha256(seq)
        cache_path = self._cache_path(cache_key, "lp")
        if cache_path.exists():
            try:
                return np.load(cache_path)
            except Exception:                         # pragma: no cover
                pass

        lp = self._forward_log_probs(seq)[
            np.arange(len(seq)),
            [self._token_idx(aa) for aa in seq],
        ]
        np.save(cache_path, lp.astype(np.float32))
        return lp

    def pseudo_log_likelihood(self, seq: str) -> float:
        return float(self.per_position_log_probs(seq).sum())

    def alt_log_probs(
        self,
        seq: str,
        positions: Sequence[int],                     # 1-based positions in seq
        alts: Sequence[str],
    ) -> np.ndarray:
        """log p(alt_k | seq) for each (position, alt) pair, using the full
        (unmutated) sequence as context. One forward pass shared across all
        positions. Returns (len(positions),) log-probs.
        """
        if not positions:
            return np.zeros(0, dtype=np.float32)
        full = self._forward_log_probs(seq)
        out = np.zeros(len(positions), dtype=np.float32)
        for k, (pos, alt) in enumerate(zip(positions, alts)):
            out[k] = full[pos - 1, self._token_idx(alt)]
        return out

    def _forward_log_probs_batch(self, seqs: Sequence[str], mask_positions_1based: Sequence[int | None] | None = None) -> list[np.ndarray]:
        """Batched forward pass with optional per-sequence 1-based position masking and bf16 autocast."""
        torch = self._torch
        pairs = [(f"q{i}", s) for i, s in enumerate(seqs)]
        _, _, toks = self._batch_converter(pairs)
        if mask_positions_1based is not None:
            mask_idx = self._alphabet.mask_idx
            for i, pos in enumerate(mask_positions_1based):
                if pos is not None:
                    toks[i, pos] = mask_idx  # index 0 is BOS, so 1-based residue pos == token index pos!
        toks = toks.to(self.device)
        use_amp = str(self.device).startswith("cuda")
        with torch.no_grad():
            if use_amp:
                with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    out = self._model(toks, repr_layers=[], return_contacts=False)
            else:
                out = self._model(toks, repr_layers=[], return_contacts=False)
        logits = out["logits"].float()
        log_softmax = torch.log_softmax(logits, dim=-1).detach().cpu().numpy()
        return [log_softmax[i, 1 : 1 + len(s)] for i, s in enumerate(seqs)]

    def forward_log_probs_at_masked_sites(
        self,
        seqs: Sequence[str],
        mask_positions_1based: Sequence[int],
    ) -> np.ndarray:
        """Fast GPU-gathered masked log-probs: returns shape `(len(seqs), vocab_size)`
        at each sequence's masked 1-based position ONLY (avoids copying full `(B, L, V)` to CPU).
        """
        if not seqs:
            return np.zeros((0, 0), dtype=np.float32)
        torch = self._torch
        pairs = [(f"q{i}", s) for i, s in enumerate(seqs)]
        _, _, toks = self._batch_converter(pairs)
        mask_idx = self._alphabet.mask_idx
        for i, pos in enumerate(mask_positions_1based):
            toks[i, pos] = mask_idx  # token 0 is BOS, so 1-based residue == token index
        toks = toks.to(self.device, non_blocking=True)
        row_idx = torch.arange(len(seqs), device=self.device, dtype=torch.long)
        pos_idx = torch.tensor(mask_positions_1based, device=self.device, dtype=torch.long)
        use_amp = str(self.device).startswith("cuda")
        with torch.inference_mode():
            if use_amp:
                with torch.amp.autocast("cuda", dtype=torch.bfloat16):
                    out = self._model(toks, repr_layers=[], return_contacts=False)
            else:
                out = self._model(toks, repr_layers=[], return_contacts=False)
            site_logits = out["logits"][row_idx, pos_idx, :].float()
            site_lp = torch.log_softmax(site_logits, dim=-1)
        return site_lp.cpu().numpy()

    def masked_log_odds_at_sites(
        self,
        context_seq: str,
        positions_1based: Sequence[int],
        ref_aas: Sequence[str],
        alt_aas: Sequence[str],
        *,
        batch_size: int = 32,
    ) -> np.ndarray:
        """True masked-marginal log-odds: log p(alt_k | context_{!=pos_k}) - log p(ref_k | context_{!=pos_k}).

        Fixes the unmasked self-reconstruction bias of `per_position_log_probs`:
        each target site k is explicitly replaced with `<mask>` before running
        the batched forward pass.
        """
        n = len(positions_1based)
        if n == 0:
            return np.zeros(0, dtype=np.float32)
        out = np.zeros(n, dtype=np.float32)
        for start in range(0, n, batch_size):
            end = min(n, start + batch_size)
            pos_chunk = list(positions_1based[start:end])
            seqs_chunk = [context_seq] * len(pos_chunk)
            lps = self._forward_log_probs_batch(seqs_chunk, mask_positions_1based=pos_chunk)
            for j, lp_mat in enumerate(lps):
                idx = start + j
                p0 = positions_1based[idx] - 1
                out[idx] = float(
                    lp_mat[p0, self._token_idx(alt_aas[idx])]
                    - lp_mat[p0, self._token_idx(ref_aas[idx])]
                )
        return out

    # ─────────────────────────────────────────────────────────────────────
    # Core forward pass — returns (L, V) log-softmax over the vocabulary for
    # the L residues of `seq` (BOS/EOS trimmed).
    # ─────────────────────────────────────────────────────────────────────
    def _forward_log_probs(self, seq: str) -> np.ndarray:
        torch = self._torch
        _, _, toks = self._batch_converter([("query", seq)])
        toks = toks.to(self.device)
        with torch.no_grad():
            out = self._model(toks, repr_layers=[], return_contacts=False)
        logits = out["logits"][0]                    # (L+2, V) incl. BOS/EOS
        log_softmax = torch.log_softmax(logits, dim=-1)
        # Drop BOS (idx 0) and EOS (idx -1) rows.
        return log_softmax[1:-1].detach().cpu().numpy()


def sequences_differ_only_at(
    ref: str, hap: str, positions: Iterable[int]
) -> bool:
    """Sanity check: return True iff ref and hap agree at every position EXCEPT
    the (1-based) `positions`. Used by the epistasis module to verify that its
    additive/joint decomposition only touches substitution positions.
    """
    if len(ref) != len(hap):
        return False
    positions = set(positions)
    for i in range(1, len(ref) + 1):
        if i in positions:
            continue
        if ref[i - 1] != hap[i - 1]:
            return False
    return True
