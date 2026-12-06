"""
Option D — `HapliNet`: Interpretable Multimodal Whole-Unit Pathogenicity & Epistasis Model.

Fuses three biophysical streams into a clinically auditable decomposed prediction:
  1. **Protein & 3D Structural Epistasis Stream**:
     - Pooled PLM mutant-vs-ref delta embedding (from ProSST-2048 / ESM3 / ESM-2)
     - Pairwise 3D structural features (`s_additive`, `s_joint`, `residual`,
       `ddg_a`, `ddg_b`, `ddg_ab`, `dddg`, `min_cb_dist`, `max_seq_sep`, `n_variants`)
     - Explicitly outputs `coding_additive` + `coding_epistasis_delta` (L1-regularized
       so epistasis only activates when justified by structural/evolutionary signal!).
  2. **License-Clean Regulatory Stream (Borzoi Apache 2.0 ONLY)**:
     - Borzoi 1-Mb locus delta embedding + (`expr_log2fc`, `splice_max_delta`, `tad_broken`),
       strictly gated by `has_regulatory_shift ∈ {0, 1}`.
  3. **Whole-Genome Copy & Diploid Topology Stream**:
     - Encodes copy class (`native_intact`, `relocated_intact`, `processed_retrocopy`,
       `dispersed_dup`, `broken_orf`, `deleted`), `intron_retention_ratio`, `orf_intact`,
       `frameshift_restored`, `ptc_frac`, `n_viable_copies`, `gnomad_loeuf`,
       `clingen_hi`, `diploid_partner_score`, and `homomultimer_flag`.

Multi-task training heads:
  - `ddg_pred`           : double-mutant folding stability ΔΔG_AB (Tsuboyama / Domainome)
  - `dddg_pred`          : explicit epistasis ΔΔΔG (tail-weighted on strong rescue & synergy!)
  - `fitness_pred`       : multi-mutant functional fitness ranking (ProteinGym)
  - `pathogenicity_logit`: calibrated whole-unit pathogenicity (ClinVar / gnomAD / PharmVar / Redin / HPRC2)
"""

from __future__ import annotations

from dataclasses import dataclass

import torch
import torch.nn as nn
import torch.nn.functional as F


@dataclass
class HapliNetConfig:
    d_plm: int = 1280              # ProSST-2048 / ESM2-650M / ESM3 delta embedding dim
    d_struct_scalars: int = 10     # [s_add, s_joint, res, ddg_a, ddg_b, ddg_ab, dddg, cb_dist, seq_sep, n_vars]
    d_borzoi: int = 256            # projected Borzoi (Apache 2.0) trunk delta embedding dim
    d_reg_scalars: int = 4         # [expr_log2fc, splice_delta, tad_broken, has_reg_shift]
    d_unit_topo: int = 18          # copy_type one-hot (8) + 10 whole-genome/diploid scalars
    d_hidden: int = 256
    n_heads: int = 4
    dropout: float = 0.15
    additive_feature_indices: tuple[int, ...] | None = None
    strict_decomposition: bool = False


class _ResBlock(nn.Module):
    def __init__(self, d: int, dropout: float = 0.15) -> None:
        super().__init__()
        self.net = nn.Sequential(
            nn.LayerNorm(d),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d, d),
            nn.LayerNorm(d),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(d, d),
        )

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return x + self.net(x)


class HapliNet(nn.Module):
    """Cross-modal attention whole-unit pathogenicity and epistasis network."""

    def __init__(self, cfg: HapliNetConfig | None = None) -> None:
        super().__init__()
        self.cfg = cfg or HapliNetConfig()
        d = self.cfg.d_hidden
        self._add_idx = (
            list(self.cfg.additive_feature_indices)
            if self.cfg.additive_feature_indices is not None
            else None
        )
        d_add_in = len(self._add_idx) if self._add_idx is not None else self.cfg.d_struct_scalars

        # Stream 1a: Additive single-variant projection (strictly isolated to additive features when configured)
        self.additive_enc = nn.Sequential(
            nn.LayerNorm(d_add_in),
            nn.Linear(d_add_in, d // 2),
            nn.GELU(),
            nn.Linear(d // 2, 1),
        )

        # Stream 1b: Joint protein + 3D structural epistasis token
        self.protein_proj = nn.Sequential(
            nn.LayerNorm(self.cfg.d_plm + self.cfg.d_struct_scalars),
            nn.Linear(self.cfg.d_plm + self.cfg.d_struct_scalars, d),
            _ResBlock(d, self.cfg.dropout),
        )

        # Stream 2: License-clean Borzoi regulatory token (gated by has_reg_shift)
        self.reg_proj = nn.Sequential(
            nn.LayerNorm(self.cfg.d_borzoi + self.cfg.d_reg_scalars),
            nn.Linear(self.cfg.d_borzoi + self.cfg.d_reg_scalars, d),
            _ResBlock(d, self.cfg.dropout),
        )

        # Stream 3: Whole-genome copy / relocation / diploid topology token
        self.topo_proj = nn.Sequential(
            nn.LayerNorm(self.cfg.d_unit_topo),
            nn.Linear(self.cfg.d_unit_topo, d),
            _ResBlock(d, self.cfg.dropout),
        )

        # Learnable [UNIT] CLS token + 2-layer cross-modal self-attention over [CLS, PROT, REG, TOPO]
        self.cls_token = nn.Parameter(torch.zeros(1, 1, d))
        nn.init.normal_(self.cls_token, std=0.02)
        enc_layer = nn.TransformerEncoderLayer(
            d_model=d,
            nhead=self.cfg.n_heads,
            dim_feedforward=d * 2,
            dropout=self.cfg.dropout,
            activation="gelu",
            batch_first=True,
            norm_first=True,
        )
        self.fusion_transformer = nn.TransformerEncoder(
            enc_layer, num_layers=2, enable_nested_tensor=False
        )
        self.final_norm = nn.LayerNorm(d)

        # Decomposed interpretable heads
        self.head_epistasis_delta = nn.Sequential(nn.Linear(d, d // 2), nn.GELU(), nn.Linear(d // 2, 1))
        self.head_ddg = nn.Linear(d, 1)
        self.head_dddg = nn.Linear(d, 1)
        self.head_fitness = nn.Linear(d, 1)
        self.head_pathogenicity = nn.Sequential(nn.Linear(d + 2, d // 2), nn.GELU(), nn.Linear(d // 2, 1))

    def forward(
        self,
        plm_emb: torch.Tensor,          # (B, d_plm)
        struct_scalars: torch.Tensor,   # (B, d_struct_scalars)
        borzoi_emb: torch.Tensor,       # (B, d_borzoi)
        reg_scalars: torch.Tensor,      # (B, d_reg_scalars); last col is has_reg_shift in {0, 1}
        unit_topo: torch.Tensor,        # (B, d_unit_topo)
    ) -> dict[str, torch.Tensor]:
        B = plm_emb.shape[0]
        add_in = struct_scalars[:, self._add_idx] if self._add_idx is not None else struct_scalars
        coding_add = self.additive_enc(add_in).squeeze(-1)          # (B,)

        t_prot = self.protein_proj(torch.cat([plm_emb, struct_scalars], dim=-1))
        has_reg = reg_scalars[:, -1:].clamp(0.0, 1.0)               # (B, 1)
        t_reg = self.reg_proj(torch.cat([borzoi_emb, reg_scalars], dim=-1)) * has_reg
        t_topo = self.topo_proj(unit_topo)

        cls = self.cls_token.expand(B, -1, -1)
        tokens = torch.stack([t_prot, t_reg, t_topo], dim=1)        # (B, 3, d)
        seq = torch.cat([cls, tokens], dim=1)                       # (B, 4, d)
        fused = self.final_norm(self.fusion_transformer(seq)[:, 0, :])  # (B, d)

        epi_delta = self.head_epistasis_delta(fused).squeeze(-1)
        # Only allow non-zero epistasis delta when n_variants >= 2 (last col of struct_scalars)
        is_multi = (struct_scalars[:, -1] >= 2.0).to(fused.dtype)
        epi_delta = epi_delta * is_multi

        ddg_pred = self.head_ddg(fused).squeeze(-1)
        dddg_pred = self.head_dddg(fused).squeeze(-1) * is_multi
        if self.cfg.strict_decomposition:
            fitness_pred = coding_add + epi_delta
        else:
            fitness_pred = coding_add + epi_delta + 0.1 * self.head_fitness(fused).squeeze(-1)

        path_in = torch.cat([fused, coding_add.unsqueeze(-1), epi_delta.unsqueeze(-1)], dim=-1)
        path_logit = self.head_pathogenicity(path_in).squeeze(-1)

        return {
            "coding_additive": coding_add,
            "epistasis_delta": epi_delta,
            "ddg_pred": ddg_pred,
            "dddg_pred": dddg_pred,
            "fitness_pred": fitness_pred,
            "pathogenicity_logit": path_logit,
        }


def compute_multitask_loss(
    out: dict[str, torch.Tensor],
    batch: dict[str, torch.Tensor],
    *,
    w_ddg: float = 1.0,
    w_dddg: float = 2.0,
    w_fitness: float = 1.0,
    w_epi: float = 2.0,
    w_path: float = 1.5,
    w_epi_l1: float = 0.02,
    epistasis_tail_threshold: float = 1.0,
    epistasis_tail_weight: float = 3.0,
) -> tuple[torch.Tensor, dict[str, float]]:
    """Multi-task loss with tail-weighted epistasis + within-assay ranking + sparsity regularization."""
    total = torch.zeros((), device=out["pathogenicity_logit"].device, dtype=out["pathogenicity_logit"].dtype)
    logs: dict[str, float] = {}

    # 1. Folding stability ΔΔG_AB (masked where observed)
    if "ddg_mask" in batch and batch["ddg_mask"].any():
        m = batch["ddg_mask"].bool()
        l_ddg = F.huber_loss(out["ddg_pred"][m], batch["ddg_target"][m], delta=1.0)
        total = total + w_ddg * l_ddg
        logs["loss_ddg"] = float(l_ddg.detach().item())

    # 2. Explicit 3D epistasis ΔΔΔG with 3x upweighting on strong rescue/synergy tails!
    if "dddg_mask" in batch and batch["dddg_mask"].any():
        m = batch["dddg_mask"].bool()
        tgt = batch["dddg_target"][m]
        pred = out["dddg_pred"][m]
        weights = torch.where(
            tgt.abs() >= epistasis_tail_threshold,
            torch.full_like(tgt, epistasis_tail_weight),
            torch.ones_like(tgt),
        )
        per_ex = F.huber_loss(pred, tgt, delta=0.5, reduction="none")
        l_dddg = (per_ex * weights).mean()
        total = total + w_dddg * l_dddg
        logs["loss_dddg"] = float(l_dddg.detach().item())

    # 2b. Direct supervision on post-isotonic specific epistasis residual (orthogonal to Otwinowski global epistasis!)
    if "epi_mask" in batch and batch["epi_mask"].any():
        m = batch["epi_mask"].bool()
        tgt = batch["epi_target"][m]
        pred = out["epistasis_delta"][m]
        weights = torch.where(
            tgt.abs() >= epistasis_tail_threshold,
            torch.full_like(tgt, epistasis_tail_weight),
            torch.ones_like(tgt),
        )
        l_epi_huber = (F.huber_loss(pred, tgt, delta=0.5, reduction="none") * weights).mean()
        l_epi = l_epi_huber
        if "assay_idx" in batch and m.sum() >= 2:
            aid = batch["assay_idx"][m]
            same_a = aid.unsqueeze(1) == aid.unsqueeze(0)
            diff_t = tgt.unsqueeze(1) - tgt.unsqueeze(0)
            diff_p = pred.unsqueeze(1) - pred.unsqueeze(0)
            vp = (diff_t > 0.15) & same_a
            if vp.any():
                l_epi = l_epi + 0.5 * F.softplus(-diff_p[vp]).mean()
        total = total + w_epi * l_epi
        logs["loss_epi"] = float(l_epi.detach().item())

    # 3. Within-assay pairwise ranking loss on multi-mutant DMS fitness (ESM-MSR style!)
    if "fitness_mask" in batch and batch["fitness_mask"].sum() >= 2:
        m = batch["fitness_mask"].bool()
        fp = out["fitness_pred"][m]
        ft = batch["fitness_target"][m]
        diff_t = ft.unsqueeze(1) - ft.unsqueeze(0)
        diff_p = fp.unsqueeze(1) - fp.unsqueeze(0)
        valid_pairs = diff_t > 0.05
        if "assay_idx" in batch:
            aid = batch["assay_idx"][m]
            valid_pairs = valid_pairs & (aid.unsqueeze(1) == aid.unsqueeze(0))
        if valid_pairs.any():
            l_fit = F.softplus(-diff_p[valid_pairs]).mean()
            total = total + w_fitness * l_fit
            logs["loss_fitness"] = float(l_fit.detach().item())
        # Also supervise additive branch strictly against additive single-mutant targets if provided
        if "add_target" in batch and "add_mask" in batch and batch["add_mask"].any():
            am = batch["add_mask"].bool()
            l_add = F.huber_loss(out["coding_additive"][am], batch["add_target"][am], delta=1.0)
            total = total + 0.5 * l_add
            logs["loss_add"] = float(l_add.detach().item())

    # 4. Whole-unit pathogenicity classification (ClinVar / gnomAD / PharmVar / Redin / HPRC2)
    if "path_mask" in batch and batch["path_mask"].any():
        m = batch["path_mask"].bool()
        l_path = F.binary_cross_entropy_with_logits(
            out["pathogenicity_logit"][m], batch["path_target"][m].float()
        )
        total = total + w_path * l_path
        logs["loss_path"] = float(l_path.detach().item())

    # 5. Mild L1 sparsity on epistasis_delta so additive controls stay near zero
    l_reg = out["epistasis_delta"].abs().mean()
    total = total + w_epi_l1 * l_reg
    logs["loss_total"] = float(total.detach().item())
    return total, logs


__all__ = [
    "HapliNet",
    "HapliNetConfig",
    "compute_multitask_loss",
]
