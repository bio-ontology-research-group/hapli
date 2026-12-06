"""
Diploid report assembly — the Phase 4 aggregator.

Collapses the per-gene Evidence bundle into a *two-number* summary that
deliberately refuses to commit to a single "diploid call". Downstream
clinical pipelines decide how to combine the two numbers with constraint
priors (pLI, haploinsufficiency, etc.) according to their own disease
model — a choice that belongs to the clinical pipeline, not to hapli.

Two numbers:

  hap1_score, hap2_score ∈ [0, 1]  — "function preservation" on each haplotype.
    1.0 : gene present, ORF intact, protein matches reference.
    0.0 : gene absent, or protein severely truncated at the N-terminus.
    intermediate values : length-preserving substitutions + late PTCs scale
                          linearly with alignment identity / stop-codon position.

The two-number output is complemented by:

  min_score, max_score   — convenience; trivial to recompute but saves consumers work.
  compound_het_lof       — both haplotypes independently called LoF (score below
                          `LOF_THRESHOLD`). Surfaces the autosomal-recessive
                          compound-het pattern even when the actual variants differ.
  constraints            — gnomAD / ClinGen priors for this gene (may be empty).

Decision rule helpers are exported so downstream code can apply its own
thresholds consistently:

  - score_haplotype(presence, protein_diff) → Optional[float]
  - is_lof(score, threshold)               → bool
"""

from __future__ import annotations

import logging
from typing import Optional

from ..core.schema import (
    ConstraintPriors,
    DiploidReport,
    EpistasisClass,
    GeneEvidence,
    PresenceCall,
    ProteinDiff,
    RegulatoryIntegrityScore,
    StructuralEpistasisScore,
    UnitCopy,
)

# Curated homomultimeric enzymes with established clinical in-trans intragenic
# complementation (Regime 5, e.g. Turner et al. 1997 PNAS for ASL homotetramer).
HOMOMULTIMER_COMPLEMENTATION_GENES: set[str] = {
    "ASL", "ASS1", "PAH", "PCCB", "G6PD", "GALT", "CPS1", "OTC", "MMUT", "CBS",
}


LOF_THRESHOLD: float = 0.5
"""Haplotypes with score ≤ this are treated as LoF for compound-het detection."""


# ─────────────────────────────────────────────────────────────────────────────
# Scoring
# ─────────────────────────────────────────────────────────────────────────────
def score_haplotype(
    presence: PresenceCall | None,
    protein_diffs: list[ProteinDiff] | None = None,
    *,
    nterm_ptc_fraction: float = 0.10,
) -> Optional[float]:
    """Return a [0, 1] "function preservation" score for a single haplotype.

    The formula is intentionally simple and transparent so clinical consumers
    can audit it:

      * presence=deleted                     → 0.0                 (gene gone)
      * presence=not_run / no diffs          → None                (undetermined)
      * any transcript has N-terminal PTC    → 0.0                 (LoF)
      * any transcript has mid-protein PTC   → identity * (ptc_pos / ref_len)
      * otherwise                            → min transcript identity across isoforms

    A haplotype with multiple transcripts takes the MIN identity — the gene
    is only as functional as its worst transcript (conservative).
    """
    if presence is None or presence.status == "not_run":
        return None
    if presence.status == "deleted":
        return 0.0
    if not protein_diffs:
        # Lifted with some QC signal but no protein diff: fall back to presence.
        if presence.status == "intact":
            return 1.0
        if presence.status == "duplicated":
            return 1.0
        if presence.status in ("low_identity", "partial", "uncertain"):
            # Conservative middle — presence is known, function is not.
            return presence.sequence_identity or 0.5
        return None

    # Restrict the score to the gene's *principal* transcript — the longest
    # ref_length-bearing isoform. A naïve MIN-across-all-isoforms is too
    # punitive: GENCODE annotates many minor / NMD-target / non-coding
    # transcripts per gene that are not the protein's canonical product, and
    # a single broken minor isoform should not classify the whole gene as LoF.
    # Selecting the longest reference protein is a reasonable proxy for the
    # canonical / MANE-Select isoform in the absence of explicit canonical
    # annotation in the GFF.
    coding = [d for d in protein_diffs if d.ref_length]
    if not coding:
        # No transcript has a reference CDS (all ref_length=0). Defer to
        # presence-only fallback.
        if presence.status == "intact":
            return 1.0
        if presence.status in ("low_identity", "partial", "uncertain"):
            return presence.sequence_identity or 0.5
        return None

    principal = max(coding, key=lambda d: d.ref_length)
    ref_len = principal.ref_length
    pts = principal.premature_stop_at
    if pts is not None:
        frac = pts / ref_len
        if frac <= nterm_ptc_fraction:
            protein_score = 0.0
        else:
            protein_score = principal.identity * frac
    else:
        protein_score = principal.identity

    # Cap by presence quality: Liftoff may report a degraded presence call
    # (low_identity, partial, uncertain) even when the protein extracted from
    # the lift happens to match reference — e.g. an inversion that Liftoff
    # mapped only over its unaffected flanks. In those cases the protein-only
    # score misses the structural signal. Take min(protein_score, presence_id)
    # so the structural disruption dampens the final call.
    if presence.status in ("low_identity", "partial"):
        cap = presence.sequence_identity
        if cap is not None:
            protein_score = min(protein_score, cap)
    return max(0.0, protein_score)


def is_lof(score: Optional[float], threshold: float = LOF_THRESHOLD) -> bool:
    """True iff the haplotype is called loss-of-function at the given threshold."""
    return score is not None and score <= threshold


# ─────────────────────────────────────────────────────────────────────────────
# Assembly
# ─────────────────────────────────────────────────────────────────────────────
def score_unit_copy(
    copy: UnitCopy,
    epistasis_scores: list[StructuralEpistasisScore] | None = None,
    regulatory_scores: list[RegulatoryIntegrityScore] | None = None,
    *,
    nterm_ptc_fraction: float = 0.10,
) -> tuple[float, EpistasisClass, bool]:
    """Compute effective functional preservation `F(c) = F_coding(c) * F_reg(c)` for one `UnitCopy`.

    Returns `(effective_score ∈ [0, 1], epistasis_class, position_effect_disrupted)`.
    """
    if copy.copy_type == "deleted":
        return 0.0, "none", False

    # Intronless processed retrocopy does NOT rescue unless regulatory check proves active expression
    reg_match = next(
        (r for r in (regulatory_scores or []) if r.copy_id == copy.copy_id or (copy.dna_1mb_key and r.dna_1mb_key == copy.dna_1mb_key)),
        None,
    )
    if copy.copy_type == "processed_retrocopy":
        if reg_match is not None and reg_match.regulatory_preserved and reg_match.expr_log2fc >= -0.5:
            f_reg = reg_match.regulatory_score
        else:
            return 0.0, "none", False
    elif reg_match is not None:
        f_reg = reg_match.regulatory_score
    else:
        f_reg = 1.0

    position_effect_disrupted = bool(
        reg_match is not None and not reg_match.regulatory_preserved and copy.orf_intact
    )

    # Coding integrity score
    if copy.copy_type == "broken_orf" and not copy.frameshift_restored:
        if copy.premature_stop_at is not None and copy.protein_length > 0:
            frac = copy.premature_stop_at / max(copy.protein_length, copy.premature_stop_at)
            f_coding = 0.0 if frac <= nterm_ptc_fraction else copy.sequence_identity * frac
        else:
            f_coding = 0.1
    elif copy.copy_type == "partial_copy":
        f_coding = min(copy.coverage, copy.sequence_identity) * 0.6
    else:
        f_coding = copy.sequence_identity

    # Apply non-additive epistasis override when >=2 substitutions scored structurally/jointly
    epi_cls: EpistasisClass = "none"
    epi_matches = [
        e for e in (epistasis_scores or [])
        if e.haplotype == copy.haplotype and (not copy.protein_sha256 or e.protein_sha256 == copy.protein_sha256 or e.transcript == copy.transcript)
    ]
    if epi_matches:
        # Prefer structural epistasis scorer (ThermoMPNN-D / ProSST / ESM-MSR) when present
        best_epi = max(epi_matches, key=lambda e: (e.dddg_epistasis is not None, abs(e.residual)))
        epi_cls = best_epi.epistasis_class
        if epi_cls == "cis_rescue":
            # Two individually pathogenic variants offset each other -> restore functional score
            f_coding = max(f_coding, 0.85)
        elif epi_cls == "cis_synergy":
            # Two individually benign variants jointly abolish function -> drop below LoF threshold
            f_coding = min(f_coding, 0.25)

    eff = max(0.0, min(1.0, f_coding * f_reg))
    return round(eff, 4), epi_cls, position_effect_disrupted


def detect_trans_complementation(
    gene: str,
    hap1_copies: list[UnitCopy],
    hap2_copies: list[UnitCopy],
    *,
    min_seq_separation: int = 30,
) -> bool:
    """Regime 5 check: flag candidate in-trans intragenic complementation in homomultimers.

    True iff `gene` is a known complementing homomultimer AND both haplotypes
    carry full-length intact-ORF missense alleles (no PTC/deletion) whose
    mutated residues are non-overlapping and separated along the sequence/interface
    (e.g., ASL D87G / Q286R, Turner et al. 1997).
    """
    if gene not in HOMOMULTIMER_COMPLEMENTATION_GENES:
        return False
    h1_miss = [c for c in hap1_copies if c.orf_intact and c.premature_stop_at is None and c.n_substitutions >= 1 and c.mutations_hgvs]
    h2_miss = [c for c in hap2_copies if c.orf_intact and c.premature_stop_at is None and c.n_substitutions >= 1 and c.mutations_hgvs]
    if not h1_miss or not h2_miss:
        return False

    def _positions(muts: list[str]) -> set[int]:
        out: set[int] = set()
        for m in muts:
            digits = "".join(ch for ch in m if ch.isdigit())
            if digits:
                out.add(int(digits))
        return out

    p1 = _positions(h1_miss[0].mutations_hgvs)
    p2 = _positions(h2_miss[0].mutations_hgvs)
    if not p1 or not p2 or (p1 & p2):
        return False
    return min(abs(a - b) for a in p1 for b in p2) >= min_seq_separation


def build_diploid_report(
    evidence: GeneEvidence,
    constraints: ConstraintPriors | None = None,
    *,
    lof_threshold: float = LOF_THRESHOLD,
    logger: logging.Logger | None = None,
) -> DiploidReport:
    """Collapse the per-gene Evidence into a DiploidReport.

    When `evidence.unit_inventory` is populated (Schema v3 / Option C), aggregates
    across ALL physical copies genome-wide on each haplotype, resolving:
      - Case 1: `relocation_rescued` (canonical deleted, intact relocated copy viable)
      - Case 2/3: `epistasis_class` (`cis_rescue` / `cis_synergy`)
      - Case 4: `compound_het_lof` (both haplotypes non-functional)
      - Case 5: `trans_complementation_candidate` (homomultimer trans-missense rescue)
      - Case 6: `copy_buffered` (canonical broken, tandem/dispersed copy intact)
      - Case 7: `position_effect_disrupted` (coding-intact copy fails 1-Mb regulatory check)

    When `evidence.unit_inventory` is empty, preserves exact Schema v2 behavior.
    """
    logger = logger or logging.getLogger(__name__)

    relocation_rescued = False
    copy_buffered = False
    position_effect_disrupted = False
    epistasis_class: EpistasisClass = "none"
    trans_comp = False

    if evidence.unit_inventory:
        hap_scores: dict[int, float | None] = {1: None, 2: None}
        copies_by_hap: dict[int, list[UnitCopy]] = {1: [], 2: []}
        for uc in evidence.unit_inventory:
            copies_by_hap.setdefault(uc.haplotype, []).append(uc)

        for hap_idx in (1, 2):
            h_copies = copies_by_hap.get(hap_idx, [])
            if not h_copies:
                continue
            scored_copies: list[tuple[UnitCopy, float, EpistasisClass, bool]] = []
            for uc in h_copies:
                sc, ecls, pe_dis = score_unit_copy(
                    uc, evidence.structural_epistasis, evidence.regulatory
                )
                scored_copies.append((uc, sc, ecls, pe_dis))
                if pe_dis:
                    position_effect_disrupted = True
                if ecls in ("cis_rescue", "cis_synergy"):
                    epistasis_class = ecls

            best_uc, best_sc, _, _ = max(scored_copies, key=lambda x: x[1])
            hap_scores[hap_idx] = best_sc

            # Case 1 relocation rescue: canonical locus absent/broken, best copy is relocated_intact & viable!
            canon_copies = [x for x in scored_copies if x[0].is_canonical_locus]
            canon_lost = (not canon_copies) or all(x[1] <= lof_threshold for x in canon_copies)
            if canon_lost and best_sc > lof_threshold:
                if best_uc.copy_type == "relocated_intact":
                    relocation_rescued = True
                elif best_uc.copy_type in ("tandem_dup", "dispersed_dup"):
                    copy_buffered = True

        hap1_score = hap_scores[1]
        hap2_score = hap_scores[2]
        trans_comp = detect_trans_complementation(
            evidence.gene, copies_by_hap.get(1, []), copies_by_hap.get(2, [])
        )
    else:
        diffs_by_hap: dict[int, list[ProteinDiff]] = {1: [], 2: []}
        for d in evidence.protein:
            diffs_by_hap.setdefault(d.haplotype, []).append(d)

        hap1_score = score_haplotype(evidence.presence.get("hap1"), diffs_by_hap.get(1))
        hap2_score = score_haplotype(evidence.presence.get("hap2"), diffs_by_hap.get(2))

    known = [s for s in (hap1_score, hap2_score) if s is not None]
    min_score = min(known) if known else None
    max_score = max(known) if known else None

    compound_het = (
        hap1_score is not None
        and hap2_score is not None
        and is_lof(hap1_score, lof_threshold)
        and is_lof(hap2_score, lof_threshold)
    )

    report = DiploidReport(
        hap1_score=hap1_score,
        hap2_score=hap2_score,
        min_score=min_score,
        max_score=max_score,
        compound_het_lof=compound_het,
        relocation_rescued=relocation_rescued,
        copy_buffered=copy_buffered,
        position_effect_disrupted=position_effect_disrupted,
        epistasis_class=epistasis_class,
        trans_complementation_candidate=trans_comp,
        constraints=constraints or ConstraintPriors(),
    )
    logger.info(
        "%s diploid: hap1=%s hap2=%s compound_het=%s reloc_rescued=%s epi=%s",
        evidence.gene or "<gene>",
        f"{hap1_score:.3f}" if hap1_score is not None else "na",
        f"{hap2_score:.3f}" if hap2_score is not None else "na",
        compound_het,
        relocation_rescued,
        epistasis_class,
    )
    return report


__all__ = [
    "HOMOMULTIMER_COMPLEMENTATION_GENES",
    "LOF_THRESHOLD",
    "build_diploid_report",
    "detect_trans_complementation",
    "is_lof",
    "score_haplotype",
    "score_unit_copy",
]
