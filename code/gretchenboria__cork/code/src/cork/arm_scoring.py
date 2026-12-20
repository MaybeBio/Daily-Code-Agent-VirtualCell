"""Four-arm §8.2/§8.3 separation index and §5.3/§5.4 response-divergence evaluator.

Enforces frozen pre-registration parameters (`configs/preregistration.yaml`) and §12
identifier discipline (`ifn_score`, `humoral_score`, `apc_score`, `inflammasome_score`,
`separation_index_*`, never single-letter or transposed abbreviations).
"""
from __future__ import annotations

import math
from typing import Mapping, Sequence

from cork import MANDATORY_DISCLAIMER_BANNER
from cork.contracts import DecodedExpression, SeparationEvaluation
from cork.prereg import FrozenPreregistration


def _panel_mean_lfc(
    gene_to_lfc: Mapping[str, float],
    panel_genes: Sequence[str],
) -> tuple[float, dict[str, float]]:
    per_gene: dict[str, float] = {}
    for sym in panel_genes:
        if sym not in gene_to_lfc:
            raise KeyError(f"Pre-registered panel gene {sym!r} missing from decoded vocabulary")
        per_gene[sym] = float(gene_to_lfc[sym])
    return sum(per_gene.values()) / len(panel_genes), per_gene


def compute_arm_tau_floors(
    prereg: FrozenPreregistration,
    *,
    peak_in_dist_ifn: float,
    peak_in_dist_humoral: float,
    peak_in_dist_apc: float,
) -> tuple[float, float, float]:
    """Compute frozen per-arm preserve floor tau_a = max(tau_min_lfc, tau_fraction * peak_a)."""
    f = prereg.tau_fraction
    floor = prereg.tau_min_lfc
    return (
        max(floor, f * peak_in_dist_ifn),
        max(floor, f * peak_in_dist_humoral),
        max(floor, f * peak_in_dist_apc),
    )


def evaluate_separation(
    decoded: DecodedExpression,
    prereg: FrozenPreregistration,
    *,
    peak_in_dist_ifn: float = 0.60,
    peak_in_dist_humoral: float = 0.40,
    peak_in_dist_apc: float = 0.50,
) -> SeparationEvaluation:
    """Compute all three §8.3 separation indices and verify frozen tau constraints."""
    gene_to_lfc = {g: lfc for g, lfc in zip(decoded.genes, decoded.predicted_lfc)}
    ifn_val, ifn_genes = _panel_mean_lfc(gene_to_lfc, prereg.preserve_a_genes)
    hum_val, hum_genes = _panel_mean_lfc(gene_to_lfc, prereg.preserve_b_genes)
    apc_val, apc_genes = _panel_mean_lfc(gene_to_lfc, prereg.preserve_c_genes)
    inflam_val, inflam_genes = _panel_mean_lfc(gene_to_lfc, prereg.oppose_genes)

    sep_cell = ifn_val - inflam_val
    sep_hum = hum_val - inflam_val
    sep_apc = apc_val - inflam_val

    tau_cell, tau_hum, tau_apc = compute_arm_tau_floors(
        prereg,
        peak_in_dist_ifn=peak_in_dist_ifn,
        peak_in_dist_humoral=peak_in_dist_humoral,
        peak_in_dist_apc=peak_in_dist_apc,
    )

    return SeparationEvaluation(
        ifn_score=ifn_val,
        humoral_score=hum_val,
        apc_score=apc_val,
        inflammasome_score=inflam_val,
        separation_index_cellular=sep_cell,
        separation_index_humoral=sep_hum,
        separation_index_apc=sep_apc,
        tau_cellular=tau_cell,
        tau_humoral=tau_hum,
        tau_apc=tau_apc,
        passes_tau_cellular=ifn_val >= tau_cell,
        passes_tau_humoral=hum_val >= tau_hum,
        passes_tau_apc=apc_val >= tau_apc,
        per_panel_gene_lfcs={
            "preserve_a_cellular": ifn_genes,
            "preserve_b_humoral": hum_genes,
            "preserve_c_apc": apc_genes,
            "oppose_reactogenic": inflam_genes,
        },
        confound_banner=prereg.confound_banner,
        disclaimer_banner=MANDATORY_DISCLAIMER_BANNER,
    )


def compute_response_divergence(
    *,
    genotype_provoked_expr: Sequence[float],
    genotype_unprovoked_expr: Sequence[float],
    reference_provoked_expr: Sequence[float],
    reference_unprovoked_expr: Sequence[float],
) -> float:
    """Compute §5.3 difference-of-differences L2/RMS divergence D(g, p, c).

    R(g, p, c) = expr(g + p, c) - expr(g, c)
    D(g, p, c) = RMS( R(g, p, c) - R(reference, p, c) )
    Blind to constitutive genotype offsets (where R(g) == R(ref)) and sensitive to
    exposure-conditional response divergence.
    """
    n = len(reference_unprovoked_expr)
    if (
        len(genotype_provoked_expr) != n
        or len(genotype_unprovoked_expr) != n
        or len(reference_provoked_expr) != n
        or n == 0
    ):
        raise ValueError("Expression vectors must be non-empty and equal length")
    sq_sum = 0.0
    for gp, gu, rp, ru in zip(
        genotype_provoked_expr,
        genotype_unprovoked_expr,
        reference_provoked_expr,
        reference_unprovoked_expr,
    ):
        r_geno = float(gp) - float(gu)
        r_ref = float(rp) - float(ru)
        diff = r_geno - r_ref
        sq_sum += diff * diff
    return math.sqrt(sq_sum / n)


def compute_specificity_adjusted_divergence(
    divergence_target: float,
    divergence_orthogonal: float,
    *,
    noise_floor_95th: float,
) -> dict[str, float | bool]:
    """Compute §5.4 Control 1 + Control 3 specificity-adjusted statistic."""
    adjusted = float(divergence_target) - float(divergence_orthogonal)
    exceeds_floor = float(divergence_target) > float(noise_floor_95th)
    return {
        "divergence_target": float(divergence_target),
        "divergence_orthogonal": float(divergence_orthogonal),
        "noise_floor_95th": float(noise_floor_95th),
        "specificity_adjusted_divergence": adjusted,
        "exceeds_m4b_noise_floor": exceeds_floor,
        "is_specific_conditional_hit": exceeds_floor and adjusted > 0.0,
    }
