"""Dual-Compartment Pareto Optimizer for Onconephrology Cytoprotective Screening."""

from __future__ import annotations

from typing import Any, Mapping, Sequence

import numpy as np
import pandas as pd

from cisprotect.evaluation.metrics import rank_list_to_signed_scores, signature_activity_score
from cisprotect.prompts.cellgemma_prompt import parse_residual_genes


def score_single_prediction(
    generated_text: str,
    compartment: str,
    signatures: Mapping[str, Sequence[str]],
    valid_genes: set[str] | None = None,
) -> dict[str, float]:
    """Compute biological axis scores from a single Stage 1 CellGemma generation."""
    up, down = parse_residual_genes(generated_text, valid_genes=valid_genes)
    gene_scores = rank_list_to_signed_scores(up, down)

    out: dict[str, float] = {
        "n_up_tokens": float(len(up)),
        "n_down_tokens": float(len(down)),
    }
    if compartment in {"kidney_pt", "kidney_organoid"}:
        out["pt_injury_score"] = signature_activity_score(gene_scores, signatures["pt_cisplatin_injury_up"])
        out["pt_identity_score"] = signature_activity_score(gene_scores, signatures["pt_healthy_identity_up"])
        uptake = signature_activity_score(
            gene_scores, signatures["pt_cisplatin_uptake_transporters"]["uptake_reduce"]
        )
        efflux = signature_activity_score(
            gene_scores, signatures["pt_cisplatin_uptake_transporters"]["efflux_increase"]
        )
        # Positive = less uptake (OCT2/CTR1 down) + more efflux (MATE1/MRP2 up)
        out["pt_transporter_protection"] = efflux - uptake
    elif compartment == "kidney_bystander":
        out["bystander_toxicity_score"] = signature_activity_score(
            gene_scores, signatures["bystander_nephron_toxicity_up"]
        )
    elif compartment == "tumor":
        kill_up = signature_activity_score(gene_scores, signatures["tumor_cisplatin_killing_up"])
        prolif_down = -signature_activity_score(gene_scores, signatures["tumor_proliferation_survival_down"])
        out["tumor_killing_score"] = 0.6 * kill_up + 0.4 * prolif_down
    return out


def compute_pareto_frontier(
    df: pd.DataFrame,
    x_col: str = "composite_kidney_protection",
    y_col: str = "tumor_killing_retention",
) -> pd.Series:
    """Return boolean mask identifying non-dominated Pareto-optimal points maximizing (x_col, y_col)."""
    vals = df[[x_col, y_col]].to_numpy(dtype=np.float64)
    n = len(vals)
    is_pareto = np.ones(n, dtype=bool)
    for i in range(n):
        if not np.all(np.isfinite(vals[i])):
            is_pareto[i] = False
            continue
        # Point j dominates i if j >= i on both axes and strictly > on at least one
        dominates = (
            (vals[:, 0] >= vals[i, 0])
            & (vals[:, 1] >= vals[i, 1])
            & ((vals[:, 0] > vals[i, 0]) | (vals[:, 1] > vals[i, 1]))
        )
        if np.any(dominates):
            is_pareto[i] = False
    return pd.Series(is_pareto, index=df.index, name="is_pareto_optimal")


def rank_dual_compartment_candidates(
    predictions_df: pd.DataFrame,
    signatures: Mapping[str, Any],
    pareto_weights: Mapping[str, float],
) -> pd.DataFrame:
    """Aggregate Stage 1 predictions into Dual-Compartment Pareto rankings.

    Expects `predictions_df` with columns:
      ['candidate_drug', 'condition', 'compartment', 'profile_id', 'generated_text']
    where `condition` is either 'cisplatin_alone' (anchor) or 'cisplatin_plus_drug'.
    """
    scored_rows: list[dict[str, Any]] = []
    for row in predictions_df.itertuples(index=False):
        scores = score_single_prediction(
            generated_text=str(row.generated_text),
            compartment=str(row.compartment),
            signatures=signatures,
        )
        scored_rows.append(
            {
                "candidate_drug": str(row.candidate_drug),
                "condition": str(row.condition),
                "compartment": str(row.compartment),
                "profile_id": str(row.profile_id),
                **scores,
            }
        )

    scored_df = pd.DataFrame(scored_rows)
    if scored_df.empty:
        return scored_df

    # Compute cisplatin-alone anchor per (compartment, profile_id)
    anchors = (
        scored_df[scored_df["condition"] == "cisplatin_alone"]
        .groupby(["compartment", "profile_id"], as_index=False)
        .mean(numeric_only=True)
    )
    anchor_lookup = {
        (r.compartment, r.profile_id): r for r in anchors.itertuples(index=False)
    }

    combos = scored_df[scored_df["condition"] == "cisplatin_plus_drug"].copy()
    if combos.empty:
        return pd.DataFrame()

    # Compute delta relative to paired cisplatin-alone baseline on the same profile
    def _delta(row: pd.Series, col: str, default: float = 0.0) -> float:
        anc = anchor_lookup.get((row["compartment"], row["profile_id"]))
        val = row.get(col, np.nan)
        if pd.isna(val):
            return np.nan
        anc_val = getattr(anc, col, default) if anc is not None else default
        if pd.isna(anc_val):
            anc_val = default
        return float(val - anc_val)

    combos["injury_suppression_delta"] = combos.apply(
        lambda r: -_delta(r, "pt_injury_score"), axis=1
    )
    combos["identity_preservation_delta"] = combos.apply(
        lambda r: _delta(r, "pt_identity_score"), axis=1
    )
    combos["bystander_safety_delta"] = combos.apply(
        lambda r: -_delta(r, "bystander_toxicity_score"), axis=1
    )
    combos["tumor_killing_retention"] = combos.apply(
        lambda r: _delta(r, "tumor_killing_score"), axis=1
    )

    kidney_agg = (
        combos[combos["compartment"].isin(["kidney_pt", "kidney_organoid"])]
        .groupby("candidate_drug", as_index=False)
        .agg(
            kidney_injury_suppression=("injury_suppression_delta", "mean"),
            kidney_identity_preservation=("identity_preservation_delta", "mean"),
            pt_transporter_protection=("pt_transporter_protection", "mean"),
            n_kidney_runs=("profile_id", "count"),
        )
    )

    bystander_agg = (
        combos[combos["compartment"] == "kidney_bystander"]
        .groupby("candidate_drug", as_index=False)
        .agg(bystander_nephron_safety=("bystander_safety_delta", "mean"))
    )

    tumor_agg = (
        combos[combos["compartment"] == "tumor"]
        .groupby("candidate_drug", as_index=False)
        .agg(
            tumor_killing_retention=("tumor_killing_retention", "mean"),
            n_tumor_runs=("profile_id", "count"),
        )
    )

    merged = kidney_agg.merge(tumor_agg, on="candidate_drug", how="outer")
    if not bystander_agg.empty:
        merged = merged.merge(bystander_agg, on="candidate_drug", how="left")
    else:
        merged["bystander_nephron_safety"] = 0.0
    merged["bystander_nephron_safety"] = merged["bystander_nephron_safety"].fillna(0.0)

    w_inj = float(pareto_weights.get("kidney_injury_suppression", 0.45))
    w_id = float(pareto_weights.get("kidney_identity_preservation", 0.35))
    w_safe = float(pareto_weights.get("bystander_nephron_safety", 0.20))
    max_antag = float(pareto_weights.get("max_tumor_antagonism_tolerance", 0.05))

    merged["composite_kidney_protection"] = (
        w_inj * merged["kidney_injury_suppression"].fillna(0.0)
        + w_id * merged["kidney_identity_preservation"].fillna(0.0)
        + w_safe * merged["bystander_nephron_safety"].fillna(0.0)
    )

    merged["passes_oncology_safety"] = (
        merged["tumor_killing_retention"].fillna(-999.0) >= -max_antag
    )
    merged["is_pareto_optimal"] = compute_pareto_frontier(
        merged,
        x_col="composite_kidney_protection",
        y_col="tumor_killing_retention",
    )

    return merged.sort_values(
        by=["passes_oncology_safety", "is_pareto_optimal", "composite_kidney_protection"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
