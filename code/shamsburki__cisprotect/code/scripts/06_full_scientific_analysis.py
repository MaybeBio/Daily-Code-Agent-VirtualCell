#!/usr/bin/env python3
"""Step 6 (Local Mac): Deep mechanistic audit & multi-layer triangulation (CellGemma + GSE145085 + FAERS)."""

from __future__ import annotations

import collections
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

from cisprotect.config import load_config, resolve_path
from cisprotect.evaluation.metrics import rank_list_to_signed_scores
from cisprotect.evaluation.pareto import rank_dual_compartment_candidates
from cisprotect.prompts.cellgemma_prompt import parse_residual_genes


def jaccard(a: set[str], b: set[str]) -> float:
    if not a and not b:
        return 1.0
    return len(a & b) / max(len(a | b), 1)


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    pred_dir = resolve_path(cfg, "predictions_dir")
    res_dir = resolve_path(cfg, "results_dir")

    mean_deltas = json.loads((proc_dir / "tahoe_mean_deltas.json").read_text(encoding="utf-8"))
    deg_df = pd.read_csv(proc_dir / "gse145085_cisplatin_deg.csv").set_index("gene")
    panel_df = pd.read_csv(proc_dir / "curated_onconephrology_panel.csv")
    faers_df = pd.read_csv(res_dir / "faers_curated_27_panel.csv")

    p2_path = pred_dir / "phase2_curated_onconephrology_preds.jsonl"
    p2_rows = [json.loads(line) for line in p2_path.open("r", encoding="utf-8") if line.strip()]
    p2_df = pd.DataFrame(p2_rows)

    print("=" * 80)
    print("DIAGNOSTIC 1: tahoe_mean_deltas.json vs GSE145085 for Canonical Markers")
    print("=" * 80)
    canonical = [
        "CDKN1A", "MDM2", "GDF15", "BAX", "BBC3", "PMAIP1", "GADD45A", "BTG2",
        "HAVCR1", "LCN2", "SPP1", "MMP7", "VCAM1", "HNF4A", "LRP2", "PPARA",
        "MKI67", "TOP2A", "CDK1", "MYC",
    ]
    diag_rows = []
    for g in canonical:
        diag_rows.append(
            {
                "gene": g,
                "tahoe_mean_delta": round(float(mean_deltas.get(g, np.nan)), 4) if g in mean_deltas else np.nan,
                "gse145085_true_delta": round(float(deg_df.loc[g, "delta_log1p"]), 3) if g in deg_df.index else np.nan,
            }
        )
    print(pd.DataFrame(diag_rows).to_string(index=False))

    print("\n" + "=" * 80)
    print("DIAGNOSTIC 2: Cisplatin-Alone & Combinatorial Output Volume — Kidney (OOD) vs Tumor (ID)")
    print("=" * 80)
    for comp, grp in p2_df.groupby("compartment"):
        anc = grp[grp["condition"] == "cisplatin_alone"]
        cmb = grp[grp["condition"] == "cisplatin_plus_drug"]
        print(
            f"Compartment={comp:<16} | anchor n={len(anc)} median_genes={np.median(anc['n_up']+anc['n_down']):.0f} "
            f"| combo n={len(cmb)} median_genes={np.median(cmb['n_up']+cmb['n_down']):.0f} "
            f"(min={int((cmb['n_up']+cmb['n_down']).min())}, max={int((cmb['n_up']+cmb['n_down']).max())})"
        )
        # Check canonical p53/killing/injury hit frequency in this compartment across ALL runs
        up_counts = collections.Counter()
        dn_counts = collections.Counter()
        for r in grp.itertuples(index=False):
            for g in r.up_genes:
                up_counts[g] += 1
            for g in r.down_genes:
                dn_counts[g] += 1
        marker_hits = {
            g: f"+{up_counts[g]}/-{dn_counts[g]}"
            for g in ["CDKN1A", "MDM2", "GDF15", "BAX", "BBC3", "GADD45A", "HAVCR1", "SPP1", "MMP7", "MKI67", "TOP2A", "MYC", "HNF4A", "LRP2"]
            if (up_counts[g] + dn_counts[g]) > 0
        }
        print(f"  Canonical marker appearances (+up/-down out of {len(grp)} runs): {marker_hits}")
        print(f"  Top 10 most frequent +UP in {comp}: {up_counts.most_common(10)}")
        print(f"  Top 10 most frequent -DN in {comp}: {dn_counts.most_common(10)}")

    print("\n" + "=" * 80)
    print("DIAGNOSTIC 3: Per-Drug Combinatorial Reprogramming Magnitude vs Cisplatin Anchor")
    print("=" * 80)
    # Build anchor gene sets per profile_id
    anchor_sets: dict[str, set[str]] = {}
    for pid, grp in p2_df[p2_df["condition"] == "cisplatin_alone"].groupby("profile_id"):
        union_toks: set[str] = set()
        for r in grp.itertuples(index=False):
            union_toks.update(f"+{g}" for g in r.up_genes)
            union_toks.update(f"-{g}" for g in r.down_genes)
        anchor_sets[str(pid)] = union_toks

    shift_rows = []
    for r in p2_df[p2_df["condition"] == "cisplatin_plus_drug"].itertuples(index=False):
        toks = {f"+{g}" for g in r.up_genes} | {f"-{g}" for g in r.down_genes}
        anc = anchor_sets.get(str(r.profile_id), set())
        shift_rows.append(
            {
                "candidate_drug": r.candidate_drug,
                "compartment": r.compartment,
                "n_up": r.n_up,
                "n_down": r.n_down,
                "total_genes": r.n_up + r.n_down,
                "jaccard_vs_cisplatin": jaccard(toks, anc),
                "reprogramming_divergence": 1.0 - jaccard(toks, anc),
            }
        )
    shift_df = pd.DataFrame(shift_rows)
    drug_shift = (
        shift_df.pivot_table(
            index="candidate_drug",
            columns="compartment",
            values=["total_genes", "reprogramming_divergence"],
            aggfunc="mean",
        )
    )
    drug_shift.columns = [f"{a}_{b}" for a, b in drug_shift.columns]
    drug_shift = drug_shift.reset_index()

    # Standard Pareto scoring
    pareto_df = rank_dual_compartment_candidates(
        predictions_df=p2_df,
        signatures=cfg["signatures"],
        pareto_weights=cfg["pareto_weights"],
    )

    # Also compute a BROADER empirical GSE145085 cisplatin-reversal score (using top 250 empirical UP & DOWN DEGs!)
    top_emp_up = set(deg_df.sort_values("delta_log1p", ascending=False).head(250).index)
    top_emp_dn = set(deg_df.sort_values("delta_log1p", ascending=True).head(250).index)

    emp_rows = []
    for r in p2_df.itertuples(index=False):
        up, dn = parse_residual_genes(str(r.generated_text))
        gs = rank_list_to_signed_scores(up, dn)
        # Reversal score: downregulating empirically cisplatin-UP genes + upregulating empirically cisplatin-DOWN genes
        rev_up = float(np.mean([-gs.get(g, 0.0) for g in top_emp_up]))
        rev_dn = float(np.mean([gs.get(g, 0.0) for g in top_emp_dn]))
        emp_rows.append(
            {
                "candidate_drug": r.candidate_drug,
                "condition": r.condition,
                "compartment": r.compartment,
                "profile_id": r.profile_id,
                "empirical_reversal_raw": rev_up + rev_dn,
                "n_emp_up_suppressed": len(set(dn) & top_emp_up),
                "n_emp_dn_rescued": len(set(up) & top_emp_dn),
            }
        )
    emp_df = pd.DataFrame(emp_rows)
    emp_anc_kid = emp_df[(emp_df["condition"] == "cisplatin_alone") & (emp_df["compartment"] == "kidney_organoid")]["empirical_reversal_raw"].mean()
    emp_kid = (
        emp_df[(emp_df["condition"] == "cisplatin_plus_drug") & (emp_df["compartment"] == "kidney_organoid")]
        .groupby("candidate_drug", as_index=False)
        .agg(
            emp_gse145085_reversal_delta=("empirical_reversal_raw", lambda s: float(s.mean() - emp_anc_kid)),
            n_emp_up_suppressed=("n_emp_up_suppressed", "mean"),
            n_emp_dn_rescued=("n_emp_dn_rescued", "mean"),
        )
    )

    # Merge EVERYTHING: Panel Mechanism + Pareto + Divergence + Empirical GSE145085 Reversal + OpenFDA FAERS
    master = (
        panel_df[["drug_name_upper", "mechanism_class"]]
        .rename(columns={"drug_name_upper": "candidate_drug"})
        .merge(pareto_df, on="candidate_drug", how="left")
        .merge(emp_kid, on="candidate_drug", how="left")
        .merge(drug_shift, on="candidate_drug", how="left")
        .merge(
            faers_df[["drug_name", "coexposure_total", "aki_with_drug_a", "ror", "ror_ci_low", "ror_ci_high", "fdr_bh", "signal_class"]],
            left_on="candidate_drug",
            right_on="drug_name",
            how="left",
        )
        .drop(columns=["drug_name"], errors="ignore")
    )
    master = master.sort_values(
        by=["passes_oncology_safety", "composite_kidney_protection", "emp_gse145085_reversal_delta"],
        ascending=[False, False, False],
    ).reset_index(drop=True)
    master.to_csv(res_dir / "master_triangulation_27_drugs.csv", index=False)

    print("\n" + "=" * 80)
    print("MASTER TRIANGULATION TABLE (CellGemma Dual-Compartment + GSE145085 Reversal + FAERS)")
    print("=" * 80)
    show_cols = [
        "candidate_drug", "mechanism_class", "composite_kidney_protection",
        "tumor_killing_retention", "passes_oncology_safety", "is_pareto_optimal",
        "emp_gse145085_reversal_delta", "total_genes_kidney_organoid", "total_genes_tumor",
        "coexposure_total", "ror", "signal_class",
    ]
    print(master[[c for c in show_cols if c in master.columns]].to_string(index=False))

    # Build a clean 2-panel summary figure
    fig, axes = plt.subplots(1, 2, figsize=(14, 6), dpi=200)

    # Panel A: Dual-Compartment CellGemma Pareto Space
    ax = axes[0]
    safe = master["passes_oncology_safety"].fillna(False)
    pareto = master["is_pareto_optimal"].fillna(False)
    ax.scatter(
        master.loc[~safe, "composite_kidney_protection"],
        master.loc[~safe, "tumor_killing_retention"],
        color="#d95f02", s=55, alpha=0.8, label="Tumor Antagonism Flag",
    )
    ax.scatter(
        master.loc[safe & ~pareto, "composite_kidney_protection"],
        master.loc[safe & ~pareto, "tumor_killing_retention"],
        color="#386cb0", s=55, alpha=0.8, label="Oncology-Safe",
    )
    ax.scatter(
        master.loc[pareto, "composite_kidney_protection"],
        master.loc[pareto, "tumor_killing_retention"],
        color="#1b9e77", edgecolor="black", linewidth=0.9, s=95, zorder=5, label="Pareto Frontier",
    )
    for r in master.itertuples(index=False):
        if r.is_pareto_optimal or abs(r.composite_kidney_protection) > 0.005 or abs(r.tumor_killing_retention) > 0.005:
            ax.annotate(
                r.candidate_drug,
                (r.composite_kidney_protection, r.tumor_killing_retention),
                xytext=(4, 3), textcoords="offset points", fontsize=7.5,
            )
    ax.axhline(0.0, color="gray", ls="--", lw=0.8)
    ax.axvline(0.0, color="gray", ls="--", lw=0.8)
    ax.set_title("A. CellGemma Dual-Compartment Pareto Space (27 FDA Drugs)")
    ax.set_xlabel("Composite Kidney Protection (Curated Signatures)")
    ax.set_ylabel("Tumor Cisplatin Killing Retention (Tahoe Solid Tumors)")
    ax.legend(fontsize=8, frameon=True)

    # Panel B: Real-World OpenFDA FAERS Cisplatin-AKI ROR (N >= 30 co-exposed)
    ax2 = axes[1]
    fsub = faers_df[faers_df["meets_min_n"] == True].sort_values("ror", ascending=True).copy()
    y_pos = np.arange(len(fsub))
    colors = [
        "#1b9e77" if s == "PROTECTIVE_SIGNAL" else ("#d95f02" if s == "NEPHROTOXIC_SIGNAL" else "#7570b3")
        for s in fsub["signal_class"]
    ]
    ax2.errorbar(
        fsub["ror"],
        y_pos,
        xerr=[fsub["ror"] - fsub["ror_ci_low"], fsub["ror_ci_high"] - fsub["ror"]],
        fmt="none", ecolor="gray", elinewidth=1.0, capsize=2, zorder=2,
    )
    ax2.scatter(fsub["ror"], y_pos, c=colors, s=45, zorder=3)
    ax2.axvline(1.0, color="black", ls="--", lw=1.0)
    ax2.set_xscale("log")
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([f"{r.drug_name} (n={int(r.coexposure_total)})" for r in fsub.itertuples(index=False)], fontsize=7.5)
    ax2.set_xlabel("Cisplatin-AKI Reporting Odds Ratio (log scale, 95% CI)")
    ax2.set_title("B. Real-World OpenFDA FAERS Validation (79,026 Cisplatin Patients)")
    fig.tight_layout()
    fig.savefig(res_dir / "cisprotect_triangulation_figure.png")
    plt.close(fig)
    print(f"\nSaved master table -> {res_dir / 'master_triangulation_27_drugs.csv'}")
    print(f"Saved figure -> {res_dir / 'cisprotect_triangulation_figure.png'}")


if __name__ == "__main__":
    main()
