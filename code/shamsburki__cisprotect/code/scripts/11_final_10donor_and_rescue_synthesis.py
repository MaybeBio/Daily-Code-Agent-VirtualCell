#!/usr/bin/env python3
"""Step 11: Final 10-Donor Paired Statistical Synthesis, Tumor Safety, FAERS Triangulation & 4-Panel Figure."""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from cisprotect.config import load_config, resolve_path
from cisprotect.evaluation.metrics import (
    evaluate_stage1_against_ground_truth,
    rank_list_to_signed_scores,
    signature_activity_score,
)
from cisprotect.evaluation.pareto import score_single_prediction


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    pred_dir = resolve_path(cfg, "predictions_dir")
    res_dir = resolve_path(cfg, "results_dir")

    deg = pd.read_csv(proc_dir / "kpmp_donor_level_aki_deg.csv")
    true_all = dict(zip(deg["gene"], deg["aki_minus_healthy_delta"]))
    sig_deg = deg[deg["fdr"] < 0.05]
    true_sig = dict(zip(sig_deg["gene"], sig_deg["aki_minus_healthy_delta"]))

    donor_profs = json.loads((proc_dir / "kpmp_20donor_pt_profiles.json").read_text(encoding="utf-8"))
    aki_meta = {}
    for p in donor_profs:
        if p["group"] == "aki":
            g2v = dict(zip(p["genes"], p["expression"]))
            aki_meta[p["donor_id"]] = {
                "sex": p["sex"],
                "n_cells": p["n_cells_used"],
                "HAVCR1": g2v.get("HAVCR1", 0.0),
                "SPP1": g2v.get("SPP1", 0.0),
                "CUBN": g2v.get("CUBN", 0.0),
                "LRP2": g2v.get("LRP2", 0.0),
                "FKBP5": g2v.get("FKBP5", 0.0),
            }

    aki_inj_genes = ["SPP1", "WFDC2", "CDH6", "MMP7", "HAVCR1", "LCN2", "VCAM1", "CCL2", "CXCL8", "IL1B", "TIMP1", "CLU", "S100A11", "GSTP1", "TMSB10", "TMSB4X"]
    pt_id_genes = ["GSTA2", "ALDOB", "GSTA1", "PDK4", "FABP1", "FKBP5", "HPD", "PCK1", "MIOX", "LRP2", "CUBN", "SLC5A2", "HNF4A", "PPARA", "FXYD2", "GATM", "CDH16", "GPX3", "EHHADH"]

    rows = [
        json.loads(l)
        for l in (pred_dir / "expB2_B3_10donor_and_tumor_verification_preds.jsonl").open("r", encoding="utf-8")
        if l.strip()
    ]

    # -------------------------------------------------------------------------
    # 1. EXP B2: Per-Donor (10 AKI Patients x 8 Drugs = 80 runs) Detailed Table
    # -------------------------------------------------------------------------
    b2_rows = []
    for r in rows:
        if r["phase"] != "expB2_10donor_aki_verification":
            continue
        up, dn = r["up_genes"], r["down_genes"]
        gs = rank_list_to_signed_scores(up, dn)
        ms = evaluate_stage1_against_ground_truth(up, dn, true_sig)
        ma = evaluate_stage1_against_ground_truth(up, dn, true_all)
        inj_sup = -signature_activity_score(gs, aki_inj_genes)
        pt_rest = signature_activity_score(gs, pt_id_genes)
        meta = aki_meta.get(r["donor_id"], {})
        b2_rows.append(
            {
                "candidate_drug": r["candidate_drug"],
                "mechanism_class": r["mechanism_class"],
                "donor_id": r["donor_id"],
                "sex": meta.get("sex", "unknown"),
                "baseline_HAVCR1": meta.get("HAVCR1", np.nan),
                "baseline_SPP1": meta.get("SPP1", np.nan),
                "baseline_CUBN": meta.get("CUBN", np.nan),
                "total_genes": r["n_up"] + r["n_down"],
                "aki_r_fdr05": ms["spearman_r"],
                "aki_r_all": ma["spearman_r"],
                "rev_acc_fdr05": 1.0 - ms["directional_accuracy"],
                "inj_suppression": inj_sup,
                "pt_restoration": pt_rest,
                "aki_dn_hits": ",".join(sorted(set(dn) & set(aki_inj_genes))),
                "pt_up_hits": ",".join(sorted(set(up) & set(pt_id_genes))),
            }
        )
    b2_df = pd.DataFrame(b2_rows)
    b2_df.to_csv(res_dir / "expB2_10donor_aki_per_patient.csv", index=False)

    # Paired comparison vs negative control PANTOPRAZOLE across identical 10 patients!
    panto_by_donor = b2_df[b2_df["candidate_drug"] == "PANTOPRAZOLE"].set_index("donor_id")

    # Combine FAERS tables (curated 27 + blind ChEMBL hits)
    faers_1 = pd.read_csv(res_dir / "faers_curated_27_panel.csv")
    faers_2 = pd.read_csv(res_dir / "faers_new_chembl_hits.csv")
    faers_all = pd.concat([faers_1, faers_2], ignore_index=True).drop_duplicates(subset=["drug_name"], keep="first").set_index("drug_name")

    # Combine Tahoe Tumor Non-Interference scores (Phase 2 curated + Exp B3 new 3 ChEMBL hits)
    p2_rows = [json.loads(l) for l in (pred_dir / "phase2_curated_onconephrology_preds.jsonl").open("r", encoding="utf-8") if l.strip()]
    p2_tum = [r for r in p2_rows if r.get("compartment") == "tumor"]
    b3_tum = [r for r in rows if r["phase"] == "expB3_tumor_safety"]
    # Anchor tumor killing score per profile_id from Phase 2 cisplatin_alone anchors
    anc_scores: dict[str, list[float]] = {}
    for r in p2_tum:
        if r.get("condition") == "cisplatin_alone":
            sc = score_single_prediction(r["generated_text"], "tumor", cfg["signatures"])
            anc_scores.setdefault(r["profile_id"], []).append(sc["tumor_killing_score"])
    anc_mean = {k: float(np.mean(v)) for k, v in anc_scores.items()}

    tumor_retention: dict[str, list[float]] = {}
    for r in p2_tum + b3_tum:
        if r.get("condition") == "cisplatin_plus_drug":
            sc = score_single_prediction(r["generated_text"], "tumor", cfg["signatures"])
            delta = sc["tumor_killing_score"] - anc_mean.get(r["profile_id"], 0.0)
            tumor_retention.setdefault(r["candidate_drug"], []).append(delta)
    tumor_ret_mean = {k: float(np.mean(v)) for k, v in tumor_retention.items()}

    # Summarize all 8 drugs across the 10 AKI donors
    drug_summaries = []
    for drug, g in b2_df.groupby("candidate_drug", sort=False):
        g = g.set_index("donor_id").loc[panto_by_donor.index]  # exact donor pairing
        r_fdr = g["aki_r_fdr05"].to_numpy()
        r_all = g["aki_r_all"].to_numpy()
        rev = g["rev_acc_fdr05"].to_numpy()
        inj = g["inj_suppression"].to_numpy()
        panto_r = panto_by_donor["aki_r_fdr05"].to_numpy()

        ci_lo, ci_hi = stats.t.interval(0.95, len(r_fdr) - 1, loc=r_fdr.mean(), scale=stats.sem(r_fdr))
        _, p_vs_0 = stats.ttest_1samp(r_fdr, 0.0)
        _, p_all_vs_0 = stats.ttest_1samp(r_all, 0.0)
        if drug != "PANTOPRAZOLE":
            _, p_vs_panto_t = stats.ttest_rel(r_fdr, panto_r)
            _, p_vs_panto_w = stats.wilcoxon(r_fdr - panto_r)
            diff_vs_panto = float((r_fdr - panto_r).mean())
        else:
            p_vs_panto_t = np.nan
            p_vs_panto_w = np.nan
            diff_vs_panto = 0.0

        f_row = faers_all.loc[drug] if drug in faers_all.index else None
        drug_summaries.append(
            {
                "drug": drug,
                "class": g["mechanism_class"].iloc[0],
                "n_donors": len(r_fdr),
                "n_reversing_fdr05": int((r_fdr < 0).sum()),
                "mean_r_fdr05": round(float(r_fdr.mean()), 4),
                "ci95_lo_fdr05": round(float(ci_lo), 4),
                "ci95_hi_fdr05": round(float(ci_hi), 4),
                "p_fdr05_vs_0": float(p_vs_0),
                "mean_r_all": round(float(r_all.mean()), 4),
                "p_all_vs_0": float(p_all_vs_0),
                "mean_rev_acc_fdr05": round(float(rev.mean()), 4),
                "mean_inj_suppression": round(float(inj.mean()), 4),
                "delta_vs_pantoprazole": round(diff_vs_panto, 4),
                "paired_t_p_vs_panto": float(p_vs_panto_t) if np.isfinite(p_vs_panto_t) else np.nan,
                "paired_wilcox_p_vs_panto": float(p_vs_panto_w) if np.isfinite(p_vs_panto_w) else np.nan,
                "tumor_killing_retention": round(tumor_ret_mean.get(drug, np.nan), 4),
                "faers_n": int(f_row["coexposure_total"]) if f_row is not None else 0,
                "faers_ror": round(float(f_row["ror"]), 3) if f_row is not None else np.nan,
                "faers_signal": str(f_row["signal_class"]) if f_row is not None else "NA",
            }
        )

    sum_df = pd.DataFrame(drug_summaries).sort_values("mean_r_fdr05", ascending=True).reset_index(drop=True)
    # BH-FDR on paired_t_p_vs_panto across the 7 non-control drugs
    valid_p = sum_df["paired_t_p_vs_panto"].notna()
    sum_df["paired_fdr_vs_panto"] = np.nan
    if valid_p.sum() > 0:
        _, q, _, _ = multipletests(sum_df.loc[valid_p, "paired_t_p_vs_panto"].to_numpy(), method="fdr_bh")
        sum_df.loc[valid_p, "paired_fdr_vs_panto"] = q

    sum_df.to_csv(res_dir / "expB2_10donor_aki_drug_summary.csv", index=False)

    print("=" * 120)
    print("EXP B2 FINAL: 10 INDIVIDUAL HUMAN KPMP AKI PATIENTS x 8 DRUGS (PAIRED STATS + TUMOR SAFETY + FAERS)")
    print("=" * 120)
    cols = [
        "drug", "n_reversing_fdr05", "mean_r_fdr05", "ci95_lo_fdr05", "ci95_hi_fdr05",
        "p_fdr05_vs_0", "mean_r_all", "mean_rev_acc_fdr05", "delta_vs_pantoprazole",
        "paired_t_p_vs_panto", "paired_fdr_vs_panto", "tumor_killing_retention", "faers_n", "faers_ror", "faers_signal",
    ]
    print(sum_df[cols].to_string(index=False))

    # -------------------------------------------------------------------------
    # 2. Biological Covariate Stratification (Sex & Baseline Severity!)
    # -------------------------------------------------------------------------
    print("\n=== DONOR COVARIATE STRATIFICATION (SEX & BASELINE SEVERITY) ===")
    sex_counts = b2_df[b2_df["candidate_drug"] == "BICALUTAMIDE"]["sex"].value_counts().to_dict()
    print("10 AKI Donor Sex Distribution:", sex_counts)
    for drug in ["BICALUTAMIDE", "VORINOSTAT", "FENOFIBRATE", "BARICITINIB", "TELMISARTAN", "PANTOPRAZOLE"]:
        sub = b2_df[b2_df["candidate_drug"] == drug]
        m_vals = sub[sub["sex"] == "male"]["aki_r_fdr05"].to_numpy()
        f_vals = sub[sub["sex"] == "female"]["aki_r_fdr05"].to_numpy()
        r_spp1, p_spp1 = stats.spearmanr(sub["baseline_SPP1"], sub["aki_r_fdr05"])
        r_hav, p_hav = stats.spearmanr(sub["baseline_HAVCR1"], sub["aki_r_fdr05"])
        m_str = f"{m_vals.mean():+.3f} (n={len(m_vals)})" if len(m_vals) else "NA"
        f_str = f"{f_vals.mean():+.3f} (n={len(f_vals)})" if len(f_vals) else "NA"
        print(
            f"  {drug:<14} | Male r={m_str:<16} | Female r={f_str:<16} "
            f"| corr(SPP1,r)={r_spp1:+.2f} (p={p_spp1:.2f}) | corr(HAVCR1,r)={r_hav:+.2f} (p={p_hav:.2f})"
        )

    # -------------------------------------------------------------------------
    # 3. Generate Publication-Grade 4-Panel Manuscript Figure
    # -------------------------------------------------------------------------
    exp_a = pd.read_csv(res_dir / "expA_10donor_forward_stats.csv")
    exp_b1 = pd.read_csv(res_dir / "expB1_60drug_aki_rescue_leaderboard.csv")

    fig, axes = plt.subplots(2, 2, figsize=(15.5, 11.2), dpi=200)

    # Panel A: Exp A — 10 Healthy Adult KPMP Donors Forward Cytokine Validation
    ax = axes[0, 0]
    for i, (pert, col) in enumerate([("IFNG", "#1b9e77"), ("TNF", "#7570b3")]):
        sub = exp_a[exp_a["pert_name"] == pert]
        x_r = np.random.default_rng(42 + i).normal(i - 0.16, 0.04, size=len(sub))
        x_a = np.random.default_rng(99 + i).normal(i + 0.16, 0.04, size=len(sub))
        ax.boxplot([sub["spearman_fdr05"]], positions=[i - 0.16], widths=0.22, patch_artist=True,
                   boxprops=dict(facecolor=col, alpha=0.25), medianprops=dict(color="black", lw=1.5), showfliers=False)
        ax.scatter(x_r, sub["spearman_fdr05"], color=col, edgecolor="black", lw=0.5, s=42, zorder=4,
                   label=f"{pert} Spearman r (mean {sub['spearman_fdr05'].mean():+.2f})")
        ax.boxplot([sub["dir_acc_fdr05"]], positions=[i + 0.16], widths=0.22, patch_artist=True,
                   boxprops=dict(facecolor="#e7298a", alpha=0.20), medianprops=dict(color="black", lw=1.5), showfliers=False)
        ax.scatter(x_a, sub["dir_acc_fdr05"], color="#e7298a", marker="^", edgecolor="black", lw=0.5, s=44, zorder=4,
                   label=f"{pert} Dir. Acc. ({sub['dir_acc_fdr05'].mean():.1%})" if i == 0 else None)
    ax.axhline(0.5, color="#e7298a", ls=":", lw=0.9, alpha=0.7, label="Chance Dir. Acc. (50%)")
    ax.axhline(0.0, color="gray", ls="--", lw=0.8)
    ax.set_xticks([0, 1])
    ax.set_xticklabels(["IFNG\n(n=10 Healthy Kidneys)\np = 4.1e-8 / 6.7e-10", "TNF\n(n=10 Healthy Kidneys)\np = 1.1e-5 / 1.7e-5"], fontsize=8.5)
    ax.set_ylim(-0.05, 1.02)
    ax.set_ylabel("Alignment with 10v10 In Vivo Human AKI DEGs")
    ax.set_title("A. Exp A: Zero-Shot 10-Donor Forward AKI Recapitulation")
    ax.legend(fontsize=7.2, loc="lower right", frameon=True)
    ax.grid(axis="y", alpha=0.2)

    # Panel B: Exp B1 — 60 Organic FDA Drug Waterfall on Pooled KPMP AKI PT
    ax1 = axes[0, 1]
    b1_sorted = exp_b1.sort_values("aki_r_fdr05", ascending=True).reset_index(drop=True)
    x_b1 = np.arange(len(b1_sorted))
    colors_b1 = [
        "#1b9e77" if r < -0.25 else ("#d95f02" if r > 0.25 else "#999999")
        for r in b1_sorted["aki_r_fdr05"]
    ]
    ax1.bar(x_b1, b1_sorted["aki_r_fdr05"], color=colors_b1, width=0.82, alpha=0.88)
    ax1.axhline(0.0, color="black", lw=0.9)
    annot_drugs = {
        "FENOFIBRATE": (0, -0.507, (6, -6)),
        "BARICITINIB": (1, -0.443, (12, -2)),
        "GUANABENZ": (2, -0.346, (16, 4)),
        "VORINOSTAT": (5, -0.287, (16, 8)),
        "ILOPROST": (6, -0.283, (22, 16)),
        "TELMISARTAN": (7, -0.256, (20, 25)),
        "LANSOPRAZOLE": (51, 0.272, (-75, 14)),
        "ONDANSETRON": (56, 0.382, (-75, 6)),
        "PANTOPRAZOLE": (59, 0.502, (-88, -6)),
    }
    for dname, (_, _, offset) in annot_drugs.items():
        m = b1_sorted[b1_sorted["drug"] == dname]
        if not m.empty:
            idx_i = int(m.index[0])
            val = float(m["aki_r_fdr05"].iloc[0])
            ax1.annotate(
                dname, (idx_i, val), xytext=offset, textcoords="offset points",
                fontsize=7.0, fontweight="bold",
                arrowprops=dict(arrowstyle="-", color="gray", lw=0.6),
            )
    ax1.set_xlabel("60 Organic FDA-Approved Drugs Ranked by AKI Reversal")
    ax1.set_ylabel("Spearman r vs. 10v10 Human AKI DEGs\n(Negative = Disease Reversal)")
    ax1.set_title("B. Exp B1: 60-Drug Organic FDA Screen on Adult KPMP AKI PT")
    ax1.grid(axis="y", alpha=0.2)

    # Panel C: Exp B2 — 10-Patient Individual AKI Donor Paired Verification (8 Drugs)
    ax2 = axes[1, 0]
    order_8 = sum_df["drug"].tolist()
    y_pos = np.arange(len(order_8))
    rng = np.random.default_rng(7)
    for i, d in enumerate(order_8):
        sub = b2_df[b2_df["candidate_drug"] == d]
        vals = sub["aki_r_fdr05"].to_numpy()
        col = "#d95f02" if d == "PANTOPRAZOLE" else ("#1b9e77" if sum_df.loc[i, "p_fdr05_vs_0"] < 0.05 else "#386cb0")
        ax2.boxplot([vals], positions=[i], vert=False, widths=0.52, patch_artist=True,
                    boxprops=dict(facecolor=col, alpha=0.25), medianprops=dict(color="black", lw=1.5), showfliers=False)
        jitter = rng.normal(i, 0.08, size=len(vals))
        ax2.scatter(vals, jitter, color=col, edgecolor="black", lw=0.5, s=36, zorder=4)
    ax2.axvline(0.0, color="black", ls="--", lw=1.0)
    ax2.set_yticks(y_pos)
    ax2.set_yticklabels([
        f"{r.drug} ({int(r.n_reversing_fdr05)}/10, p={r.p_fdr05_vs_0:.3f})"
        for r in sum_df.itertuples(index=False)
    ], fontsize=8.0)
    ax2.invert_yaxis()
    ax2.set_xlabel("Per-Patient AKI Reversal Spearman r (10 Independent KPMP AKI Donors)")
    ax2.set_title("C. Exp B2: 10-Patient Per-Donor Verification (Each Dot = 1 Human Kidney)")
    ax2.grid(axis="x", alpha=0.2)

    # Panel D: Convergent Triangulation (10-Donor Mean AKI Reversal vs OpenFDA FAERS ROR)
    ax3 = axes[1, 1]
    plot_d = sum_df[sum_df["faers_n"] >= 30].copy()
    for r in plot_d.itertuples(index=False):
        col = "#d95f02" if r.faers_signal == "NEPHROTOXIC_SIGNAL" else ("#1b9e77" if r.mean_r_fdr05 < -0.1 and r.faers_ror < 1.0 else "#386cb0")
        ax3.scatter(r.mean_r_fdr05, r.faers_ror, s=95, color=col, edgecolor="black", lw=0.9, zorder=4)
        dx = -58 if r.mean_r_fdr05 > 0.05 else 8
        dy = 6 if r.drug != "TELMISARTAN" else -12
        ax3.annotate(
            f"{r.drug}\n(FAERS n={int(r.faers_n)}, ROR={r.faers_ror:.2f})",
            (r.mean_r_fdr05, r.faers_ror),
            xytext=(dx, dy), textcoords="offset points", fontsize=7.5, fontweight="bold",
        )
    ax3.axvline(0.0, color="gray", ls="--", lw=0.9)
    ax3.axhline(1.0, color="gray", ls="--", lw=0.9)
    ax3.fill_between([-0.45, 0.0], 0.5, 1.0, color="#1b9e77", alpha=0.08, label="Convergent Protective Quadrant")
    ax3.set_xlim(-0.42, 0.35)
    ax3.set_ylim(0.55, 1.75)
    ax3.set_xlabel("10-Patient Mean CellGemma KPMP AKI Reversal r (Negative = Better)")
    ax3.set_ylabel("Real-World OpenFDA FAERS Cisplatin-AKI ROR (<1.0 = Protective)")
    ax3.set_title("D. Convergent In Silico x Real-World Clinical Validation\n(Drugs with FAERS n >= 30 Cisplatin Patients)")
    ax3.legend(fontsize=7.5, loc="upper left", frameon=True)
    ax3.grid(alpha=0.2)

    fig.tight_layout()
    out_fig = res_dir / "kpmp_10donor_and_rescue_final_figure.png"
    fig.savefig(out_fig)
    plt.close(fig)
    print(f"\nSaved 4-panel final figure -> {out_fig}")


if __name__ == "__main__":
    main()
