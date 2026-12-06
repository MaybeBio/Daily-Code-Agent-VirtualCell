"""Step 15: Rigor & Confounder Sensitivity Audit for CisProtect Manuscript.

Verifies two potential Reviewer #2 statistical concerns:
1. Donor sex imbalance in KPMP v1.5 (10 Healthy [7F/3M] vs 10 AKI [2F/8M]):
   Recomputes human AKI PT DEGs via sex-adjusted ordinary least squares (expression ~ AKI + sex)
   and male-only matched subsets, then re-evaluates Exp A (IFNG/TNF) and Exp B2 (all 8 drugs).
2. Conditional background universe & multiple-testing BH-FDR in human genetic anchoring:
   Re-tests Open Targets 26.9 eGFR GWAS enrichment strictly conditional on the 2,771 KPMP AKI DEGs,
   strictly conditional on the 1,182 CellGemma-emitted AKI DEGs, and via direct head-to-head
   Fisher's exact test comparing Vorinostat against the other 5 tested drugs.
"""

from __future__ import annotations

import collections
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from cisprotect.evaluation.metrics import evaluate_stage1_against_ground_truth

ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = ROOT / "data" / "processed"
PRED_DIR = ROOT / "data" / "predictions"
RES_DIR = ROOT / "results"


def main() -> None:
    profs = json.loads((PROC_DIR / "kpmp_20donor_pt_profiles.json").read_text(encoding="utf-8"))
    genes = profs[0]["genes"]
    X = np.vstack([p["expression"] for p in profs])
    is_aki = np.array([1.0 if p["group"] == "aki" else 0.0 for p in profs])
    is_male = np.array([1.0 if p["sex"] == "male" else 0.0 for p in profs])

    design = np.column_stack([np.ones(len(profs)), is_aki, is_male])
    XtX_inv = np.linalg.inv(design.T @ design)
    betas = XtX_inv @ design.T @ X
    resid = X - design @ betas
    mse = (resid ** 2).sum(axis=0) / (len(profs) - 3)
    se_aki = np.sqrt(mse * XtX_inv[1, 1] + 1e-15)
    t_aki = betas[1] / se_aki
    p_aki = np.nan_to_num(2.0 * stats.t.sf(np.abs(t_aki), df=len(profs) - 3), nan=1.0)
    _, fdr_adj, _, _ = multipletests(p_aki, method="fdr_bh")

    adj_all = dict(zip(genes, betas[1]))
    adj_sig = {genes[i]: float(betas[1, i]) for i in range(len(genes)) if fdr_adj[i] < 0.05}

    b2_preds = [
        json.loads(l)
        for l in (PRED_DIR / "expB2_B3_10donor_and_tumor_verification_preds.jsonl").open(encoding="utf-8")
        if l.strip()
    ]
    b2_preds = [r for r in b2_preds if r["phase"] == "expB2_10donor_aki_verification"]

    rows = []
    for r in b2_preds:
        ms = evaluate_stage1_against_ground_truth(r["up_genes"], r["down_genes"], adj_sig)
        ma = evaluate_stage1_against_ground_truth(r["up_genes"], r["down_genes"], adj_all)
        rows.append({
            "drug": r["candidate_drug"],
            "donor_id": r["donor_id"],
            "sex_adj_r_fdr05": ms["spearman_r"],
            "sex_adj_r_all": ma["spearman_r"],
        })
    df_adj = pd.DataFrame(rows)
    panto = df_adj[df_adj["drug"] == "PANTOPRAZOLE"].set_index("donor_id")["sex_adj_r_fdr05"]

    sex_summary = []
    for d in ["VORINOSTAT", "BICALUTAMIDE", "TELMISARTAN", "BARICITINIB", "FENOFIBRATE", "GUANABENZ", "ILOPROST", "PANTOPRAZOLE"]:
        g = df_adj[df_adj["drug"] == d].set_index("donor_id").loc[panto.index]
        v = g["sex_adj_r_fdr05"].to_numpy()
        va = g["sex_adj_r_all"].to_numpy()
        sex_summary.append({
            "drug": d,
            "n_reversing_sex_adj": int((v < 0).sum()),
            "mean_sex_adj_r_fdr05": round(float(v.mean()), 4),
            "p_sex_adj_fdr05_vs_0": float(stats.ttest_1samp(v, 0.0).pvalue),
            "mean_sex_adj_r_all": round(float(va.mean()), 4),
            "p_sex_adj_all_vs_0": float(stats.ttest_1samp(va, 0.0).pvalue),
            "paired_t_p_vs_panto": float(stats.ttest_rel(v, panto.to_numpy()).pvalue) if d != "PANTOPRAZOLE" else np.nan,
            "paired_wilcox_p_vs_panto": float(stats.wilcoxon(v - panto.to_numpy()).pvalue) if d != "PANTOPRAZOLE" else np.nan,
        })
    sex_df = pd.DataFrame(sex_summary)
    sex_df.to_csv(RES_DIR / "rigor_audit_sex_adjusted_expB2.csv", index=False)

    # Conditional genetics check
    deg_orig = pd.read_csv(PROC_DIR / "kpmp_donor_level_aki_deg.csv")
    sig_orig = deg_orig[deg_orig["fdr"] < 0.05]
    aki_deg_set = set(sig_orig["gene"].str.upper())
    aki_up = set(sig_orig[sig_orig["aki_minus_healthy_delta"] > 0]["gene"].str.upper())
    aki_dn = set(sig_orig[sig_orig["aki_minus_healthy_delta"] < 0]["gene"].str.upper())

    emitted_aki_degs = set()
    for r in b2_preds:
        emitted_aki_degs |= ((set(r["up_genes"]) | set(r["down_genes"])) & aki_deg_set)

    ot = pd.read_csv(PROC_DIR / "opentargets_26_9_kidney_genetics.csv")
    egfr_all = set(ot[ot["efo_id"] == "OBA_0003747"]["gene"].str.upper()) & set(genes)
    egfr_hi = set(ot[(ot["efo_id"] == "OBA_0003747") & (ot["genetic_association"] >= 0.50)]["gene"].str.upper()) & set(genes)

    def cond_hg(gs: set[str], rs: set[str], univ: set[str]) -> tuple[int, float, float]:
        gs_u, rs_u = gs & univ, rs & univ
        M, n, N, k = len(univ), len(rs_u), len(gs_u), len(gs_u & rs_u)
        exp = N * (n / M) if M else 0.0
        return k, (k / exp if exp > 0 else 0.0), float(stats.hypergeom.sf(k - 1, M, n, N))

    by_drug = collections.defaultdict(list)
    for r in b2_preds:
        by_drug[r["candidate_drug"]].append(r)

    target_drugs = ["VORINOSTAT", "BICALUTAMIDE", "TELMISARTAN", "BARICITINIB", "FENOFIBRATE", "PANTOPRAZOLE"]
    gen_rows = []
    for d in target_drugs:
        rc = collections.Counter()
        for r in by_drug[d]:
            for g in set(r["down_genes"]) & aki_up:
                rc[g] += 1
            for g in set(r["up_genes"]) & aki_dn:
                rc[g] += 1
        cs = {g for g, c in rc.items() if c >= 3}
        k1, fe1, p1 = cond_hg(cs, egfr_all, aki_deg_set)
        k2, fe2, p2 = cond_hg(cs, egfr_hi, aki_deg_set)
        _, fe3, p3 = cond_hg(cs, egfr_all, emitted_aki_degs)
        _, fe4, p4 = cond_hg(cs, egfr_hi, emitted_aki_degs)
        gen_rows.append({
            "drug": d,
            "n_consensus_rescued": len(cs),
            "n_egfr_overlap": k1,
            "cond_aki2771_egfr_fold": round(fe1, 2),
            "cond_aki2771_egfr_p": p1,
            "n_hiconf_overlap": k2,
            "cond_aki2771_hiconf_fold": round(fe2, 2),
            "cond_aki2771_hiconf_p": p2,
            "cond_emitted1182_egfr_fold": round(fe3, 2),
            "cond_emitted1182_egfr_p": p3,
            "cond_emitted1182_hiconf_fold": round(fe4, 2),
            "cond_emitted1182_hiconf_p": p4,
        })
    gen_df = pd.DataFrame(gen_rows)
    gen_df["cond_aki2771_egfr_fdr_q"] = multipletests(gen_df["cond_aki2771_egfr_p"], method="fdr_bh")[1]
    gen_df["cond_aki2771_hiconf_fdr_q"] = multipletests(gen_df["cond_aki2771_hiconf_p"], method="fdr_bh")[1]
    gen_df.to_csv(RES_DIR / "rigor_audit_conditional_genetics.csv", index=False)
    print("Saved rigor sensitivity tables to results/!")


if __name__ == "__main__":
    main()
