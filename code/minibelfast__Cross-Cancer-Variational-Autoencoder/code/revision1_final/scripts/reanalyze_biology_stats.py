"""Complete statistics for Fig. 5j and the supplementary co-abundance analysis."""
import os
import json
import itertools
import re
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
from scipy import stats
from statsmodels.stats.multitest import multipletests
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch")
SOURCE = BASE / "results_new_cross_cancer_ccvae"
OUT = BASE / "revision1_final/biology_stats"
OUT.mkdir(parents=True, exist_ok=True)
MODULES = {
    "Exhaustion_Score": ["PDCD1", "HAVCR2", "CTLA4", "LAG3", "TOX", "ENTPD1"],
    "Suppressive_Score": ["IL10", "VEGFA", "TGFB1", "ARG1", "SPP1", "TREM2"],
    "Remodeling_Score": ["COL1A1", "FN1", "MMP2", "ACTA2", "LOXL2", "FAP"],
}


def spearman_ci(x, y, n_boot=5000, seed=0):
    x, y = np.asarray(x), np.asarray(y)
    n = len(x)
    rho, p = stats.spearmanr(x, y)
    if n > 3 and np.isfinite(rho) and abs(rho) < 1:
        z = np.arctanh(rho)
        se = 1 / np.sqrt(n - 3)
        lo, hi = np.tanh([z - 1.96 * se, z + 1.96 * se])
    else:
        lo = hi = np.nan
    rng = np.random.default_rng(seed)
    boots = []
    for _ in range(n_boot):
        idx = rng.integers(0, n, n)
        if len(np.unique(x[idx])) < 3 or len(np.unique(y[idx])) < 3:
            continue
        value = stats.spearmanr(x[idx], y[idx])[0]
        if np.isfinite(value):
            boots.append(value)
    return {"rho": rho, "p": p, "n_samples": n, "ci_lo_fisher": lo, "ci_hi_fisher": hi,
            "ci_lo_boot": np.percentile(boots, 2.5) if boots else np.nan,
            "ci_hi_boot": np.percentile(boots, 97.5) if boots else np.nan}


def partial_spearman(x, y, covariate):
    """Rank residualization with partial-correlation degrees of freedom."""
    x, y = stats.rankdata(x), stats.rankdata(y)
    d = pd.get_dummies(pd.Series(covariate), drop_first=True).astype(float)
    Z = np.column_stack([np.ones(len(x)), d.values])
    rx = x - Z @ np.linalg.lstsq(Z, x, rcond=None)[0]
    ry = y - Z @ np.linalg.lstsq(Z, y, rcond=None)[0]
    rho = np.corrcoef(rx, ry)[0, 1]
    df = len(x) - d.shape[1] - 2
    t = rho * np.sqrt(df / (1 - rho ** 2))
    p = 2 * stats.t.sf(abs(t), df)
    return rho, p


def spearman_test(x, y, exact_max=8):
    """Two-sided Spearman test with exact permutation P values for small samples."""
    x, y = np.asarray(x), np.asarray(y)
    n = len(x)
    if n <= exact_max:
        rx, ry = stats.rankdata(x), stats.rankdata(y)
        rx, ry = rx - rx.mean(), ry - ry.mean()
        denom = np.sqrt((rx @ rx) * (ry @ ry))
        if denom == 0:
            return np.nan, np.nan, "undefined"
        observed = float(rx @ ry / denom)
        perm = np.asarray(list(itertools.permutations(range(n))))
        null = (rx[perm] @ ry) / denom
        p = float(np.mean(np.abs(null) >= abs(observed) - 1e-12))
        return observed, p, "exact permutation"
    rho, p = stats.spearmanr(x, y)
    return rho, p, "asymptotic"


def triad():
    arrays = {
        "T": sc.read_h5ad(SOURCE / "05_Tcells_adata_ccvae.h5ad"),
        "Mac": sc.read_h5ad(SOURCE / "05_Macrophages_adata_ccvae.h5ad"),
        "Fib": sc.read_h5ad(SOURCE / "05_Fibroblasts_adata_ccvae.h5ad"),
    }
    mapping = {"T": ("Exhaustion_Score", "T_Cell_Exhaustion"),
               "Mac": ("Suppressive_Score", "Macrophage_Suppression"),
               "Fib": ("Remodeling_Score", "CAF_Remodeling")}
    for key, (score_name, _) in mapping.items():
        genes = [g for g in MODULES[score_name] if g in arrays[key].var_names]
        sc.tl.score_genes(arrays[key], genes, score_name=score_name,
                          ctrl_size=50, random_state=0)

    samples = sorted(set(arrays["Mac"].obs["Batch"].astype(str)))
    rows = []
    for sid in samples:
        row = {"Sample_ID": sid}
        for key, (score_name, output_name) in mapping.items():
            a = arrays[key]
            mask = a.obs["Batch"].astype(str) == sid
            n = int(mask.sum())
            row[f"n_{key}"] = n
            row[output_name] = float(a.obs.loc[mask, score_name].mean()) if n >= 10 else np.nan
            if key == "Mac":
                row["Cancer_Type"] = a.obs.loc[mask, "Cancer_Type"].iloc[0]
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "triad_per_sample.csv", index=False)

    pairs = [("Macrophage_Suppression", "T_Cell_Exhaustion"),
             ("CAF_Remodeling", "T_Cell_Exhaustion"),
             ("CAF_Remodeling", "Macrophage_Suppression")]
    stats_rows = []
    for left, right in pairs:
        d = df.dropna(subset=[left, right])
        result = spearman_ci(d[left], d[right])
        pr, pp = partial_spearman(d[left], d[right], d["Cancer_Type"])
        stats_rows.append({"pair": f"{left} vs {right}", "scope": "pooled", **result,
                           "rho_partial_cancer_adjusted": pr, "p_partial_cancer_adjusted": pp})
        for cancer in d["Cancer_Type"].unique():
            dc = d[d["Cancer_Type"] == cancer]
            if len(dc) >= 4:
                rho, p, test = spearman_test(dc[left], dc[right])
                stats_rows.append({"pair": f"{left} vs {right}", "scope": "within_cancer",
                                   "Cancer_Type": cancer, "rho": rho, "p": p,
                                   "n_samples": len(dc), "test": test})
    result = pd.DataFrame(stats_rows)
    pooled = result["scope"] == "pooled"
    within = result["scope"] == "within_cancer"
    result.loc[pooled, "BH_q"] = multipletests(result.loc[pooled, "p"], method="fdr_bh")[1]
    result.loc[within, "BH_q"] = multipletests(result.loc[within, "p"], method="fdr_bh")[1]
    result.to_csv(OUT / "triad_stats.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    colors = {"Colon": "#4C78A8", "NSCLC": "#F58518", "GBM": "#54A24B", "PDAC": "#B279A2"}
    for ax, (left, right) in zip(axes, pairs[:2]):
        d = df.dropna(subset=[left, right])
        for cancer, dc in d.groupby("Cancer_Type"):
            ax.scatter(dc[left], dc[right], s=55, alpha=0.85,
                       color=colors.get(cancer, "#777777"), label=cancer, edgecolor="white", linewidth=0.4)
        r = result[(result["pair"] == f"{left} vs {right}") & (result["scope"] == "pooled")].iloc[0]
        text = (f"Spearman $\\rho$ = {r['rho']:.3f}\nP = {r['p']:.3g}; BH q = {r['BH_q']:.3g}\n"
                f"n = {int(r['n_samples'])} samples\n95% CI [{r['ci_lo_fisher']:.3f}, {r['ci_hi_fisher']:.3f}]")
        ax.text(0.03, 0.97, text, transform=ax.transAxes, va="top", fontsize=9,
                bbox={"facecolor": "white", "edgecolor": "#BBBBBB", "alpha": 0.9, "pad": 4})
        ax.set_xlabel(left.replace("_", " ")); ax.set_ylabel(right.replace("_", " "))
        ax.spines[["top", "right"]].set_visible(False)
    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=4, frameon=False)
    fig.tight_layout(rect=[0, 0.08, 1, 1])
    fig.savefig(OUT / "Figure5j_revised.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(OUT / "Figure5j_revised.png", dpi=300, bbox_inches="tight")
    plt.close(fig)
    print(result.round(5).to_string(index=False), flush=True)
    patient_level_analysis(arrays, samples)


def patient_level_analysis(arrays, samples):
    """Aggregate replicate samples from the same patient before correlation testing."""
    def patient_id(sample_id):
        match = re.match(r"GSM\d+_(wna_\d+_[A-Z]+)", sample_id)
        return match.group(1) if match else sample_id

    patients = {}
    for sid in samples:
        patients.setdefault(patient_id(sid), []).append(sid)
    mapping = {"T": ("Exhaustion_Score", "T_Cell_Exhaustion"),
               "Mac": ("Suppressive_Score", "Macrophage_Suppression"),
               "Fib": ("Remodeling_Score", "CAF_Remodeling")}
    rows = []
    for pid, sample_ids in patients.items():
        row = {"Patient_ID": pid, "Sample_IDs": ";".join(sample_ids)}
        for key, (score_name, output_name) in mapping.items():
            a = arrays[key]
            mask = a.obs["Batch"].astype(str).isin(sample_ids)
            n = int(mask.sum())
            row[f"n_{key}"] = n
            row[output_name] = float(a.obs.loc[mask, score_name].mean()) if n >= 10 else np.nan
            if key == "Mac":
                row["Cancer_Type"] = a.obs.loc[mask, "Cancer_Type"].iloc[0]
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(OUT / "triad_per_patient.csv", index=False)

    pairs = [("Macrophage_Suppression", "T_Cell_Exhaustion"),
             ("CAF_Remodeling", "T_Cell_Exhaustion"),
             ("CAF_Remodeling", "Macrophage_Suppression")]
    stats_rows = []
    for left, right in pairs:
        d = df.dropna(subset=[left, right])
        result = spearman_ci(d[left], d[right], seed=1)
        result["n_samples"] = len(d)
        pr, pp = partial_spearman(d[left], d[right], d["Cancer_Type"])
        stats_rows.append({"pair": f"{left} vs {right}", "scope": "pooled", **result,
                           "rho_partial_cancer_adjusted": pr, "p_partial_cancer_adjusted": pp})
        for cancer in d["Cancer_Type"].unique():
            dc = d[d["Cancer_Type"] == cancer]
            if len(dc) >= 4:
                rho, p, test = spearman_test(dc[left], dc[right])
                stats_rows.append({"pair": f"{left} vs {right}", "scope": "within_cancer",
                                   "Cancer_Type": cancer, "rho": rho, "p": p,
                                   "n_samples": len(dc), "test": test})
    result = pd.DataFrame(stats_rows)
    pooled = result["scope"] == "pooled"
    within = result["scope"] == "within_cancer"
    result.loc[pooled, "BH_q"] = multipletests(result.loc[pooled, "p"], method="fdr_bh")[1]
    result.loc[within, "BH_q"] = multipletests(result.loc[within, "p"], method="fdr_bh")[1]
    result.to_csv(OUT / "triad_patient_stats.csv", index=False)
    print("patient-level sensitivity:", result[result["scope"] == "pooled"].round(5).to_string(index=False), flush=True)


def coabundance():
    files = {"T": "08_Tcells_adata_fine_ccvae.h5ad",
             "Mac": "08_Macrophages_adata_fine_ccvae.h5ad",
             "Fib": "08_Fibroblasts_adata_fine_ccvae.h5ad"}
    proportion_tables = []
    for lineage, filename in files.items():
        a = sc.read_h5ad(SOURCE / filename, backed="r")
        obs = a.obs[["Batch", "Cancer_Type", "CellType_Fine"]].copy()
        obs = obs[obs["CellType_Fine"].astype(str) != "Unknown"]
        counts = obs.groupby(["Batch", "Cancer_Type", "CellType_Fine"], observed=True).size().rename("n").reset_index()
        counts["lineage_total"] = counts.groupby("Batch")["n"].transform("sum")
        counts = counts[counts["lineage_total"] >= 10]
        counts["proportion"] = counts["n"] / counts["lineage_total"]
        counts["subtype"] = counts["CellType_Fine"].astype(str)
        proportion_tables.append(counts[["Batch", "Cancer_Type", "subtype", "proportion", "lineage_total"]])
    long = pd.concat(proportion_tables)
    wide = long.pivot_table(index=["Batch", "Cancer_Type"], columns="subtype",
                            values="proportion", aggfunc="first").reset_index()
    long.to_csv(OUT / "coabundance_per_sample_proportions.csv", index=False)
    wide.to_csv(OUT / "coabundance_wide.csv", index=False)
    subtypes = [c for c in wide.columns if c not in ["Batch", "Cancer_Type"]]
    rows = []
    for cancer, group in wide.groupby("Cancer_Type"):
        for i, left in enumerate(subtypes):
            for right in subtypes[i + 1:]:
                d = group[["Batch", left, right]].dropna()
                if len(d) < 6 or d[left].nunique() < 2 or d[right].nunique() < 2:
                    continue
                rho, p, test = spearman_test(d[left], d[right])
                rows.append({"Cancer_Type": cancer, "left": left, "right": right,
                             "n_samples": len(d), "rho": rho, "p": p, "test": test})
    result = pd.DataFrame(rows)
    result["BH_q_within_cancer"] = np.nan
    for cancer, idx in result.groupby("Cancer_Type").groups.items():
        result.loc[idx, "BH_q_within_cancer"] = multipletests(result.loc[idx, "p"], method="fdr_bh")[1]
    result.to_csv(OUT / "coabundance_stats.csv", index=False)
    print("co-abundance tests:", len(result), "significant q<0.05:",
          int((result["BH_q_within_cancer"] < 0.05).sum()), flush=True)


if __name__ == "__main__":
    triad()
    coabundance()
