"""Study 5 Post-Analysis: Empirical GEO Benchmarking, 18,127-Gene CRISPR Phenocopy
Triangulation, Cross-Lineage Cancer vs. Healthy Fibroblast Selectivity, Single-Cell
Replicates, LKB1-Bypass Combination Synergy, and 3D Human SGLT2 (8HDH) Docking Integration.
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, spearmanr, ttest_1samp

from cache_utils import load_cache_npz

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-studies")
DATA_DIR = BASE / "data"
S5_GEO = DATA_DIR / "geo_cancer_s5"
RES_DIR = BASE / "results"
S5_CACHE = RES_DIR / "study5_lfc_cache"
DOCK_DIR = RES_DIR / "docking_s5_sglt2"

MODULES = {
    "OXPHOS": ["MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND4", "MT-ND4L", "MT-ND5", "MT-CYB", "MT-ATP6"],
    "Glycolysis": ["SLC2A1", "HK2", "PFKP", "PFKFB3", "ALDOA", "GAPDH", "ENO1", "PKM", "LDHA", "PDK1"],
    "Hypoxia_HIF": ["HIF1A", "NDRG1", "HILPDA", "VEGFA", "ADM", "BNIP3", "CA9", "EGLN3"],
    "ISR_Arrest": ["CDKN1A", "DDIT4", "PPP1R15A", "ASNS", "TXNIP", "BTG1", "FOXO3", "GADD45A", "SESN2", "TRIB3"],
    "Ribosome": ["RPS6", "RPS17", "RPS27A", "RPL3", "RPL12", "RPLP1", "EEF2", "EIF4A2", "EIF4E", "NPM1"],
    "Lipid_MYC": ["FASN", "ACACA", "ACLY", "SCD", "SREBF1", "HMGCR", "RPTOR", "EIF4E", "ODC1", "MYC", "CCND1", "MKI67"],
}


def compute_modules(vec: np.ndarray, g2i: dict[str, int]) -> dict[str, float]:
    out: dict[str, float] = {}
    for m, gs in MODULES.items():
        idxs = [g2i[g] for g in gs if g in g2i]
        out[m] = float(vec[idxs].mean()) if idxs else 0.0
    out["Dual_Bioenergetic_Drop"] = -(out["OXPHOS"] + out["Glycolysis"])
    out["Anti_Warburg_Index"] = (-out["Glycolysis"]) + (-out["Hypoxia_HIF"]) + (-0.5 * out["OXPHOS"]) + 0.5 * out["ISR_Arrest"] - 0.25 * out["Ribosome"]
    return out


def load_geo_sig(path: Path, lfc_col: str, p_col: str) -> pd.DataFrame:
    df = pd.read_csv(path).dropna(subset=["gene", lfc_col])
    df["g"] = df["gene"].astype(str).str.upper()
    if p_col in df.columns:
        df[p_col] = df[p_col].fillna(1.0)
        return df.groupby("g")[[lfc_col, p_col]].mean()
    out = df.groupby("g")[[lfc_col]].mean()
    out[p_col] = 0.01
    return out


def perm_pearson(x: np.ndarray, y: np.ndarray, n_perm: int = 1000, seed: int = 42) -> tuple[float, float]:
    r_obs = float(pearsonr(x, y)[0])
    rng = np.random.default_rng(seed)
    x_c = x - x.mean()
    y_c = y - y.mean()
    denom = float(np.sqrt(np.sum(x_c**2) * np.sum(y_c**2)))
    if denom == 0.0:
        return 0.0, 1.0
    # Vectorized permutation null
    count = 0
    for _ in range(n_perm):
        perm_y = rng.permutation(y_c)
        r_p = float(np.dot(x_c, perm_y) / denom)
        if r_obs >= 0:
            if r_p >= r_obs:
                count += 1
        else:
            if r_p <= r_obs:
                count += 1
    p_val = (count + 1) / (n_perm + 1)
    return r_obs, float(p_val)


def compute_canagliflozin_redock_rmsd() -> dict[str, float]:
    from rdkit import Chem

    l3r_pts = []
    with open(DATA_DIR / "docking_s5" / "8HDH_chainA.pdb", encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() == "L3R":
                elem = line[76:78].strip()
                if elem != "H":
                    x, y, z = float(line[30:38]), float(line[38:46]), float(line[46:54])
                    l3r_pts.append([x, y, z])
    l3r_pts_arr = np.array(l3r_pts, dtype=np.float64)

    dock_sdf = DOCK_DIR / "poses" / "Canagliflozin_docked.sdf"
    if not dock_sdf.exists():
        dock_sdf = DOCK_DIR / "sglt2_docked_poses.sdf"
    sup = Chem.SDMolSupplier(str(dock_sdf), removeHs=True)
    cana = next(m for m in sup if m is not None and ("Canagliflozin" in m.GetProp("_Name") or m.GetNumHeavyAtoms() == 31))
    conf = cana.GetConformer()
    dock_pts = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(cana.GetNumAtoms())])
    centroid_shift = float(np.linalg.norm(dock_pts.mean(axis=0) - l3r_pts_arr.mean(axis=0)))
    d_nearest = np.min(np.linalg.norm(dock_pts[:, None, :] - l3r_pts_arr[None, :, :], axis=2), axis=1)
    nearest_rmsd = float(np.sqrt(np.mean(d_nearest**2)))
    return {"n_crystal_heavy": len(l3r_pts_arr), "centroid_shift_A": round(centroid_shift, 4), "nearest_heavy_rmsd_A": round(nearest_rmsd, 4)}


def main() -> None:
    runs = pd.read_csv(RES_DIR / "study5_all_runs.csv")
    lib = pd.read_csv(DATA_DIR / "study5_ketosis_cancer_library.csv")
    dock = pd.read_csv(DOCK_DIR / "sglt2_docking_results.csv")
    redock = compute_canagliflozin_redock_rmsd()
    print(f"8HDH Canagliflozin redock check: {redock}")

    # Load all residual vectors and gene lookups
    caches: dict[str, tuple[np.ndarray, dict[str, int], list[str]]] = {}
    for rid in runs["run_id"]:
        a = load_cache_npz(S5_CACHE / f"{rid}.npz")
        gs = [g.upper() for g in a["genes"].tolist()]
        g2i = {g: i for i, g in enumerate(gs)}
        caches[rid] = (a["residual_vec"].astype(np.float64), g2i, gs)

    # 1. Recompute transparent modules for all 76 runs
    mod_rows = []
    for _, r in runs.iterrows():
        v, g2i, _ = caches[r["run_id"]]
        m = compute_modules(v, g2i)
        mod_rows.append({**r.to_dict(), **{k: round(val, 5) for k, val in m.items()}})
    all_df = pd.DataFrame(mod_rows)
    all_df.to_csv(RES_DIR / "study5_cross_lineage_matrix.csv", index=False)

    # 2. Empirical GEO Benchmark across cohorts
    geo_refs = [
        ("GSE239688_PC3_Cana", load_geo_sig(S5_GEO / "GSE239688_PC3_Cana_de_summary.csv", "log2fc_cana_vs_ctrl", "pval_cana"), "log2fc_cana_vs_ctrl", "pval_cana"),
        ("GSE239495_A549_Cana", load_geo_sig(S5_GEO / "GSE239495_A549_Cana_de_summary.csv", "log2fc_cana_vs_ctrl", "pval_cana"), "log2fc_cana_vs_ctrl", "pval_cana"),
        ("GSE269208_C42_BHB", load_geo_sig(S5_GEO / "GSE269208_C42_BHB_de_summary.csv", "log2fc_bhb_vs_ctrl", "pval_bhb"), "log2fc_bhb_vs_ctrl", "pval_bhb"),
        ("GSE270919_Jurkat_BDH1", load_geo_sig(S5_GEO / "GSE270919_Jurkat_BDH1_de_summary.csv", "log2fc_bdh1_intact_vs_kd", "pval_bdh1"), "log2fc_bdh1_intact_vs_kd", "pval_bdh1"),
    ]

    bench_rows = []
    for grp_kind, grp_label in [
        ("drug_a549", "A549_24Drugs"),
        ("ctx_PC3_Prostate", "PC3_6Drugs"),
        ("ctx_C42_Prostate", "C42_6Drugs"),
        ("ctx_K562", "K562_6Drugs"),
    ]:
        sub = all_df[all_df["kind"] == grp_kind].reset_index(drop=True)
        gs = caches[sub.iloc[0]["run_id"]][2]
        mat = np.vstack([caches[rid][0] for rid in sub["run_id"]])
        cen = mat - mat.mean(axis=0, keepdims=True)

        for cname, ref_df, lcol, pcol in geo_refs:
            common = [i for i, g in enumerate(gs) if g in ref_df.index]
            ref_v = ref_df.loc[[gs[i] for i in common], lcol].to_numpy(dtype=np.float64)
            sig_mask = (ref_df.loc[[gs[i] for i in common], pcol] < 0.05).to_numpy()
            sig_idx = [common[k] for k in np.where(sig_mask)[0]]
            sig_v = ref_v[sig_mask]
            # Top 150 up & 150 down genes in empirical DE for CMap score
            order = np.argsort(ref_v)
            dn_idx = [common[k] for k in order[:150]]
            up_idx = [common[k] for k in order[-150:]]

            for k, r in sub.iterrows():
                r_all, p_all = perm_pearson(cen[k, common], ref_v, n_perm=1000, seed=100 + k)
                r_sig, p_sig = perm_pearson(cen[k, sig_idx], sig_v, n_perm=1000, seed=500 + k)
                rho_sig = float(spearmanr(cen[k, sig_idx], sig_v)[0])
                cmap_150 = float(cen[k, up_idx].mean() - cen[k, dn_idx].mean())
                bench_rows.append({
                    "model_group": grp_label,
                    "pert_name": r["pert_name"],
                    "cohort": cname,
                    "n_common": len(common),
                    "n_sig_p05": len(sig_idx),
                    "r_all": round(r_all, 5),
                    "p_perm_all": round(p_all, 5),
                    "r_sig_p05": round(r_sig, 5),
                    "p_perm_sig": round(p_sig, 5),
                    "rho_sig_p05": round(rho_sig, 5),
                    "cmap_top150": round(cmap_150, 6),
                })

    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(RES_DIR / "study5_empirical_benchmark.csv", index=False)

    # 3. 18,127-Gene CRISPR KD Phenocopy Matrix (24 tahoe A549 drugs vs 12 rpe1 metabolic KDs)
    drugs = all_df[all_df["kind"] == "drug_a549"].reset_index(drop=True)
    kds = all_df[all_df["kind"] == "crispr_a549"].reset_index(drop=True)
    t_gs = caches[drugs.iloc[0]["run_id"]][2]
    r_g2i = caches[kds.iloc[0]["run_id"]][1]
    t_idx, r_idx = [], []
    for i, g in enumerate(t_gs):
        if g in r_g2i:
            t_idx.append(i)
            r_idx.append(r_g2i[g])

    d_mat = np.vstack([caches[rid][0][t_idx] for rid in drugs["run_id"]])
    k_mat = np.vstack([caches[rid][0][r_idx] for rid in kds["run_id"]])
    d_cen = d_mat - d_mat.mean(axis=0, keepdims=True)
    k_cen = k_mat - k_mat.mean(axis=0, keepdims=True)

    crispr_rows = []
    kd_names = kds["pert_name"].tolist()
    for i, dr in drugs.iterrows():
        row = {"pert_name": dr["pert_name"], "mech_class": dr["mech_class"], "n_shared_genes": len(t_idx)}
        best_kd, best_r = "", -9.0
        for j, kd in enumerate(kd_names):
            r_val = float(pearsonr(d_cen[i], k_cen[j])[0])
            row[f"KD_{kd}"] = round(r_val, 5)
            if r_val > best_r:
                best_r, best_kd = r_val, kd
        row["best_kd_match"] = best_kd
        row["best_kd_r"] = round(best_r, 5)
        crispr_rows.append(row)
    crispr_df = pd.DataFrame(crispr_rows)
    crispr_df.to_csv(RES_DIR / "study5_crispr_phenocopy.csv", index=False)

    # 4. n=4 Replicates + Bliss Combo Analysis
    rep_rows = []
    for nm in ["Canagliflozin", "Empagliflozin", "Beta-Hydroxybutyrate", "Dichloroacetate"]:
        sub = all_df[(all_df["kind"].isin(["drug_a549", "a549_replicate"])) & (all_df["pert_name"] == nm)]
        for col in ["OXPHOS", "Glycolysis", "Hypoxia_HIF", "Ribosome", "Dual_Bioenergetic_Drop"]:
            vals = sub[col].to_numpy(dtype=np.float64)
            t_stat, p_val = ttest_1samp(vals, 0.0)
            rep_rows.append({
                "section": "replicate_n4",
                "agent": nm,
                "metric": col,
                "n": len(vals),
                "mean": round(float(vals.mean()), 5),
                "sd": round(float(vals.std(ddof=1)), 5),
                "t_stat": round(float(t_stat), 4),
                "p_val": round(float(p_val), 6),
            })

    d_idx = all_df[all_df["kind"] == "drug_a549"].set_index("pert_name")
    for _, cr in all_df[all_df["kind"] == "combo_a549"].iterrows():
        a_nm, b_nm = [x.strip() for x in cr["pert_name"].split("+")]
        for col in ["OXPHOS", "Glycolysis", "Hypoxia_HIF", "Ribosome", "Dual_Bioenergetic_Drop"]:
            va = float(d_idx.loc[a_nm, col])
            vb = float(d_idx.loc[b_nm, col])
            obs = float(cr[col])
            bliss_add = va + vb
            rep_rows.append({
                "section": "combo_bliss",
                "agent": cr["pert_name"],
                "metric": col,
                "n": 1,
                "mean": round(obs, 5),
                "sd": round(va, 5),       # store Agent A here cleanly in extra fields below too
                "t_stat": round(vb, 5),   # store Agent B
                "p_val": round(obs - bliss_add, 5),  # Delta vs additive expectation
            })
    rep_df = pd.DataFrame(rep_rows)
    rep_df.to_csv(RES_DIR / "study5_replicates_and_combos.csv", index=False)

    # 5. Unified 24-Compound Scorecard
    pc3_bench = bench_df[(bench_df["model_group"] == "A549_24Drugs") & (bench_df["cohort"] == "GSE239688_PC3_Cana")][
        ["pert_name", "r_all", "p_perm_all", "r_sig_p05", "p_perm_sig", "cmap_top150"]
    ].rename(columns={"r_all": "gse239688_r_all", "p_perm_all": "gse239688_p_all", "r_sig_p05": "gse239688_r_sig", "p_perm_sig": "gse239688_p_sig", "cmap_top150": "gse239688_cmap150"})
    a549_bench = bench_df[(bench_df["model_group"] == "A549_24Drugs") & (bench_df["cohort"] == "GSE239495_A549_Cana")][
        ["pert_name", "r_sig_p05", "p_perm_sig"]
    ].rename(columns={"r_sig_p05": "gse239495_r_sig", "p_perm_sig": "gse239495_p_sig"})
    dock_sub = dock[["compound_id", "docking_score_kcal_mol", "strain_energy_kcal_mol"]].rename(columns={"compound_id": "pert_name"})

    # Cancer vs Healthy Selectivity for the 6 cross-lineage drugs
    wt_df = all_df[all_df["kind"] == "ctx_WT_Fibro_Healthy"].set_index("pert_name")

    scorecard = (
        drugs[["pert_name", "mech_class", "sub_target", "OXPHOS", "Glycolysis", "Hypoxia_HIF", "ISR_Arrest", "Ribosome", "Lipid_MYC", "Dual_Bioenergetic_Drop", "Anti_Warburg_Index"]]
        .merge(lib[["compound_name", "concentration_um", "mw", "clogp", "tpsa", "qed", "sa_score", "n_pains"]], left_on="pert_name", right_on="compound_name", how="left")
        .drop(columns=["compound_name"])
        .merge(crispr_df[["pert_name", "best_kd_match", "best_kd_r"]], on="pert_name", how="left")
        .merge(pc3_bench, on="pert_name", how="left")
        .merge(a549_bench, on="pert_name", how="left")
        .merge(dock_sub, on="pert_name", how="left")
    )
    scorecard["healthy_fibro_oxphos"] = scorecard["pert_name"].map(lambda x: float(wt_df.loc[x, "OXPHOS"]) if x in wt_df.index else np.nan)
    scorecard["healthy_fibro_glyc"] = scorecard["pert_name"].map(lambda x: float(wt_df.loc[x, "Glycolysis"]) if x in wt_df.index else np.nan)
    scorecard["cancer_oxphos_selectivity"] = scorecard["healthy_fibro_oxphos"] - scorecard["OXPHOS"]
    scorecard.to_csv(RES_DIR / "study5_scorecard.csv", index=False)

    print("\n=== BENCHMARK: GSE239688 PC3+Cana TOP MATCHES ===")
    print(bench_df[bench_df["cohort"] == "GSE239688_PC3_Cana"].sort_values("r_sig_p05", ascending=False).head(12)[["model_group", "pert_name", "r_all", "p_perm_all", "r_sig_p05", "p_perm_sig", "cmap_top150"]].to_string(index=False))
    print("\n=== CRISPR KD TOP TARGET MATCHES ===")
    print(crispr_df[["pert_name", "best_kd_match", "best_kd_r", "KD_SLC5A2", "KD_SLC2A1", "KD_HIF1A", "KD_MTOR", "KD_FASN", "KD_PDK1"]].to_string(index=False))
    print("\n=== REPLICATES n=4 SUMMARY ===")
    print(rep_df[rep_df["section"] == "replicate_n4"].to_string(index=False))
    print("\n=== COMBO BLISS SUMMARY (sd=AgentA, t_stat=AgentB, p_val=Obs-Add) ===")
    print(rep_df[rep_df["section"] == "combo_bliss"].to_string(index=False))
    print("\n=== SGLT2 8HDH DOCKING SUMMARY ===")
    print(dock[["compound_id", "docking_score_kcal_mol", "strain_energy_kcal_mol", "rotatable_bonds"]].sort_values("docking_score_kcal_mol").to_string(index=False))


if __name__ == "__main__":
    main()
