"""Step 4: Post-Analysis for Myelin Regeneration Study:
  - 6 biologically grounded transcriptional modules across all 76 runs
  - 1,000-permutation empirical benchmarking against 4 human GEO cohorts
  - 18,127-gene CRISPR knockdown phenocopy matrix (RRMS_OPC)
  - 4-neural-context reproducibility & ATP-myeloid pyroptosis rescue analysis
  - 3-target AutoDock Vina (6OHT EBP, 5CXV CHRM1, 3LD6 CYP51A1) structural integration
"""

from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.stats import pearsonr, ttest_1samp

from cache_utils import load_cache_npz

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-myelin-regeneration")
DATA_DIR = BASE / "data"
GEO_DIR = DATA_DIR / "geo_processed"
RES_DIR = BASE / "results"
CACHE_DIR = RES_DIR / "myelin_lfc_cache"

MODULES = {
    "Immature_OPC_Progenitor": ["SOX4", "SOX11", "PTPRZ1", "FABP7", "HOPX", "MARCKSL1", "TUBB2B", "TUBB2A", "RTN4", "VIM", "HES1", "ID2", "ID4"],
    "NRF2_Cytoprotection": ["HMOX1", "GDF15", "NQO1", "SLC7A11", "SQSTM1", "TXNRD1", "DHRS2", "MT1X", "MT2A", "ATF3", "DDIT4"],
    "Sterol_Mevalonate": ["HMGCR", "HMGCS1", "MSMO1", "SCD", "SQLE", "FDFT1", "INSIG1", "CYP51A1", "DHCR24", "ACAT2", "EBP", "LSS"],
    "Mito_Respiration": ["MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND5", "MT-CYB", "MT-ATP6"],
    "Inflam_Antigen_Myeloid": ["IL1B", "CASP1", "GSDMD", "NLRP3", "PYCARD", "CD74", "HLA-DRB5", "CIITA", "NFKBIA", "CXCL8", "CCL2", "TLR4", "C3", "SERPINA1"],
    "Oligo_ECM_Remodeling": ["BNIP3", "ADM", "PFKFB4", "CA2", "HACD3", "QKI", "ENPP2", "PLCG1", "TRIP6", "POSTN", "COL1A1", "COL6A1", "TIMP1"],
}


def perm_pearson(x: np.ndarray, y: np.ndarray, n_perm: int = 1000, seed: int = 42) -> tuple[float, float]:
    x_c = x - x.mean()
    y_c = y - y.mean()
    denom = float(np.sqrt(np.sum(x_c**2) * np.sum(y_c**2)))
    if denom == 0.0:
        return 0.0, 1.0
    r_obs = float(np.dot(x_c, y_c) / denom)
    rng = np.random.default_rng(seed)
    count = 0
    for _ in range(n_perm):
        r_p = float(np.dot(x_c, rng.permutation(y_c)) / denom)
        if (r_obs >= 0 and r_p >= r_obs) or (r_obs < 0 and r_p <= r_obs):
            count += 1
    return r_obs, float((count + 1) / (n_perm + 1))


def load_geo(fname: str, lcol: str, pcol: str) -> pd.DataFrame:
    df = pd.read_csv(GEO_DIR / fname).dropna(subset=["gene", lcol]).copy()
    df["g"] = df["gene"].astype(str).str.upper()
    df[pcol] = df[pcol].fillna(1.0)
    return df.groupby("g")[[lcol, pcol]].mean()


def redock_rmsd(pdb_path: Path, resname: str, docked_sdf: Path) -> dict[str, float]:
    from rdkit import Chem

    c_pts = []
    with open(pdb_path, encoding="utf-8") as f:
        for line in f:
            if line.startswith(("ATOM  ", "HETATM")) and line[17:20].strip() == resname and line[21] == "A":
                if line[76:78].strip() != "H":
                    c_pts.append([float(line[30:38]), float(line[38:46]), float(line[46:54])])
    c_arr = np.array(c_pts, dtype=np.float64)
    m = next(x for x in Chem.SDMolSupplier(str(docked_sdf), removeHs=True) if x is not None)
    conf = m.GetConformer()
    d_arr = np.array([[conf.GetAtomPosition(i).x, conf.GetAtomPosition(i).y, conf.GetAtomPosition(i).z] for i in range(m.GetNumAtoms())])
    shift = float(np.linalg.norm(d_arr.mean(axis=0) - c_arr.mean(axis=0)))
    nrmsd = float(np.sqrt(np.mean(np.min(np.linalg.norm(d_arr[:, None, :] - c_arr[None, :, :], axis=2), axis=1) ** 2)))
    return {"centroid_shift_A": round(shift, 4), "nearest_heavy_rmsd_A": round(nrmsd, 4)}


def main() -> None:
    runs = pd.read_csv(RES_DIR / "myelin_all_runs.csv")
    lib = pd.read_csv(DATA_DIR / "myelin_drug_library.csv")

    ebp_dock = pd.read_csv(RES_DIR / "docking_ebp" / "ebp_docking_results.csv")[["compound_id", "docking_score_kcal_mol", "strain_energy_kcal_mol"]].rename(
        columns={"compound_id": "pert_name", "docking_score_kcal_mol": "vina_ebp_6OHT", "strain_energy_kcal_mol": "strain_ebp"}
    )
    m1_dock = pd.read_csv(RES_DIR / "docking_chrm1" / "chrm1_docking_results.csv")[["compound_id", "docking_score_kcal_mol"]].rename(
        columns={"compound_id": "pert_name", "docking_score_kcal_mol": "vina_chrm1_5CXV"}
    )
    cyp_dock = pd.read_csv(RES_DIR / "docking_cyp51" / "cyp51_docking_results.csv")[["compound_id", "docking_score_kcal_mol"]].rename(
        columns={"compound_id": "pert_name", "docking_score_kcal_mol": "vina_cyp51_3LD6"}
    )
    print("Redock validation 6OHT U18666A:", redock_rmsd(DATA_DIR / "docking" / "6OHT_chainA.pdb", "MKM", RES_DIR / "docking_ebp" / "poses" / "U18666A_docked.sdf"))
    print("Redock validation 3LD6 Ketoconazole:", redock_rmsd(DATA_DIR / "docking" / "3LD6_chainA.pdb", "KKK", RES_DIR / "docking_cyp51" / "poses" / "Ketoconazole_docked.sdf"))

    caches: dict[str, tuple[np.ndarray, dict[str, int], list[str]]] = {}
    for rid in runs["run_id"]:
        a = load_cache_npz(CACHE_DIR / f"{rid}.npz")
        gs = [g.upper() for g in a["genes"].tolist()]
        caches[rid] = (a["residual_vec"].astype(np.float64), {g: i for i, g in enumerate(gs)}, gs)

    geo_refs = [
        ("GSE297672_Clem_vs_DMSO", load_geo("GSE297672_organoid_clemastine_de.csv", "log2fc_clem_vs_dmso", "pval_clem"), "log2fc_clem_vs_dmso", "pval_clem"),
        ("GSE297672_Remyel_vs_Demyel", load_geo("GSE297672_organoid_remyel_vs_demyel_de.csv", "log2fc_remyel_vs_demyel", "pval_remyel"), "log2fc_remyel_vs_demyel", "pval_remyel"),
        ("GSE268150_Pyroptosis_CLM_ATP", load_geo("GSE268150_clem_pyroptosis_de.csv", "log2fc_clm_atp_vs_atp", "pval_pyro"), "log2fc_clm_atp_vs_atp", "pval_pyro"),
        ("GSE330029_Healthy_OPC_Rescue", load_geo("GSE330029_ms_opc_de.csv", "log2fc_ctrl_rescue_target", "pval_ms"), "log2fc_ctrl_rescue_target", "pval_ms"),
        ("GSE298674_Astro_Remyel", load_geo("GSE298674_astro_remyel_de.csv", "log2fc_astro_remyel", "pvalue"), "log2fc_astro_remyel", "pvalue"),
    ]

    # Precompute fast index alignment per decoder dataset
    pyro_df = geo_refs[2][1]
    opc_df = geo_refs[3][1]

    # 1. All 76 runs enriched with clean modules & uncentered pyroptosis/OPC rescue alignment
    mod_rows = []
    for _, r in runs.iterrows():
        v, g2i, gs = caches[r["run_id"]]
        m = {k: float(v[[g2i[g] for g in mgs if g in g2i]].mean()) if any(g in g2i for g in mgs) else 0.0 for k, mgs in MODULES.items()}
        m["Progenitor_Exit"] = -m["Immature_OPC_Progenitor"]
        m["Anti_Pyro_OPC_Score"] = m["Progenitor_Exit"] + m["NRF2_Cytoprotection"] + m["Oligo_ECM_Remodeling"] - m["Inflam_Antigen_Myeloid"]

        c_py = [g2i[g] for g in pyro_df.index if g in g2i and pyro_df.loc[g, "pval_pyro"] < 0.05]
        py_v = pyro_df.loc[[gs[i] for i in c_py], "log2fc_clm_atp_vs_atp"].to_numpy()
        r_py_raw, p_py_raw = perm_pearson(v[c_py], py_v, n_perm=1000, seed=77) if np.std(v[c_py]) > 0 else (0.0, 1.0)

        c_op = [g2i[g] for g in opc_df.index if g in g2i and opc_df.loc[g, "pval_ms"] < 0.05]
        op_v = opc_df.loc[[gs[i] for i in c_op], "log2fc_ctrl_rescue_target"].to_numpy()
        r_op_raw, p_op_raw = perm_pearson(v[c_op], op_v, n_perm=1000, seed=88) if np.std(v[c_op]) > 0 else (0.0, 1.0)

        mod_rows.append({
            **r.to_dict(),
            "n_active_genes": int(r["n_up"] + r["n_down"]),
            **{k: round(val, 5) for k, val in m.items()},
            "r_pyro_uncentered": round(r_py_raw, 5),
            "p_pyro_uncentered": round(p_py_raw, 5),
            "r_opc_rescue_uncentered": round(r_op_raw, 5),
            "p_opc_rescue_uncentered": round(p_op_raw, 5),
        })
    all_df = pd.DataFrame(mod_rows)
    all_df.to_csv(RES_DIR / "myelin_cross_lineage_matrix.csv", index=False)

    # 2. Mean-centered Empirical GEO Benchmark across cohorts (filtering active runs >= 60 genes for clean centering)
    bench_rows = []
    for grp_kind, grp_label in [
        ("drug_rrms_opc", "RRMS_OPC_Drugs"),
        ("ctx_SPMS_OPC", "SPMS_OPC_6Drugs"),
        ("ctx_Demyel_Organoid", "Demyel_Organoid_6Drugs"),
        ("ctx_Ctrl_OPC", "Ctrl_OPC_6Drugs"),
        ("ctx_ATP_Myeloid", "ATP_Myeloid_6Drugs"),
        ("ctx_Reactive_Astrocyte", "Reactive_Astrocyte_6Drugs"),
    ]:
        sub = all_df[(all_df["kind"] == grp_kind) & (all_df["n_active_genes"] >= 60)].reset_index(drop=True)
        gs = caches[sub.iloc[0]["run_id"]][2]
        mat = np.vstack([caches[rid][0] for rid in sub["run_id"]])
        cen = mat - mat.mean(axis=0, keepdims=True)
        for cname, rdf, lcol, pcol in geo_refs:
            common = [i for i, g in enumerate(gs) if g in rdf.index]
            rv = rdf.loc[[gs[i] for i in common], lcol].to_numpy()
            sig_mask = (rdf.loc[[gs[i] for i in common], pcol] < 0.05).to_numpy()
            sig_idx = [common[k] for k in np.where(sig_mask)[0]]
            sv = rv[sig_mask]
            order = np.argsort(rv)
            dn_idx = [common[k] for k in order[:150]]
            up_idx = [common[k] for k in order[-150:]]
            for k, r in sub.iterrows():
                r_all, p_all = perm_pearson(cen[k, common], rv, n_perm=1000, seed=100 + k)
                r_sig, p_sig = perm_pearson(cen[k, sig_idx], sv, n_perm=1000, seed=500 + k)
                cmap = float(cen[k, up_idx].mean() - cen[k, dn_idx].mean())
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
                    "cmap_top150": round(cmap, 6),
                })
    bench_df = pd.DataFrame(bench_rows)
    bench_df.to_csv(RES_DIR / "myelin_empirical_benchmark.csv", index=False)

    # 3. 18,127-gene CRISPR KD phenocopy matrix (excluding ultra-sparse <60-gene runs)
    drugs = all_df[(all_df["kind"] == "drug_rrms_opc") & (all_df["n_active_genes"] >= 60)].reset_index(drop=True)
    kds = all_df[(all_df["kind"] == "crispr_rrms_opc") & (all_df["n_active_genes"] >= 60)].reset_index(drop=True)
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
    kd_names = kds["pert_name"].tolist()
    crispr_rows = []
    for i, dr in drugs.iterrows():
        row = {"pert_name": dr["pert_name"], "mech_class": dr["mech_class"], "n_shared_genes": len(t_idx)}
        best_kd, best_r = "", -9.0
        for j, kd in enumerate(kd_names):
            rv = float(pearsonr(d_cen[i], k_cen[j])[0])
            row[f"KD_{kd}"] = round(rv, 5)
            if rv > best_r:
                best_r, best_kd = rv, kd
        row["best_kd_match"] = best_kd
        row["best_kd_r"] = round(best_r, 5)
        crispr_rows.append(row)
    crispr_df = pd.DataFrame(crispr_rows)
    crispr_df.to_csv(RES_DIR / "myelin_crispr_phenocopy.csv", index=False)

    # 4. 4-Neural Context Replicates (n=4 per core6 drug) & Combination Pyroptosis Rescue
    combo_rep_rows = []
    core6 = ["Clemastine", "Bazedoxifene", "TASIN-1", "Sobetirome", "Miconazole", "JNJ-47965567"]
    neural_kinds = ["drug_rrms_opc", "ctx_SPMS_OPC", "ctx_Demyel_Organoid", "ctx_Ctrl_OPC"]
    for ag in core6:
        sub = all_df[(all_df["kind"].isin(neural_kinds)) & (all_df["pert_name"] == ag)]
        for col in ["Progenitor_Exit", "Oligo_ECM_Remodeling", "Sterol_Mevalonate", "r_pyro_uncentered", "r_opc_rescue_uncentered"]:
            vals = sub[col].to_numpy(dtype=np.float64)
            ts, pv = ttest_1samp(vals, 0.0)
            combo_rep_rows.append({
                "section": "neural_n4",
                "context_id": "4_Neural_Contexts",
                "agent": ag,
                "metric": col,
                "n": len(vals),
                "mean_or_obs": round(float(vals.mean()), 5),
                "sd_or_expected": round(float(vals.std(ddof=1)), 5),
                "stat_or_delta": round(float(ts), 4),
                "p_val": round(float(pv), 6),
            })

    # Combo Bliss vs Additive Comparison
    mono_rrms = all_df[all_df["kind"] == "drug_rrms_opc"].set_index("pert_name")
    mono_atp = all_df[all_df["kind"] == "ctx_ATP_Myeloid"].set_index("pert_name")
    for _, cr in all_df[all_df["stage"] == "Stage2B_Combos"].iterrows():
        a_nm, b_nm = [x.strip() for x in cr["pert_name"].split("+")]
        ref_tbl = mono_rrms if cr["context_id"] == "RRMS_OPC" else mono_atp
        for col in ["Progenitor_Exit", "Oligo_ECM_Remodeling", "Inflam_Antigen_Myeloid", "r_pyro_uncentered", "r_opc_rescue_uncentered"]:
            obs = float(cr[col])
            va = float(ref_tbl.loc[a_nm, col]) if a_nm in ref_tbl.index else np.nan
            vb = float(ref_tbl.loc[b_nm, col]) if b_nm in ref_tbl.index else np.nan
            exp = va + vb if not (np.isnan(va) or np.isnan(vb)) else np.nan
            combo_rep_rows.append({
                "section": f"combo_{cr['context_id']}",
                "context_id": cr["context_id"],
                "agent": cr["pert_name"],
                "metric": col,
                "n": 1,
                "mean_or_obs": round(obs, 5),
                "sd_or_expected": round(exp, 5) if not np.isnan(exp) else np.nan,
                "stat_or_delta": round(obs - va, 5),  # delta vs primary agent A (Clemastine/Bazedoxifene/Metformin)
                "p_val": round(float(cr["p_pyro_uncentered"]), 5) if "pyro" in col else np.nan,
            })
    cr_df = pd.DataFrame(combo_rep_rows)
    cr_df.to_csv(RES_DIR / "myelin_combos_and_replicates.csv", index=False)

    # 5. Master 24-Compound Scorecard
    sc = (
        all_df[all_df["kind"] == "drug_rrms_opc"][
            ["pert_name", "mech_class", "sub_target", "n_active_genes", "Progenitor_Exit", "Sterol_Mevalonate", "NRF2_Cytoprotection", "Oligo_ECM_Remodeling", "Inflam_Antigen_Myeloid", "Anti_Pyro_OPC_Score", "r_pyro_uncentered", "p_pyro_uncentered", "r_opc_rescue_uncentered", "p_opc_rescue_uncentered"]
        ]
        .merge(lib[["compound_name", "pubchem_cid", "concentration_um", "mw", "clogp", "tpsa", "qed", "sa_score", "n_pains", "n_brenk"]], left_on="pert_name", right_on="compound_name", how="left")
        .drop(columns=["compound_name"])
        .merge(crispr_df[["pert_name", "best_kd_match", "best_kd_r"]], on="pert_name", how="left")
        .merge(ebp_dock, on="pert_name", how="left")
        .merge(m1_dock, on="pert_name", how="left")
        .merge(cyp_dock, on="pert_name", how="left")
    )
    sc["ebp_over_chrm1_selectivity"] = (sc["vina_chrm1_5CXV"] - sc["vina_ebp_6OHT"]).round(3)  # positive = tighter EBP than CHRM1
    sc.to_csv(RES_DIR / "myelin_scorecard.csv", index=False)

    print("\n=== EMPIRICAL BENCHMARKS: TOP MATCHES PER COHORT ===")
    for coh in bench_df["cohort"].unique():
        sub = bench_df[bench_df["cohort"] == coh].sort_values("r_sig_p05", ascending=False)
        print(f"\nCohort: {coh}")
        print(pd.concat([sub.head(4), sub.tail(3)])[["model_group", "pert_name", "r_sig_p05", "p_perm_sig", "cmap_top150"]].to_string(index=False))

    print("\n=== 4-NEURAL-CONTEXT REPLICATES (mean +- SD) ===")
    print(cr_df[cr_df["section"] == "neural_n4"].to_string(index=False))

    print("\n=== CLEMASTINE PYROPTOSIS RESCUE COMBOS ===")
    print(cr_df[cr_df["metric"].isin(["r_pyro_uncentered", "Oligo_ECM_Remodeling", "Progenitor_Exit"]) & (cr_df["section"].str.startswith("combo_"))].to_string(index=False))

    print("\n=== DUAL-TARGET DOCKING (EBP 6OHT vs CHRM1 5CXV vs CYP51A1 3LD6) ===")
    print(sc.dropna(subset=["vina_ebp_6OHT"])[["pert_name", "vina_ebp_6OHT", "strain_ebp", "vina_chrm1_5CXV", "vina_cyp51_3LD6", "ebp_over_chrm1_selectivity"]].sort_values("vina_ebp_6OHT").to_string(index=False))


if __name__ == "__main__":
    main()
