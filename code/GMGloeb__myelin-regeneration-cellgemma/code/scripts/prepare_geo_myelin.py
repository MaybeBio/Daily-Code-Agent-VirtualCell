"""Step 1: Download and preprocess 4 empirical human remyelination / MS GEO cohorts:
  1. GSE297672 (Sci Transl Med 2025, PMID 40929244): Human Myelinated Brain Organoids + Microglia
     - Remyelination vs Demyelination DE
     - Clemastine 1 uM vs DMSO DE
     - Demyelinated +MG TPM baseline profile
  2. GSE268150 (J Clin Invest 2025, PMID 40371642): Human Clemastine + ATP Pyroptosis (TRAP-MS)
     - Paired ATP+CLM vs ATP pyroptosis DE signature
     - ATP-primed innate myeloid baseline profile
  3. GSE330029 (Neuron 2026, PMID 42567160): Human iPSC-Derived OPCs (Healthy, RRMS, SPMS; n=108)
     - Healthy Ctrl OPC, RRMS OPC, and SPMS OPC baselines
     - MS (RRMS+SPMS) vs Healthy Ctrl OPC differential signature
  4. GSE298674: Human iPSC-Derived Astrocytes (shCLCN2 vs shCtrl)
     - Astrocytic myelin-permissive DE signature & reactive shCtrl astrocyte baseline
"""

from __future__ import annotations

import gzip
import io
import re
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from scipy.stats import ttest_ind, ttest_rel

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-myelin-regeneration")
RAW = BASE / "data" / "geo_raw"
OUT = BASE / "data" / "geo_processed"
RAW.mkdir(parents=True, exist_ok=True)
OUT.mkdir(parents=True, exist_ok=True)


def fetch_bytes(url: str, dest: Path) -> bytes:
    if dest.exists() and dest.stat().st_size > 0:
        return dest.read_bytes()
    r = requests.get(url, timeout=60)
    r.raise_for_status()
    dest.write_bytes(r.content)
    return r.content


def process_gse297672() -> None:
    print("Processing GSE297672 (Human Myelinated Brain Organoids)...")
    b1 = fetch_bytes(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297672/suppl/GSE297672_PS-13893_refseq_tpm.gct.gz",
        RAW / "GSE297672_PS-13893_refseq_tpm.gct.gz",
    )
    b2 = fetch_bytes(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE297nnn/GSE297672/suppl/GSE297672_PS-22410_refseq_tpm.gct.gz",
        RAW / "GSE297672_PS-22410_refseq_tpm.gct.gz",
    )
    with gzip.GzipFile(fileobj=io.BytesIO(b1)) as gz:
        g1 = pd.read_csv(gz, sep="\t", skiprows=2)
    with gzip.GzipFile(fileobj=io.BytesIO(b2)) as gz:
        g2 = pd.read_csv(gz, sep="\t", skiprows=2)

    # PS-13893 mapping verified from GSM metadata:
    demyel_cols_1 = ["Readout_2", "Readout_9", "Readout_16"]
    remyel_cols_1 = ["Readout_3", "Readout_10", "Readout_17"]
    dmso_cols_1 = ["Readout_4", "Readout_11", "Readout_18"]
    clem_cols_1 = ["Readout_5", "Readout_12", "Readout_19"]
    ctrl_cols_1 = ["Readout_1", "Readout_8", "Readout_15"]

    g1 = g1.dropna(subset=["Description"]).copy()
    g1["gene"] = g1["Description"].astype(str).str.upper()
    g1_grp = g1.groupby("gene")[ctrl_cols_1 + demyel_cols_1 + remyel_cols_1 + dmso_cols_1 + clem_cols_1].mean()
    # Filter expressed genes (max group mean TPM >= 1.0)
    expr_mask = g1_grp.max(axis=1) >= 1.0
    g1_exp = g1_grp[expr_mask]

    # 1. Clemastine 1 uM vs Remyelination DMSO (+MG)
    log_clem = np.log2(g1_exp[clem_cols_1].to_numpy() + 1.0)
    log_dmso = np.log2(g1_exp[dmso_cols_1].to_numpy() + 1.0)
    lfc_clem = log_clem.mean(axis=1) - log_dmso.mean(axis=1)
    _, p_clem = ttest_ind(log_clem, log_dmso, axis=1, equal_var=False)
    clem_df = pd.DataFrame({
        "gene": g1_exp.index,
        "log2fc_clem_vs_dmso": lfc_clem,
        "pval_clem": np.nan_to_num(p_clem, nan=1.0),
        "dmso_tpm": g1_exp[dmso_cols_1].mean(axis=1).to_numpy(),
        "clem_tpm": g1_exp[clem_cols_1].mean(axis=1).to_numpy(),
    })
    clem_df.to_csv(OUT / "GSE297672_organoid_clemastine_de.csv", index=False)

    # 2. Remyelination vs Demyelination in PS-22410 (+MG) + PS-13893 (+MG)
    g2 = g2.dropna(subset=["Description"]).copy()
    g2["gene"] = g2["Description"].astype(str).str.upper()
    ctrl2 = ["BioNi37A_4Control_10C_MG_Rep1", "BioNi37A_4Control_10C_MG_Rep2", "BioNi37A_4Control_10C_MG_Rep3"]
    demyel2 = ["BioNi37A_5LPC_Demyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep1", "BioNi37A_5LPC_Demyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep2", "BioNi37A_5LPC_Demyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep3"]
    remyel2 = ["BioNi37A_6Remyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep1", "BioNi37A_6Remyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep2", "BioNi37A_6Remyelination_10C_MG_LPC_Conc_0_1mM_D_3div_Rep3"]
    g2_grp = g2.groupby("gene")[ctrl2 + demyel2 + remyel2].mean()
    common_g = g1_grp.index.intersection(g2_grp.index)
    # Pooled within-batch centered contrast (PS-13893 + PS-22410, n=6 per arm)
    sub1 = g1_grp.loc[common_g]
    sub2 = g2_grp.loc[common_g]
    keep = (sub1.max(axis=1) >= 1.0) | (sub2.max(axis=1) >= 1.0)
    sub1, sub2 = sub1[keep], sub2[keep]
    d1 = np.log2(sub1[remyel_cols_1].to_numpy() + 1.0) - np.log2(sub1[demyel_cols_1].to_numpy() + 1.0).mean(axis=1, keepdims=True)
    c1 = np.log2(sub1[demyel_cols_1].to_numpy() + 1.0) - np.log2(sub1[demyel_cols_1].to_numpy() + 1.0).mean(axis=1, keepdims=True)
    d2 = np.log2(sub2[remyel2].to_numpy() + 1.0) - np.log2(sub2[demyel2].to_numpy() + 1.0).mean(axis=1, keepdims=True)
    c2 = np.log2(sub2[demyel2].to_numpy() + 1.0) - np.log2(sub2[demyel2].to_numpy() + 1.0).mean(axis=1, keepdims=True)
    rem_mat = np.hstack([d1, d2])
    dem_mat = np.hstack([c1, c2])
    lfc_rem = rem_mat.mean(axis=1)
    _, p_rem = ttest_ind(rem_mat, dem_mat, axis=1, equal_var=False)
    rem_df = pd.DataFrame({
        "gene": sub1.index,
        "log2fc_remyel_vs_demyel": lfc_rem,
        "pval_remyel": np.nan_to_num(p_rem, nan=1.0),
    })
    rem_df.to_csv(OUT / "GSE297672_organoid_remyel_vs_demyel_de.csv", index=False)

    # Save Organoid Demyelinated + Healthy + Clemastine TPM baselines
    base_df = pd.DataFrame({
        "gene": common_g,
        "org_ctrl_tpm": 0.5 * (g1_grp.loc[common_g, ctrl_cols_1].mean(axis=1) + g2_grp.loc[common_g, ctrl2].mean(axis=1)).to_numpy(),
        "org_demyel_tpm": 0.5 * (g1_grp.loc[common_g, demyel_cols_1].mean(axis=1) + g2_grp.loc[common_g, demyel2].mean(axis=1)).to_numpy(),
        "org_remyel_tpm": 0.5 * (g1_grp.loc[common_g, remyel_cols_1].mean(axis=1) + g2_grp.loc[common_g, remyel2].mean(axis=1)).to_numpy(),
    })
    base_df.to_csv(OUT / "GSE297672_organoid_baselines.csv", index=False)
    idx_r = rem_df.set_index("gene")
    assert float(idx_r.loc["HMGCR", "log2fc_remyel_vs_demyel"]) > 0.0 and float(idx_r.loc["CYP51A1", "log2fc_remyel_vs_demyel"]) > 0.0, "Sterol remyelination axis should increase!"
    print(f"  GSE297672 saved: Clem DE n={len(clem_df)} (p<0.05: {(clem_df['pval_clem']<0.05).sum()}); Remyel vs Demyel n={len(rem_df)} (p<0.05: {(rem_df['pval_remyel']<0.05).sum()}); HMGCR LFC={idx_r.loc['HMGCR','log2fc_remyel_vs_demyel']:+.3f}, CYP51A1 LFC={idx_r.loc['CYP51A1','log2fc_remyel_vs_demyel']:+.3f}")


def process_gse268150() -> None:
    print("Processing GSE268150 (Clemastine + ATP Pyroptosis, TRAP-MS)...")
    b = fetch_bytes(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE268nnn/GSE268150/suppl/GSE268150_normalized_counts.txt.gz",
        RAW / "GSE268150_normalized_counts.txt.gz",
    )
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        df = pd.read_csv(gz, sep="\t")
    df = df.dropna(subset=["Symbol"]).copy()
    df["gene"] = df["Symbol"].astype(str).str.upper()

    con_cols = ["X04196", "X04201", "X04206"]
    atp_cols = ["X04198", "X04203", "X04208"]
    clm_cols = ["X04199", "X04204", "X04209"]
    grp = df.groupby("gene")[con_cols + atp_cols + clm_cols].mean()
    print("  GSE268150 value range:", round(float(grp.min().min()), 2), "to", round(float(grp.max().max()), 2))
    # Paired log2 normalized counts (clm_cols - atp_cols)
    keep = grp.max(axis=1) > 1.0
    grp = grp[keep]
    atp_m = grp[atp_cols].to_numpy()
    clm_m = grp[clm_cols].to_numpy()
    lfc = (clm_m - atp_m).mean(axis=1)
    _, pval = ttest_rel(clm_m, atp_m, axis=1)
    de = pd.DataFrame({
        "gene": grp.index,
        "log2fc_clm_atp_vs_atp": lfc,
        "pval_pyro": np.nan_to_num(pval, nan=1.0),
        "ctrl_log2": grp[con_cols].mean(axis=1).to_numpy(),
        "atp_log2": grp[atp_cols].mean(axis=1).to_numpy(),
        "atp_clm_log2": grp[clm_cols].mean(axis=1).to_numpy(),
    })
    de.to_csv(OUT / "GSE268150_clem_pyroptosis_de.csv", index=False)

    # Linear scale baselines (2**x - 1 clipped >= 0) for CellGemma custom normalization
    base = pd.DataFrame({
        "gene": grp.index,
        "myeloid_ctrl_lin": np.maximum(0.0, np.power(2.0, grp[con_cols].mean(axis=1).to_numpy()) - 1.0),
        "myeloid_atp_lin": np.maximum(0.0, np.power(2.0, grp[atp_cols].mean(axis=1).to_numpy()) - 1.0),
    })
    base.to_csv(OUT / "GSE268150_myeloid_baselines.csv", index=False)
    idx = de.set_index("gene")
    for mk in ["IL1B", "NLRP3", "CASP1", "GSDMD"]:
        if mk in idx.index:
            print(f"    {mk:6s} ATP+CLM vs ATP LFC = {idx.loc[mk, 'log2fc_clm_atp_vs_atp']:+.3f} (p={idx.loc[mk, 'pval_pyro']:.4f})")
    print(f"  GSE268150 saved: n={len(de)} genes (p<0.05: {(de['pval_pyro']<0.05).sum()})")


def process_gse330029() -> None:
    print("Processing GSE330029 (Human iPSC-Derived OPCs: Control, RRMS, SPMS)...")
    soft_txt = requests.get("https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE330029&targ=gsm&form=text&view=full", timeout=30).text
    ctrl_libs, rrms_libs, spms_libs = [], [], []
    cur_t, cur_lib = "", ""
    for line in soft_txt.splitlines():
        if line.startswith("^SAMPLE ="):
            cur_t, cur_lib = "", ""
        elif line.startswith("!Sample_title ="):
            cur_t = line.split("=", 1)[1].strip()
        elif line.startswith("!Sample_description =") and "Library name:" in line:
            m = re.search(r"(TDR72Z_\d+)_", line)
            if m:
                cur_lib = m.group(1)
        if cur_t and cur_lib and "excluded from analysis" not in cur_t.lower():
            if "control_" in cur_t:
                ctrl_libs.append(cur_lib)
            elif "RRMS_" in cur_t:
                rrms_libs.append(cur_lib)
            elif "SPMS_" in cur_t:
                spms_libs.append(cur_lib)
            cur_lib = ""

    ctrl_libs = sorted(set(ctrl_libs))
    rrms_libs = sorted(set(rrms_libs))
    spms_libs = sorted(set(spms_libs))
    print(f"  Included GSM libraries -> Ctrl={len(ctrl_libs)}, RRMS={len(rrms_libs)}, SPMS={len(spms_libs)}")

    b = fetch_bytes(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE330nnn/GSE330029/suppl/GSE330029_Expression_matrix.tsv.gz",
        RAW / "GSE330029_Expression_matrix.tsv.gz",
    )
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        df = pd.read_csv(gz, sep="\t")
    df = df.dropna(subset=["gene_name"]).copy()
    df["gene"] = df["gene_name"].astype(str).str.upper()

    ctrl_c = [f"{k}_cpm" for k in ctrl_libs if f"{k}_cpm" in df.columns]
    rrms_c = [f"{k}_cpm" for k in rrms_libs if f"{k}_cpm" in df.columns]
    spms_c = [f"{k}_cpm" for k in spms_libs if f"{k}_cpm" in df.columns]
    grp = df.groupby("gene")[ctrl_c + rrms_c + spms_c].mean()
    keep = grp.max(axis=1) >= 1.0
    grp_exp = grp[keep]

    ms_cols = rrms_c + spms_c
    l_ms = np.log2(grp_exp[ms_cols].to_numpy() + 1.0)
    l_ct = np.log2(grp_exp[ctrl_c].to_numpy() + 1.0)
    lfc_ms_vs_ctrl = l_ms.mean(axis=1) - l_ct.mean(axis=1)
    _, p_ms = ttest_ind(l_ms, l_ct, axis=1, equal_var=False)
    l_spms = np.log2(grp_exp[spms_c].to_numpy() + 1.0)
    lfc_spms = l_spms.mean(axis=1) - l_ct.mean(axis=1)
    _, p_spms = ttest_ind(l_spms, l_ct, axis=1, equal_var=False)

    de = pd.DataFrame({
        "gene": grp_exp.index,
        "log2fc_ms_vs_ctrl": lfc_ms_vs_ctrl,
        "log2fc_ctrl_rescue_target": -lfc_ms_vs_ctrl,  # Positive = restores Healthy OPC from MS OPC state
        "pval_ms": np.nan_to_num(p_ms, nan=1.0),
        "log2fc_spms_vs_ctrl": lfc_spms,
        "pval_spms": np.nan_to_num(p_spms, nan=1.0),
    })
    de.to_csv(OUT / "GSE330029_ms_opc_de.csv", index=False)

    base = pd.DataFrame({
        "gene": grp.index,
        "ctrl_opc_cpm": grp[ctrl_c].mean(axis=1).to_numpy(),
        "rrms_opc_cpm": grp[rrms_c].mean(axis=1).to_numpy(),
        "spms_opc_cpm": grp[spms_c].mean(axis=1).to_numpy(),
    })
    base.to_csv(OUT / "GSE330029_opc_baselines.csv", index=False)
    print(f"  GSE330029 saved: n={len(de)} expressed genes (p<0.05 MS vs Ctrl: {(de['pval_ms']<0.05).sum()}, SPMS: {(de['pval_spms']<0.05).sum()})")


def process_gse298674() -> None:
    print("Processing GSE298674 (Human iPSC-Derived Astrocytes shCLCN2 vs shCtrl)...")
    b = fetch_bytes(
        "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE298nnn/GSE298674/suppl/GSE298674_raw-count.txt.gz",
        RAW / "GSE298674_raw-count.txt.gz",
    )
    with gzip.GzipFile(fileobj=io.BytesIO(b)) as gz:
        df = pd.read_csv(gz, sep="\t")
    df = df.dropna(subset=["Anno", "log2FoldChange"]).copy()
    df["gene"] = df["Anno"].astype(str).str.upper()
    # Notice sign check: SPP1/CD44 downregulated when CLCN2 is knocked down (remyelinating)!
    grp = df.groupby("gene")[["shCtrl-1", "shCtrl-2", "shCtrl-3", "shCLCN2-1", "shCLCN2-2", "shCLCN2-3", "log2FoldChange", "pvalue", "padj"]].mean().reset_index()
    # Check empirical sign of SPP1 & CLCN2
    idx = grp.set_index("gene")
    raw_clcn2 = float(idx.loc["CLCN2", "log2FoldChange"])
    raw_spp1 = float(idx.loc["SPP1", "log2FoldChange"])
    print(f"  GSE298674 raw log2FoldChange: CLCN2={raw_clcn2:+.3f}, SPP1={raw_spp1:+.3f}")
    # Ensure positive = shCLCN2 (remyelination-permissive state) vs shCtrl
    sign = -1.0 if raw_clcn2 > 0 else 1.0
    grp["log2fc_astro_remyel"] = sign * grp["log2FoldChange"]
    grp["astro_shctrl_mean"] = grp[["shCtrl-1", "shCtrl-2", "shCtrl-3"]].mean(axis=1)
    grp[["gene", "log2fc_astro_remyel", "pvalue", "padj", "astro_shctrl_mean"]].to_csv(OUT / "GSE298674_astro_remyel_de.csv", index=False)
    print(f"  GSE298674 saved: n={len(grp)} genes (p<0.05: {(grp['pvalue']<0.05).sum()}), signed SPP1={float(grp.set_index('gene').loc['SPP1','log2fc_astro_remyel']):+.3f}")


def main() -> None:
    process_gse297672()
    process_gse268150()
    process_gse330029()
    process_gse298674()
    print("\nAll 4 empirical human myelin regeneration GEO cohorts preprocessed cleanly!")


if __name__ == "__main__":
    main()
