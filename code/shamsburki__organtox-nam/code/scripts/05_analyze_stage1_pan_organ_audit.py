"""Step 5: Analyze Stage 1 Pan-Organ Human Operating-Envelope Audit (19 Lineages x 12 Probes = 228 Runs).

Computes:
1. Complete 19-lineage x 12-probe collapse rate, output length, sign-balance (+only collapse),
   and canonical mechanistic pathway recovery matrix (including paired KPMP scRNA vs snRNA PT control).
2. Lineage-class statistical comparisons (Epithelial vs Hematopoietic/Immune vs Vascular/Mesenchymal vs Excitable).
3. Zero-Shot Pre-Inference OOD Reliability Gate predicting silent model collapse BEFORE inference,
   validated under strict 19-fold Leave-One-Lineage-Out (LOLO) cross-validation.
4. Publication-grade 3-panel Figure 1: Human Body Map of Virtual Cell Reliability.
"""

from __future__ import annotations

import json
import shutil
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import GroupKFold
from sklearn.preprocessing import StandardScaler

from cisprotect.evaluation.metrics import rank_list_to_signed_scores, signature_activity_score

OX_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = OX_ROOT / "data" / "processed"
PROMPT_DIR = OX_ROOT / "data" / "prompts"
PRED_DIR = OX_ROOT / "data" / "predictions"
RES_DIR = OX_ROOT / "results"
RES_DIR.mkdir(parents=True, exist_ok=True)
ARTIFACT_DIR = Path("/Users/shams/.gemini/antigravity/brain/0eaffae2-d64c-41ec-bbf7-6c5be5012dde")

# Canonical mechanistic pathway gene sets for Stage 1 fidelity verification
PATHWAYS: dict[str, list[str]] = {
    "IFNG_ISG": ["STAT1", "IRF1", "B2M", "PSMB8", "PSMB9", "TAP1", "HLA-DRA", "HLA-B", "GBP1", "ISG15", "CXCL9", "CXCL10", "IFITM1", "IFITM3"],
    "TNF_NFKB": ["NFKBIA", "NFKB1", "NFKB2", "RELB", "TNFAIP3", "TRAF1", "BIRC3", "ICAM1", "CCL2", "CXCL8", "CD83", "SOD2"],
    "HDAC_RESPONSE": ["DHRS2", "HMGCS1", "HSPA5", "INSIG1", "DNAJB1", "IDI1", "TUBA1A", "FOS", "CDKN1A", "GDF15", "H3-3B"],
    "P53_DDR_APOP": ["CDKN1A", "MDM2", "BTG2", "GADD45A", "GDF15", "BAX", "BBC3", "PMAIP1", "FDXR", "SESN1", "DDB2", "FAS", "TNFRSF10B"],
    "MITO_ER_STRESS": ["DDIT3", "ATF3", "ATF4", "HSPA5", "HMOX1", "GDF15", "CHAC1", "SLC7A11", "TRIB3", "ASNS", "XBP1", "TXNIP"],
    "MITO_OXPHOS_DN": ["MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND3", "MT-ND4", "MT-ND4L", "MT-ATP6", "MT-CYB"],
    "CELL_CYCLE_DN": ["MKI67", "TOP2A", "CDK1", "CCNB1", "CCNA2", "BIRC5", "AURKA", "AURKB", "PCNA", "MYC", "E2F1"],
}

EXPECTED_PATHWAY = {
    "cytokine_IFNG": "IFNG_ISG",
    "cytokine_TNF": "TNF_NFKB",
    "Panobinostat_0.5uM": "HDAC_RESPONSE",
    "Doxorubicin_1uM": "P53_DDR_APOP",
    "Troglitazone_10uM": "MITO_ER_STRESS",
    "Acetaminophen_10uM": "MITO_ER_STRESS",
    "Cisapride_1uM": "MITO_ER_STRESS",
    "Clozapine_10uM": "MITO_ER_STRESS",
    "Cisplatin_10uM": "P53_DDR_APOP",
    "Cyclosporine_1uM": "MITO_ER_STRESS",
    "ValproicAcid_10uM": "HDAC_RESPONSE",
    "Famotidine_1uM": "MITO_ER_STRESS",
}


def main() -> None:
    pred_path = PRED_DIR / "stage1_pan_organ_228_preds.jsonl"
    preds = [json.loads(l) for l in pred_path.open("r", encoding="utf-8") if l.strip()]
    ood = pd.read_csv(PROC_DIR / "stage1_lineage_ood_features.csv")

    rows = []
    for r in preds:
        up, dn = r["up_genes"], r["down_genes"]
        n_up, n_dn = len(up), len(dn)
        tot = n_up + n_dn
        # Define silent generation collapse rigorously: <100 total genes OR complete loss of downregulated genes (n_down == 0)
        is_collapsed = (tot < 100) or (n_dn == 0)
        is_plus_only = (n_up > 0) and (n_dn == 0)
        gs = rank_list_to_signed_scores(up, dn)

        exp_pw = EXPECTED_PATHWAY.get(r["probe_id"], "MITO_ER_STRESS")
        pw_scores = {k: round(signature_activity_score(gs, gset), 4) for k, gset in PATHWAYS.items()}
        exp_hits = sorted(set(up) & set(PATHWAYS[exp_pw]))

        rows.append({
            "prompt_id": r["prompt_id"],
            "lineage_id": r["lineage_id"],
            "organ": r["organ"],
            "lineage_class": r["lineage_class"],
            "probe_id": r["probe_id"],
            "probe_name": r["probe_name"],
            "modality": r["modality"],
            "mech_class": r["mech_class"],
            "n_up": n_up,
            "n_down": n_dn,
            "total_genes": tot,
            "is_collapsed": int(is_collapsed),
            "is_plus_only": int(is_plus_only),
            "expected_pathway": exp_pw,
            "expected_pw_score": pw_scores[exp_pw],
            "n_expected_hits": len(exp_hits),
            "expected_hits": ",".join(exp_hits),
            "p53_score": pw_scores["P53_DDR_APOP"],
            "mito_er_score": pw_scores["MITO_ER_STRESS"],
            "oxphos_score": pw_scores["MITO_OXPHOS_DN"],
            "cell_cycle_score": pw_scores["CELL_CYCLE_DN"],
            "top5_up": " ".join(up[:5]),
            "top5_dn": " ".join(dn[:5]),
        })

    df = pd.DataFrame(rows).merge(ood, on=["lineage_id", "organ", "lineage_class"], how="left")

    # Add prompt-derived ribo100 & snRNA profile indicator directly from prompts JSONL (zero-training pre-inference features)
    prompt_feats = {}
    with (PROMPT_DIR / "stage1_pan_organ_228_prompts.jsonl").open("r", encoding="utf-8") as pf:
        for line in pf:
            pr = json.loads(line)
            lid = pr["lineage_id"]
            if lid not in prompt_feats:
                genes = pr["prompt"].split("Source: ")[1].split("\n")[0].strip().split()
                r100 = sum(1 for x in genes[:100] if x.startswith(("RPL", "RPS")))
                r1000 = sum(1 for x in genes if x.startswith(("RPL", "RPS")))
                m100 = sum(1 for x in genes[:100] if x.startswith("MT-"))
                prompt_feats[lid] = {
                    "lineage_id": lid,
                    "n_ribo_top100": r100,
                    "n_mito_top100": m100,
                    "is_snrna_profile": int(r100 <= 2 and r1000 <= 10),
                }
    pf_df = pd.DataFrame(list(prompt_feats.values()))
    df = df.merge(pf_df, on="lineage_id", how="left")
    meta = pd.read_csv(PROC_DIR / "pan_organ_18lineages_metadata.csv")
    df = df.merge(meta[["lineage_id", "top1000_expr_share"]], on="lineage_id", how="left")

    # Save canonical 228-run audit file (and keep legacy alias if anything checks it)
    df.to_csv(RES_DIR / "stage1_pan_organ_228_audit.csv", index=False)

    # Lineage-level summary (19 lineages)
    lin_sum = (
        df.groupby(["lineage_id", "organ", "lineage_class"], as_index=False)
        .agg(
            n_probes=("probe_id", "count"),
            collapse_rate=("is_collapsed", "mean"),
            plus_only_rate=("is_plus_only", "mean"),
            median_genes=("total_genes", "median"),
            min_genes=("total_genes", "min"),
            max_genes=("total_genes", "max"),
            mean_expected_hits=("n_expected_hits", "mean"),
            mean_jaccard_tahoe=("mean_jaccard_tahoe_top1000", "first"),
            n_ribo_top100=("n_ribo_top100", "first"),
            n_ribo_top1000=("n_ribo_in_top1000", "first"),
            is_snrna_profile=("is_snrna_profile", "first"),
            top1000_expr_share=("top1000_expr_share", "first"),
        )
        .sort_values(["collapse_rate", "median_genes"], ascending=[True, False])
    )
    # Add small-molecule-only collapse rate (10 drugs excluding IFNG/TNF)
    drug_coll = (
        df[df["modality"] != "cytokine_id"]
        .groupby("lineage_id")["is_collapsed"]
        .mean()
    )
    lin_sum["drug_collapse_rate"] = lin_sum["lineage_id"].map(drug_coll)

    # Fix exact IFNG/TNF/Panobinostat/Doxorubicin/Cisplatin hits per lineage
    for col_name, pid in [
        ("ifng_hits", "cytokine_IFNG"),
        ("tnf_hits", "cytokine_TNF"),
        ("pano_hits", "Panobinostat_0.5uM"),
        ("dox_p53_hits", "Doxorubicin_1uM"),
        ("cisp_p53_hits", "Cisplatin_10uM"),
    ]:
        m = df[df["probe_id"] == pid].set_index("lineage_id")["n_expected_hits"]
        lin_sum[col_name] = lin_sum["lineage_id"].map(m).fillna(0).astype(int)

    # Pre-inference OOD Reliability Gate (Paradoxical Nuclear/Mesenchymal Tahoe Overlap Gate!)
    # Note: HIGHER top-1000 Jaccard overlap with Parse/Tahoe fixed-cell nuclear/mesenchymal profiles
    # predicts HIGHER silent generation collapse (Spearman r = +0.705, P = 7.5e-4)!
    y_col = df["is_collapsed"].to_numpy()
    groups = df["lineage_id"].to_numpy()
    X_gate = df[["mean_jaccard_tahoe_top1000"]].to_numpy()
    oof_probs = np.zeros(len(df))
    gkf = GroupKFold(n_splits=len(np.unique(groups)))
    for tr, te in gkf.split(X_gate, y_col, groups):
        sc = StandardScaler()
        clf = LogisticRegression(C=0.5)
        clf.fit(sc.fit_transform(X_gate[tr]), y_col[tr])
        oof_probs[te] = clf.predict_proba(sc.transform(X_gate[te]))[:, 1]
    df["lolo_collapse_prob"] = oof_probs
    df.to_csv(RES_DIR / "stage1_pan_organ_228_audit.csv", index=False)

    lolo_by_lin = df.groupby("lineage_id")["lolo_collapse_prob"].mean()
    lin_sum["lolo_collapse_prob"] = lin_sum["lineage_id"].map(lolo_by_lin)
    lin_sum.to_csv(RES_DIR / "stage1_lineage_summary.csv", index=False)

    print(f"\n=== STAGE 1: PAN-ORGAN HUMAN BODY OPERATING ENVELOPE ({len(lin_sum)} PRIMARY LINEAGES x 12 PROBES = {len(df)} RUNS) ===")
    print(lin_sum[["lineage_id", "organ", "lineage_class", "is_snrna_profile", "collapse_rate", "drug_collapse_rate", "plus_only_rate", "median_genes", "mean_jaccard_tahoe", "top1000_expr_share"]].to_string(index=False))

    # Lineage-class comparison
    print("\n=== BY DEVELOPMENTAL / LINEAGE CLASS ===")
    cls_sum = df.groupby("lineage_class", as_index=False).agg(
        n_lineages=("lineage_id", "nunique"),
        n_runs=("is_collapsed", "count"),
        collapse_rate=("is_collapsed", "mean"),
        plus_only_rate=("is_plus_only", "mean"),
        median_genes=("total_genes", "median"),
        mean_expected_hits=("n_expected_hits", "mean"),
    ).sort_values("collapse_rate")
    print(cls_sum.to_string(index=False))

    # Exact statistical evaluation of Pre-Inference Collapse Gate
    auc_run_raw = roc_auc_score(y_col, df["mean_jaccard_tahoe_top1000"])
    auc_run_lolo = roc_auc_score(y_col, oof_probs)
    auc_lin50_raw = roc_auc_score((lin_sum["collapse_rate"] >= 0.50).astype(int), lin_sum["mean_jaccard_tahoe"])
    auc_lin50_lolo = roc_auc_score((lin_sum["collapse_rate"] >= 0.50).astype(int), lin_sum["lolo_collapse_prob"])
    auc_lin25_lolo = roc_auc_score((lin_sum["collapse_rate"] >= 0.25).astype(int), lin_sum["lolo_collapse_prob"])
    r_jacc, p_jacc = stats.spearmanr(lin_sum["mean_jaccard_tahoe"], lin_sum["collapse_rate"])
    sub_sh = lin_sum.dropna(subset=["top1000_expr_share"])
    r_sh, p_sh = stats.spearmanr(sub_sh["top1000_expr_share"], sub_sh["collapse_rate"])
    print("\n=== PRE-INFERENCE OOD RELIABILITY GATE (PARADOXICAL TAHOE NUCLEAR/MESENCHYMAL OVERLAP) ===")
    print(f"  Spearman(Jaccard_Tahoe, collapse_rate) [n=19]: r = {r_jacc:+.3f}, P = {p_jacc:.4g}")
    print(f"  Spearman(top1000_expr_share, collapse) [n=18]: r = {r_sh:+.3f}, P = {p_sh:.4g}")
    print(f"  Run-level (n={len(df)}): Raw AUROC(+Jaccard) = {auc_run_raw:.4f} | 19-fold LOLO-CV AUROC = {auc_run_lolo:.4f}")
    print(f"  Lineage-level (>=50% severe collapse): Raw AUROC = {auc_lin50_raw:.4f} | LOLO-CV AUROC = {auc_lin50_lolo:.4f} (Naive -Jaccard = {1 - auc_lin50_raw:.4f}!)")
    print(f"  Lineage-level (>=25% collapse): LOLO-CV AUROC = {auc_lin25_lolo:.4f}")

    # Probe-level summary across non-collapsing lineages!
    healthy_lins = set(lin_sum[lin_sum["collapse_rate"] <= 0.25]["lineage_id"])
    print(f"\n=== PROBE FIDELITY ACROSS STABLE LINEAGES (<=25% collapse, n={len(healthy_lins)} lineages) ===")
    sub_ok = df[df["lineage_id"].isin(healthy_lins)]
    p_sum = sub_ok.groupby(["probe_id", "mech_class"], as_index=False).agg(
        n_ok=("total_genes", "count"),
        collapse_rate=("is_collapsed", "mean"),
        median_genes=("total_genes", "median"),
        mean_exp_hits=("n_expected_hits", "mean"),
        mean_p53=("p53_score", "mean"),
        mean_mito_er=("mito_er_score", "mean"),
        mean_oxphos=("oxphos_score", "mean"),
    ).sort_values("mean_exp_hits", ascending=False)
    print(p_sum.to_string(index=False))

    # ------------------------------------------------------------------
    # FIGURE 1: 3-Panel Human Body Operating Envelope & Pre-Inference Gate
    # ------------------------------------------------------------------
    plt.rcParams.update({
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Arial", "Helvetica"],
        "axes.spines.top": False,
        "axes.spines.right": False,
    })
    fig = plt.figure(figsize=(19.2, 7.6), dpi=300, facecolor="white")
    # Generous horizontal margins so colorbar never collides with Panel B y-label!
    axA = fig.add_axes([0.155, 0.165, 0.340, 0.685])
    cax = fig.add_axes([0.503, 0.165, 0.011, 0.685])
    axB = fig.add_axes([0.585, 0.165, 0.175, 0.685])
    axC = fig.add_axes([0.815, 0.165, 0.168, 0.685])

    # Panel A: Heatmap of Total Predicted Genes (19 primary lineages x 12 probes)
    lin_order = lin_sum["lineage_id"].tolist()
    probe_order = [
        "cytokine_IFNG", "cytokine_TNF", "Panobinostat_0.5uM", "Doxorubicin_1uM",
        "Troglitazone_10uM", "Acetaminophen_10uM", "Cisapride_1uM", "Clozapine_10uM",
        "Cisplatin_10uM", "Cyclosporine_1uM", "ValproicAcid_10uM", "Famotidine_1uM",
    ]
    probe_short = ["IFN-γ", "TNF", "Panob.", "Doxorub.", "Troglit.", "Acetam.", "Cisapr.", "Clozap.", "Cisplat.", "Cyclos.", "Valpro.", "Famot."]
    piv = df.pivot(index="lineage_id", columns="probe_id", values="total_genes").loc[lin_order, probe_order]
    piv_po = df.pivot(index="lineage_id", columns="probe_id", values="is_plus_only").loc[lin_order, probe_order]

    im = axA.imshow(piv.to_numpy(), aspect="auto", cmap="YlGnBu", vmin=0, vmax=260)
    for i in range(len(lin_order)):
        for j in range(len(probe_order)):
            val = int(piv.iloc[i, j])
            po = int(piv_po.iloc[i, j])
            txt_col = "white" if val >= 150 else "#0f172a"
            po_col = "#fecaca" if val >= 150 else "#dc2626"
            lbl = f"{val}*" if po else f"{val}"
            axA.text(j, i, lbl, ha="center", va="center", fontsize=6.4, fontweight="bold" if po or val < 100 else "normal", color=po_col if po else txt_col)

    pretty_lin = {
        "liver_hepatocyte_z3": "Liver: Zone-3 Hepatocyte [Epi, scRNA] ★",
        "liver_cholangiocyte": "Liver: Cholangiocyte [Epi, scRNA]",
        "kidney_proximal_tubule": "Kidney: Proximal Tubule [Epi, snRNA]",
        "kidney_pt_scrna_kpmp": "Kidney: Proximal Tubule [Epi, scRNA] ★",
        "kidney_tal": "Kidney: Thick Asc. Limb [Epi, snRNA]",
        "lung_at2": "Lung: Alveolar Type 2 [Epi, scRNA]",
        "marrow_gmp": "Marrow: GMP Progenitor [Imm, scRNA] ★",
        "marrow_erythroid_prog": "Marrow: Erythroid Prog. [Imm, scRNA]",
        "marrow_cd4_tcell": "Marrow: Naive CD4 T Cell [Imm, scRNA]",
        "liver_kupffer": "Liver: Kupffer Macrophage [Imm, scRNA]",
        "brain_microglia": "Brain: Microglia [Imm, snRNA]",
        "liver_lsec": "Liver: Sinusoidal Endo. [Vasc, scRNA]",
        "kidney_endothelial": "Kidney: Endothelial Cell [Vasc, scRNA]",
        "kidney_podocyte": "Kidney: Podocyte [Vasc/Mes, snRNA]",
        "heart_endocardial": "Heart: Endocardial Cell [Vasc, scRNA]",
        "heart_fibroblast": "Heart: Cardiac Fibroblast [Mes, scRNA]",
        "heart_cardiomyocyte": "Heart: Ventr. Cardiomyocyte [Exc, snRNA] ★",
        "brain_glut_neuron": "Brain: Glutamatergic Neuron [Exc, snRNA] ★",
        "brain_astrocyte": "Brain: Astrocyte [Exc/Glia, snRNA]",
    }
    axA.set_yticks(np.arange(len(lin_order)))
    axA.set_yticklabels([pretty_lin.get(x, x) for x in lin_order], fontsize=7.5)
    axA.set_xticks(np.arange(len(probe_order)))
    axA.set_xticklabels(probe_short, fontsize=7.6, rotation=38, ha="right")
    axA.set_title("A. Pan-Organ Output Completeness (19 Adult Lineages × 12 Probes = 228 Runs)\n(*Red = Unidirectional +Only Collapse; ★ = Stage 3 Target Parenchyma)", fontsize=9.2, fontweight="bold", pad=10)
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("Predicted Genes", fontsize=8.0, labelpad=4)
    cbar.ax.tick_params(labelsize=7.4)

    # Panel B: Collapse Rate by Developmental Lineage Class
    cls_order = ["epithelial_parenchyma", "excitable_parenchyma", "hematopoietic_immune", "vascular_mesenchymal"]
    cs_map = cls_sum.set_index("lineage_class")
    cls_labels = [
        f"Epithelial\nParenchyma\n({int(cs_map.loc['epithelial_parenchyma','n_lineages'])} lin.)",
        f"Excitable &\nCNS Glia\n({int(cs_map.loc['excitable_parenchyma','n_lineages'])} lin.)",
        f"Hematopoietic\n& Immune\n({int(cs_map.loc['hematopoietic_immune','n_lineages'])} lin.)",
        f"Vascular &\nMesenchymal\n({int(cs_map.loc['vascular_mesenchymal','n_lineages'])} lin.)",
    ]
    cls_cols = ["#0f766e", "#2563eb", "#0284c7", "#dc2626"]
    rates = [100.0 * cs_map.loc[c, "collapse_rate"] for c in cls_order]
    po_rates = [100.0 * cs_map.loc[c, "plus_only_rate"] for c in cls_order]
    bx = np.arange(len(cls_order))
    axB.bar(bx, rates, color=cls_cols, edgecolor="#0f172a", lw=0.8, width=0.58, alpha=0.92, label="Total collapse")
    axB.bar(bx, po_rates, color="none", edgecolor="white", hatch="///", lw=0.0, width=0.58)
    for i, (v, po) in enumerate(zip(rates, po_rates)):
        axB.text(i, v + 2.0, f"{v:.1f}%\n({po:.0f}% +only)", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color=cls_cols[i])
    axB.set_xticks(bx)
    axB.set_xticklabels(cls_labels, fontsize=7.4)
    axB.set_ylim(0, 82)
    axB.set_ylabel("Silent Generation Collapse Rate (%)", fontsize=8.6, fontweight="bold")
    axB.grid(axis="y", ls=":", alpha=0.4)
    axB.set_title("B. Collapse by Lineage Class\n(Hatched = +Only Failure)", fontsize=9.2, fontweight="bold", pad=10)

    # Panel C: Paradoxical Pre-Inference OOD Reliability Gate
    cls_col_map = dict(zip(cls_order, cls_cols))
    gate_thresh = 0.165
    axC.axvspan(0.05, gate_thresh, color="#dcfce7", alpha=0.45, zorder=0)
    axC.axvspan(gate_thresh, 0.26, color="#fee2e2", alpha=0.40, zorder=0)
    axC.axvline(gate_thresh, color="#b91c1c", ls="--", lw=1.1, zorder=2)

    for r in lin_sum.itertuples(index=False):
        marker = "s" if r.is_snrna_profile else "o"
        axC.scatter(
            r.mean_jaccard_tahoe,
            100.0 * r.collapse_rate,
            s=72,
            marker=marker,
            color=cls_col_map.get(r.lineage_class, "#64748b"),
            edgecolor="#0f172a",
            lw=0.85,
            zorder=4,
        )

    # Paired KPMP arrow: snRNA PT -> scRNA PT
    pt_sn = lin_sum[lin_sum["lineage_id"] == "kidney_proximal_tubule"].iloc[0]
    pt_sc = lin_sum[lin_sum["lineage_id"] == "kidney_pt_scrna_kpmp"].iloc[0]
    axC.annotate(
        "",
        xy=(pt_sc["mean_jaccard_tahoe"] + 0.005, 100.0 * pt_sc["collapse_rate"] + 3.0),
        xytext=(pt_sn["mean_jaccard_tahoe"] - 0.004, 100.0 * pt_sn["collapse_rate"] + 1.0),
        arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.4, connectionstyle="arc3,rad=0.25"),
        zorder=5,
    )
    axC.text(0.140, 35.5, "KPMP PT\nsn→scRNA", fontsize=6.5, fontweight="bold", color="#0f766e", ha="center")

    # Selective non-overlapping callouts
    callouts = [
        ("brain_microglia", "Microglia", (-14, -14)),
        ("heart_fibroblast", "Card. Fibro", (-48, -2)),
        ("liver_hepatocyte_z3", "Hep. Z3", (-4, -13)),
        ("heart_cardiomyocyte", "Cardiomyocyte", (-56, -13)),
        ("brain_glut_neuron", "Glut. Neuron", (-24, -13)),
    ]
    for lid, txt, (dx, dy) in callouts:
        row = lin_sum[lin_sum["lineage_id"] == lid].iloc[0]
        axC.annotate(
            txt,
            xy=(row["mean_jaccard_tahoe"], 100.0 * row["collapse_rate"]),
            xytext=(dx, dy),
            textcoords="offset points",
            fontsize=6.5,
            color="#1e293b",
            fontweight="bold",
        )

    axC.text(0.056, 94.0, "Safe Zone\n(<0.165)", fontsize=6.9, fontweight="bold", color="#166534")
    axC.text(0.170, 5.0, "Nuclear/Stromal\nCollapse Zone", fontsize=6.7, fontweight="bold", color="#991b1b")
    axC.set_xlim(0.052, 0.256)
    axC.set_ylim(-6, 108)
    axC.set_xlabel("Top-1000 Jaccard to Parse/Tahoe-100M\n(Nuclear/Mesenchymal Overlap)", fontsize=8.0, fontweight="bold")
    axC.set_ylabel("Lineage Collapse Rate (%)", fontsize=8.6, fontweight="bold")
    axC.grid(ls=":", alpha=0.35)
    axC.set_title(
        f"C. Paradoxical Pre-Inference Gate\n(LOLO Lin AUROC={auc_lin50_lolo:.3f}, r=+{r_jacc:.2f})",
        fontsize=9.2,
        fontweight="bold",
        pad=10,
    )
    # Minimal marker legend (circle = scRNA, square = snRNA)
    axC.scatter([], [], s=42, marker="o", color="#64748b", edgecolor="#0f172a", label="scRNA-seq")
    axC.scatter([], [], s=42, marker="s", color="#64748b", edgecolor="#0f172a", label="snRNA-seq")
    axC.legend(loc="upper left", bbox_to_anchor=(0.01, 0.84), fontsize=6.6, frameon=True, framealpha=0.88)

    fig.suptitle(
        "OrganTox-NAM Stage 1: Human Body Map of CellGemma Operating Envelope Across 6 Organs & 19 Adult Lineages",
        fontsize=12.6,
        fontweight="bold",
        y=0.962,
    )
    out_png = RES_DIR / "figure1_human_body_operating_envelope.png"
    out_pdf = RES_DIR / "figure1_human_body_operating_envelope.pdf"
    fig.savefig(out_png, dpi=300)
    fig.savefig(out_pdf)
    shutil.copy2(out_png, ARTIFACT_DIR / "figure1_human_body_operating_envelope.png")
    print(f"\nSaved Figure 1 -> {out_png} & {out_pdf}")


if __name__ == "__main__":
    main()
