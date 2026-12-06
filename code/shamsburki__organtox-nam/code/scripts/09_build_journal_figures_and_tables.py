"""Step 9: Render Journal-Compliant Figures (NEJM AI & Nature Biotechnology) and Supplementary/Source Data Excel Workbooks.

Generates two strictly separated, publication-ready figure suites (no internal 'Stage 1/Stage 4' headers):
  1. organtox_nam/submissions/nejm_ai/figures/Figure1..4.{tiff,pdf,png}
     - Uppercase bold panel labels (A, B, C), 300-DPI LZW TIFF + vector PDF + PNG
  2. organtox_nam/submissions/nature_biotechnology/figures/Fig1..4.{tiff,pdf,png}
     - Nature Portfolio lowercase bold panel labels (a, b, c), clean top-left positioning, no suptitles,
       300-DPI LZW TIFF + vector PDF + PNG
Also generates:
  - NEJM_AI_Supplementary_Tables.xlsx (6 sheets: S1-S6)
  - Supplementary_Tables_NBT.xlsx (6 sheets: S1-S6)
  - Source_Data_Figures_1_to_4.xlsx (Nature Portfolio mandatory Source Data workbook)
"""

from __future__ import annotations

import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from PIL import Image
from scipy import stats
from sklearn.decomposition import TruncatedSVD
from sklearn.ensemble import RandomForestClassifier
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.model_selection import StratifiedGroupKFold
from sklearn.preprocessing import StandardScaler
from xgboost import XGBClassifier

from cisprotect.evaluation.metrics import rank_list_to_signed_scores, signature_activity_score

OX_ROOT = Path(__file__).resolve().parents[1]
PROC_DIR = OX_ROOT / "data" / "processed"
PRED_DIR = OX_ROOT / "data" / "predictions"
RES_DIR = OX_ROOT / "results"

NEJM_DIR = OX_ROOT / "submissions" / "nejm_ai"
NBT_DIR = OX_ROOT / "submissions" / "nature_biotechnology"
(NEJM_DIR / "figures").mkdir(parents=True, exist_ok=True)
(NBT_DIR / "figures").mkdir(parents=True, exist_ok=True)

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
    "axes.spines.top": False,
    "axes.spines.right": False,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

EP_LABELS = {
    "label_liver_dili": "Liver\nDILI",
    "label_heart_dict": "Heart\nDICT (All)",
    "label_heart_structural": "Heart\nStructural",
    "label_heart_arrhythmia": "Heart\nArrhythmia",
    "label_kidney_nephro": "Kidney\nNephrotox",
    "label_marrow_heme": "Marrow\nHematotox",
    "label_brain_neuro": "Brain\nNeurotox",
}


def save_tri_format(fig: plt.Figure, out_dir: Path, stem: str) -> None:
    png_path = out_dir / f"{stem}.png"
    pdf_path = out_dir / f"{stem}.pdf"
    tiff_path = out_dir / f"{stem}.tiff"
    fig.savefig(png_path, dpi=300, facecolor="white")
    fig.savefig(pdf_path, facecolor="white")
    with Image.open(png_path) as im:
        im.convert("RGB").save(tiff_path, compression="tiff_lzw", dpi=(300, 300))


def decision_curve_nb(y_true: np.ndarray, y_prob: np.ndarray, thresholds: np.ndarray) -> np.ndarray:
    n = len(y_true)
    return np.array([
        (((y_prob >= pt) & (y_true == 1)).sum() / n)
        - (((y_prob >= pt) & (y_true == 0)).sum() / n) * (pt / (1.0 - pt))
        for pt in thresholds
    ])


def panel_tag(ax: plt.Axes, letter: str, style: str, x: float = -0.10, y: float = 1.07) -> None:
    lbl = letter.lower() if style == "nbt" else letter.upper()
    ax.text(x, y, lbl, transform=ax.transAxes, fontsize=13.0 if style == "nbt" else 12.0,
            fontweight="bold", va="bottom", ha="left", color="#0f172a")


def render_figure1(style: str, out_dir: Path, stem: str) -> None:
    df = pd.read_csv(RES_DIR / "stage1_pan_organ_228_audit.csv")
    lin_sum = pd.read_csv(RES_DIR / "stage1_lineage_summary.csv")
    cls_sum = df.groupby("lineage_class", as_index=False).agg(
        n_lineages=("lineage_id", "nunique"),
        collapse_rate=("is_collapsed", "mean"),
        plus_only_rate=("is_plus_only", "mean"),
    )
    cs_map = cls_sum.set_index("lineage_class")

    fig = plt.figure(figsize=(18.8, 7.1), dpi=300, facecolor="white")
    axA = fig.add_axes([0.165, 0.16, 0.335, 0.72])
    cax = fig.add_axes([0.508, 0.16, 0.011, 0.72])
    axB = fig.add_axes([0.590, 0.16, 0.170, 0.72])
    axC = fig.add_axes([0.818, 0.16, 0.165, 0.72])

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
            axA.text(j, i, lbl, ha="center", va="center", fontsize=6.4,
                     fontweight="bold" if po or val < 100 else "normal", color=po_col if po else txt_col)

    pretty_lin = {
        "liver_hepatocyte_z3": "Liver: Zone-3 Hepatocyte [Epi, scRNA] [T]",
        "liver_cholangiocyte": "Liver: Cholangiocyte [Epi, scRNA]",
        "kidney_proximal_tubule": "Kidney: Proximal Tubule [Epi, snRNA]",
        "kidney_pt_scrna_kpmp": "Kidney: Proximal Tubule [Epi, scRNA] [T]",
        "kidney_tal": "Kidney: Thick Asc. Limb [Epi, snRNA]",
        "lung_at2": "Lung: Alveolar Type 2 [Epi, scRNA]",
        "marrow_gmp": "Marrow: GMP Progenitor [Imm, scRNA] [T]",
        "marrow_erythroid_prog": "Marrow: Erythroid Prog. [Imm, scRNA]",
        "marrow_cd4_tcell": "Marrow: Naive CD4 T Cell [Imm, scRNA]",
        "liver_kupffer": "Liver: Kupffer Macrophage [Imm, scRNA]",
        "brain_microglia": "Brain: Microglia [Imm, snRNA]",
        "liver_lsec": "Liver: Sinusoidal Endo. [Vasc, scRNA]",
        "kidney_endothelial": "Kidney: Endothelial Cell [Vasc, scRNA]",
        "kidney_podocyte": "Kidney: Podocyte [Vasc/Mes, snRNA]",
        "heart_endocardial": "Heart: Endocardial Cell [Vasc, scRNA]",
        "heart_fibroblast": "Heart: Cardiac Fibroblast [Mes, scRNA]",
        "heart_cardiomyocyte": "Heart: Ventr. Cardiomyocyte [Exc, snRNA] [T]",
        "brain_glut_neuron": "Brain: Glutamatergic Neuron [Exc, snRNA] [T]",
        "brain_astrocyte": "Brain: Astrocyte [Exc/Glia, snRNA]",
    }
    axA.set_yticks(np.arange(len(lin_order)))
    axA.set_yticklabels([pretty_lin.get(x, x) for x in lin_order], fontsize=7.5)
    axA.set_xticks(np.arange(len(probe_order)))
    axA.set_xticklabels(probe_short, fontsize=7.6, rotation=38, ha="right")
    axA.set_title("Pan-Organ Output Completeness (19 Adult Lineages × 12 Probes)\n(*Red = Unidirectional +Only Collapse; [T] = Clinical Target)", fontsize=8.8, fontweight="bold", pad=8)
    panel_tag(axA, "A", style, x=-0.46, y=1.06)
    cbar = fig.colorbar(im, cax=cax)
    cbar.set_label("Predicted Genes", fontsize=8.0, labelpad=4)
    cbar.ax.tick_params(labelsize=7.4)

    cls_order = ["epithelial_parenchyma", "excitable_parenchyma", "hematopoietic_immune", "vascular_mesenchymal"]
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
    axB.bar(bx, rates, color=cls_cols, edgecolor="#0f172a", lw=0.8, width=0.58, alpha=0.92)
    axB.bar(bx, po_rates, color="none", edgecolor="white", hatch="///", lw=0.0, width=0.58)
    for i, (v, po) in enumerate(zip(rates, po_rates)):
        axB.text(i, v + 2.0, f"{v:.1f}%\n({po:.0f}% +only)", ha="center", va="bottom", fontsize=7.3, fontweight="bold", color=cls_cols[i])
    axB.set_xticks(bx)
    axB.set_xticklabels(cls_labels, fontsize=7.3)
    axB.set_ylim(0, 82)
    axB.set_ylabel("Silent Generation Collapse Rate (%)", fontsize=8.5, fontweight="bold")
    axB.grid(axis="y", ls=":", alpha=0.4)
    axB.set_title("Collapse by Lineage Class\n(Hatched = +Only Failure)", fontsize=8.8, fontweight="bold", pad=8)
    panel_tag(axB, "B", style, x=-0.18, y=1.06)

    cls_col_map = dict(zip(cls_order, cls_cols))
    gate_thresh = 0.165
    axC.axvspan(0.05, gate_thresh, color="#dcfce7", alpha=0.45, zorder=0)
    axC.axvspan(gate_thresh, 0.26, color="#fee2e2", alpha=0.40, zorder=0)
    axC.axvline(gate_thresh, color="#b91c1c", ls="--", lw=1.1, zorder=2)

    for r in lin_sum.itertuples(index=False):
        marker = "s" if r.is_snrna_profile else "o"
        axC.scatter(r.mean_jaccard_tahoe, 100.0 * r.collapse_rate, s=72, marker=marker,
                    color=cls_col_map.get(r.lineage_class, "#64748b"), edgecolor="#0f172a", lw=0.85, zorder=4)

    pt_sn = lin_sum[lin_sum["lineage_id"] == "kidney_proximal_tubule"].iloc[0]
    pt_sc = lin_sum[lin_sum["lineage_id"] == "kidney_pt_scrna_kpmp"].iloc[0]
    axC.annotate("", xy=(pt_sc["mean_jaccard_tahoe"] + 0.005, 100.0 * pt_sc["collapse_rate"] + 3.0),
                 xytext=(pt_sn["mean_jaccard_tahoe"] - 0.004, 100.0 * pt_sn["collapse_rate"] + 1.0),
                 arrowprops=dict(arrowstyle="->", color="#0f766e", lw=1.4, connectionstyle="arc3,rad=0.25"), zorder=5)
    axC.text(0.140, 35.5, "KPMP PT\nsn→scRNA", fontsize=6.5, fontweight="bold", color="#0f766e", ha="center")

    for lid, txt, (dx, dy) in [
        ("brain_microglia", "Microglia", (-14, -14)),
        ("heart_fibroblast", "Card. Fibro", (-48, -2)),
        ("liver_hepatocyte_z3", "Hep. Z3", (-4, -13)),
        ("heart_cardiomyocyte", "Cardiomyocyte", (-56, -13)),
        ("brain_glut_neuron", "Glut. Neuron", (-24, -13)),
    ]:
        row = lin_sum[lin_sum["lineage_id"] == lid].iloc[0]
        axC.annotate(txt, xy=(row["mean_jaccard_tahoe"], 100.0 * row["collapse_rate"]), xytext=(dx, dy),
                     textcoords="offset points", fontsize=6.5, color="#1e293b", fontweight="bold")

    axC.text(0.056, 94.0, "Safe Zone\n(<0.165)", fontsize=6.8, fontweight="bold", color="#166534")
    axC.text(0.170, 5.0, "Nuclear/Stromal\nCollapse Zone", fontsize=6.6, fontweight="bold", color="#991b1b")
    axC.set_xlim(0.052, 0.256)
    axC.set_ylim(-6, 108)
    axC.set_xlabel("Top-1,000 Jaccard to Parse/Tahoe-100M\n(Nuclear/Mesenchymal Overlap)", fontsize=7.9, fontweight="bold")
    axC.set_ylabel("Lineage Collapse Rate (%)", fontsize=8.5, fontweight="bold")
    axC.grid(ls=":", alpha=0.35)
    axC.set_title("Paradoxical Pre-Inference Gate\n(LOLO AUROC = 0.949, r = +0.71)", fontsize=8.8, fontweight="bold", pad=8)
    panel_tag(axC, "C", style, x=-0.18, y=1.06)
    axC.scatter([], [], s=42, marker="o", color="#64748b", edgecolor="#0f172a", label="scRNA-seq")
    axC.scatter([], [], s=42, marker="s", color="#64748b", edgecolor="#0f172a", label="snRNA-seq")
    axC.legend(loc="upper left", bbox_to_anchor=(0.01, 0.84), fontsize=6.6, frameon=True, framealpha=0.88)

    save_tri_format(fig, out_dir, stem)
    plt.close(fig)


def render_figure2(sum_df: pd.DataFrame, style: str, out_dir: Path, stem: str) -> None:
    fig = plt.figure(figsize=(18.8, 6.4), dpi=300, facecolor="white")
    axA = fig.add_axes([0.055, 0.21, 0.43, 0.67])
    axB = fig.add_axes([0.550, 0.21, 0.190, 0.67])
    axC = fig.add_axes([0.800, 0.21, 0.180, 0.67])

    eps = sum_df["endpoint"].tolist()
    x = np.arange(len(eps))
    w = 0.145
    models = [
        ("null_length_auroc",   "Null (Length)",     "#cbd5e1"),
        ("genetics_only_auroc", "Human Genetics",    "#94a3b8"),
        ("zeroshot_vc_auroc",   "CellGemma 0-Shot",  "#38bdf8"),
        ("vc_probe_auroc",      "CellGemma Probe",   "#0284c7"),
        ("chem_sota_auroc",     "Chemistry QSAR",    "#d97706"),
        ("fusion_auroc",        "Tri-Modal Fusion",  "#0f766e"),
    ]
    offsets = np.linspace(-2.5 * w, 2.5 * w, len(models))
    for off, (col, lbl, color) in zip(offsets, models):
        vals = sum_df[col].to_numpy(dtype=float)
        axA.bar(x + off, vals, width=w * 0.94, color=color, edgecolor="#0f172a", lw=0.55, label=lbl, zorder=3)
        if col in ("vc_probe_auroc", "chem_sota_auroc", "fusion_auroc"):
            lo_col = col.replace("_auroc", "_ci_lo")
            hi_col = col.replace("_auroc", "_ci_hi")
            yerr = np.vstack([
                np.maximum(0.0, vals - sum_df[lo_col].to_numpy(dtype=float)),
                np.maximum(0.0, sum_df[hi_col].to_numpy(dtype=float) - vals),
            ])
            axA.errorbar(x + off, vals, yerr=yerr, fmt="none", ecolor="#0f172a", elinewidth=0.75, capsize=1.8, zorder=4)

    for i, r in enumerate(sum_df.itertuples(index=False)):
        top_y = max(r.chem_sota_ci_hi, r.fusion_ci_hi, r.vc_probe_ci_hi) + 0.015
        delta = r.fusion_vs_chem_delta
        sig = "*" if r.fusion_vs_chem_delong_p < 0.05 else ""
        col_txt = "#0f766e" if delta > 0.005 else ("#b91c1c" if delta < -0.005 else "#475569")
        axA.text(i, min(0.96, top_y), f"Δ{delta:+.3f}{sig}", ha="center", va="bottom", fontsize=7.2, fontweight="bold", color=col_txt)

    axA.axhline(0.50, color="#64748b", ls="--", lw=0.9, zorder=1)
    axA.set_xticks(x)
    axA.set_xticklabels([EP_LABELS.get(e, e) for e in eps], fontsize=8.0, fontweight="bold")
    axA.set_ylim(0.35, 1.00)
    axA.set_ylabel("5-Fold Bemis-Murcko Scaffold AUROC (95% CI)", fontsize=8.6, fontweight="bold")
    axA.grid(axis="y", ls=":", alpha=0.4, zorder=0)
    axA.legend(loc="upper center", bbox_to_anchor=(0.5, -0.175), ncol=3, fontsize=7.6, frameon=False)
    axA.set_title("Multi-Organ Clinical Toxicity Shootout (Δ = Fusion − Chemistry)", fontsize=9.2, fontweight="bold", pad=8)
    panel_tag(axA, "A", style, x=-0.10, y=1.06)

    y_pos = np.arange(len(eps))
    axB.axvline(0.50, color="#64748b", ls="--", lw=0.8)
    for i, r in enumerate(sum_df.itertuples(index=False)):
        axB.plot([r.vc_probe_ood_auroc, r.chem_sota_ood_auroc, r.fusion_ood_auroc], [i, i, i], color="#cbd5e1", lw=1.6, zorder=2)
        axB.scatter(r.vc_probe_ood_auroc, i, s=55, color="#0284c7", edgecolor="#0f172a", lw=0.7, zorder=4, label="CellGemma (OOD)" if i == 0 else "")
        axB.scatter(r.chem_sota_ood_auroc, i, s=55, color="#d97706", edgecolor="#0f172a", lw=0.7, zorder=4, label="Chemistry (OOD)" if i == 0 else "")
        axB.scatter(r.fusion_ood_auroc, i, s=62, marker="D", color="#0f766e", edgecolor="#0f172a", lw=0.7, zorder=5, label="Fusion (OOD)" if i == 0 else "")
    axB.set_yticks(y_pos)
    axB.set_yticklabels([EP_LABELS.get(e, e).replace("\n", " ") for e in eps], fontsize=7.5)
    axB.invert_yaxis()
    axB.set_xlim(0.42, 0.90)
    axB.set_xlabel("Unseen Non-Tahoe OOD AUROC", fontsize=8.3, fontweight="bold")
    axB.grid(axis="x", ls=":", alpha=0.4)
    axB.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.9)
    axB.set_title("Strictly Unseen OOD Drugs\n(Zero Tahoe-100M Overlap)", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axB, "B", style, x=-0.26, y=1.06)

    thresholds = np.linspace(0.10, 0.65, 45)
    odf = pd.read_csv(RES_DIR / "stage4_oof_preds_label_liver_dili.csv")
    yv = odf["label_liver_dili"].to_numpy(dtype=int)
    prev = yv.mean()
    nb_all = prev - (1.0 - prev) * (thresholds / (1.0 - thresholds))
    axC.plot(thresholds, nb_all, color="#94a3b8", ls=":", lw=1.2, label="Flag All (Liver)")
    axC.axhline(0.0, color="#334155", lw=0.9, label="Flag None")
    axC.plot(thresholds, decision_curve_nb(yv, odf["oof_vc"].to_numpy(), thresholds), color="#0284c7", lw=1.7, label="CellGemma (Liver)")
    axC.plot(thresholds, decision_curve_nb(yv, odf["oof_chem"].to_numpy(), thresholds), color="#d97706", lw=1.8, label="Chemistry (Liver)")
    axC.plot(thresholds, decision_curve_nb(yv, odf["oof_fusion"].to_numpy(), thresholds), color="#0f766e", lw=2.1, label="Fusion (Liver)")
    axC.set_xlim(0.10, 0.65)
    axC.set_ylim(-0.04, 0.42)
    axC.set_xlabel("Decision Threshold Probability ($p_t$)", fontsize=8.3, fontweight="bold")
    axC.set_ylabel("Clinical Net Benefit", fontsize=8.5, fontweight="bold")
    axC.grid(ls=":", alpha=0.4)
    axC.legend(loc="upper right", fontsize=6.7, frameon=True, framealpha=0.9)
    axC.set_title("Decision Curve Net Benefit\n(Preclinical Liver Screening)", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axC, "C", style, x=-0.18, y=1.06)

    save_tri_format(fig, out_dir, stem)
    plt.close(fig)


def render_figure3(sum_df: pd.DataFrame, style: str, out_dir: Path, stem: str) -> None:
    fig = plt.figure(figsize=(18.8, 6.2), dpi=300, facecolor="white")
    axA = fig.add_axes([0.055, 0.16, 0.255, 0.71])
    axB = fig.add_axes([0.378, 0.16, 0.262, 0.71])
    axC = fig.add_axes([0.708, 0.16, 0.242, 0.71])

    sub_wd = sum_df[sum_df["endpoint"].isin([
        "label_liver_dili", "label_heart_structural", "label_heart_arrhythmia",
        "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro",
    ])].copy()
    x = np.arange(len(sub_wd))
    w = 0.25
    axA.bar(x - w, 100.0 * sub_wd["withdrawn_sens90_vc"].fillna(0), width=w, color="#0284c7", edgecolor="#0f172a", lw=0.6, label="CellGemma")
    axA.bar(x,     100.0 * sub_wd["withdrawn_sens90_chem"].fillna(0), width=w, color="#d97706", edgecolor="#0f172a", lw=0.6, label="Chemistry QSAR")
    axA.bar(x + w, 100.0 * sub_wd["withdrawn_sens90_fusion"].fillna(0), width=w, color="#0f766e", edgecolor="#0f172a", lw=0.6, label="Tri-Modal Fusion")
    axA.set_xticks(x)
    axA.set_xticklabels([EP_LABELS.get(e, e) for e in sub_wd["endpoint"]], fontsize=7.4, fontweight="bold")
    axA.set_ylim(0, 105)
    axA.set_ylabel("Withdrawn Drug Sensitivity at 90% Spec. (%)", fontsize=8.3, fontweight="bold")
    axA.grid(axis="y", ls=":", alpha=0.4)
    axA.legend(loc="upper right", fontsize=7.1, frameon=True)
    axA.set_title("Capture of Withdrawn FDA Organ Toxins\n(90% Specificity Threshold)", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axA, "A", style, x=-0.16, y=1.06)

    bdf = pd.read_csv(RES_DIR / "stage4_lexical_blinding_ablation.csv")
    groups = [
        ("In-Tahoe\n(Seen Drugs)", bdf[bdf["in_tahoe_100m"] == True]["signed_cosine"].dropna().to_numpy(), "#dc2626"),
        ("Unseen OOD\n(Non-Tahoe)", bdf[bdf["in_tahoe_100m"] == False]["signed_cosine"].dropna().to_numpy(), "#0284c7"),
        ("Withdrawn\nToxins", bdf[bdf["chembl_withdrawn"] == True]["signed_cosine"].dropna().to_numpy(), "#d97706"),
        ("Clean FDA\nControls", bdf[bdf["label"] == 0]["signed_cosine"].dropna().to_numpy(), "#0f766e"),
    ]
    rng = np.random.default_rng(42)
    for i, (_, vals, col) in enumerate(groups):
        axB.boxplot(vals, positions=[i], widths=0.44, patch_artist=True, showfliers=False,
                    boxprops=dict(facecolor=col, alpha=0.35, edgecolor="#0f172a", lw=0.9),
                    medianprops=dict(color="#0f172a", lw=1.8), whiskerprops=dict(color="#0f172a"), capprops=dict(color="#0f172a"))
        axB.scatter(i + rng.uniform(-0.14, 0.14, size=len(vals)), vals, s=18, color=col, alpha=0.75, edgecolor="#0f172a", lw=0.35, zorder=4)
        axB.text(i, 1.035, f"Med = {np.median(vals):.2f}", ha="center", va="bottom", fontsize=7.4, fontweight="bold", color="#0f172a")
    axB.set_xticks(range(len(groups)))
    axB.set_xticklabels([g[0] for g in groups], fontsize=7.5, fontweight="bold")
    axB.set_ylim(-0.12, 1.15)
    axB.set_ylabel("Named vs. Blinded ('Compound_XXXX')\nTranscriptome Cosine Similarity", fontsize=8.2, fontweight="bold")
    axB.grid(axis="y", ls=":", alpha=0.4)
    p_mwu = stats.mannwhitneyu(groups[0][1], groups[1][1]).pvalue
    axB.set_title(f"Drug-Name Blinding Audit (n = {len(bdf)})\n(In-Tahoe vs. OOD P = {p_mwu:.2e})", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axB, "B", style, x=-0.18, y=1.06)

    xdf = pd.read_csv(RES_DIR / "stage4_cross_organ_specificity.csv")
    piv = xdf.pivot(index="target_clinical_endpoint", columns="virtual_cell_tissue", values="vc_probe_auroc")
    piv_np = xdf.pivot(index="target_clinical_endpoint", columns="virtual_cell_tissue", values="n_pos")
    order = ["liver", "heart", "kidney", "marrow", "brain"]
    piv, piv_np = piv.loc[order, order], piv_np.loc[order, order]
    im = axC.imshow(piv.to_numpy(dtype=float), cmap="YlGnBu", vmin=0.35, vmax=0.72, aspect="auto")
    for i in range(len(order)):
        for j in range(len(order)):
            v, np_val = piv.iloc[i, j], int(piv_np.iloc[i, j])
            star = "†" if np_val < 15 else ""
            axC.text(j, i, f"{v:.3f}{star}\n(n+={np_val})", ha="center", va="center", fontsize=6.6,
                     fontweight="bold" if i == j else "normal", color="white" if v >= 0.57 else "#0f172a")
            if i == j:
                axC.add_patch(plt.Rectangle((j - 0.5, i - 0.5), 1, 1, fill=False, edgecolor="#dc2626", lw=2.0))
    nice = {"liver": "Liver", "heart": "Heart", "kidney": "Kidney", "marrow": "Marrow", "brain": "Brain"}
    axC.set_xticks(range(len(order)))
    axC.set_xticklabels([nice[o] for o in order], fontsize=8.0, fontweight="bold")
    axC.set_yticks(range(len(order)))
    axC.set_yticklabels([nice[o] for o in order], fontsize=8.0, fontweight="bold")
    axC.set_xlabel("Virtual Cell Tissue Context († = n+ < 15)", fontsize=8.0, fontweight="bold")
    axC.set_ylabel("FDA Clinical Toxicity Organ", fontsize=8.3, fontweight="bold")
    cbar = fig.colorbar(im, ax=axC, fraction=0.045, pad=0.03)
    cbar.set_label("VC Probe AUROC", fontsize=7.8)
    wp = xdf[xdf["n_pos"] >= 15]
    dm = wp[wp["is_matched_organ"] == 1]["vc_probe_auroc"].mean()
    om = wp[wp["is_matched_organ"] == 0]["vc_probe_auroc"].mean()
    p_do = stats.mannwhitneyu(wp[wp["is_matched_organ"] == 1]["vc_probe_auroc"], wp[wp["is_matched_organ"] == 0]["vc_probe_auroc"]).pvalue
    axC.set_title(f"Cross-Organ Specificity Matrix\n(Diag {dm:.3f} vs. Off {om:.3f}, P = {p_do:.2f})", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axC, "C", style, x=-0.18, y=1.06)

    save_tri_format(fig, out_dir, stem)
    plt.close(fig)


def render_figure4(sum_df: pd.DataFrame, style: str, out_dir: Path, stem: str) -> None:
    fig = plt.figure(figsize=(18.8, 6.3), dpi=300, facecolor="white")
    axA = fig.add_axes([0.055, 0.15, 0.275, 0.72])
    axB = fig.add_axes([0.388, 0.15, 0.275, 0.72])
    axC = fig.add_axes([0.725, 0.15, 0.250, 0.72])

    for ax, letter, ep, title in [
        (axA, "A", "label_liver_dili", "Liver DILI: Chemistry vs. CellGemma"),
        (axB, "B", "label_heart_dict", "Heart DICT: Chemistry vs. CellGemma"),
    ]:
        odf = pd.read_csv(RES_DIR / f"stage4_oof_preds_{ep}.csv")
        neg = odf[odf[ep] == 0]
        pos_nwd = odf[(odf[ep] == 1) & (~odf["chembl_withdrawn"])]
        pos_wd = odf[(odf[ep] == 1) & (odf["chembl_withdrawn"])]
        ax.scatter(neg["oof_chem"], neg["oof_vc"], s=18, color="#cbd5e1", alpha=0.65, label=f"Clean Controls (n={len(neg)})", zorder=2)
        ax.scatter(pos_nwd["oof_chem"], pos_nwd["oof_vc"], s=24, color="#f59e0b", alpha=0.70, edgecolor="none", label=f"Toxic Non-Withdrawn (n={len(pos_nwd)})", zorder=3)
        ax.scatter(pos_wd["oof_chem"], pos_wd["oof_vc"], s=58, marker="^", color="#dc2626", edgecolor="#0f172a", lw=0.7, label=f"FDA Withdrawn (n={len(pos_wd)})", zorder=5)
        ax.axvline(0.50, color="#64748b", ls="--", lw=0.85)
        ax.axhline(0.50, color="#64748b", ls="--", lw=0.85)

        rescues = pos_wd[(pos_wd["oof_chem"] < 0.45) & (pos_wd["oof_vc"] > 0.52)].sort_values("oof_vc", ascending=False).head(3).sort_values("oof_chem")
        offsets = [(-22, 26), (10, 44), (24, 24)]
        for idx, r in enumerate(rescues.itertuples(index=False)):
            dx, dy = offsets[idx % len(offsets)]
            ax.annotate(str(r.drug_name).capitalize()[:14], xy=(r.oof_chem, r.oof_vc), xytext=(dx, dy),
                        textcoords="offset points", fontsize=6.8, fontweight="bold", color="#991b1b",
                        bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="#fca5a5", lw=0.6, alpha=0.92),
                        arrowprops=dict(arrowstyle="-", color="#991b1b", lw=0.7), zorder=6)

        r_val = stats.spearmanr(odf["oof_chem"], odf["oof_vc"]).statistic
        ax.set_xlim(-0.02, 1.02)
        ax.set_ylim(-0.02, 1.02)
        ax.set_xlabel("Chemistry QSAR Risk Probability", fontsize=8.3, fontweight="bold")
        ax.set_ylabel("CellGemma Virtual Cell Risk Probability", fontsize=8.3, fontweight="bold")
        ax.grid(ls=":", alpha=0.35)
        ax.legend(loc="lower right", fontsize=6.7, frameon=True, framealpha=0.92)
        ax.set_title(f"{title}\n(Withdrawn Toxins Highlighted; r = {r_val:+.2f})", fontsize=9.0, fontweight="bold", pad=8)
        panel_tag(ax, letter, style, x=-0.15, y=1.06)

    main5 = sum_df[sum_df["endpoint"].isin(["label_liver_dili", "label_heart_dict", "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro"])].copy()
    x = np.arange(len(main5))
    axC.bar(x, 100.0 * main5["collapse_rate"], color="#0f766e", edgecolor="#0f172a", lw=0.7, width=0.55, label="Total Collapse (<100g or 0 down)")
    axC.bar(x, 100.0 * main5["plus_only_rate"], color="#dc2626", edgecolor="#0f172a", lw=0.7, width=0.55, label="Unidirectional +Only Failure")
    for i, r in enumerate(main5.itertuples(index=False)):
        axC.text(i, 100.0 * r.collapse_rate + 1.2, f"{100.0*r.collapse_rate:.1f}%\n(n={r.n_total})", ha="center", va="bottom", fontsize=7.2, fontweight="bold")
    axC.set_xticks(x)
    axC.set_xticklabels([EP_LABELS.get(e, e) for e in main5["endpoint"]], fontsize=7.6, fontweight="bold")
    axC.set_ylim(0, 54.0)
    axC.set_ylabel("Scale-Up Silent Collapse Rate (%)", fontsize=8.3, fontweight="bold")
    axC.grid(axis="y", ls=":", alpha=0.4)
    axC.legend(loc="upper right", fontsize=7.0, frameon=True)
    axC.set_title("Prospective Operating-Envelope Validation\n(Pilot → Scale-Up r = +0.95, P = 0.014)", fontsize=9.0, fontweight="bold", pad=8)
    panel_tag(axC, "C", style, x=-0.16, y=1.06)

    save_tri_format(fig, out_dir, stem)
    plt.close(fig)


def build_supplementary_and_source_workbooks(sum_df: pd.DataFrame) -> None:
    # Compute S2 (6-architecture probe sensitivity across all 7 endpoints) and S3 (ATC dissection) cleanly!
    df_m = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    preds = [json.loads(l) for l in (PRED_DIR / "stage3_all5organs_plus_ablation_1950_preds.jsonl").open() if l.strip()]
    by_org: dict[str, dict[str, dict]] = {}
    for r in preds:
        if not r.get("is_name_blinded"):
            by_org.setdefault(r["organ"], {})[str(r["inchikey14"])] = r

    PATHWAYS = {
        "p53_ddr": ["CDKN1A","MDM2","BTG2","GADD45A","GDF15","BAX","BBC3","PMAIP1","FDXR","SESN1","DDB2","FAS","TNFRSF10B","ZMAT3"],
        "er_upr": ["DDIT3","ATF3","ATF4","HSPA5","HSP90B1","PDIA3","PDIA4","PDIA6","P4HB","XBP1","TRIB3","ASNS","CHAC1","PPP1R15A","HERPUD1"],
        "nrf2_ox": ["HMOX1","NQO1","GCLM","GCLC","TXNRD1","SLC7A11","SQSTM1","FTH1","FTL","SRXN1","GPX2","CBR1","CBR3","AKR1C1","AKR1C2"],
        "hsp_proteo": ["HSPA1A","HSPA1B","HSPA6","HSPA8","HSPB1","HSPH1","DNAJB1","HSP90AA1","HSP90AB1","BAG3","UBC","STIP1"],
        "nfkb_infl": ["NFKBIA","NFKB1","TNFAIP3","CCL2","CXCL8","IL6","PTGS2","ICAM1","BIRC3","SOD2","RELB","TRAF1","CXCL1","CXCL2"],
        "mito_oxphos": ["MT-CO1","MT-CO2","MT-CO3","MT-ND1","MT-ND2","MT-ND3","MT-ND4","MT-ND4L","MT-ND5","MT-ATP6","MT-ATP8","MT-CYB"],
        "cell_cycle": ["MKI67","TOP2A","CDK1","CCNB1","CCNA2","BIRC5","AURKA","AURKB","PCNA","MYC","E2F1","RRM2","UBE2C","TYMS"],
        "cholesterol": ["HMGCS1","HMGCR","INSIG1","LDLR","SQLE","FDPS","IDI1","FDFT1","MSMO1","DHCR24","SCD","FASN","SREBF1"],
        "hep_ident": ["ALB","APOB","APOA1","APOC1","APOC3","CYP3A4","CYP2E1","CYP2C8","CYP2C9","HNF4A","FGG","FGA","FGB","HP","SAA1","SERPINA1","FABP1","ALDOB"],
        "card_ident": ["MYH7","MYH6","TNNT2","TNNI3","ACTC1","TPM1","RYR2","ATP2A2","PLN","TTN","MYL2","MYL3","PPARGC1A","CAMK2D","PDLIM5","PRKN"],
        "fibro_emt": ["COL1A1","COL1A2","FN1","VIM","SERPINE1","CTGF","POSTN","TIMP1","SPP1","ACTA2","TAGLN","LOXL2","THBS1"],
        "ribo_trans": ["RPLP1","RPL10","RPL13","RPL19","RPS6","RPS18","RPS27","EEF1A1","EEF2","TPT1","PABPC1"],
    }

    s2_rows = []
    for organ, lcol in [
        ("liver","label_liver_dili"), ("heart","label_heart_dict"), ("heart","label_heart_structural"),
        ("heart","label_heart_arrhythmia"), ("kidney","label_kidney_nephro"), ("marrow","label_marrow_heme"), ("brain","label_brain_neuro"),
    ]:
        pdict = by_org[organ]
        sub = df_m[(df_m["is_organic_small_mol"]) & (df_m[lcol].notna()) & (df_m["inchikey14"].isin(pdict))].reset_index(drop=True)
        y = sub[lcol].to_numpy(dtype=int)
        groups = np.where(sub["murcko_scaffold"].fillna("").str.len() > 0, sub["murcko_scaffold"], sub["inchikey14"])
        ood = ~sub["in_tahoe_100m"].to_numpy()
        gcounts, gs_list, pw_rows = {}, [], []
        for ik in sub["inchikey14"]:
            r = pdict[ik]
            gs = rank_list_to_signed_scores(r["up_genes"], r["down_genes"])
            gs_list.append(gs)
            for g in gs: gcounts[g] = gcounts.get(g, 0) + 1
            pw_rows.append([signature_activity_score(gs, gset) for gset in PATHWAYS.values()])
        vocab = sorted([g for g, c in gcounts.items() if c >= 5])
        g2i = {g: i for i, g in enumerate(vocab)}
        Xg = np.zeros((len(sub), len(vocab)), dtype=np.float32)
        for i, gs in enumerate(gs_list):
            for g, v in gs.items():
                if g in g2i: Xg[i, g2i[g]] = v
        Xpw = np.asarray(pw_rows, dtype=np.float32)

        sgkf = StratifiedGroupKFold(n_splits=5)
        probes = {k: np.zeros(len(y)) for k in ["PW_12_LR", "Raw_L2_LR", "SVD30_LR", "RF_Genes", "XGB_Genes"]}
        n_svd = min(30, max(5, Xg.shape[1] - 1), len(y) // 5)
        for tr, va in sgkf.split(Xg, y, groups):
            sc_p = StandardScaler()
            probes["PW_12_LR"][va] = LogisticRegression(C=0.2, class_weight="balanced", max_iter=500).fit(sc_p.fit_transform(Xpw[tr]), y[tr]).predict_proba(sc_p.transform(Xpw[va]))[:, 1]
            probes["Raw_L2_LR"][va] = LogisticRegression(C=0.05, class_weight="balanced", max_iter=500).fit(Xg[tr], y[tr]).predict_proba(Xg[va])[:, 1]
            svd = TruncatedSVD(n_components=n_svd, random_state=42)
            sc_s = StandardScaler()
            probes["SVD30_LR"][va] = LogisticRegression(C=0.1, class_weight="balanced", max_iter=500).fit(sc_s.fit_transform(svd.fit_transform(Xg[tr])), y[tr]).predict_proba(sc_s.transform(svd.transform(Xg[va])))[:, 1]
            probes["RF_Genes"][va] = RandomForestClassifier(n_estimators=250, max_features="sqrt", class_weight="balanced", random_state=42, n_jobs=4).fit(Xg[tr], y[tr]).predict_proba(Xg[va])[:, 1]
            pos_w = (y[tr]==0).sum() / max((y[tr]==1).sum(), 1)
            probes["XGB_Genes"][va] = XGBClassifier(n_estimators=150, max_depth=3, learning_rate=0.05, subsample=0.8, colsample_bytree=0.3, scale_pos_weight=pos_w, eval_metric="logloss", random_state=42, n_jobs=4).fit(Xg[tr], y[tr]).predict_proba(Xg[va])[:, 1]

        row = {"endpoint": lcol, "n_total": len(y), "n_vocab_genes": len(vocab)}
        for k, p in probes.items():
            row[f"{k}_all_auroc"] = round(float(roc_auc_score(y, p)), 4)
            row[f"{k}_ood_auroc"] = round(float(roc_auc_score(y[ood], p[ood])), 4)
        s2_rows.append(row)
    s2_df = pd.DataFrame(s2_rows)
    s2_df.to_csv(RES_DIR / "stage4_probe_architecture_audit_all7.csv", index=False)

    # S3: ATC therapeutic class dissection across Liver & Heart
    ATC_NAMES = {"A":"Alimentary/Metabolic","B":"Blood/Hematopoietic","C":"Cardiovascular","D":"Dermatological","G":"Genito-urinary","H":"Hormones","J":"Anti-infectives","L":"Antineoplastic/Immunomodulating","M":"Musculoskeletal/NSAID","N":"Nervous System/CNS","P":"Antiparasitic","R":"Respiratory"}
    s3_rows = []
    for ep in ["label_liver_dili", "label_heart_dict", "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro"]:
        odf = pd.read_csv(RES_DIR / f"stage4_oof_preds_{ep}.csv").merge(df_m[["inchikey14","atc_codes"]], on="inchikey14", how="left")
        odf["atc1"] = odf["atc_codes"].fillna("").astype(str).str.strip().str[:1]
        for code, grp in odf.groupby("atc1"):
            if code in ATC_NAMES and len(grp) >= 20 and grp[ep].sum() >= 5 and (grp[ep]==0).sum() >= 5:
                s3_rows.append({
                    "endpoint": ep, "atc_code": code, "atc_class": ATC_NAMES[code],
                    "n_drugs": int(len(grp)), "n_pos": int(grp[ep].sum()),
                    "vc_probe_auroc": round(float(roc_auc_score(grp[ep], grp["oof_vc"])), 4),
                    "chem_sota_auroc": round(float(roc_auc_score(grp[ep], grp["oof_chem"])), 4),
                    "fusion_auroc": round(float(roc_auc_score(grp[ep], grp["oof_fusion"])), 4),
                })
    s3_df = pd.DataFrame(s3_rows)

    # S6: All withdrawn organ-toxic drugs across 5 organs with per-drug probabilities
    s6_list = []
    for ep in ["label_liver_dili", "label_heart_dict", "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro"]:
        odf = pd.read_csv(RES_DIR / f"stage4_oof_preds_{ep}.csv")
        wd = odf[(odf[ep] == 1) & (odf["chembl_withdrawn"] == True)].copy()
        wd.insert(0, "endpoint", ep)
        s6_list.append(wd[["endpoint","inchikey14","drug_name","in_tahoe_100m","first_approval_year","dictrank_subtype","is_collapsed","total_genes","zs_tox_score","oof_vc","oof_chem","oof_fusion"]])
    s6_df = pd.concat(s6_list, ignore_index=True)

    s1_df = pd.read_csv(RES_DIR / "stage1_lineage_summary.csv")
    s4_df = pd.read_csv(RES_DIR / "stage4_lexical_blinding_ablation.csv")
    s5_df = pd.read_csv(RES_DIR / "stage4_cross_organ_specificity.csv")

    for xlsx_path in [NEJM_DIR / "NEJM_AI_Supplementary_Tables.xlsx", NBT_DIR / "Supplementary_Tables_NBT.xlsx"]:
        with pd.ExcelWriter(xlsx_path, engine="openpyxl") as xw:
            s1_df.to_excel(xw, sheet_name="S1_19Lineages_Envelope", index=False)
            s2_df.to_excel(xw, sheet_name="S2_Probe_Architectures", index=False)
            s3_df.to_excel(xw, sheet_name="S3_ATC_Class_Dissection", index=False)
            s4_df.to_excel(xw, sheet_name="S4_Blinding_120Drugs", index=False)
            s5_df.to_excel(xw, sheet_name="S5_CrossOrgan_Matrix", index=False)
            s6_df.to_excel(xw, sheet_name="S6_Withdrawn_Toxins", index=False)

    # Nature Portfolio Source Data Workbook (Figures 1-4)
    s1_raw = pd.read_csv(RES_DIR / "stage1_pan_organ_228_audit.csv")
    liv_oof = pd.read_csv(RES_DIR / "stage4_oof_preds_label_liver_dili.csv")
    hrt_oof = pd.read_csv(RES_DIR / "stage4_oof_preds_label_heart_dict.csv")
    with pd.ExcelWriter(NBT_DIR / "Source_Data_Figures_1_to_4.xlsx", engine="openpyxl") as xw:
        s1_raw.to_excel(xw, sheet_name="Fig1a_228_Runs", index=False)
        s1_df.to_excel(xw, sheet_name="Fig1bc_Lineage_Gate", index=False)
        sum_df.to_excel(xw, sheet_name="Fig2ab_Fig3a_Fig4c_Summary", index=False)
        liv_oof.to_excel(xw, sheet_name="Fig2c_Fig4a_Liver_OOF", index=False)
        hrt_oof.to_excel(xw, sheet_name="Fig4b_Heart_OOF", index=False)
        s4_df.to_excel(xw, sheet_name="Fig3b_Blinding_120", index=False)
        s5_df.to_excel(xw, sheet_name="Fig3c_CrossOrgan_5x5", index=False)

    print("Saved Supplementary Tables & Source Data Excel workbooks cleanly.")
    print("\n=== ALL-7 PROBE ARCHITECTURE SENSITIVITY AUDIT ===")
    print(s2_df.to_string(index=False))


def main() -> None:
    sum_df = pd.read_csv(RES_DIR / "stage4_multiorgan_nam_shootout_summary.csv")
    print("Rendering NEJM AI figure suite (Uppercase A/B/C, TIFF+PDF+PNG)...")
    render_figure1("nejm", NEJM_DIR / "figures", "Figure1")
    render_figure2(sum_df, "nejm", NEJM_DIR / "figures", "Figure2")
    render_figure3(sum_df, "nejm", NEJM_DIR / "figures", "Figure3")
    render_figure4(sum_df, "nejm", NEJM_DIR / "figures", "Figure4")

    print("Rendering Nature Biotechnology figure suite (Lowercase a/b/c, TIFF+PDF+PNG)...")
    render_figure1("nbt", NBT_DIR / "figures", "Fig1")
    render_figure2(sum_df, "nbt", NBT_DIR / "figures", "Fig2")
    render_figure3(sum_df, "nbt", NBT_DIR / "figures", "Fig3")
    render_figure4(sum_df, "nbt", NBT_DIR / "figures", "Fig4")

    build_supplementary_and_source_workbooks(sum_df)
    print("ALL JOURNAL FIGURES AND TABLES GENERATED SUCCESSFULLY.")


if __name__ == "__main__":
    main()
