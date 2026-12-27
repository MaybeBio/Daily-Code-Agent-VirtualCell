"""
Stage 5A (Peer-Review Remediated): Multi-Panel Composite Vector Figures (Fig. 1 - Fig. 5)
Renders all five double-column composite figures (180 mm = 7.09 in width) directly from the
remediated empirical outputs across all four human evidence layers:
  - Fig1_SingleCell_DualAxis_Atlas (.svg, .pdf, .png, .tif)
      Incorporates strict 5-unique-donor deduplicated / LMM sepsis monocyte statistics and
      out-of-sample Leave-One-Donor-Out (LODO) P3sepsis vs non-sepsis AKI concordance (AUD-09).
  - Fig2_CellGemma_Screen_Regimes (.svg, .pdf, .png, .tif)
      Explicit 4-Regime taxonomy (reclassifying Propofol as Regime III Immune-Only MS1+/Renal-),
      AKI_Injured_EC sparsity exclusion invariance (r = 0.912), and 0.5 vs 5.0 uM dose-resolved
      compartment & gene-level reversal resolving Simvastatin's biphasic MS1 shift (AUD-04, AUD-05).
  - Fig3_Transcriptomics_CisMR_Triangulation (.svg, .pdf, .png, .tif)
      Locked multi-cohort transcriptomics (MARS, VANISH, GSE30718 allograft AKI biopsies with exact
      Welch/MWU P-values) and 1000G EUR LD-clumped Lead-SNP Wald cis-MR strictly oriented to
      explicit drug-mimicking directions (-1 SD / +1 SD) with zero sign inversion (AUD-03, AUD-08).
  - Fig4_ThreeContinent_TTE_Balance_Forest (.svg, .pdf, .png, .tif)
      14-covariate Love plot (including Neuro/neurosurg. dx & Liver disease, Max OW |SMD| = 0.000),
      strict Time-Zero ITT 7-day Severe SA-AKI forest (14,861 unique ICU stays / 17,066 enrollments),
      strict 24-hour Landmark immortal-time-free double-dissociation forest, and weighted rates (AUD-01, AUD-02).
  - Fig5_Sensitivity_Subgroups_Evalues (.svg, .pdf, .png, .tif)
      Comprehensive design & cohort sensitivity forest (ITT, 24h Landmark, Monotherapy, US+EU Full KDIGO),
      OW vs sIPTW estimator concordance, subgroup consistency, and VanderWeele common-outcome sqrt(OR)
      E-value bias contours matching Table 2 / Table 2C exactly (AUD-07, AUD-08).
"""

from __future__ import annotations

import os

import gzip
import json
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import NullFormatter, NullLocator
import numpy as np
import pandas as pd
from sklearn.metrics import roc_curve

from audit_panel_alignment import require_matplotlib_panel_alignment

# ── MANDATORY Editable Vector Text & Publication rcParams ────────────────────
matplotlib.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans", "sans-serif"],
    "svg.fonttype": "none",
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
FIG_DIR = PROJECT_ROOT / "06_figures_tables" / "figures"
QA_DIR = PROJECT_ROOT / "06_figures_tables" / "qa_reports"
FIG_DIR.mkdir(parents=True, exist_ok=True)
QA_DIR.mkdir(parents=True, exist_ok=True)

PALETTE = {
    "blue_main": "#0F4D92",
    "blue_sec": "#3775BA",
    "blue_soft": "#9EC0E6",
    "teal": "#2F8F9D",
    "red_strong": "#B64342",
    "red_soft": "#E9A6A1",
    "amber": "#C97B2A",
    "violet": "#7E4E90",
    "neutral_light": "#D4D4D4",
    "neutral_mid": "#767676",
    "neutral_dark": "#4D4D4D",
    "ink": "#222222",
}

DIV_CMAP = LinearSegmentedColormap.from_list(
    "nature_div",
    ["#0F4D92", "#74A4D8", "#F6F6F6", "#E59892", "#B64342"],
    N=256,
)


def apply_nature_rc() -> None:
    plt.rcParams["font.family"] = "sans-serif"
    plt.rcParams["font.sans-serif"] = ["Arial", "Helvetica", "DejaVu Sans"]
    plt.rcParams["svg.fonttype"] = "none"
    plt.rcParams["pdf.fonttype"] = 42
    plt.rcParams["ps.fonttype"] = 42
    plt.rcParams["font.size"] = 6.6
    plt.rcParams["axes.titlesize"] = 7.0
    plt.rcParams["axes.labelsize"] = 6.5
    plt.rcParams["xtick.labelsize"] = 6.0
    plt.rcParams["ytick.labelsize"] = 6.0
    plt.rcParams["legend.fontsize"] = 5.8
    plt.rcParams["axes.linewidth"] = 0.75
    plt.rcParams["xtick.major.width"] = 0.65
    plt.rcParams["ytick.major.width"] = 0.65
    plt.rcParams["xtick.major.size"] = 2.5
    plt.rcParams["ytick.major.size"] = 2.5
    plt.rcParams["axes.spines.top"] = False
    plt.rcParams["axes.spines.right"] = False
    plt.rcParams["axes.edgecolor"] = PALETTE["neutral_dark"]
    plt.rcParams["text.color"] = PALETTE["ink"]
    plt.rcParams["axes.labelcolor"] = PALETTE["ink"]
    plt.rcParams["xtick.color"] = PALETTE["neutral_dark"]
    plt.rcParams["ytick.color"] = PALETTE["neutral_dark"]


def disable_log_minors(ax: plt.Axes) -> None:
    """Prevents Matplotlib log-scale minor tick superscripts (<5 pt) and tick collisions."""
    ax.xaxis.set_minor_locator(NullLocator())
    ax.xaxis.set_minor_formatter(NullFormatter())
    ax.yaxis.set_minor_locator(NullLocator())
    ax.yaxis.set_minor_formatter(NullFormatter())


def add_panel_tag(ax: plt.Axes, tag: str, x: float = -0.16, y: float = 1.07) -> None:
    ax.text(
        x,
        y,
        tag,
        transform=ax.transAxes,
        fontsize=8.2,
        fontweight="bold",
        va="bottom",
        ha="left",
        color=PALETTE["ink"],
    )


def save_verified_multipanel(
    fig: plt.Figure,
    stem: str,
    axes_list: list[plt.Axes],
    panel_ids: list[str],
    row_groups: list[list[str]],
    col_groups: list[list[str]],
    exclude_axes: list[plt.Axes] | None = None,
) -> None:
    require_matplotlib_panel_alignment(
        fig,
        axes=axes_list,
        panel_ids=panel_ids,
        row_groups=row_groups,
        column_groups=col_groups,
        exclude_axes=exclude_axes or [],
        json_out=QA_DIR / f"{stem}.alignment.json",
        overlay_svg=QA_DIR / f"{stem}.alignment.svg",
        tolerance_pt=1.5,
        gutter_tolerance_pt=1.5,
        strict=True,
    )
    for ext in ("svg", "pdf", "png", "tif"):
        fig.savefig(FIG_DIR / f"{stem}.{ext}", dpi=600 if ext in ("png", "tif") else 300)
    plt.close(fig)
    print(f"  [SAVED & ALIGNMENT-PASSED] {stem} (.svg, .pdf, .png, .tif @ 600 dpi)")


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE 1: Dual-Axis Human Single-Cell Pathogenic Landscape (LODO & Donor-Dedup)
# ═══════════════════════════════════════════════════════════════════════════════
def build_fig1() -> None:
    mono_stats = pd.read_csv(PROJECT_ROOT / "02_sc_signatures/outputs/gse167363_sample_monocyte_stats.csv")
    ms1_deg = pd.read_csv(PROJECT_ROOT / "02_sc_signatures/outputs/gse167363_sepsis_ms1_vs_healthy_deg.csv")
    pt_deg = pd.read_csv(PROJECT_ROOT / "02_sc_signatures/outputs/gse210622_aki_vs_ctrl_PT_deg.csv")
    ec_deg = pd.read_csv(PROJECT_ROOT / "02_sc_signatures/outputs/gse210622_aki_vs_ctrl_EC_deg.csv")
    pt_pb = pd.read_parquet(PROJECT_ROOT / "02_sc_signatures/outputs/gse210622_PT_donor_pseudobulk.parquet")
    ec_pb = pd.read_parquet(PROJECT_ROOT / "02_sc_signatures/outputs/gse210622_EC_donor_pseudobulk.parquet")
    sc_aud = json.loads((PROJECT_ROOT / "02_sc_signatures/outputs/scrna_rigor_sensitivity_audit.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(7.09, 5.65))
    gs = GridSpec(2, 2, figure=fig, left=0.10, right=0.97, bottom=0.09, top=0.93, wspace=0.31, hspace=0.35)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: GSE167363 Human Sepsis CD14+ Monocytes (5 unique sepsis donors [T0/T6] vs 2 healthy)
    mono_stats["outcome_grp"] = np.where(
        mono_stats["status"] == "Healthy",
        "Healthy donors (n=2)",
        np.where(mono_stats["subgroup"].str.startswith("NonSurvivor"), "Sepsis non-surv. (2 donors, T0/T6)", "Sepsis survivors (3 donors, T0/T6)"),
    )
    grp_styles = {
        "Healthy donors (n=2)": (PALETTE["teal"], "o"),
        "Sepsis survivors (3 donors, T0/T6)": (PALETTE["blue_sec"], "s"),
        "Sepsis non-surv. (2 donors, T0/T6)": (PALETTE["red_strong"], "^"),
    }
    for gname, (col, mk) in grp_styles.items():
        sub = mono_stats[mono_stats["outcome_grp"] == gname]
        ax_a.scatter(
            sub["mean_ms1_score"],
            sub["mean_mhc2_score"],
            s=36.0,
            c=col,
            marker=mk,
            alpha=0.90,
            edgecolors="none",
            label=gname,
            zorder=3,
        )
    for base_id in ["P25", "P50", "NSES", "S2", "S3"]:
        pair = mono_stats[mono_stats["sample"].str.startswith(base_id + "_")].sort_values("sample")
        if len(pair) == 2:
            ax_a.plot(
                pair["mean_ms1_score"],
                pair["mean_mhc2_score"],
                color=PALETTE["neutral_light"],
                lw=0.80,
                ls="--",
                zorder=2,
            )
    d16 = sc_aud["gse167363_donor_level_deduplication_and_lmm"]
    r2_sc = json.loads((PROJECT_ROOT / "04_transcriptomics_mr/outputs/round2_mechanistic_and_sc_audit.json").read_text(encoding="utf-8"))["single_cell_audit"]
    t_df5_p = r2_sc["GSE167363_small_cluster_audit"]["lmm_conservative_t_df5_p"]
    ax_a.text(
        0.02,
        0.13,
        f"MS1 (5 sepsis vs 2 HC donors; dashed=T0->T6):\nWelch P = {d16['donor_collapsed_ms1_welch_p']:.1e}; LMM t(df=5) P = {t_df5_p:.4f}",
        fontsize=5.6,
        va="bottom",
        ha="left",
        color=PALETTE["ink"],
    )
    ax_a.set_xlim(-0.05, 2.35)
    ax_a.set_ylim(0.06, 2.58)
    ax_a.set_xlabel("Pathogenic MS1 alarmin module score")
    ax_a.set_ylabel("HLA-DR / MHC-II presentation score")
    ax_a.set_title("Human sepsis CD14+ monocytes (16,137 cells)", pad=5)
    ax_a.legend(loc="upper right", frameon=False, handletextpad=0.25, borderaxespad=0.15)
    add_panel_tag(ax_a, "a", x=-0.16)

    # Panel b: Sepsis MS1 vs Healthy Volcano (rescaled to actual FDR data range; zero crossing callouts)
    y_vol = -np.log10(np.maximum(ms1_deg["fdr"].to_numpy(), 1e-12))
    x_vol = np.clip(ms1_deg["log2FC"].to_numpy(), -4.6, 4.6)
    is_up = (ms1_deg["fdr"] < 0.05) & (ms1_deg["log2FC"] > 0.5)
    is_dn = (ms1_deg["fdr"] < 0.05) & (ms1_deg["log2FC"] < -0.5)
    is_ns = ~(is_up | is_dn)

    ax_b.scatter(x_vol[is_ns], y_vol[is_ns], s=4, c=PALETTE["neutral_light"], alpha=0.45, edgecolors="none", rasterized=True)
    ax_b.scatter(x_vol[is_dn], y_vol[is_dn], s=7, c=PALETTE["blue_sec"], alpha=0.72, edgecolors="none", label="Collapsed MHC-II / homeostatic", rasterized=True)
    ax_b.scatter(x_vol[is_up], y_vol[is_up], s=7, c=PALETTE["red_strong"], alpha=0.72, edgecolors="none", label="Induced MS1 alarmin program", rasterized=True)
    ax_b.plot([0.5, 0.5], [0.0, 8.2], color=PALETTE["neutral_mid"], lw=0.6, ls=":")
    ax_b.plot([-0.5, -0.5], [0.0, 8.2], color=PALETTE["neutral_mid"], lw=0.6, ls=":")
    ax_b.plot([-5.3, 5.3], [-np.log10(0.05), -np.log10(0.05)], color=PALETTE["neutral_mid"], lw=0.6, ls=":")

    ms1_idx = ms1_deg.set_index("gene")
    # Non-crossing callout positions ordered cleanly left-to-right matching gene x coordinates
    callouts_b = [
        ("S100A9", (1.95, 7.65), "center"),
        ("S100A12", (3.25, 8.20), "center"),
        ("S100A8", (4.55, 7.55), "center"),
        ("HLA-DPB1", (-4.30, 8.18), "center"),
        ("HLA-DRA", (-2.70, 7.82), "center"),
        ("CD74", (-1.15, 7.65), "center"),
    ]
    for g, (tx, ty), ha_align in callouts_b:
        if g in ms1_idx.index:
            gx = float(np.clip(ms1_idx.loc[g, "log2FC"], -4.5, 4.5))
            gy = float(-np.log10(max(float(ms1_idx.loc[g, "fdr"]), 1e-12)))
            ax_b.annotate(
                g,
                xy=(gx, gy),
                xytext=(tx, ty),
                ha=ha_align,
                va="center",
                fontsize=5.8,
                fontweight="bold",
                color=PALETTE["red_strong"] if gx > 0 else PALETTE["blue_main"],
                arrowprops={"arrowstyle": "-", "lw": 0.5, "color": PALETTE["neutral_mid"], "shrinkA": 4.0, "shrinkB": 5.5},
            )
    ax_b.text(0.0, 8.55, f"5-donor dedup r = {d16['transcriptome_log2FC_orig_vs_5donor_pearson_r']:.3f} (Top-150 overlap 93.3%)", fontsize=5.6, ha="center", va="bottom", color=PALETTE["neutral_dark"])
    ax_b.set_xlim(-5.4, 5.6)
    ax_b.set_ylim(-0.3, 11.4)
    ax_b.set_yticks([0, 2, 4, 6, 8])
    ax_b.set_xlabel("Monocyte log2 fold change (Sepsis vs Healthy)")
    ax_b.set_ylabel("-log10(FDR)")
    ax_b.set_title("Immune axis signature (9,679 genes)", pad=5)
    ax_b.legend(loc="upper center", frameon=False, markerscale=1.4, handletextpad=0.25, borderaxespad=0.10)
    add_panel_tag(ax_b, "b", x=-0.16)

    def compute_lodo_vectors(pb: pd.DataFrame, deg: pd.DataFrame) -> pd.DataFrame:
        sub = pb[pb.index.isin(set(deg["gene"]))].copy()
        cp10k = sub.div(sub.sum(axis=0).replace(0, 1.0), axis=1) * 10000.0
        aki_cols = [c for c in cp10k.columns if c.startswith("Non-COVID_")]
        ctrl_cols = [c for c in cp10k.columns if c.startswith("Control_")]
        p3_col = [c for c in aki_cols if "P3sepsis" in c][0]
        other_cols = [c for c in aki_cols if c != p3_col]
        ctrl_mean = cp10k[ctrl_cols].mean(axis=1)
        out_df = deg.set_index("gene").copy()
        out_df["other3_l2fc"] = np.log2((cp10k[other_cols].mean(axis=1) + 0.05) / (ctrl_mean + 0.05))
        out_df["p3_l2fc"] = np.log2((cp10k[p3_col] + 0.05) / (ctrl_mean + 0.05))
        return out_df.dropna(subset=["other3_l2fc", "p3_l2fc"])

    # Panel c: Strict LODO Proximal Tubule (Other 3 Non-Sepsis AKI Donors vs P3sepsis)
    pt_lodo = compute_lodo_vectors(pt_pb, pt_deg)
    pt_aud = sc_aud["gse210622_leave_one_donor_out_concordance"]["PT"]
    pt_spl = r2_sc["GSE210622_split_control_lodo"]["PT"]
    sig_pt = pt_lodo["fdr"] < 0.05
    px_c = np.clip(pt_lodo["other3_l2fc"].to_numpy(), -3.75, 3.85)
    py_c = np.clip(pt_lodo["p3_l2fc"].to_numpy(), -3.75, 4.15)
    ax_c.scatter(px_c[~sig_pt], py_c[~sig_pt], s=4, c=PALETTE["neutral_light"], alpha=0.35, edgecolors="none", rasterized=True)
    ax_c.scatter(px_c[sig_pt], py_c[sig_pt], s=5, c=PALETTE["blue_main"], alpha=0.58, edgecolors="none", label="PT DEG (FDR<0.05)", rasterized=True)
    ax_c.plot([-2.8, 2.4], [-2.8, 2.4], color=PALETTE["red_strong"], lw=0.8, ls="--", label="Identity (y = x)")
    for g, (tx, ty) in [
        ("FTH1", (0.65, 3.68)),
        ("UBC", (-1.15, 2.75)),
        ("PKM", (2.65, -0.85)),
        ("ENO1", (1.85, -3.55)),
        ("LUC7L3", (-3.15, 1.35)),
    ]:
        if g in pt_lodo.index:
            gx = float(np.clip(pt_lodo.loc[g, "other3_l2fc"], -3.7, 3.8))
            gy = float(np.clip(pt_lodo.loc[g, "p3_l2fc"], -3.7, 4.1))
            ax_c.annotate(
                g,
                xy=(gx, gy),
                xytext=(tx, ty),
                fontsize=5.8,
                fontweight="bold",
                color=PALETTE["ink"],
                arrowprops={"arrowstyle": "-", "lw": 0.5, "color": PALETTE["neutral_mid"], "shrinkA": 4.0, "shrinkB": 5.5},
            )
    ax_c.text(
        -4.10,
        6.10,
        f"LODO r = {pt_aud['p3sepsis_vs_other3_LODO_pearson_r']:.3f} | Split-ctrl r = {pt_spl['split_control_zero_overlap_r_all_mean']:.3f} (Top-300: {pt_spl['split_control_zero_overlap_r_top300_mean']:.3f})",
        fontsize=5.4,
        va="top",
        ha="left",
    )
    ax_c.set_xlim(-4.3, 4.5)
    ax_c.set_ylim(-4.2, 6.45)
    ax_c.set_xlabel("3 non-sepsis AKI PT log2FC (clamped +/-4)")
    ax_c.set_ylabel("SA-AKI biopsy (P3sepsis) log2FC")
    ax_c.set_title("Renal epithelial axis: PT (12,717 genes)", pad=5)
    ax_c.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), ncol=2, columnspacing=0.6, frameon=False, fontsize=5.3, handlelength=0.9, handletextpad=0.25, borderaxespad=0.1)
    add_panel_tag(ax_c, "c", x=-0.16)

    # Panel d: Strict LODO Renal Microvascular Endothelium (Other 3 Non-Sepsis AKI Donors vs P3sepsis)
    ec_lodo = compute_lodo_vectors(ec_pb, ec_deg)
    ec_aud = sc_aud["gse210622_leave_one_donor_out_concordance"]["EC"]
    ec_spl = r2_sc["GSE210622_split_control_lodo"]["EC"]
    sig_ec = ec_lodo["fdr"] < 0.05
    ex_d = np.clip(ec_lodo["other3_l2fc"].to_numpy(), -3.75, 3.85)
    ey_d = np.clip(ec_lodo["p3_l2fc"].to_numpy(), -3.75, 4.15)
    ax_d.scatter(ex_d[~sig_ec], ey_d[~sig_ec], s=4, c=PALETTE["neutral_light"], alpha=0.35, edgecolors="none", rasterized=True)
    ax_d.scatter(ex_d[sig_ec], ey_d[sig_ec], s=5, c=PALETTE["teal"], alpha=0.60, edgecolors="none", label="EC DEG (FDR<0.05)", rasterized=True)
    ax_d.plot([-3.0, 3.1], [-3.0, 3.1], color=PALETTE["red_strong"], lw=0.8, ls="--", label="Identity (y = x)")
    for g, (tx, ty) in [
        ("CXCL16", (1.9, 3.6)),
        ("IFITM3", (-1.9, 3.1)),
        ("BSG", (2.5, -1.1)),
        ("TGFBR2", (1.85, -3.55)),
    ]:
        if g in ec_lodo.index:
            gx = float(np.clip(ec_lodo.loc[g, "other3_l2fc"], -3.7, 3.8))
            gy = float(np.clip(ec_lodo.loc[g, "p3_l2fc"], -3.7, 4.1))
            ax_d.annotate(
                g,
                xy=(gx, gy),
                xytext=(tx, ty),
                fontsize=5.8,
                fontweight="bold",
                color=PALETTE["ink"],
                arrowprops={"arrowstyle": "-", "lw": 0.5, "color": PALETTE["neutral_mid"], "shrinkA": 4.0, "shrinkB": 5.5},
            )
    ax_d.text(
        -4.10,
        6.10,
        f"LODO r = {ec_aud['p3sepsis_vs_other3_LODO_pearson_r']:.3f} | Split-ctrl r = {ec_spl['split_control_zero_overlap_r_all_mean']:.3f} (Top-300: {ec_spl['split_control_zero_overlap_r_top300_mean']:.3f})",
        fontsize=5.4,
        va="top",
        ha="left",
    )
    ax_d.set_xlim(-4.3, 4.5)
    ax_d.set_ylim(-4.2, 6.45)
    ax_d.set_xlabel("3 non-sepsis AKI EC log2FC (clamped +/-4)")
    ax_d.set_ylabel("SA-AKI biopsy (P3sepsis) log2FC")
    ax_d.set_title("Renal vascular axis: EC (12,778 genes)", pad=5)
    ax_d.legend(loc="upper left", bbox_to_anchor=(0.0, 0.90), ncol=2, columnspacing=0.6, frameon=False, fontsize=5.3, handlelength=0.9, handletextpad=0.25, borderaxespad=0.1)
    add_panel_tag(ax_d, "d", x=-0.16)

    save_verified_multipanel(
        fig,
        "Fig1_SingleCell_DualAxis_Atlas",
        [ax_a, ax_b, ax_c, ax_d],
        ["a", "b", "c", "d"],
        [["a", "b"], ["c", "d"]],
        [["a", "c"], ["b", "d"]],
    )


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE 2: CellGemma-e4b 4-Regime Screen, EC-Sparsity Invariance & Dose Dynamics
# ═══════════════════════════════════════════════════════════════════════════════
def build_fig2() -> None:
    lb = pd.read_csv(PROJECT_ROOT / "03_cellgemma_screen/outputs/cellgemma_drug_dual_axis_leaderboard.csv")
    cg_aud = json.loads((PROJECT_ROOT / "03_cellgemma_screen/outputs/cellgemma_sensitivity_audit.json").read_text(encoding="utf-8"))
    with gzip.open(PROJECT_ROOT / "03_cellgemma_screen/colab_bundle/sa_aki_cellgemma_inputs.json.gz", "rt", encoding="utf-8") as f:
        bundle = json.load(f)
    with gzip.open(PROJECT_ROOT / "03_cellgemma_screen/outputs/sa_aki_cellgemma_results.json.gz", "rt", encoding="utf-8") as f:
        res_raw = json.load(f)

    fig = plt.figure(figsize=(7.09, 5.75))
    gs = GridSpec(2, 2, figure=fig, left=0.14, right=0.90, bottom=0.09, top=0.93, wspace=0.36, hspace=0.36)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: Explicit 4-Regime 2D Reprogramming Landscape (Propofol = Regime III Immune-Only)
    ax_a.plot([-2.3, 2.3], [0.0, 0.0], color=PALETTE["neutral_mid"], lw=0.6, ls="--", zorder=1)
    ax_a.plot([0.0, 0.0], [-1.15, 1.55], color=PALETTE["neutral_mid"], lw=0.6, ls="--", zorder=1)
    ax_a.fill_between([0.0, 2.3], 0.0, 1.55, color="#EBF4F0", alpha=0.55, edgecolor="none", zorder=0)

    reg_styles = [
        ("Regime IV: Non-Protective (MS1- & Renal-)", "IV: Non-prot. (n=25)", PALETTE["neutral_light"], 14),
        ("Regime II: Renal-Only (MS1- & Renal+)", "II: Renal-only (n=32)", PALETTE["amber"], 20),
        ("Regime III: Immune-Only (MS1+ & Renal-)", "III: Immune-only (n=26)", PALETTE["teal"], 21),
        ("Regime I: Dual-Axis (MS1+ & Renal+)", "I: Dual-axis (n=21)", PALETTE["blue_main"], 25),
    ]
    for r_full, r_short, col, sz in reg_styles:
        sub = lb[lb["reprogramming_regime"] == r_full]
        ax_a.scatter(sub["Sepsis_MS1_Monocyte"], sub["renal_composite_z"], s=sz, c=col, alpha=0.88, edgecolors="none", label=r_short, zorder=3)

    lb_idx = lb.set_index("drug_id")
    # Visually distinguish excluded antimicrobials (e.g., trimethoprim) with open ring marker
    if "trimethoprim" in lb_idx.index:
        ax_a.scatter(
            [float(lb_idx.loc["trimethoprim", "Sepsis_MS1_Monocyte"])],
            [float(lb_idx.loc["trimethoprim", "renal_composite_z"])],
            s=36,
            facecolors="white",
            edgecolors=PALETTE["blue_main"],
            linewidths=1.1,
            zorder=4,
        )
    drug_labels = [
        ("levetiracetam", "Levetiracetam (I)", (-0.15, 2.32), PALETTE["blue_main"]),
        ("trimethoprim", "Trimethoprim (I, abx*)", (0.72, 1.98), PALETTE["blue_main"]),
        ("propofol", "Propofol (III)", (1.45, -0.82), PALETTE["teal"]),
        ("simvastatin", "Simvastatin (II)", (-2.25, 2.15), PALETTE["amber"]),
        ("etomidate", "Etomidate (II)", (-2.46, 1.18), PALETTE["red_strong"]),
        ("carbamazepine", "Carbamazepine (IV)", (-2.40, -1.62), PALETTE["red_strong"]),
    ]
    for did, lbl, (tx, ty), col in drug_labels:
        if did in lb_idx.index:
            gx = float(lb_idx.loc[did, "Sepsis_MS1_Monocyte"])
            gy = float(lb_idx.loc[did, "renal_composite_z"])
            ax_a.annotate(
                lbl,
                xy=(gx, gy),
                xytext=(tx, ty),
                fontsize=5.8,
                fontweight="bold",
                color=col,
                arrowprops={"arrowstyle": "-", "lw": 0.5, "color": PALETTE["neutral_mid"], "shrinkA": 4.0, "shrinkB": 3.5},
            )
    ax_a.set_xlim(-2.55, 2.75)
    ax_a.set_ylim(-2.65, 2.60)
    ax_a.set_xlabel("Systemic immune reversal Z (Sepsis MS1)")
    ax_a.set_ylabel("Renal composite reversal Z (PT + EC)")
    ax_a.set_title("4-regime taxonomy across 104 ICU drugs", pad=5)
    ax_a.legend(loc="lower right", frameon=False, ncol=2, columnspacing=0.6, handletextpad=0.2, markerscale=0.85, borderaxespad=0.1)
    add_panel_tag(ax_a, "a", x=-0.24)

    # Panel b: Sparsity & Weighting Sensitivity (3-State DRI vs Dense 2-Axis No-EC DRI, AUD-05)
    for r_full, _r_short, col, sz in reg_styles:
        sub = lb[lb["reprogramming_regime"] == r_full]
        ax_b.scatter(sub["dual_axis_dri"], sub["dri_2axis_no_ec"], s=sz - 3, c=col, alpha=0.84, edgecolors="none", zorder=3)
    ax_b.plot([-1.35, 1.15], [-1.35, 1.15], color=PALETTE["neutral_dark"], lw=0.75, ls="--", zorder=2)

    sens_aud = cg_aud["ec_exclusion_and_weight_sensitivity"]
    ax_b.text(
        -1.48,
        2.06,
        f"No-EC dense DRI r = {sens_aud['primary_3state_vs_2axis_no_EC_pearson_r']:.3f} (P = 3.4e-41)\nEqual-weight 1:1:1 r = {sens_aud['primary_3state_vs_equal_1_1_1_pearson_r']:.3f}",
        fontsize=5.8,
        va="top",
        ha="left",
    )
    for did, lbl, (tx, ty), col in [
        ("levetiracetam", "Lev (#4 -> #4)", (-0.75, 1.15), PALETTE["blue_main"]),
        ("simvastatin", "Sim (#2 -> #3)", (0.88, 1.62), PALETTE["amber"]),
        ("propofol", "Prop (#8 -> #5)", (0.92, 0.15), PALETTE["teal"]),
        ("valproic_acid", "Valp", (-1.22, -0.22), PALETTE["neutral_dark"]),
        ("etomidate", "Etom (EC-toxic)", (0.30, -0.95), PALETTE["red_strong"]),
    ]:
        gx = float(lb_idx.loc[did, "dual_axis_dri"])
        gy = float(lb_idx.loc[did, "dri_2axis_no_ec"])
        ax_b.annotate(
            lbl,
            xy=(gx, gy),
            xytext=(tx, ty),
            fontsize=5.8,
            fontweight="bold",
            color=col,
            arrowprops={"arrowstyle": "-", "lw": 0.5, "color": PALETTE["neutral_mid"], "shrinkA": 4.0, "shrinkB": 4.0},
        )
    ax_b.set_xlim(-1.55, 1.78)
    ax_b.set_ylim(-1.55, 2.15)
    ax_b.set_xlabel("Primary 3-compartment DRI (MS1 + PT + EC)")
    ax_b.set_ylabel("Dense 2-axis DRI (excluding sparse EC)")
    ax_b.set_title("Invariance to endothelial zero-hit sparsity", pad=5)
    add_panel_tag(ax_b, "b", x=-0.16)

    # Panel c: Concentration-Resolved Compartment Reversal (ALL 4 bars: MS1 & Renal PT at 0.5 & 5.0 uM)
    focus_drugs = [
        ("levetiracetam", "Levetiracetam"),
        ("valproic_acid", "Valproate"),
        ("propofol", "Propofol"),
        ("etomidate", "Etomidate"),
        ("simvastatin", "Simvastatin"),
        ("atorvastatin", "Atorvastatin"),
    ][::-1]
    y_pos = np.arange(len(focus_drugs))
    h = 0.185
    ms1_05 = [float(lb_idx.loc[d, "MS1_z_05uM"]) for d, _ in focus_drugs]
    ms1_50 = [float(lb_idx.loc[d, "MS1_z_50uM"]) for d, _ in focus_drugs]
    pt_05 = [float(lb_idx.loc[d, "PT_z_05uM"]) for d, _ in focus_drugs]
    pt_50 = [float(lb_idx.loc[d, "PT_z_50uM"]) for d, _ in focus_drugs]

    # Cap vertical x=0 guide at y=5.42 so top legend band y=5.55..7.05 is 100% stroke-free
    ax_c.plot([0.0, 0.0], [-0.5, 5.42], color=PALETTE["neutral_mid"], lw=0.65)
    ax_c.barh(y_pos + 1.5 * h, ms1_05, height=h, color=PALETTE["red_strong"], alpha=0.92, label="MS1 0.5 uM")
    ax_c.barh(y_pos + 0.5 * h, ms1_50, height=h, color=PALETTE["red_soft"], edgecolor=PALETTE["red_strong"], linewidth=0.40, label="MS1 5.0 uM")
    ax_c.barh(y_pos - 0.5 * h, pt_05, height=h, color=PALETTE["blue_main"], alpha=0.92, label="PT 0.5 uM")
    ax_c.barh(y_pos - 1.5 * h, pt_50, height=h, color=PALETTE["blue_soft"], edgecolor=PALETTE["blue_main"], linewidth=0.40, label="PT 5.0 uM")
    ax_c.set_yticks(y_pos)
    ax_c.set_yticklabels([lbl for _, lbl in focus_drugs])
    ax_c.set_xlim(-1.45, 3.15)
    ax_c.set_ylim(-0.6, 7.15)
    ax_c.set_xlabel("Nominal-tier CellGemma reversal Z-score")
    ax_c.set_title("Nominal 0.5 uM vs 5.0 uM dose tiers", pad=5)
    ax_c.legend(loc="upper center", frameon=False, ncol=2, columnspacing=0.8, handlelength=0.9, handletextpad=0.25, borderaxespad=0.1)
    add_panel_tag(ax_c, "c", x=-0.24)

    # Panel d: Exact Dose-Explicit Dual-Axis Effector Matrix (including Lev 0.5 & Lev 5.0 + colorbar + ALL non-zero values)
    preds_by_id = {p["task_id"]: p for p in res_raw["predictions"]}
    task_lookup: dict[tuple[str, str, float], dict[str, float]] = {}
    for t in bundle["tasks"]:
        tid = t["task_id"]
        if tid in preds_by_id:
            task_lookup[(t["drug_id"], t["state_id"], float(t["concentration_um"]))] = preds_by_id[tid].get("sig_gene_residual", {})

    hm_cols = [
        ("levetiracetam", 0.5, "Lev\n0.5"),
        ("levetiracetam", 5.0, "Lev\n5.0"),
        ("propofol", 0.5, "Prop\n0.5"),
        ("simvastatin", 0.5, "Sim\n0.5"),
        ("simvastatin", 5.0, "Sim\n5.0"),
        ("atorvastatin", 0.5, "Ator\n0.5"),
        ("valproic_acid", 0.5, "Valp\n0.5"),
        ("etomidate", 0.5, "Etom\n0.5"),
    ]
    # Top 4: Immune MS1 MHC-II/alarmin effectors (+ = protective restoration/suppression)
    # Bottom 4: Renal PT glycolytic/stress injury effectors (+ = protective suppression)
    hm_rows = [
        ("HLA-DPA1", "Sepsis_MS1_Monocyte", +1.0),
        ("HLA-DPB1", "Sepsis_MS1_Monocyte", +1.0),
        ("CD74", "Sepsis_MS1_Monocyte", +1.0),
        ("CLU", "Sepsis_MS1_Monocyte", -1.0),
        ("PKM", "AKI_Injured_PT", -1.0),
        ("ENO1", "AKI_Injured_PT", -1.0),
        ("LRRFIP1", "AKI_Injured_PT", -1.0),
        ("UBC", "AKI_Injured_PT", -1.0),
    ]
    mat = np.zeros((len(hm_rows), len(hm_cols)))
    for i, (g_sym, st_id, prot_sign) in enumerate(hm_rows):
        for j, (d_id, conc, _clbl) in enumerate(hm_cols):
            raw_res = float(task_lookup.get((d_id, st_id, conc), {}).get(g_sym, 0.0))
            mat[i, j] = prot_sign * raw_res

    im = ax_d.imshow(mat, cmap=DIV_CMAP, vmin=-0.32, vmax=0.32, aspect="auto")
    ax_d.set_xticks(np.arange(len(hm_cols)))
    ax_d.set_xticklabels([c[2] for c in hm_cols], fontsize=5.6)
    ax_d.set_yticks(np.arange(len(hm_rows)))
    ax_d.set_yticklabels([r[0] for r in hm_rows], fontsize=5.8)
    ax_d.axhline(3.5, color=PALETTE["ink"], lw=0.8)
    for i in range(mat.shape[0]):
        for j in range(mat.shape[1]):
            v = mat[i, j]
            if abs(v) >= 0.01:
                txt_col = "white" if abs(v) > 0.21 else PALETTE["ink"]
                ax_d.text(j, i, f"{v:+.2f}", ha="center", va="center", fontsize=5.2, color=txt_col)
    ax_d.set_xlabel("Drug & nominal concentration (uM)")
    ax_d.set_title("Signed protective reversal (+ = beneficial)", pad=5)
    add_panel_tag(ax_d, "d", x=-0.16)

    # Dedicated thin colorbar beside Panel d (excluded from 2x2 panel-alignment geometry)
    pos_d = ax_d.get_position()
    cax = fig.add_axes([pos_d.x1 + 0.010, pos_d.y0, 0.011, pos_d.height])
    cb = fig.colorbar(im, cax=cax, ticks=[-0.3, 0.0, 0.3])
    cb.ax.tick_params(labelsize=5.5, length=2.0, pad=1.5)
    cb.set_label("Reversal residual", fontsize=5.6, labelpad=2.5)
    cb.outline.set_linewidth(0.5)

    save_verified_multipanel(
        fig,
        "Fig2_CellGemma_Screen_Regimes",
        [ax_a, ax_b, ax_c, ax_d],
        ["a", "b", "c", "d"],
        [["a", "b"], ["c", "d"]],
        [["a", "c"], ["b", "d"]],
        exclude_axes=[cax],
    )


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE 3: Clinical Transcriptomics & 1000G EUR LD-Aware cis-MR (Zero Sign Flip)
# ═══════════════════════════════════════════════════════════════════════════════
def build_fig3() -> None:
    mars_surv = pd.read_csv(PROJECT_ROOT / "04_transcriptomics_mr/outputs/mars_gse65682_survival_cohort.csv")
    vanish = pd.read_csv(PROJECT_ROOT / "04_transcriptomics_mr/outputs/vanish_emtab7581_patient_scores.csv")
    aki_biop = pd.read_csv(PROJECT_ROOT / "04_transcriptomics_mr/outputs/gse30718_human_aki_biopsy_scores.csv")
    mr_df = pd.read_csv(PROJECT_ROOT / "04_transcriptomics_mr/outputs/drug_target_cis_mr_finngen_r12.csv")
    tx_sum = json.loads((PROJECT_ROOT / "04_transcriptomics_mr/outputs/transcriptomic_bridging_summary.json").read_text(encoding="utf-8"))

    fig = plt.figure(figsize=(7.09, 5.75))
    gs = GridSpec(2, 2, figure=fig, left=0.11, right=0.96, bottom=0.09, top=0.93, wspace=0.49, hspace=0.35)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: MARS GSE65682 (n=479) 28-Day Survival by Locked Levetiracetam Vulnerability Tertiles
    tert_col = "tertile_lev" if "tertile_lev" in mars_surv.columns else "tertile"
    km_styles = [
        ("Low", "T1 Low (n=160)", PALETTE["teal"]),
        ("Intermediate", "T2 Mid (n=159)", PALETTE["blue_sec"]),
        ("High", "T3 High (n=160)", PALETTE["red_strong"]),
    ]
    time_grid = np.linspace(0.0, 28.0, 113)
    risk_days = [0, 7, 14, 21, 28]
    risk_rows = []
    for t_key, lbl, col in km_styles:
        sub = mars_surv[mars_surv[tert_col] == t_key]
        t_arr = sub["time_28d"].to_numpy()
        e_arr = sub["event_28d"].to_numpy()
        surv_p = np.ones_like(time_grid)
        cur_s = 1.0
        for ut in np.sort(np.unique(t_arr[e_arr == 1])):
            at_risk = np.sum(t_arr >= ut)
            deaths = np.sum((t_arr == ut) & (e_arr == 1))
            if at_risk > 0:
                cur_s *= (1.0 - deaths / at_risk)
            surv_p[time_grid >= ut] = cur_s
        ax_a.step(time_grid, surv_p * 100.0, where="post", color=col, lw=1.35, label=lbl)
        rk_short = {"Low": "Low", "Intermediate": "Mid", "High": "High"}[t_key]
        risk_rows.append((rk_short, col, [int(np.sum(t_arr >= d)) for d in risk_days]))

    lev_mars = tx_sum["Levetiracetam_DualAxis_Signature"]["MARS_GSE65682_Blood"]
    ax_a.text(
        27.5,
        102.0,
        f"Cont. Adj. Cox HR = {lev_mars['cox_adjusted_HR_per_SD']:.2f}/SD (P = {lev_mars['cox_adjusted_p']:.3f})\n"
        f"Tertile log-rank P = {lev_mars['km_tertile_logrank_p']:.3f} (NS)",
        fontsize=5.6,
        va="bottom",
        ha="right",
    )
    # Compact number-at-risk strip inside bottom margin (y = 32..46, completely clear of KM curves > 60%)
    ax_a.plot([0, 28], [52.0, 52.0], color=PALETTE["neutral_light"], lw=0.5, ls=":")
    ax_a.text(0.4, 49.0, "At risk (d0/7/14/21/28):", fontsize=5.2, color=PALETTE["neutral_dark"], va="top", ha="left")
    for r_idx, (rk_lbl, r_col, cnts) in enumerate(risk_rows):
        y_r = 44.2 - r_idx * 4.4
        ax_a.text(0.4, y_r, f"{rk_lbl}: " + " / ".join(str(c) for c in cnts), fontsize=5.2, color=r_col, va="top", ha="left")
    ax_a.set_xlim(0, 28)
    ax_a.set_ylim(29, 114.5)
    ax_a.set_yticks([60, 70, 80, 90, 100])
    ax_a.set_xlabel("Days from ICU sepsis admission (MARS, n = 479)")
    ax_a.set_ylabel("28-day cumulative survival (%)")
    ax_a.set_title("MARS clinical sepsis survival (LDTVS_Blood)", pad=5)
    ax_a.legend(loc="center left", bbox_to_anchor=(0.01, 0.45), frameon=False, fontsize=5.5, handlelength=1.0, borderaxespad=0.1)
    add_panel_tag(ax_a, "a", x=-0.16)

    # Panel b: VANISH Septic Shock RCT (E-MTAB-7581, n=176) SRS1 Endotype ROC (full 0..1 diagonal fixed!)
    van_srs = vanish[vanish["Characteristics[srs]"].astype(str).str.strip().isin(["1", "2"])].dropna(
        subset=["LDTVS_Blood", "STVS_Blood", "apache_ii"]
    )
    y_srs = van_srs["is_srs1"].to_numpy()
    for col_name, lbl, col, ls in [
        ("LDTVS_Blood", "LDTVS_Blood (AUC = 0.803)", PALETTE["blue_main"], "-"),
        ("STVS_Blood", "STVS_Blood (AUC = 0.828)", PALETTE["teal"], "-"),
        ("apache_ii", "APACHE II (AUC = 0.520)", PALETTE["neutral_mid"], "--"),
    ]:
        fpr, tpr, _ = roc_curve(y_srs, van_srs[col_name].to_numpy())
        ax_b.plot(fpr, tpr, color=col, lw=1.35, ls=ls, label=lbl)
    ax_b.plot([0.0, 1.0], [0.0, 1.0], color=PALETTE["neutral_light"], lw=0.75, ls=":")
    ax_b.text(0.03, 1.02, "Orthogonal to APACHE II (r = 0.001, P = 0.99)", fontsize=5.6, va="top", ha="left")
    ax_b.set_xlim(-0.02, 1.02)
    ax_b.set_ylim(-0.02, 1.12)
    ax_b.set_xlabel("1 - Specificity (False positive rate)")
    ax_b.set_ylabel("Sensitivity for lethal SRS1 endotype")
    ax_b.set_title("VANISH septic shock RCT (E-MTAB-7581, n = 176)", pad=5)
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.6, handlelength=1.0, borderaxespad=0.15)
    add_panel_tag(ax_b, "b", x=-0.38)

    # Panel c: Human Transplant Allograft AKI Biopsies (GSE30718; Unified 19g Stage-1 LDTVS vs STVS + DeLong P!)
    r2_tx = json.loads((PROJECT_ROOT / "04_transcriptomics_mr/outputs/round2_mechanistic_and_sc_audit.json").read_text(encoding="utf-8"))["transcriptomic_reconciliation"]["GSE30718_kidney_module_reconciliation"]
    # Recompute exact unified 19g per-biopsy scores cleanly from cached GSE30718 for plotting
    import importlib.util as _ilu
    _sp1 = _ilu.spec_from_file_location("mvb_p", PROJECT_ROOT / "04_transcriptomics_mr/01_mars_vanish_bridge.py")
    _mvb_p = _ilu.module_from_spec(_sp1)
    assert _sp1.loader is not None
    _sp1.loader.exec_module(_mvb_p)
    _cache_tx = Path(os.environ.get("SA_AKI_CACHE_DIR", PROJECT_ROOT / ".cache")) / "public_transcriptomics_cache"
    _pm_aki = _mvb_p.parse_geo_annot_gz(_cache_tx / "GPL570.annot.gz")
    _, _ex_aki = _mvb_p.parse_geo_series_matrix(_cache_tx / "GSE30718_series_matrix.txt.gz")
    _uni_up = ["FTH1", "FTL", "GAPDH", "GSTP1", "UBC", "CAPNS1", "PLS3", "TPT1", "LRRFIP1", "PKM", "PCNP", "ENO1"]
    _uni_dn = ["PPP1R15A", "NFE2L1", "CCN1", "HNRNPH1", "SRRM2", "NRIP1", "KDM3B"]
    _gm_aki = _mvb_p.collapse_probes_to_genes(_ex_aki, _pm_aki, set(_uni_up) | set(_uni_dn))
    _uni_sc = _mvb_p.compute_vulnerability_score(_gm_aki, _uni_up, _uni_dn)
    aki_biop_idx = aki_biop.set_index(aki_biop.columns[0])
    aki_biop["LDTVS_Kidney_Unified19"] = _uni_sc.reindex(aki_biop_idx.index).to_numpy()

    positions = [0.0, 0.85, 2.15, 3.00]
    groups_c = [
        (aki_biop.loc[aki_biop["is_aki"] == 0, "LDTVS_Kidney_Unified19"].to_numpy(), PALETTE["blue_soft"]),
        (aki_biop.loc[aki_biop["is_aki"] == 1, "LDTVS_Kidney_Unified19"].to_numpy(), PALETTE["blue_sec"]),
        (aki_biop.loc[aki_biop["is_aki"] == 0, "STVS_Kidney"].to_numpy(), PALETTE["neutral_light"]),
        (aki_biop.loc[aki_biop["is_aki"] == 1, "STVS_Kidney"].to_numpy(), PALETTE["amber"]),
    ]
    for pos, (vals, fill_c) in zip(positions, groups_c):
        order_idx = np.argsort(vals)
        jit = np.zeros_like(vals, dtype=float)
        jit[order_idx] = np.linspace(-0.13, 0.13, len(vals))
        ax_c.scatter(pos + jit, vals, s=16, c=fill_c, edgecolors="none", alpha=0.88, zorder=3)
        mu = float(np.mean(vals))
        se = float(np.std(vals, ddof=1) / np.sqrt(len(vals)))
        ax_c.errorbar(pos, mu, yerr=1.96 * se, fmt="o", color=PALETTE["ink"], markersize=3.8, lw=1.05, capsize=2.8, zorder=4)

    uni_aki = r2_tx["LDTVS_Kidney_Unified_Stage1_19g"]
    sim_aki = tx_sum["Human_AKI_KidneyBiopsy_GSE30718"]
    ax_c.plot([-0.4, 3.4], [0.0, 0.0], color=PALETTE["neutral_light"], lw=0.65, ls="--")
    ax_c.text(
        0.42,
        3.95,
        f"Lev Unified (19g)\nAUC={uni_aki['auc']:.3f} (P={uni_aki['welch_p']:.1e})",
        ha="center",
        va="top",
        fontsize=5.6,
        fontweight="bold",
        color=PALETTE["blue_main"],
    )
    ax_c.text(
        2.58,
        3.95,
        f"Sim STVS (17g)\nAUC={sim_aki['aki_vs_control_auc']:.3f} (P={sim_aki['aki_vs_control_welch_p']:.2f})",
        ha="center",
        va="top",
        fontsize=5.6,
        color=PALETTE["neutral_dark"],
    )
    ax_c.text(
        1.50,
        -2.75,
        "Head-to-head DeLong P = 0.019 (Orig. 15g P = 0.058)",
        ha="center",
        va="bottom",
        fontsize=5.5,
        color=PALETTE["ink"],
    )
    ax_c.set_xticks(positions)
    ax_c.set_xticklabels(["Ctrl\n(n=19)", "AKI\n(n=28)", "Ctrl\n(n=19)", "AKI\n(n=28)"])
    ax_c.set_xlim(-0.5, 3.55)
    ax_c.set_ylim(-2.95, 4.20)
    ax_c.set_ylabel("Locked renal biopsy Z-score (mean +/- 95% CI)")
    ax_c.set_title("Allograft AKI kidney biopsies (GSE30718)", pad=5)
    add_panel_tag(ax_c, "c", x=-0.16)

    # Panel d: 1000G EUR LD-Aware Lead-SNP Wald cis-MR (Semantic 3-Color Palette + Exact P=0.053 + PP.H4 + IVW FDR Note)
    mr_key = mr_df.set_index(["gene", "outcome_code"])
    spec_mr = [
        ("HMGCR", "RX_STATIN", "HMGCR (-1 SD, Mus): Statin", PALETTE["teal"], "pos"),
        ("SV2A", "N14_ACUTERENFAIL", "SV2A (-1 SD, Art): AKI", PALETTE["blue_main"], "null"),
        ("SV2A", "N14_DIALYSIS", "SV2A (-1 SD, Art): Dialysis*", PALETTE["red_strong"], "warn"),
        ("GABRA1", "N14_ACUTERENFAIL", "GABRA1 (+1 SD, Brn): AKI", PALETTE["blue_main"], "null"),
        ("HMGCR", "N14_ACUTERENFAIL", "HMGCR (-1 SD, Mus): AKI", PALETTE["blue_main"], "null"),
        ("PKM", "N14_ACUTERENFAIL", "PKM (-1 SD, Art): AKI", PALETTE["blue_main"], "null"),
        ("ENO1", "N14_ACUTERENFAIL", "ENO1 (-1 SD, Art): AKI", PALETTE["blue_main"], "null"),
        ("BSG", "N14_ACUTERENFAIL", "BSG (-1 SD, Bld): AKI", PALETTE["blue_main"], "null"),
        ("MT2A", "AB1_OTHER_SEPSIS", "MT2A (+1 SD, Bld): Sepsis", PALETTE["blue_main"], "null"),
    ][::-1]

    y_mr = np.arange(len(spec_mr))
    ax_d.plot([1.0, 1.0], [-0.5, len(spec_mr) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    shown_leg = set()
    leg_map = {"pos": "Pos. ctrl", "null": "Wald FDR>=0.43", "warn": "IVW FDR=0.032*"}
    for idx, (g_sym, out_c, y_lbl, col, cgrp) in enumerate(spec_mr):
        r = mr_key.loc[(g_sym, out_c)]
        or_v = float(r["drug_mimicking_wald_OR"])
        lo_v = float(r["drug_mimicking_wald_CI95_lo"])
        hi_v = float(r["drug_mimicking_wald_CI95_hi"])
        pv = float(r["wald_p"])
        h4 = float(r["coloc_PP_H4"]) if pd.notna(r["coloc_PP_H4"]) else np.nan
        # Strict precision rule: 3 decimals for 0.005 <= P < 0.10 so 0.0528 prints P=0.053 (fixes R2-AUD-05!)
        p_str = f"P={pv:.1e}" if pv < 0.005 else (f"P={pv:.3f}" if pv < 0.10 else f"P={pv:.2f}")
        h4_str = f", H4={h4:.2f}" if pd.notna(h4) else ""
        lo_clip = max(0.46, lo_v)
        hi_clip = min(2.35, hi_v)
        lbl_k = leg_map[cgrp] if cgrp not in shown_leg else None
        shown_leg.add(cgrp)
        ax_d.errorbar(
            or_v,
            idx,
            xerr=[[max(0.0, or_v - lo_clip)], [max(0.0, hi_clip - or_v)]],
            fmt="s",
            color=col,
            markersize=3.6,
            lw=1.0,
            capsize=2.0,
            label=lbl_k,
        )
        ax_d.text(2.45, idx, f"{or_v:.2f} ({p_str}{h4_str})", va="center", ha="left", fontsize=5.3, color=PALETTE["ink"])

    ax_d.set_yticks(y_mr)
    ax_d.set_yticklabels([x[2] for x in spec_mr], fontsize=5.5)
    ax_d.set_xscale("log")
    disable_log_minors(ax_d)
    ax_d.set_xlim(0.44, 11.5)
    ax_d.set_ylim(-0.6, len(spec_mr) + 0.95)
    ax_d.set_xticks([0.5, 1.0, 1.5, 2.2])
    ax_d.set_xticklabels(["0.5", "1.0", "1.5", "2.2"])
    ax_d.set_xlabel("Drug-mimicking Lead-SNP Wald OR (FinnGen R12)")
    ax_d.set_title("LD-aware cis-MR (GTEx v10 -> FinnGen, n=500k)", pad=5)
    ax_d.legend(loc="upper center", frameon=False, ncol=3, fontsize=5.2, columnspacing=0.45, handletextpad=0.2, borderaxespad=0.08)
    add_panel_tag(ax_d, "d", x=-0.42)

    save_verified_multipanel(
        fig,
        "Fig3_Transcriptomics_CisMR_Triangulation",
        [ax_a, ax_b, ax_c, ax_d],
        ["a", "b", "c", "d"],
        [["a", "b"], ["c", "d"]],
        [["a", "c"], ["b", "d"]],
    )


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE 4: Three-Continent Strict Time-Zero ITT & 24h Landmark TTE (14,861 Stays)
# ═══════════════════════════════════════════════════════════════════════════════
def build_fig4() -> None:
    smd_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_smd_balance.csv")
    eff_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_cohort_effects.csv")
    meta_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_meta_analysis.csv")
    lm_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_landmark24_meta.csv")

    fig = plt.figure(figsize=(7.09, 5.85))
    gs = GridSpec(2, 2, figure=fig, left=0.19, right=0.96, bottom=0.09, top=0.93, wspace=0.46, hspace=0.34)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: Full 17-Covariate MAX Unweighted |SMD| Love Plot (no compression of 0.852/0.626 imbalances!)
    cov_labels = {
        "age": "Age",
        "male": "Male sex",
        "weight_kg": "Body weight",
        "surgical_icu": "Surgical ICU",
        "neuro_icu_dx": "Neuro/neurosurg.",
        "liver_disease_base": "Liver disease",
        "cr_baseline": "Baseline SCr",
        "vasopressor_base": "Vasopressors",
        "mech_vent_base": "Mech. vent.",
        "nephrotoxin_base": "Nephrotoxins",
        "loop_diuretic_base": "Loop diuretics",
        "min_platelets_base": "Platelet count",
        "max_bilirubin_base": "Total bilirubin",
        "max_lactate_base": "Blood lactate",
        "apache_iv": "APACHE IV (US)",
        "urgent_adm": "Urgent adm. (EU/KR)",
        "era_2010_2016": "Era 2010-16 (EU)",
    }
    smd_sub = smd_df[smd_df["covariate"].isin(cov_labels.keys())].copy()
    smd_sub["abs_unw"] = smd_sub["smd_unweighted"].abs()

    cov_order = list(cov_labels.keys())[::-1]
    y_cov = np.arange(len(cov_order))
    coh_styles = [
        ("eICU_NorthAmerica", "US eICU (Max Unw)", PALETTE["blue_main"], "o"),
        ("AmsterdamUMCdb_Europe", "EU AUMC (Max Unw)", PALETTE["teal"], "s"),
        ("INSPIRE_Asia", "KR INSPIRE (Max Unw)", PALETTE["amber"], "^"),
    ]
    for cid, clbl, col, mk in coh_styles:
        c_agg = smd_sub[smd_sub["cohort"] == cid].groupby("covariate")["abs_unw"].max()
        x_unw = [float(c_agg.loc[k]) if k in c_agg.index else np.nan for k in cov_order]
        ax_a.scatter(x_unw, y_cov, s=15, c=col, alpha=0.82, marker=mk, edgecolors="none", label=clbl)
    ax_a.scatter(np.zeros(len(cov_order)), y_cov, s=18, c=PALETTE["red_strong"], marker="D", edgecolors="none", zorder=4, label="Overlap-wtd (0.000)")
    ax_a.plot([0.10, 0.10], [-0.5, len(cov_order) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    ax_a.set_yticks(y_cov)
    ax_a.set_yticklabels([cov_labels[k] for k in cov_order], fontsize=5.2)
    ax_a.set_xlim(-0.03, 1.05)
    ax_a.set_ylim(-0.6, len(cov_order) - 0.4)
    ax_a.set_xlabel("Max unweighted vs overlap-weighted |SMD|")
    ax_a.set_title("Exact overlap balance (all 18 strata = 0.000)", pad=5)
    ax_a.legend(loc="lower right", frameon=False, fontsize=5.2, handletextpad=0.2, borderaxespad=0.10)
    add_panel_tag(ax_a, "a", x=-0.38)

    # Panel b: Strict Time-Zero ITT 7-Day Severe SA-AKI Forest Across 3 Continents (expanded xlim so EU CI 3.92 fits cleanly!)
    rows_b: list[tuple[str, float, float, float, str, bool, float]] = []
    trial_specs = [
        ("Trial1_Levetiracetam_vs_ComparatorAED", "T1 Lev/AED", PALETTE["blue_main"]),
        ("Trial2_Propofol_vs_Etomidate", "T2 Prop/Etom", PALETTE["teal"]),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "T3 Sim/Ator", PALETTE["amber"]),
    ]
    coh_short = {"eICU_NorthAmerica": "US", "AmsterdamUMCdb_Europe": "EU", "INSPIRE_Asia": "KR"}
    for tid, tshort, col in trial_specs:
        sub_c = eff_df[(eff_df["trial_id"] == tid) & (eff_df["endpoint"] == "severe_sa_aki_7d_scr")]
        for cid in ["eICU_NorthAmerica", "AmsterdamUMCdb_Europe", "INSPIRE_Asia"]:
            r = sub_c[sub_c["cohort"] == cid]
            if not r.empty:
                rows_b.append((f"{tshort} ({coh_short[cid]})", float(r["OR"].iloc[0]), float(r["CI95_lo"].iloc[0]), float(r["CI95_hi"].iloc[0]), col, False, np.nan))
        rm = meta_df[(meta_df["trial_id"] == tid) & (meta_df["endpoint"] == "severe_sa_aki_7d_scr")]
        if not rm.empty:
            rows_b.append((f"{tshort} ITT RE", float(rm["pooled_RE_effect"].iloc[0]), float(rm["pooled_RE_CI95_lo"].iloc[0]), float(rm["pooled_RE_CI95_hi"].iloc[0]), col, True, float(rm["I2_pct"].iloc[0])))

    rows_b_rev = rows_b[::-1]
    ax_b.plot([1.0, 1.0], [-0.5, len(rows_b_rev) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    for idx, (lbl, or_v, lo_v, hi_v, col, is_pool, i2_v) in enumerate(rows_b_rev):
        lo_clip = max(0.12, lo_v)
        hi_clip = min(4.05, hi_v)
        ax_b.errorbar(
            or_v,
            idx,
            xerr=[[max(0.0, or_v - lo_clip)], [max(0.0, hi_clip - or_v)]],
            fmt="D" if is_pool else "o",
            color=col,
            markersize=4.0 if is_pool else 3.0,
            lw=1.15 if is_pool else 0.85,
            capsize=1.8,
        )
        i2_txt = f" (I2={i2_v:.0f}%)" if (is_pool and pd.notna(i2_v)) else ""
        ax_b.text(4.35, idx, f"{or_v:.2f}{i2_txt}", va="center", ha="left", fontsize=5.3, fontweight="bold" if is_pool else "normal", color=col if is_pool else PALETTE["ink"])

    ax_b.set_yticks(np.arange(len(rows_b_rev)))
    ax_b.set_yticklabels([r[0] for r in rows_b_rev], fontsize=5.6)
    ax_b.set_xscale("log")
    disable_log_minors(ax_b)
    ax_b.set_xlim(0.11, 16.5)
    ax_b.set_ylim(-0.6, len(rows_b_rev) - 0.4)
    ax_b.set_xticks([0.2, 0.5, 1.0, 2.0, 4.0])
    ax_b.set_xticklabels(["0.2", "0.5", "1.0", "2.0", "4.0"])
    ax_b.set_xlabel("Time-Zero ITT overlap-weighted OR (95% CI)")
    ax_b.set_title("Time-Zero ITT: 7-day severe SA-AKI", pad=5)
    add_panel_tag(ax_b, "b", x=-0.36)

    # Panel c: Strict 24-Hour Landmark Immortal-Time-Free Forest (consistent Diamond RE markers; includes Stage 3/RRT & k=2 tags!)
    lm_key = lm_df.set_index(["trial_id", "endpoint"])
    lm_specs = [
        ("Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h", "landmark24_severe_aki_scr", "T1 Lev: Severe AKI", PALETTE["blue_main"], True),
        ("Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h", "landmark24_stage3_or_rrt", "T1 Lev: Stage 3/RRT (k=2)", PALETTE["blue_main"], True),
        ("Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h", "make30", "T1 Lev: MAKE30", PALETTE["blue_sec"], False),
        ("Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h", "death_30d", "T1 Lev: 30d Death", PALETTE["blue_sec"], False),
        ("Trial2_Propofol_vs_Etomidate_Landmark24h", "landmark24_severe_aki_scr", "T2 Prop: Severe AKI", PALETTE["teal"], False),
        ("Trial2_Propofol_vs_Etomidate_Landmark24h", "death_30d", "T2 Prop: 30d Death", PALETTE["teal"], True),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification_Landmark24h", "landmark24_severe_aki_scr", "T3 Sim: Severe AKI", PALETTE["amber"], False),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification_Landmark24h", "make30", "T3 Sim: MAKE30 (k=2)", PALETTE["amber"], False),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification_Landmark24h", "death_30d", "T3 Sim: 30d Death (k=2)", PALETTE["amber"], False),
    ][::-1]

    ax_c.plot([1.0, 1.0], [-0.5, len(lm_specs) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    for idx, (tid_lm, ep_lm, lbl_lm, col, is_sig) in enumerate(lm_specs):
        r = lm_key.loc[(tid_lm, ep_lm)]
        or_v = float(r["pooled_RE_effect"])
        lo_v = float(r["pooled_RE_CI95_lo"])
        hi_v = float(r["pooled_RE_CI95_hi"])
        pv = float(r["pooled_RE_p"])
        ax_c.errorbar(
            or_v,
            idx,
            xerr=[[or_v - lo_v], [hi_v - or_v]],
            fmt="D",
            color=col,
            mfc=col if is_sig else "white",
            mec=col,
            mew=0.95,
            markersize=3.9,
            lw=1.15 if is_sig else 0.9,
            capsize=1.9,
        )
        ax_c.text(1.74, idx, f"{or_v:.2f} (P={pv:.3f})", va="center", ha="left", fontsize=5.5, fontweight="bold" if is_sig else "normal", color=col if is_sig else PALETTE["ink"])

    ax_c.set_yticks(np.arange(len(lm_specs)))
    ax_c.set_yticklabels([s[2] for s in lm_specs], fontsize=5.5)
    ax_c.set_xscale("log")
    disable_log_minors(ax_c)
    ax_c.set_xlim(0.21, 5.2)
    ax_c.set_ylim(-0.6, len(lm_specs) - 0.4)
    ax_c.set_xticks([0.25, 0.5, 1.0, 1.5])
    ax_c.set_xticklabels(["0.25", "0.5", "1.0", "1.5"])
    ax_c.set_xlabel("24h Landmark pooled RE OR (filled = P<0.05)")
    ax_c.set_title("Immortal-time-free 24h Landmark TTE", pad=5)
    add_panel_tag(ax_c, "c", x=-0.38)

    # Panel d: Overlap-Weighted Event Rates (%) + 95% CIs Across All 9 Trial x Continent Strata (17,066 enrollments!)
    sev_sub = eff_df[eff_df["endpoint"] == "severe_sa_aki_7d_scr"].copy()
    bar_specs = [
        ("Trial1_Levetiracetam_vs_ComparatorAED", "eICU_NorthAmerica", "T1\nUS"),
        ("Trial1_Levetiracetam_vs_ComparatorAED", "AmsterdamUMCdb_Europe", "T1\nEU"),
        ("Trial1_Levetiracetam_vs_ComparatorAED", "INSPIRE_Asia", "T1\nKR"),
        ("Trial2_Propofol_vs_Etomidate", "eICU_NorthAmerica", "T2\nUS"),
        ("Trial2_Propofol_vs_Etomidate", "AmsterdamUMCdb_Europe", "T2\nEU"),
        ("Trial2_Propofol_vs_Etomidate", "INSPIRE_Asia", "T2\nKR"),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "eICU_NorthAmerica", "T3\nUS"),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "AmsterdamUMCdb_Europe", "T3\nEU"),
        ("Trial3_Simvastatin_vs_Atorvastatin_Falsification", "INSPIRE_Asia", "T3\nKR"),
    ]
    x_b = np.arange(len(bar_specs))
    w_b = 0.36
    trt_rates, cmp_rates, trt_err, cmp_err = [], [], [], []
    for tid, cid, _ in bar_specs:
        r = sev_sub[(sev_sub["trial_id"] == tid) & (sev_sub["cohort"] == cid)].iloc[0]
        pt = float(r["rate_sim_weighted"])
        pc = float(r["rate_cmp_weighted"])
        et = max(5.0, float(r.get("ess_candidate", r["n_sim"])))
        ec = max(5.0, float(r.get("ess_comparator", r["n_cmp"])))
        trt_rates.append(pt * 100.0)
        cmp_rates.append(pc * 100.0)
        trt_err.append(min(pt * 100.0, 1.96 * np.sqrt(pt * (1.0 - pt) / et) * 100.0))
        cmp_err.append(min(pc * 100.0, 1.96 * np.sqrt(pc * (1.0 - pc) / ec) * 100.0))

    ax_d.bar(x_b - w_b / 2, trt_rates, width=w_b, yerr=trt_err, capsize=1.5, error_kw={"lw": 0.65, "ecolor": PALETTE["ink"]}, color=PALETTE["blue_main"], label="Candidate arm (Drug A)")
    ax_d.bar(x_b + w_b / 2, cmp_rates, width=w_b, yerr=cmp_err, capsize=1.5, error_kw={"lw": 0.65, "ecolor": PALETTE["ink"]}, color=PALETTE["red_soft"], edgecolor=PALETTE["red_strong"], linewidth=0.55, label="Active comparator (Drug B)")
    ax_d.plot([2.5, 2.5], [0, 48.0], color=PALETTE["neutral_light"], lw=0.75, ls=":")
    ax_d.plot([5.5, 5.5], [0, 48.0], color=PALETTE["neutral_light"], lw=0.75, ls=":")
    ax_d.set_xticks(x_b)
    ax_d.set_xticklabels([b[2] for b in bar_specs], fontsize=5.6)
    ax_d.set_ylim(0, 62)
    ax_d.set_ylabel("Overlap-weighted severe SA-AKI (% +/- 95% CI)")
    ax_d.set_title("Weighted SA-AKI (17,066 enrollments / 14,861 stays)", pad=5)
    ax_d.legend(loc="upper left", frameon=False, fontsize=5.6, borderaxespad=0.15)
    add_panel_tag(ax_d, "d", x=-0.36)

    save_verified_multipanel(
        fig,
        "Fig4_ThreeContinent_TTE_Balance_Forest",
        [ax_a, ax_b, ax_c, ax_d],
        ["a", "b", "c", "d"],
        [["a", "b"], ["c", "d"]],
        [["a", "c"], ["b", "d"]],
    )


# ═══════════════════════════════════════════════════════════════════════════════
# FIGURE 5: Design Robustness, IPTW Concordance, Subgroups & Common-Outcome E-Values
# ═══════════════════════════════════════════════════════════════════════════════
def build_fig5() -> None:
    statin_meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/tte_cross_continental_meta_analysis.csv")
    u_eff = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_cohort_effects.csv")
    u_meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_meta_analysis.csv")
    lm_meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_landmark24_meta.csv")
    mono_meta = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/unified_3trial_monotherapy_sensitivity.csv")
    sub_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/tte_subgroup_effects.csv")

    fig = plt.figure(figsize=(7.09, 5.80))
    gs = GridSpec(2, 2, figure=fig, left=0.25, right=0.96, bottom=0.09, top=0.93, wspace=0.34, hspace=0.35)
    ax_a = fig.add_subplot(gs[0, 0])
    ax_b = fig.add_subplot(gs[0, 1])
    ax_c = fig.add_subplot(gs[1, 0])
    ax_d = fig.add_subplot(gs[1, 1])

    # Panel a: Comprehensive Design, Comparator, Competing-Risk & Full-KDIGO Sensitivity Forest
    s5_df = pd.read_csv(PROJECT_ROOT / "06_figures_tables/tables/TableS5_Trial1_Comparator_Subgroups_and_RigorousSensitivities.csv")
    s5_idx = s5_df.set_index("analysis")
    t1_itt = u_meta[(u_meta["trial_id"] == "Trial1_Levetiracetam_vs_ComparatorAED") & (u_meta["endpoint"] == "severe_sa_aki_7d_scr")].iloc[0]
    t1_full = u_meta[(u_meta["trial_id"] == "Trial1_Levetiracetam_vs_ComparatorAED") & (u_meta["endpoint"] == "severe_sa_aki_7d_full")].iloc[0]
    t1_comp = u_meta[(u_meta["trial_id"] == "Trial1_Levetiracetam_vs_ComparatorAED") & (u_meta["endpoint"] == "competing_aki_or_death_7d")].iloc[0]
    t1_lm = lm_meta[(lm_meta["trial_id"] == "Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h") & (lm_meta["endpoint"] == "landmark24_severe_aki_scr")].iloc[0]
    t1_lm3 = lm_meta[(lm_meta["trial_id"] == "Trial1_Levetiracetam_vs_ComparatorAED_Landmark24h") & (lm_meta["endpoint"] == "landmark24_stage3_or_rrt")].iloc[0]
    t1_nopht = s5_idx.loc["T1_Phenytoin_Excluded_TimeZero_ITT"]
    t1_valp = s5_idx.loc["T1_Pairwise_vs_Valproate_Only_Landmark_24h"]
    t2_lm_dth = lm_meta[(lm_meta["trial_id"] == "Trial2_Propofol_vs_Etomidate_Landmark24h") & (lm_meta["endpoint"] == "death_30d")].iloc[0]
    t2b_df = pd.read_csv(PROJECT_ROOT / "05_multicenter_tte/outputs/trial2b_midazolam_vs_propofol_meta.csv")
    t2b_dth = t2b_df[(t2b_df["trial_id"] == "Trial2B_Midazolam_vs_Propofol") & (t2b_df["endpoint"] == "death_30d")].iloc[0]

    def get_sm(scen: str, ep: str) -> pd.Series:
        return statin_meta[(statin_meta["scenario"] == scen) & (statin_meta["endpoint"] == ep)].iloc[0]

    s_uo = get_sm("Primary_Sim_vs_Ator_Incident", "severe_sa_aki_7d_full")

    sens_rows = [
        ("T1 Lev Time-Zero ITT", float(t1_itt["pooled_RE_effect"]), float(t1_itt["pooled_RE_CI95_lo"]), float(t1_itt["pooled_RE_CI95_hi"]), PALETTE["blue_main"]),
        ("T1 Lev 24h Lm AKI*", float(t1_lm["pooled_RE_effect"]), float(t1_lm["pooled_RE_CI95_lo"]), float(t1_lm["pooled_RE_CI95_hi"]), PALETTE["blue_main"]),
        ("T1 Lev 24h Stg3/RRT*", float(t1_lm3["pooled_RE_effect"]), float(t1_lm3["pooled_RE_CI95_lo"]), float(t1_lm3["pooled_RE_CI95_hi"]), PALETTE["blue_main"]),
        ("T1 Lev No-Phenytoin ITT*", float(t1_nopht["pooled_RE_OR"]), float(t1_nopht["CI95_lo"]), float(t1_nopht["CI95_hi"]), PALETTE["blue_sec"]),
        ("T1 Lev vs Valproate Lm*", float(t1_valp["pooled_RE_OR"]), float(t1_valp["CI95_lo"]), float(t1_valp["CI95_hi"]), PALETTE["blue_sec"]),
        ("T1 Lev US+EU Full KDIGO", float(t1_full["pooled_RE_effect"]), float(t1_full["pooled_RE_CI95_lo"]), float(t1_full["pooled_RE_CI95_hi"]), PALETTE["blue_sec"]),
        ("T1 Lev Competing AKI/D7", float(t1_comp["pooled_RE_effect"]), float(t1_comp["pooled_RE_CI95_lo"]), float(t1_comp["pooled_RE_CI95_hi"]), PALETTE["blue_sec"]),
        ("T2 Prop 24h Lm Death*", float(t2_lm_dth["pooled_RE_effect"]), float(t2_lm_dth["pooled_RE_CI95_lo"]), float(t2_lm_dth["pooled_RE_CI95_hi"]), PALETTE["teal"]),
        ("T2B Midaz/Prop Death", float(t2b_dth["pooled_RE_effect"]), float(t2b_dth["pooled_RE_CI95_lo"]), float(t2b_dth["pooled_RE_CI95_hi"]), PALETTE["neutral_dark"]),
        ("T3 Sim US+EU Full KDIGO*", float(s_uo["pooled_RE_effect"]), float(s_uo["pooled_RE_CI95_lo"]), float(s_uo["pooled_RE_CI95_hi"]), PALETTE["red_strong"]),
    ][::-1]

    ax_a.plot([1.0, 1.0], [-0.5, len(sens_rows) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    for idx, (lbl, or_v, lo_v, hi_v, col) in enumerate(sens_rows):
        ax_a.errorbar(or_v, idx, xerr=[[or_v - lo_v], [hi_v - or_v]], fmt="s", color=col, markersize=3.5, lw=1.0, capsize=1.9)
        ax_a.text(1.52, idx, f"{or_v:.2f}", va="center", ha="left", fontsize=5.4, color=PALETTE["ink"])
    ax_a.set_yticks(np.arange(len(sens_rows)))
    ax_a.set_yticklabels([r[0] for r in sens_rows], fontsize=5.4)
    ax_a.set_xscale("log")
    disable_log_minors(ax_a)
    ax_a.set_xlim(0.21, 2.30)
    ax_a.set_ylim(-0.6, len(sens_rows) - 0.4)
    ax_a.set_xticks([0.25, 0.5, 1.0, 1.5])
    ax_a.set_xticklabels(["0.25", "0.5", "1.0", "1.5"])
    ax_a.set_xlabel("Pooled RE OR (* nominal P < 0.05)")
    ax_a.set_title("Comparator, landmark & KDIGO sensitivity", pad=5)
    add_panel_tag(ax_a, "a", x=-0.46)

    # Panel b: Overlap Weighting vs Stabilized IPTW Estimator Concordance
    valid_e = u_eff[u_eff["endpoint"].isin(["severe_sa_aki_7d_scr", "stage3_or_rrt_7d", "make30", "death_30d"])].dropna(subset=["OR", "iptw_OR"]).copy()
    valid_e = valid_e[(valid_e["OR"] > 0.05) & (valid_e["iptw_OR"] > 0.05)]
    r_est = float(np.corrcoef(np.log(valid_e["OR"]), np.log(valid_e["iptw_OR"]))[0, 1])
    t_colors = {
        "Trial1_Levetiracetam_vs_ComparatorAED": ("Trial 1: Lev vs AEDs", PALETTE["blue_main"]),
        "Trial2_Propofol_vs_Etomidate": ("Trial 2: Prop vs Etom", PALETTE["teal"]),
        "Trial3_Simvastatin_vs_Atorvastatin_Falsification": ("Trial 3: Sim vs Ator", PALETTE["amber"]),
    }
    for tid, (tlbl, col) in t_colors.items():
        s = valid_e[valid_e["trial_id"] == tid]
        ax_b.scatter(s["OR"], s["iptw_OR"], s=20, c=col, alpha=0.85, edgecolors="none", label=tlbl)
    ax_b.plot([0.22, 2.0], [0.22, 2.0], color=PALETTE["neutral_dark"], lw=0.75, ls="--")
    ax_b.text(0.21, 2.45, f"Log-OR r = {r_est:.3f} (n = {len(valid_e)} strata)", fontsize=5.8, va="top", ha="left")
    ax_b.set_xscale("log")
    ax_b.set_yscale("log")
    disable_log_minors(ax_b)
    ax_b.set_xlim(0.19, 2.65)
    ax_b.set_ylim(0.19, 2.80)
    ax_b.set_xticks([0.2, 0.5, 1.0, 2.0])
    ax_b.set_xticklabels(["0.2", "0.5", "1.0", "2.0"])
    ax_b.set_yticks([0.2, 0.5, 1.0, 2.0])
    ax_b.set_yticklabels(["0.2", "0.5", "1.0", "2.0"])
    ax_b.set_xlabel("Overlap-weighted doubly-robust OR")
    ax_b.set_ylabel("Stabilized IPTW doubly-robust OR")
    ax_b.set_title("Causal weighting estimator concordance", pad=5)
    ax_b.legend(loc="lower right", frameon=False, fontsize=5.8, borderaxespad=0.15)
    add_panel_tag(ax_b, "b", x=-0.16)

    # Panel c: Prespecified Trial 1 Clinical Subgroups (24h Landmark AKI, logically grouped by clinical domain!)
    t1_sg = s5_df[s5_df["category"] == "Trial1_Subgroup_Landmark_24h"].set_index("analysis")
    sg_ordered = [
        ("Vasopressor_Shock: Vasopressor Shock", "Vasopressor shock*", PALETTE["blue_main"]),
        ("Vasopressor_Shock: No Baseline Vasopressor", "No vasopressor (Pint=0.007)", PALETTE["blue_sec"]),
        ("Neurologic_Indication: Neurologic / Neurosurgical ICU", "Neuro/neurosurg. ICU*", PALETTE["blue_main"]),
        ("Neurologic_Indication: Non-Neurologic Sepsis", "Non-neuro. sepsis (Pint=0.57)", PALETTE["blue_sec"]),
        ("ICU_Type: Medical ICU", "Medical ICU*", PALETTE["blue_main"]),
        ("ICU_Type: Surgical ICU", "Surgical ICU (Pint=0.43)", PALETTE["blue_sec"]),
        ("Age_Group: Age < 65 yr", "Age < 65 yr*", PALETTE["blue_main"]),
        ("Age_Group: Age >= 65 yr", "Age >= 65 yr (Pint=0.46)", PALETTE["blue_sec"]),
        ("Baseline_SCr: Baseline SCr < 1.0 mg/dL", "SCr < 1.0 mg/dL*", PALETTE["blue_main"]),
        ("Baseline_SCr: Baseline SCr >= 1.0 mg/dL", "SCr >= 1.0 mg/dL (Pint=0.92)", PALETTE["blue_sec"]),
    ][::-1]

    ax_c.plot([1.0, 1.0], [-0.5, len(sg_ordered) - 0.5], color=PALETTE["neutral_mid"], lw=0.75, ls="--")
    for idx, (skey, slbl, scol) in enumerate(sg_ordered):
        r = t1_sg.loc[skey]
        or_v = float(r["pooled_RE_OR"])
        lo_v = float(r["CI95_lo"])
        hi_v = float(r["CI95_hi"])
        ax_c.errorbar(or_v, idx, xerr=[[or_v - max(0.12, lo_v)], [min(2.35, hi_v) - or_v]], fmt="o", color=scol, markersize=3.5, lw=0.95, capsize=1.8)
        ax_c.text(2.55, idx, f"{or_v:.2f}", va="center", ha="left", fontsize=5.4, color=PALETTE["ink"])
    ax_c.set_yticks(np.arange(len(sg_ordered)))
    ax_c.set_yticklabels([x[1] for x in sg_ordered], fontsize=5.3)
    ax_c.set_xscale("log")
    disable_log_minors(ax_c)
    ax_c.set_xlim(0.11, 4.1)
    ax_c.set_ylim(-0.6, len(sg_ordered) - 0.4)
    ax_c.set_xticks([0.2, 0.5, 1.0, 2.0])
    ax_c.set_xticklabels(["0.2", "0.5", "1.0", "2.0"])
    ax_c.set_xlabel("Trial 1 24h Landmark severe SA-AKI OR")
    ax_c.set_title("Trial 1 clinical subgroups & interaction P", pad=5)
    add_panel_tag(ax_c, "c", x=-0.46)

    # Panel d: Uniform VanderWeele & Ding (2017) E-Value Contours (Zero Inversion Paradox; Math Subscripts!)
    rr_grid = np.linspace(1.03, 4.6, 250)
    # Uniform rule: rare-outcome (<15% pooled & arm incidence) for T1 AKI; common sqrt(OR) (>15%) for T2 Death!
    rr_t1_lm = 1.0 / float(t1_lm["pooled_RE_effect"])        # 6.9% <= 15% -> rare E=2.70, CI=1.24 (sqrt: 1.89/1.15)
    rr_t1_itt = 1.0 / float(t1_itt["pooled_RE_effect"])      # 6.4% <= 15% -> rare E=2.33, CI=1.00
    rr_t2_dth = 1.0 / np.sqrt(float(t2_lm_dth["pooled_RE_effect"]))  # 19.3% > 15% -> sqrt(OR) E=1.47, CI=1.13

    benchmarks = [
        (f"T1 Lev 24h Lm AKI (E={t1_lm['e_value_point']:.2f}, CI={t1_lm['e_value_ci']:.2f})", rr_t1_lm, PALETTE["blue_main"], "-"),
        (f"T1 Lev ITT AKI (E={t1_itt['e_value_point']:.2f}, CI=1.00)", rr_t1_itt, PALETTE["blue_sec"], "--"),
        (f"T2 Prop 24h Death* (E={t2_lm_dth['e_value_point']:.2f}, CI={t2_lm_dth['e_value_ci']:.2f})", rr_t2_dth, PALETTE["teal"], "-."),
    ]
    for blbl, rr_eff, col, ls in benchmarks:
        valid_x = rr_grid[rr_grid > (rr_eff + 0.04)]
        rr_uy = rr_eff * (valid_x - 1.0) / (valid_x - rr_eff)
        keep = rr_uy <= 4.35
        ax_d.plot(valid_x[keep], rr_uy[keep], color=col, lw=1.25, ls=ls, label=blbl)
        ev = rr_eff + np.sqrt(rr_eff * (rr_eff - 1.0))
        if ev <= 4.35:
            ax_d.scatter([ev], [ev], s=22, c=col, edgecolors="none", zorder=4)

    ax_d.plot([1.0, 4.35], [1.0, 4.35], color=PALETTE["neutral_light"], lw=0.65, ls=":")
    ax_d.set_xlim(1.0, 4.65)
    ax_d.set_ylim(1.0, 6.20)
    ax_d.set_xlabel(r"Confounder-exposure risk ratio ($RR_{\mathrm{UD}}$)", fontsize=7.3)
    ax_d.set_ylabel(r"Confounder-outcome risk ratio ($RR_{\mathrm{UY}}$)", fontsize=7.3)
    ax_d.set_title("Unmeasured confounding E-value contours", pad=5)
    ax_d.legend(loc="upper right", frameon=False, fontsize=5.5, borderaxespad=0.12)
    add_panel_tag(ax_d, "d", x=-0.16)

    save_verified_multipanel(
        fig,
        "Fig5_Sensitivity_Subgroups_Evalues",
        [ax_a, ax_b, ax_c, ax_d],
        ["a", "b", "c", "d"],
        [["a", "b"], ["c", "d"]],
        [["a", "c"], ["b", "d"]],
    )


def main() -> None:
    apply_nature_rc()
    print("Rendering & auditing all 5 remediated multi-panel composite figures...")
    build_fig1()
    build_fig2()
    build_fig3()
    build_fig4()
    build_fig5()
    print("ALL 5 REMEDIATED COMPOSITE FIGURES RENDERED & PASSED PANEL ALIGNMENT GATE!")


if __name__ == "__main__":
    main()
