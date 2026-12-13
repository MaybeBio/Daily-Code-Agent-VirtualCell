#!/usr/bin/env python3
"""Render Main Figure 4 (Spatial 10x Visium osteolytic resorption niche anchoring and local MHC-II gating across 9 primary human osteosarcoma sections)."""
from __future__ import annotations

import json
from pathlib import Path
import sys

from matplotlib.colors import to_rgb
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.spatial.distance import cdist

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from figures.style_bone_figures import (
    CRIMSON_CMAP,
    DIV_CMAP,
    MM_TO_IN,
    MY_PALETTE,
    SCORE_CMAP,
    SPRINT_OUT,
    WIDTH_MM,
    X_PLUMB_L,
    add_frameless_colorbar,
    add_panel_letter,
    configure_rc,
    draw_ref_line,
    export_and_audit,
    make_ax,
    tint,
)


def build_fig4() -> dict:
    p3_sec = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/spatial_visium/probe3_section_level_metrics.tsv", sep="\t")
    p3_spots = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/spatial_visium/probe3_all_sections_spots.tsv", sep="\t")
    p3_nbr = pd.read_csv(SPRINT_OUT / "spatial_and_clinical/spatial_visium/probe3_b5high_neighborhood_gating.tsv", sep="\t")

    W, H = WIDTH_MM, 140.0
    fig = plt.figure(figsize=(W * MM_TO_IN, H * MM_TO_IN), dpi=300)

    add_panel_letter(fig, W, H, X_PLUMB_L, 137.5, "a")
    pt7 = p3_spots[p3_spots["section"] == "PT7"].copy()
    specs_a = [
        ("A15", "A15", SCORE_CMAP, 4.5),
        ("B5", "B5", SCORE_CMAP, 29.0),
        ("CTSK (OC)", "OC_Resorption", CRIMSON_CMAP, 53.5),
    ]
    for tit, col, cmap, xp in specs_a:
        ax = make_ax(fig, W, H, xp, 85.0, 23.0, 44.0, mode="off")
        vmin, vmax = float(pt7[col].quantile(0.02)), float(pt7[col].quantile(0.98))
        ax.scatter(pt7["pxl_col"], pt7["pxl_row"], c=np.clip(pt7[col], vmin, vmax),
                   cmap=cmap, vmin=vmin, vmax=vmax, s=2.2, edgecolor="none", rasterized=False)
        ax.invert_yaxis(); ax.set_aspect("equal")
        ax.set_title(f"PT7: {tit}", fontsize=5.8, fontweight="normal", pad=1.5, color="#000000")
        add_frameless_colorbar(fig, W, H, xp + 3.5, 80.5, 16.0, 1.7, title="", cmap=cmap,
                               vmin=vmin, vmax=vmax, ticks=[vmin, vmax], tick_labels=[f"{vmin:.1f}", f"{vmax:.1f}"], horizontal=True)

    add_panel_letter(fig, W, H, 79.0, 137.5, "b")
    ax_b = make_ax(fig, W, H, 81.0, 86.0, 36.0, 43.0, mode="off")

    b5_q = np.clip((pt7["B5"] - pt7["B5"].quantile(0.05)) / max(pt7["B5"].quantile(0.95) - pt7["B5"].quantile(0.05), 1e-6), 0, 1).to_numpy()
    oc_q = np.clip((pt7["OC_Resorption"] - pt7["OC_Resorption"].quantile(0.05)) / max(pt7["OC_Resorption"].quantile(0.95) - pt7["OC_Resorption"].quantile(0.05), 1e-6), 0, 1).to_numpy()

    def biv_rgb(u, v):
        c00 = np.array([0.94, 0.95, 0.96])
        c10 = np.array(to_rgb(MY_PALETTE["blue"]))
        c01 = np.array(to_rgb(MY_PALETTE["ochre"]))
        c11 = np.array([0.62, 0.10, 0.20])
        return np.clip((1 - u)[:, None] * (1 - v)[:, None] * c00 + u[:, None] * (1 - v)[:, None] * c10 + (1 - u)[:, None] * v[:, None] * c01 + (u * v)[:, None] * c11, 0, 1)

    cols_biv = biv_rgb(b5_q, oc_q)
    ax_b.scatter(pt7["pxl_col"], pt7["pxl_row"], c=cols_biv, s=3.2, edgecolor="none", rasterized=False)
    ax_b.margins(0.10); ax_b.invert_yaxis(); ax_b.set_aspect("equal")
    ax_b.set_title("B5 × CTSK front", fontsize=5.8, fontweight="normal", pad=2.5, color="#000000")

    hot_score = b5_q * oc_q
    hot_idx = int(np.argmax(hot_score))
    cx_h, cy_h = float(pt7["pxl_col"].iloc[hot_idx]), float(pt7["pxl_row"].iloc[hot_idx])
    span_x = (pt7["pxl_col"].max() - pt7["pxl_col"].min()) * 0.14
    ax_b.add_patch(Rectangle((cx_h - span_x, cy_h - span_x), 2 * span_x, 2 * span_x, facecolor="none", edgecolor="#000000", lw=0.55, linestyle=(0, (2.4, 1.6))))

    ax_bkey = fig.add_axes([81.5 / W, 77.5 / H, 9.0 / W, 9.0 / H])
    for i_u, u_v in enumerate([0.0, 0.5, 1.0]):
        for j_v, v_v in enumerate([0.0, 0.5, 1.0]):
            cc = biv_rgb(np.array([u_v]), np.array([v_v]))[0]
            ax_bkey.add_patch(Rectangle((i_u, j_v), 1, 1, facecolor=cc, edgecolor="#FFFFFF", lw=0.3))
    ax_bkey.set_xlim(0, 3); ax_bkey.set_ylim(0, 3)
    ax_bkey.set_xticks([]); ax_bkey.set_yticks([])
    for sp in ax_bkey.spines.values():
        sp.set_visible(False)
    ax_bkey.set_xlabel("B5 →", fontsize=5.1, labelpad=0.8)
    ax_bkey.set_ylabel("CTSK →", fontsize=5.1, labelpad=0.8)

    ax_bzoom = fig.add_axes([98.0 / W, 77.0 / H, 15.5 / W, 11.0 / H])
    in_roi = (pt7["pxl_col"].between(cx_h - span_x, cx_h + span_x)) & (pt7["pxl_row"].between(cy_h - span_x, cy_h + span_x))
    ax_bzoom.scatter(pt7.loc[in_roi, "pxl_col"], pt7.loc[in_roi, "pxl_row"], c=cols_biv[in_roi.to_numpy()], s=11.0, edgecolor="none", rasterized=False)
    ax_bzoom.invert_yaxis(); ax_bzoom.set_aspect("equal")
    ax_bzoom.set_xticks([]); ax_bzoom.set_yticks([])
    for sp in ax_bzoom.spines.values():
        sp.set_visible(True); sp.set_linewidth(0.50); sp.set_color("#000000")
    ax_bzoom.set_title("Resorption pit", fontsize=5.1, pad=1.0)

    add_panel_letter(fig, W, H, 123.0, 137.5, "c")
    ax_c = make_ax(fig, W, H, 133.0, 82.0, 46.0, 46.0, mode="open_l")
    rad_records = []
    for sec, sdf in p3_spots.groupby("section", sort=True):
        xy_um = np.column_stack([sdf["array_col"].to_numpy(float) * 50.0, sdf["array_row"].to_numpy(float) * 50.0 * np.sqrt(3.0)])
        front_xy = xy_um[sdf["OC_Resorption"].to_numpy() >= np.quantile(sdf["OC_Resorption"], 0.85)]
        ring_um = np.clip(np.round(cdist(xy_um, front_xy).min(axis=1) / 100.0) * 100.0, 0.0, 500.0).astype(int)
        lc = sdf["log_counts"].to_numpy(float)
        Xcov = np.column_stack([np.ones(len(lc)), lc])
        rec_df = pd.DataFrame({"ring_um": ring_um})
        for fk in ["B5", "A15", "Lyso_NonA15", "Osteoblastic_Tumor"]:
            yv = sdf[fk].to_numpy(float)
            res = yv - Xcov @ np.linalg.lstsq(Xcov, yv, rcond=None)[0]
            rec_df[fk] = (res - res.mean()) / max(res.std(ddof=1), 1e-8)
        for r_um, rsub in rec_df.groupby("ring_um"):
            if len(rsub) >= 5:
                rad_records.append({"section": sec, "ring_um": r_um, **{k: float(rsub[k].mean()) for k in ["B5", "A15", "Lyso_NonA15", "Osteoblastic_Tumor"]}})
    rad_umi = pd.DataFrame(rad_records)

    draw_ref_line(ax_c, 0.0, "h")
    for fk, lbl, col, ls, mk in [
        ("A15", "A15", MY_PALETTE["ochre"], "-", "o"),
        ("B5", "B5", MY_PALETTE["red"], "-", "s"),
        ("Lyso_NonA15", "V-ATPase", MY_PALETTE["purple"], "--", "^"),
        ("Osteoblastic_Tumor", "Osteoblastic", MY_PALETTE["blue"], "-.", "D"),
    ]:
        grp = rad_umi.groupby("ring_um")[fk]
        xs_r = grp.mean().index.to_numpy(dtype=float)
        mu_r = grp.mean().to_numpy(dtype=float)
        se_r = (grp.std(ddof=1) / np.sqrt(grp.count())).fillna(0.0).to_numpy(dtype=float)
        ax_c.fill_between(xs_r, mu_r - se_r, mu_r + se_r, facecolor=col, alpha=0.16, edgecolor="none", zorder=2)
        ax_c.plot(xs_r, mu_r, color=col, linestyle=ls, lw=1.10, marker=mk, ms=3.2,
                  markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, label=lbl, zorder=4)

    ax_c.set_xticks([0, 100, 200, 300, 400, 500])
    ax_c.set_xticklabels(["0", "100", "200", "300", "400", "≥500"], fontsize=5.5)
    ax_c.set_yticks([-0.4, 0.0, 0.4])
    ax_c.set_xlabel("Distance from CTSK+ front (μm)")
    ax_c.set_ylabel("UMI-adjusted score (z)")
    ax_c.legend(frameon=False, loc="upper right", ncol=2, fontsize=5.2, handlelength=1.05, columnspacing=0.40, borderpad=0.05)

    secs = p3_sec["section"].tolist()
    y_s = np.arange(len(secs))[::-1]
    raw_ab = p3_sec["rho_A15_B5_raw"].to_numpy()
    adj_ab = p3_sec["rho_A15_B5_adj_UMI_C1Q"].to_numpy()
    lyso_ab = p3_sec["rho_B5_vs_LysoNonA15_adj"].to_numpy()

    add_panel_letter(fig, W, H, X_PLUMB_L, 69.5, "d")
    ax_d = make_ax(fig, W, H, 18.5, 12.0, 45.5, 51.5, mode="open_l")
    ax_d.axvline(0.0, color="#000000", lw=0.50, zorder=2)
    for yp, r_raw, r_adj, r_lyso in zip(y_s, raw_ab, adj_ab, lyso_ab):
        ax_d.barh(yp, r_raw, height=0.68, facecolor=tint(MY_PALETTE["red"], 0.45), edgecolor="none", zorder=2)
        ax_d.barh(yp, r_adj, height=0.36, facecolor=MY_PALETTE["blue"], edgecolor="none", zorder=3)
        ax_d.scatter([r_lyso], [yp], s=16, facecolor=MY_PALETTE["ochre"], marker="D", edgecolor=MY_PALETTE["charcoal"], linewidth=0.45, zorder=5)

    ax_d.set_yticks(y_s)
    ax_d.set_yticklabels([f"{s} ({n})" for s, n in zip(secs, p3_sec["n_spots"])], fontsize=5.5)
    ax_d.set_xticks([0.0, 0.4, 0.8])
    ax_d.set_xlim(-0.08, 0.84)
    ax_d.set_ylim(-2.55, len(secs) - 0.35)
    ax_d.set_xlabel("Spatial Spearman ρ")
    leg_d = [
        Rectangle((0, 0), 1, 1, facecolor=tint(MY_PALETTE["red"], 0.45), edgecolor="none", label="Outer: Raw (9/9+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["blue"], edgecolor="none", label="Inner: | UMI, C1Q3 (8/9+)"),
        Line2D([], [], ls="none", marker="D", ms=3.8, markerfacecolor=MY_PALETTE["ochre"], markeredgecolor=MY_PALETTE["charcoal"], markeredgewidth=0.45, label="B5–V-ATPase (8/9+)"),
    ]
    ax_d.legend(handles=leg_d, frameon=False, loc="lower right", fontsize=4.9, borderpad=0.04)

    add_panel_letter(fig, W, H, 68.5, 69.5, "e")
    ax_e = make_ax(fig, W, H, 76.5, 17.5, 46.0, 46.0, mode="closed_box")
    niche_specs = [
        ("rho_B5_vs_OC_Resorption_adj", "Osteoclast\nfront"),
        ("rho_B5_vs_Hypoxia_adj", "Hypoxia &\nglycolysis"),
        ("rho_B5_vs_Osteoblastic_adj", "Osteoblast\nmatrix"),
        ("rho_B5_vs_TGFB_CAF_adj", "TGF-β &\nstroma"),
    ]
    for ci, (cname, _) in enumerate(niche_specs):
        vals = p3_sec[cname].to_numpy(dtype=float)
        for ri, yp in enumerate(y_s):
            v = vals[ri]
            fc = DIV_CMAP(np.clip((v + 0.35) / 0.70, 0.0, 1.0))
            sz = 14 + 145 * np.clip(abs(v) / 0.42, 0.0, 1.0)
            ec = "#000000" if abs(v) >= 0.12 else "#D0D4D9"
            lw_b = 0.60 if abs(v) >= 0.12 else 0.35
            ax_e.scatter([ci], [yp], s=sz, facecolor=fc, edgecolor=ec, linewidth=lw_b, zorder=3)

    ax_e.set_xlim(-0.55, 3.55); ax_e.set_ylim(-0.65, 8.65)
    ax_e.set_yticks(y_s); ax_e.set_yticklabels(secs, fontsize=5.5)
    ax_e.set_xticks(range(4))
    ax_e.set_xticklabels([n[1] for n in niche_specs], fontsize=5.2)
    ax_e.tick_params(length=1.5, width=0.50, pad=1.4)
    ax_e.text(0, 8.85, "8/9+, " + r"$\mathit{P}$" + "=0.0078", ha="center", va="bottom", fontsize=5.2, color="#000000", clip_on=False)
    add_frameless_colorbar(fig, W, H, 81.0, 9.2, 22.0, 1.6, title="", cmap=DIV_CMAP, vmin=-0.35, vmax=0.35, ticks=[-0.3, 0.0, 0.3], tick_labels=["−0.3", "0", "+0.3"], horizontal=True)
    fig.text(106.0 / W, 10.0 / H, "Black ring: |ρ| ≥ 0.12", fontsize=4.8, color="#000000", ha="left", va="center")

    add_panel_letter(fig, W, H, 127.5, 69.5, "f")
    ax_f = make_ax(fig, W, H, 137.0, 17.5, 42.0, 46.0, mode="open_l")
    ax_f.spines["left"].set_visible(False)
    ax_f.tick_params(axis="y", length=0, pad=1.6)

    nbr_idx = p3_nbr.set_index("section").loc[secs]
    d_ifng = nbr_idx["delta_MHCII6_nbrIFNG_T3_vs_T1_in_B5hi"].to_numpy(dtype=float)
    r_oc = nbr_idx["prho_MHCII6_vs_nbrOC_in_B5hi"].to_numpy(dtype=float)

    ax_f.axvline(0.0, color="#000000", lw=0.50, zorder=4)
    for yp, dv, rv in zip(y_s, d_ifng, r_oc):
        col_f = MY_PALETTE["red"] if dv >= 0 else MY_PALETTE["blue"]
        ax_f.barh(yp + 0.17, dv, height=0.34, facecolor=col_f, alpha=0.88, edgecolor="none", zorder=2)
        ax_f.barh(yp - 0.17, rv, height=0.34, facecolor=MY_PALETTE["ochre"], alpha=0.85, edgecolor="none", zorder=2)

    ax_f.set_yticks(y_s)
    ax_f.set_yticklabels(secs, fontsize=5.5)
    ax_f.set_xticks([-0.2, 0.0, 0.3, 0.6])
    ax_f.set_xlim(-0.26, 0.68)
    ax_f.set_ylim(-0.65, 8.65)
    ax_f.set_xlabel("MHC-II gating in B5-high spots")
    leg_f = [
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["red"], edgecolor="none", label="IFN-γ niche Δ (8/9+)"),
        Rectangle((0, 0), 1, 1, facecolor=MY_PALETTE["ochre"], edgecolor="none", label="OC front ρ (neutral)"),
    ]
    ax_f.legend(handles=leg_f, frameon=False, loc="lower left", bbox_to_anchor=(-0.05, 1.01), ncol=1, fontsize=5.1, handlelength=0.8, handletextpad=0.25, borderpad=0.0)

    return export_and_audit(fig, "fig4_spatial_osteolytic_niche")


def main() -> None:
    configure_rc()
    audit = build_fig4()
    print(json.dumps(audit, indent=2))


if __name__ == "__main__":
    main()
