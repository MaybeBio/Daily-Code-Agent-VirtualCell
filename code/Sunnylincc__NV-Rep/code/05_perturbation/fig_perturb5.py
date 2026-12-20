"""Extended Data figure, in silico perturbation in NV-Rep (five panels).
A, workflow; B, genome-wide knockout screen; C, candidates and positive controls ranked within their expression decile;
D, knockout and overexpression of resilience-associated candidates against matched random genes;
E, UMAP displacement of C28 and C36 cells after knockout of the focus gene.
Reads screen_all.csv, perturb_results.csv, perturb_null.csv, controls.csv, oe.csv, oe_null.csv, umap_arrows.csv.
Usage: python fig_perturb5.py   (writes EDFig_perturbation_v2.png/.pdf)"""
import os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

HERE = os.path.dirname(os.path.abspath(__file__))
FONTS = os.environ.get("NVREP_FONTS", os.path.join(os.path.dirname(os.path.abspath(__file__)), "_fonts"))
for f in ["arial.ttf", "arialbd.ttf"]:
    if os.path.exists(os.path.join(FONTS, f)): fm.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "font.family": "Arial", "pdf.fonttype": 42, "svg.fonttype": "none", "ps.fonttype": 42, "font.size": 7, "axes.titlesize": 8,
                     "axes.labelsize": 8, "text.color": "black", "axes.labelcolor": "black", "xtick.color": "black",
                     "ytick.color": "black", "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.linewidth": 0.6,
                     "axes.edgecolor": "#333333", "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                     "xtick.major.size": 2.5, "ytick.major.size": 2.5, "axes.spines.top": False, "axes.spines.right": False})
NV, NVD, NVL = "#D6604D", "#B2182B", "#FBE3DA"
BLUE, BLUEL, BLUED, GREY = "#4393C3", "#DCEAF3", "#2166AC", "#6B6B6E"
SUBCOL = {"28_FmidiOFF": "#D6604D", "36_Novel": "#4393C3"}

S = pd.read_csv(os.path.join(HERE, "screen_all.csv"))
R = pd.read_csv(os.path.join(HERE, "perturb_results.csv")); R = R[R.propagated].set_index("gene")
NK = pd.read_csv(os.path.join(HERE, "perturb_null.csv"))
CT = pd.read_csv(os.path.join(HERE, "controls.csv")).set_index("gene")
CKO = pd.read_csv(os.path.join(HERE, "cand_ko_oe.csv")); CKO["g"] = CKO.gene.str.capitalize()
CNU = pd.read_csv(os.path.join(HERE, "cand_ko_oe_null.csv")); CNU["g"] = CNU.gene.str.capitalize()
U = pd.read_csv(os.path.join(HERE, "umap_arrows.csv"))
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
CAND = [g.capitalize() for g in CFG["candidates"]]
CTRL = ["Atf3", "Atf4", "Cebpg", "Ddit3", "Map3k12", "Sarm1"]
OEG = CAND



GEOA = {'a': (0.1, 0.03, 6.7, 0.95), 'b': (0.78, 0.48, 3.2, 1.75), 'c': (0.72, 0.48, 1.55, 1.75), 'd': (0.62, 0.62, 3.2, 1.85), 'e': (0.64, 0.38, 1.7, 1.85), 'f': (0.66, 0.5, 1.55, 1.8), 'g': (0.6, 0.65, 1.6, 1.8), 'h': (0.74, 0.78, 1.25, 1.65)}
BOXA = {}

def axfactory(fig, x0, y0):
    W_, H_ = fig.get_size_inches()
    def A_(x, y, w, h, **k): return fig.add_axes([(x0 + x) / W_, (y0 + y) / H_, w / W_, h / H_], **k)
    return A_

DN = pd.read_csv(os.path.join(HERE, "dose_null.csv")); DS = pd.read_csv(os.path.join(HERE, "dose.csv"))
RB = pd.read_csv(os.path.join(HERE, "robust.csv")); RN = pd.read_csv(os.path.join(HERE, "robust_null.csv"))
LV = pd.read_csv(os.path.join(HERE, "linear_vs_nvrep.csv"))
def nullbox(ax, v, x, w=0.5):
    ax.boxplot([v], positions=[x], widths=w, showfliers=False, whis=(5, 95), patch_artist=True,
               medianprops=dict(color=GREY, lw=0.8), whiskerprops=dict(color=GREY, lw=0.6),
               capprops=dict(color=GREY, lw=0.6), boxprops=dict(fc="#EFEFEF", ec=GREY, lw=0.6))


def panel_a(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "a"
    # ---------------------------------------------------------------- A, workflow
    ax = A_(*GEOA[_K]); ax.set_xlim(0, 6.7); ax.set_ylim(0.1, 1.05); ax.axis("off")
    def box(x, w, title, sub, fc, ec):
        ax.add_patch(FancyBboxPatch((x, 0.2), w, 0.8, boxstyle="round,pad=0,rounding_size=0.06", fc=fc, ec=ec, lw=0.8))
        ax.text(x + w / 2, 0.75, title, ha="center", va="center", fontsize=8, fontweight="bold")
        ax.text(x + w / 2, 0.42, sub, ha="center", va="center", fontsize=7, linespacing=1.1)
    def arrow(x0, x1):
        ax.add_patch(FancyArrowPatch((x0, 0.6), (x1, 0.6), arrowstyle="-|>", mutation_scale=7, lw=0.9, color=GREY))
    steps = [(0.0, 1.35, "Target cells", "C28 and C36 RGCs", "white", NVD),
             (1.6, 1.55, "Perturbation", "knockout or overexpression,\nco-varying genes adjusted", BLUEL, BLUE),
             (3.4, 1.45, "Re-embedding", "trained NV-Rep,\nfive models", BLUEL, BLUE),
             (5.1, 1.6, "Readout", "shift toward the\nresilient centroid", NVL, NVD)]
    for i, (x, w, t, s, fc, ec) in enumerate(steps):
        box(x, w, t, s, fc, ec)
        if i: arrow(steps[i - 1][0] + steps[i - 1][1] + 0.03, x - 0.03)


def panel_b(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "b"
    # ---------------------------------------------------------------- B, genome-wide screen
    ax = A_(*GEOA[_K])
    enr = S.lfc_target_vs_res > 1
    ax.scatter(S.mean_expr[~enr], S["shift"][~enr], s=2.5, color="#C9C9C9", lw=0, rasterized=True, zorder=2)
    ax.scatter(S.mean_expr[enr], S["shift"][enr], s=14, color=NV, edgecolor=NVD, lw=0.5, zorder=3)
    c = S[S.gene == FOCUS].iloc[0]
    ax.scatter([c.mean_expr], [c["shift"]], s=34, marker="D", color=NV, edgecolor=NVD, lw=0.8, zorder=4)
    ax.annotate(FOCUS.capitalize(), (c.mean_expr, c["shift"]), xytext=(c.mean_expr - 1.6, 0.25), fontsize=7, ha="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#333333"))
    ax.set_yscale("symlog", linthresh=0.02, linscale=1.2)
    ax.set_yticks([-0.05, -0.02, 0, 0.02, 0.1, 0.5]); ax.set_yticklabels(["−0.05", "−0.02", "0", "0.02", "0.1", "0.5"])
    ax.set_ylim(-0.09, 0.9); ax.set_xlim(-0.1, 6.0)
    ax.axhline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    ax.set_xlabel("Mean expression (log)"); ax.set_ylabel("Shift toward resilient state")



def panel_c(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "c"
    # ---------------------------------------------------------------- C, rank within expression decile
    ax = A_(*GEOA[_K])
    genes = CAND + CTRL
    pct = [100 * S[S.gene == g.upper()].rank_in_decile.iloc[0] / (S.dec == S[S.gene == g.upper()].dec.iloc[0]).sum() for g in genes]
    ys = list(range(len(CAND))) + [len(CAND) + 0.8 + i for i in range(len(CTRL))]
    for y, g, p in zip(ys, genes, pct):
        col, ec = (NV, NVD) if g in CAND else (BLUEL, BLUED)
        ax.plot([0, p], [y, y], color="#BBBBBB", lw=0.6, zorder=1)
        ax.scatter([p], [y], s=24, marker="D" if g in CAND else "o", color=col if g in CAND else BLUE, edgecolor=ec, lw=0.7, zorder=3)
    ax.axvline(5, color=GREY, lw=0.6, ls="--", zorder=0)
    ax.set_yticks(ys, genes); ax.invert_yaxis(); ax.tick_params(axis="y", length=0, pad=2)
    ax.set_xlim(0, 100); ax.set_xticks([0, 25, 50, 75, 100])
    ax.set_xlabel("Rank within decile (%)")
    for (a, b), t in [((ys[0], ys[len(CAND) - 1]), "Candidates"), ((ys[len(CAND)], ys[-1]), "Controls")]:
        x = 1.06
        ax.plot([x, x], [a - 0.3, b + 0.3], transform=ax.get_yaxis_transform(), clip_on=False, color="#555555", lw=0.7)
        ax.text(x + 0.04, (a + b) / 2, t, transform=ax.get_yaxis_transform(), rotation=270, ha="left", va="center", fontsize=7)


def panel_d(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "d"
    # ---------------------------------------------------------------- D, knockout and overexpression
    ax = A_(*GEOA[_K])
    xs, zs, modes = [], [], []
    for i, g in enumerate(OEG):
        for k, mode in enumerate(["KO", "OE"]):
            nul = CNU[(CNU.g == g) & (CNU["mode"] == mode)]["shift"].values
            val = CKO[(CKO.g == g) & (CKO["mode"] == mode)]["shift"].iloc[0]
            xs.append(i * 1.0 + (k - 0.5) * 0.34)
            zs.append((val - nul.mean()) / (nul.std() + 1e-12)); modes.append(mode)
    ax.axhspan(-2, 2, color="#EFEFEF", lw=0, zorder=1)
    ax.axhline(0, color=GREY, lw=0.6, ls="--", zorder=2)
    for x, z, m in zip(xs, zs, modes):
        ax.plot([x, x], [0, z], color=NVD, lw=0.7, zorder=3)
        ax.scatter([x], [z], s=30, marker="D", color="white" if m == "KO" else NV,
                   edgecolor=NVD, lw=0.9, zorder=4)
    ax.set_xticks(xs); ax.set_xticklabels(modes, fontsize=6.2)
    ax.tick_params(axis="x", length=0, pad=2)
    ax.set_xlim(-0.6, len(OEG) - 0.4)
    ax.set_ylabel("Shift against matched\nrandom genes (z)")
    for i, g in enumerate(OEG):
        ax.plot([i - 0.42, i + 0.42], [-0.15, -0.15], transform=ax.get_xaxis_transform(),
                clip_on=False, color="#555555", lw=0.7)
        ax.text(i, -0.18, g, transform=ax.get_xaxis_transform(), ha="center", va="top", fontsize=6.8)


def panel_e(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "e"
    # ---------------------------------------------------------------- E, per-cell shift after knockout of the focus gene
    ax = A_(*GEOA[_K])
    Cc = pd.read_csv(os.path.join(HERE, "perturb_cells.csv")); cc = Cc[Cc.gene == FOCUS.capitalize()]
    rng = np.random.default_rng(0)
    for i, (t, lab) in enumerate([("28_FmidiOFF", "C28"), ("36_Novel", "C36")]):
        v = cc[cc.subtype == t]["shift"].values
        ax.boxplot([v], positions=[i], widths=0.5, showfliers=False, whis=(0, 100), patch_artist=True,
                   medianprops=dict(color="black", lw=0.9), whiskerprops=dict(color="#333333", lw=0.6),
                   capprops=dict(color="#333333", lw=0.6), boxprops=dict(fc="white", ec="#333333", lw=0.6))
        ax.scatter(i + rng.uniform(-0.17, 0.17, len(v)), v, s=6, color=SUBCOL[t], edgecolor="white", lw=0.3, zorder=3)
    ax.axhline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    ax.set_xticks([0, 1], ["C28", "C36"]); ax.tick_params(axis="x", length=0, pad=3); ax.set_xlim(-0.6, 1.6)
    ax.set_ylabel("Shift toward resilient state")


def panel_f(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "f"
    # ---------------------------------------------------------------- F, dose response
    ax = A_(*GEOA[_K])
    fr = [0.25, 0.5, 0.75, 1.0]
    for i, f_ in enumerate(fr): nullbox(ax, DN[DN.frac == f_]["shift"].values, i)
    ax.errorbar(range(4), DS["shift"], yerr=DS.seed_sd, fmt="D", ms=5, color=NVD, ecolor=NVD,
                lw=0, capsize=2, capthick=0.6, elinewidth=0.7, zorder=4)
    ax.axhline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    ax.set_xticks(range(4), ["25", "50", "75", "100"]); ax.tick_params(axis="x", length=0, pad=3); ax.set_xlim(-0.6, 3.6)
    ax.set_ylim(-0.04, 0.1); ax.set_yticks([-0.04, 0, 0.04, 0.08])
    ax.set_xlabel(f"{FOCUS.capitalize()} knockdown (%)"); ax.set_ylabel("Shift toward resilient state")


def panel_g(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "g"
    # ---------------------------------------------------------------- G, robustness
    ax = A_(*GEOA[_K])
    cfg = RB.config.tolist()
    for i, c in enumerate(cfg):
        nullbox(ax, RN[RN.config == c]["shift"].values, i)
        ax.scatter([i], [RB.loc[i, "shift"]], s=30, marker="D", color=NV, edgecolor=NVD, lw=0.8, zorder=4)
    ax.axhline(0, color=GREY, lw=0.6, ls="--", zorder=1)
    lab = {"K = 100": "K 100", "K = 200": "K 200", "K = 500": "K 500", "|r| ≥ 0.1": "r 0.1", "|r| ≥ 0.3": "r 0.3", "Direct only": "Direct"}
    ax.set_xticks(range(len(cfg)), [lab[c] for c in cfg], rotation=45, ha="right", rotation_mode="anchor")
    ax.tick_params(axis="x", length=0, pad=2); ax.set_xlim(-0.6, len(cfg) - 0.4)
    ax.set_ylim(-0.06, 0.16); ax.set_yticks([-0.05, 0, 0.05, 0.1, 0.15])
    ax.set_ylabel("Shift toward resilient state")


def panel_h(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    _K = "h"
    # ---------------------------------------------------------------- H, linear classifier versus NV-Rep
    ax = A_(*GEOA[_K])
    en = LV.lfc_target_vs_res > 1
    ax.scatter(LV["shift"][~en], LV.dlogit[~en], s=2.5, color="#C9C9C9", lw=0, rasterized=True, zorder=2)
    ax.scatter(LV["shift"][en], LV.dlogit[en], s=14, color=NV, edgecolor=NVD, lw=0.5, zorder=3)
    c = LV[LV.gene == FOCUS].iloc[0]
    ax.scatter([c["shift"]], [c.dlogit], s=34, marker="D", color=NV, edgecolor=NVD, lw=0.8, zorder=4)
    ax.annotate(FOCUS.capitalize(), (c["shift"], c.dlogit), xytext=(-0.06, 1.15), fontsize=7, ha="left", va="center",
                arrowprops=dict(arrowstyle="-", lw=0.5, color="#333333"))
    ax.set_xscale("symlog", linthresh=0.02); ax.set_yscale("symlog", linthresh=0.05)
    ax.set_xticks([-0.02, 0, 0.02, 0.1, 0.5]); ax.set_xticklabels(["\u22120.02", "0", "0.02", "0.1", "0.5"], rotation=45, ha="right", rotation_mode="anchor")
    ax.set_yticks([-0.5, -0.05, 0, 0.05, 0.5]); ax.set_yticklabels(["\u22120.5", "\u22120.05", "0", "0.05", "0.5"])
    ax.set_xlim(-0.09, 0.9); ax.set_ylim(-0.6, 1.6)
    ax.axhline(0, color=GREY, lw=0.5, ls="--", zorder=1); ax.axvline(0, color=GREY, lw=0.5, ls="--", zorder=1)
    ax.set_xlabel("NV-Rep shift"); ax.set_ylabel("Linear classifier, \u0394 log-odds")


PAGE_W, PAGE_H = 7.2, 9.8
BOXA = {p: b for p, b in []}
PANELS = [
    dict(key="a", fn=panel_a, box=(6.9, 1.0), pos=(0.15, 8.55), sub="Procedure"),
    dict(key="b", fn=panel_b, box=(4.15, 2.48), pos=(0.1, 5.75), sub="Knockout screen over 11,153 genes"),
    dict(key="c", fn=panel_c, box=(2.8, 2.48), pos=(4.35, 5.75), sub="Candidates and literature controls within their expression decile"),
    dict(key="d", fn=panel_d, box=(3.95, 2.5), pos=(0.1, 2.9), sub="Knockout and overexpression against matched random genes"),
    dict(key="e", fn=panel_e, box=(2.6, 2.5), pos=(4.35, 2.9), sub=f"Per-cell shift after {FOCUS.capitalize()} knockout"),
    dict(key="f", fn=panel_f, box=(2.4, 2.42), pos=(0.1, 0.1), sub="Graded knockdown"),
    dict(key="g", fn=panel_g, box=(2.45, 2.52), pos=(2.6, 0.0), sub="Robustness to the settings"),
    dict(key="h", fn=panel_h, box=(2.1, 2.5), pos=(5.1, 0.02), sub="Against a linear classifier"),
]

def compose():
    fig = plt.figure(figsize=(PAGE_W, PAGE_H))
    for p in PANELS:
        x0, y0 = p["pos"]; bh = p["box"][1]
        p["fn"](fig, x0, y0)
        lx = max(x0 - 0.58, 0.02)
        fig.text(lx / PAGE_W, (y0 + bh + 0.04) / PAGE_H, p["key"], fontsize=12, fontweight="bold", color="black", va="bottom")
        fig.text((lx + 0.30) / PAGE_W, (y0 + bh + 0.07) / PAGE_H, p["sub"], fontsize=7.5, color="black", va="bottom")
    o = os.path.join(HERE, "EDFig_perturbation_v3")
    fig.savefig(o + ".pdf", dpi=600); fig.savefig(o + ".png", dpi=300); fig.savefig(o + ".svg")
    plt.close(fig); print("composed", o)

def export_panels():
    import json
    d = os.path.join(HERE, "panels_ed1"); os.makedirs(d, exist_ok=True)
    lay = []
    for p in PANELS:
        bw, bh = p["box"]
        fig = plt.figure(figsize=(bw, bh)); p["fn"](fig, 0.0, 0.0)
        f = os.path.join(d, f"panel_{p['key']}.png")
        fig.savefig(f, dpi=600, transparent=True); fig.savefig(f.replace(".png", ".pdf")); plt.close(fig)
        lay.append(dict(key=p["key"], file=os.path.basename(f), w=bw, h=bh, x=p["pos"][0], y=p["pos"][1], sub=p["sub"]))
        print("panel", p["key"], bw, "x", bh)
    json.dump(dict(page_w=PAGE_W, page_h=PAGE_H, panels=lay), open(os.path.join(d, "layout.json"), "w"), indent=1)

if __name__ == "__main__":
    import sys
    compose()
    if "panels" in sys.argv: export_panels()
