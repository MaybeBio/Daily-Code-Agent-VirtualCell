"""Main figure, in silico perturbation of the candidate genes along the NV-Rep vulnerability axis (five panels).

a  The 575 RGCs ordered by position on the axis, subtype identity, the six candidate genes (z-scored across
   cells, 25-cell moving average) and each candidate's Pearson correlation with its cell's rank on the axis.
b  Each candidate knocked out separately in each of the six subtypes. Ribbon width is that subtype's share of
   the gene's total absolute shift; red, a shift toward the resilient state; blue, the opposite.
c  Knockout and overexpression of each candidate in the susceptible target cells, as a z score against the
   matched random genes of cand_ko_oe_null.csv (mean and population s.d. of the null). The overexpression z is
   sign-flipped. Bars are 95% confidence intervals across the five trained models (1.96 x seed s.d. / sqrt(5),
   on the z scale). The shaded band spans -2 to 2.
d  Expression-adjusted z in seven readouts for the ten genes moving most strongly in each direction that are
   shared by the three susceptible subtypes, and for the six candidates. Bars combine the three susceptible
   subtypes by Stouffer's method; the dotted line marks a one-sided P of 0.05.
e  Transcription factor programmes ranked by z against matched random gene sets, six highest and four lowest.
   Error bars, standard error across the three susceptible subtypes, carried onto the z scale.

Reads atlas_genes.csv, linear_screen.csv, atlas_regulon.csv, cell_axis.csv, cand_ko_oe.csv and
cand_ko_oe_null.csv from this folder.

  python fig_main.py           writes Fig_perturbation_main.png/.pdf/.svg and fig_main_values.csv
  python fig_main.py panels    also writes every panel on its own to panels/ with panels/layout.json
"""
import os, sys, json, numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager as fm
from matplotlib.patches import FancyArrowPatch, Rectangle, PathPatch
from matplotlib.path import Path
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py

HERE = os.path.dirname(os.path.abspath(__file__))
FONTS = os.environ.get("NVREP_FONTS", os.path.join(HERE, "_fonts"))
for f in ["arial.ttf", "arialbd.ttf"]:
    if os.path.exists(os.path.join(FONTS, f)): fm.fontManager.addfont(os.path.join(FONTS, f))
mpl.rcParams.update({"text.color": "black", "axes.labelcolor": "black", "xtick.color": "black", "ytick.color": "black",
                     "font.family": ["Arial", "DejaVu Sans"], "pdf.fonttype": 42, "svg.fonttype": "none", "font.size": 7,
                     "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "axes.linewidth": 0.6, "axes.edgecolor": "#333333", "xtick.major.width": 0.6,
                     "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5,
                     "axes.spines.top": False, "axes.spines.right": False, "axes.unicode_minus": True})
RED, BLUE, BAND, NODE = "#B2182B", "#2166AC", "#E4E4E4", "#6B6B6E"
MINUS = "−"
CMAP = plt.get_cmap("RdBu_r")
SUBS = ["28_FmidiOFF", "35_Novel", "36_Novel", "43_AlphaONS", "33_M1", "22_M5"]          # susceptible to resilient
SUBCOL = dict(zip(SUBS, ["#B2182B", "#D6604D", "#F4A582", "#92C5DE", "#4393C3", "#2166AC"]))
SUBLAB = dict(zip(SUBS, ["C28", "C35", "C36", "C43", "C33", "C22"]))
KOCOL = dict(zip(SUBS, ["ko_sus_28", "ko_sus_35", "ko_sus_36", "ko_res_43", "ko_res_33", "ko_res_22"]))
CANDS = [g.upper() for g in CFG["candidates"]]
cap = lambda g: g.capitalize()
sgncol = lambda v: RED if v > 0 else BLUE

D = pd.read_csv(os.path.join(HERE, "atlas_genes.csv"), index_col=0)
LN = pd.read_csv(os.path.join(HERE, "linear_screen.csv")).set_index("gene")
RG = pd.read_csv(os.path.join(HERE, "atlas_regulon.csv"))
CA = pd.read_csv(os.path.join(HERE, "cell_axis.csv"))
KO = pd.read_csv(os.path.join(HERE, "cand_ko_oe.csv"))
KN = pd.read_csv(os.path.join(HERE, "cand_ko_oe_null.csv"))
D["lin"] = LN.dlogit.reindex(D.index)
N_SEEDS = 5
OUT_NAME, PANEL_DIR, VALUES_NAME = "Fig_perturbation_main", "panels", "fig_main_values.csv"
VALUES = []                                   # every number drawn in b, c, d (bars) and e, for checking

def axfactory(fig, x0, y0):
    W, H = fig.get_size_inches()
    return lambda x, y, w, h: fig.add_axes([(x0 + x) / W, (y0 + y) / H, w / W, h / H])

# ------------------------------------------------------------------ a, cells ordered along the axis
WIN = 25
def smooth(v):
    v = np.asarray(v, float); k = np.ones(WIN) / WIN
    return np.convolve(np.pad(v, WIN // 2, mode="edge"), k, mode="same")[WIN // 2:WIN // 2 + len(v)]
zrow = lambda v: (np.asarray(v, float) - np.mean(v)) / (np.std(v) + 1e-9)
CA = CA.sort_values("axis_pos").reset_index(drop=True)
R_AXIS = pd.Series({g: np.corrcoef(CA[g], np.arange(len(CA)))[0, 1] for g in CANDS}).sort_values()   # as in cell_axis_gene_r.csv
ORDER = list(R_AXIS.index)                    # candidates from the susceptible to the resilient end

def panel_a(fig, x0, y0):
    A_ = axfactory(fig, x0, y0); XB, WB = 1.15, 4.20
    ax = A_(XB, 1.98, WB, 0.10); ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.add_patch(FancyArrowPatch((0.02, 0.3), (0.98, 0.3), arrowstyle="-|>", mutation_scale=8, lw=0.8, color="#333333"))
    for x, ha, t in [(0.0, "left", "Susceptible-like"), (0.5, "center", "575 RGCs ordered by position on the axis"),
                     (1.0, "right", "Resilient-like")]:
        ax.text(x, 0.85, t, ha=ha, va="bottom", fontsize=6.8)
    ax = A_(XB, 1.72, WB, 0.16)
    ax.imshow([[mpl.colors.to_rgb(SUBCOL[s]) for s in CA.subtype]], aspect="auto", interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    ax.text(-0.012, 0.5, "Subtype", transform=ax.transAxes, ha="right", va="center", fontsize=6.8)
    ax = A_(XB, 0.42, WB, 1.14)
    im = ax.imshow(np.vstack([smooth(zrow(CA[g].values)) for g in ORDER]), cmap=CMAP, vmin=-2, vmax=2,
                   aspect="auto", interpolation="nearest")
    ax.set_xticks([]); ax.set_yticks(range(len(ORDER))); ax.set_yticklabels([cap(g) for g in ORDER], fontsize=6.8)
    ax.tick_params(axis="y", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    ax.annotate("", xy=(-0.125, 1.0), xytext=(-0.125, 0.0), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="-", lw=1.5, color="black"), annotation_clip=False)
    ax.text(-0.143, 0.5, "Candidate\ngenes", transform=ax.transAxes, ha="right", va="center", fontsize=7)
    cax = A_(XB + WB + 0.16, 0.50, 0.075, 0.98)
    cb = fig.colorbar(im, cax=cax, ticks=[-2, 0, 2]); cb.set_ticklabels([f"{MINUS}2", "0", "2"])
    cb.outline.set_linewidth(0.5); cb.set_label("Moving average (z)", fontsize=6.8, labelpad=2)
    lax = A_(XB, 0.10, WB, 0.14); lax.set_xlim(0, 1); lax.set_ylim(0, 1); lax.axis("off")
    for k, t in enumerate(SUBS):
        x = 0.10 + k * 0.145
        lax.add_patch(Rectangle((x, 0.25), 0.026, 0.5, fc=SUBCOL[t], ec="none")); lax.text(x + 0.036, 0.5, SUBLAB[t], va="center", fontsize=6.8)
    bx = A_(6.12, 0.42, 0.62, 1.14); y = np.arange(len(ORDER))
    bx.barh(y, R_AXIS.values, height=0.62, color=[BLUE if v > 0 else RED for v in R_AXIS.values], lw=0)
    bx.axvline(0, color="#333333", lw=0.6); bx.set_ylim(len(ORDER) - 0.5, -0.5); bx.set_yticks([])
    bx.spines["left"].set_visible(False)
    bx.set_xlim(-0.62, 0.30); bx.set_xticks([-0.5, 0, 0.25]); bx.set_xticklabels([f"{MINUS}0.5", "0", "0.25"])
    bx.set_xlabel("Correlation with\nposition on the axis", fontsize=7)

# ------------------------------------------------------------------ b, where each knockout acts
SH = D.loc[CANDS, [KOCOL[s] for s in SUBS]].copy(); SH.columns = SUBS
TOTAL = SH.abs().sum(axis=1); SHARE = SH.abs().div(TOTAL, axis=0)
for g in ORDER: VALUES.append(dict(panel="a", row=cap(g), item="r with axis rank", value=R_AXIS[g]))
for g in CANDS:
    for s in SUBS:
        VALUES.append(dict(panel="b", row=cap(g), item=SUBLAB[s], value=SH.loc[g, s], share=SHARE.loc[g, s], total_abs_shift=TOTAL[g]))

def ribbon(ax, xl, xr, yl0, yl1, yr0, yr1, col):
    xm = (xl + xr) / 2
    v = [(xl, yl0), (xm, yl0), (xm, yr0), (xr, yr0), (xr, yr1), (xm, yr1), (xm, yl1), (xl, yl1), (xl, yl0)]
    c = [Path.MOVETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.LINETO, Path.CURVE4, Path.CURVE4, Path.CURVE4, Path.CLOSEPOLY]
    ax.add_patch(PathPatch(Path(v, c), fc=col, ec="none", alpha=0.55, lw=0))

def panel_b(fig, x0, y0):
    ax = axfactory(fig, x0, y0)(0.05, 0.22, 3.45, 2.42); ax.set_xlim(0, 3.45); ax.set_ylim(0, 2.42); ax.axis("off")
    XL, XR, NW, TOP, H, GAPL = 0.78, 3.05, 0.09, 2.20, 0.30, 0.075
    recv = SHARE.sum(axis=0); GAPR = (len(CANDS) * H + (len(CANDS) - 1) * GAPL - recv.sum() * H) / (len(SUBS) - 1)
    ytop, rtop = {}, {}; y = TOP
    for g in ORDER: ytop[g] = y; y -= H + GAPL
    y = TOP
    for s in SUBS: rtop[s] = y; y -= recv[s] * H + GAPR
    rcur = dict(rtop)
    for g in ORDER:
        ax.add_patch(Rectangle((XL - NW, ytop[g] - H), NW, H, fc=NODE, ec="none"))
        ax.text(XL - NW - 0.05, ytop[g] - 0.10, cap(g), ha="right", va="center", fontsize=7)
        ax.text(XL - NW - 0.05, ytop[g] - 0.22, f"{TOTAL[g]:.3f}", ha="right", va="center", fontsize=6.2)
        yl = ytop[g]
        for s in SUBS:
            w = SHARE.loc[g, s] * H
            ribbon(ax, XL, XR, yl - w, yl, rcur[s] - w, rcur[s], sgncol(SH.loc[g, s])); yl -= w; rcur[s] -= w
    for s in SUBS:
        ax.add_patch(Rectangle((XR, rtop[s] - recv[s] * H), NW, recv[s] * H, fc=SUBCOL[s], ec="none"))
        ax.text(XR + NW + 0.05, rtop[s] - recv[s] * H / 2, SUBLAB[s], ha="left", va="center", fontsize=7)
    ax.text(0.0, TOP + 0.10, "Candidate, total |shift|", ha="left", va="bottom", fontsize=7)
    ax.text(XR + NW + 0.30, TOP + 0.10, "RGC subtype", ha="right", va="bottom", fontsize=7)
    ax.text((XL + XR) / 2, -0.02, "Red, knockout moves that subtype toward the resilient state", ha="center", va="top", fontsize=6.8)

# ------------------------------------------------------------------ c, knockout and overexpression against matched genes
FOREST = []
for g in ORDER:
    for mode, sign in [("KO", 1), ("OE", -1)]:
        r = KO[(KO.gene == g) & (KO["mode"] == mode)].iloc[0]; nv = KN[(KN.gene == g) & (KN["mode"] == mode)]["shift"].values
        sd = nv.std(); z = sign * (r["shift"] - nv.mean()) / sd; hw = 1.96 * r["seed_sd"] / np.sqrt(N_SEEDS) / sd
        FOREST.append(dict(gene=g, mode=mode, z=z, lo=z - hw, hi=z + hw))
        VALUES.append(dict(panel="c", row=cap(g), item=mode, value=z, ci_low=z - hw, ci_high=z + hw))
FOREST = pd.DataFrame(FOREST)

def panel_c(fig, x0, y0):
    A_ = axfactory(fig, x0, y0)
    ax = A_(1.42, 0.52, 1.02, 2.00); n = len(ORDER)
    ax.axvspan(-2, 2, color=BAND, lw=0, zorder=0); ax.axvline(0, color="#333333", lw=0.8, zorder=1)
    tx = A_(0.0, 0.52, 3.45, 2.00); tx.set_xlim(0, 3.45); tx.axis("off")
    for k, r in FOREST.iterrows():
        y = (k // 2) * 1.0 + (0.0 if r["mode"] == "KO" else 0.42); col = sgncol(r.z)
        ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.0, zorder=2, solid_capstyle="butt")
        for v in (r.lo, r.hi): ax.plot([v, v], [y - 0.09, y + 0.09], color=col, lw=1.0, zorder=2)
        if r["mode"] == "KO": ax.plot(r.z, y, "D", ms=4.6, mfc=col, mec="white", mew=0.5, zorder=3)
        else: ax.plot(r.z, y, "o", ms=4.6, mfc="white", mec=col, mew=1.1, zorder=3)
        if r["mode"] == "KO": tx.text(0.05, y + 0.21, cap(r.gene), ha="left", va="center", fontsize=7.5)
        tx.text(1.30, y, "Knockout" if r["mode"] == "KO" else "Overexpr.", ha="right", va="center", fontsize=6.8)
        bold = "bold" if (r["mode"] == "KO" and abs(r.z) >= 2) else "normal"
        tx.text(2.78, y, f"{r.z:.2f}".replace("-", MINUS), ha="right", va="center", fontsize=6.8, fontweight=bold)
        tx.text(3.43, y, f"[{r.lo:.2f}, {r.hi:.2f}]".replace("-", MINUS), ha="right", va="center", fontsize=6.8)
    ylim = (n - 0.25, -0.75)
    ax.set_ylim(*ylim); tx.set_ylim(*ylim)
    for x, ha, t in [(0.05, "left", "Gene"), (1.30, "right", "Perturbation"), (2.78, "right", "z"), (3.43, "right", "95% CI")]:
        tx.text(x, -0.48, t, ha=ha, va="bottom", fontsize=7, fontweight="bold")
    tx.plot([0.02, 3.44], [-0.42, -0.42], color="#333333", lw=0.6)
    ax.set_xlim(-3.4, 3.6); ax.set_xticks([-2, 0, 2]); ax.set_xticklabels([f"{MINUS}2", "0", "2"]); ax.set_yticks([])
    ax.spines["left"].set_visible(False); ax.patch.set_alpha(0)
    ax.set_xlabel("Shift against matched random genes (z)", fontsize=7.5)

# ------------------------------------------------------------------ d, seven readouts and the combined z
COLS = [("z_ko_sus", "KO, susceptible", 1), ("z_oe_sus", "OE, susceptible", -1), ("z_ko_res", "KO, resilient", 1),
        ("z_ko_sus_28", "C28 KO", 1), ("z_ko_sus_35", "C35 KO", 1), ("z_ko_sus_36", "C36 KO", 1), ("lin", "Linear model", 1)]
M = pd.DataFrame({c: s * D[c] for c, _, s in COLS})
for c in M.columns:
    v = M[c]; med = v.median(); mad = (v - med).abs().median() * 1.4826 + 1e-9
    M[c] = ((v - med) / mad).clip(-10, 10) if c == "lin" else v.clip(-10, 10)
_okg = ~D.index.str.match(r"^(MT-|MRP|RP[SL]|GM[0-9]|MSTRG|[0-9A-Z]*RIK$)")
_s3 = D[["z_ko_sus_28", "z_ko_sus_35", "z_ko_sus_36"]]
_shared = _okg & (_s3.abs() >= 2).all(axis=1) & (np.sign(_s3).sum(axis=1).abs() == 3) & D.z_oe_sus.notna()
_sc = M[["z_ko_sus", "z_oe_sus", "z_ko_res"]].mean(axis=1)
VUL = list(_sc[_shared].nlargest(10).index); RES = list(_sc[_shared].nsmallest(10).index)
ROWS = VUL + [None] + RES + [None] + CANDS
MAT = np.full((len(ROWS), len(COLS)), np.nan)
for i, g in enumerate(ROWS):
    if g is not None: MAT[i] = M.loc[g].values
STOUFFER = _s3.sum(axis=1) / np.sqrt(3)
for g in [g for g in ROWS if g]: VALUES.append(dict(panel="d", row=cap(g), item="combined z", value=STOUFFER[g]))

def panel_d(fig, x0, y0):
    A_ = axfactory(fig, x0, y0); YB, HB = 0.78, 2.80
    ax = A_(0.92, YB, 1.72, HB)
    im = ax.imshow(MAT, cmap=CMAP, vmin=-10, vmax=10, aspect="auto")
    ax.set_xticks(range(len(COLS))); ax.set_xticklabels([c[1] for c in COLS], rotation=45, ha="right", rotation_mode="anchor", fontsize=6.3)
    ax.set_yticks([i for i, g in enumerate(ROWS) if g]); ax.set_yticklabels([cap(g) for g in ROWS if g], fontsize=6.3)
    ax.set_xticks(np.arange(-0.5, len(COLS), 1), minor=True); ax.set_yticks(np.arange(-0.5, len(ROWS), 1), minor=True)
    ax.grid(which="minor", color="white", lw=0.5); ax.tick_params(which="minor", length=0); ax.tick_params(axis="y", length=0)
    for s in ax.spines.values(): s.set_visible(False)
    for a_, b_, lab in [(0, 9, "Vulnerability"), (11, 20, "Resilience"), (22, 22 + len(CANDS) - 1, "Candidates")]:
        ax.annotate("", xy=(-2.75, a_ - 0.4), xytext=(-2.75, b_ + 0.4), arrowprops=dict(arrowstyle="-", lw=1.4, color="black"), annotation_clip=False)
        ax.text(-2.95, (a_ + b_) / 2, lab, ha="right", va="center", rotation=90, fontsize=6.8)
    bx = A_(2.74, YB, 0.72, HB); y = np.array([i for i, g in enumerate(ROWS) if g]); v = np.array([STOUFFER[g] for g in ROWS if g])
    bx.barh(y, v, height=0.66, color=[sgncol(x) for x in v], lw=0)
    bx.axvline(0, color="#333333", lw=0.6); bx.axvline(1.645, color="#333333", lw=0.6, ls=":")
    bx.set_xscale("symlog", linthresh=4); bx.set_xlim(-40, 40); bx.set_ylim(len(ROWS) - 0.5, -0.5)
    bx.set_xticks([-20, 0, 4, 20]); bx.set_xticklabels([f"{MINUS}20", "0", "4", "20"], fontsize=6.3); bx.set_yticks([])
    bx.xaxis.set_minor_locator(mpl.ticker.NullLocator()); bx.spines["left"].set_visible(False)
    bx.set_xlabel("Combined z,\nthree subtypes", fontsize=6.8)
    cax = A_(3.60, YB + 0.95, 0.075, 1.00)
    cb = fig.colorbar(im, cax=cax, ticks=[-10, 0, 10]); cb.set_ticklabels([f"{MINUS}10", "0", "10"])
    cb.outline.set_linewidth(0.5); cb.set_label("Shift toward resilient state (z)", fontsize=6.8, labelpad=2)

# ------------------------------------------------------------------ e, transcription factor programmes
RG["se_z"] = RG[["shift_28", "shift_35", "shift_36"]].std(axis=1, ddof=1) / np.sqrt(3) * (RG.z / RG["shift"]).abs()
_rs = RG.sort_values("z", ascending=False)
TFSEL = pd.concat([_rs.head(6), _rs.tail(4).iloc[::-1]])          # six highest, then the four lowest
for _, r in TFSEL.iterrows(): VALUES.append(dict(panel="e", row=r.tf.capitalize(), item="z", value=r.z, se=r.se_z))

def panel_e(fig, x0, y0):
    ax = axfactory(fig, x0, y0)(0.80, 0.60, 1.95, 2.85); y = np.arange(len(TFSEL))
    ax.barh(y, TFSEL.z.values, xerr=TFSEL.se_z.values, height=0.66, color=[sgncol(v) for v in TFSEL.z], lw=0,
            error_kw=dict(ecolor="black", elinewidth=0.8, capsize=2, capthick=0.8))
    ax.set_yticks(y); ax.set_yticklabels([t.capitalize() for t in TFSEL.tf], fontsize=7); ax.set_ylim(len(TFSEL) - 0.4, -0.6)
    ax.axvline(0, color="#333333", lw=0.6, zorder=1)
    ax.set_xlim(-6, 9); ax.set_xticks([-5, 0, 5]); ax.set_xticklabels([f"{MINUS}5", "0", "5"])
    ax.set_xlabel("Regulon knockdown (z)"); ax.set_ylabel("Transcription factor")

# ------------------------------------------------------------------ layout
PAGE_W, PAGE_H = 7.2, 9.3
PANELS = [dict(key="a", fn=panel_a, box=(7.10, 2.20), pos=(0.05, 7.05)),
          dict(key="b", fn=panel_b, box=(3.55, 2.80), pos=(0.05, 4.10)),
          dict(key="c", fn=panel_c, box=(3.45, 2.80), pos=(3.70, 4.10)),
          dict(key="d", fn=panel_d, box=(3.95, 3.85), pos=(0.05, 0.05)),
          dict(key="e", fn=panel_e, box=(2.90, 3.85), pos=(4.20, 0.05))]

def compose():
    fig = plt.figure(figsize=(PAGE_W, PAGE_H))
    for p in PANELS:
        x0, y0 = p["pos"]; p["fn"](fig, x0, y0)
        fig.text((x0 + 0.02) / PAGE_W, (y0 + p["box"][1]) / PAGE_H, p["key"], fontsize=12, fontweight="bold", va="top")
    out = os.path.join(HERE, OUT_NAME)
    fig.savefig(out + ".pdf", dpi=600); fig.savefig(out + ".png", dpi=300); fig.savefig(out + ".svg")
    plt.close(fig)
    pd.DataFrame(VALUES).to_csv(os.path.join(HERE, VALUES_NAME), index=False)
    print("composed", out)

def export_panels():
    d = os.path.join(HERE, PANEL_DIR); os.makedirs(d, exist_ok=True); layout = []
    for p in PANELS:
        bw, bh = p["box"]; fig = plt.figure(figsize=(bw, bh)); p["fn"](fig, 0.0, 0.0)
        f = os.path.join(d, f"panel_{p['key']}.png")
        fig.savefig(f, dpi=600, transparent=True); fig.savefig(f.replace(".png", ".pdf")); plt.close(fig)
        layout.append(dict(key=p["key"], file=os.path.basename(f), w=bw, h=bh, x=p["pos"][0], y=p["pos"][1]))
    json.dump(dict(page_w=PAGE_W, page_h=PAGE_H, panels=layout), open(os.path.join(d, "layout.json"), "w"), indent=1)

if __name__ == "__main__":
    compose()
    if "panels" in sys.argv: export_panels()
