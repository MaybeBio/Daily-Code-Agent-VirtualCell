import os as _os; WORK = _os.environ.get("NVREP_WORK", _os.path.dirname(_os.path.abspath(__file__))); UPLOADS = _os.environ.get("NVREP_UPLOADS", _os.path.join(_os.path.dirname(_os.path.abspath(__file__)), "..", "data"))  # configurable paths, see README
"""scIB-style results table (Luecken et al. 2022): rows = model x variant, circle columns = task x metric,
circle size and shade = min-max scaled score within the column, bar columns = mean score and paired change."""
import numpy as np, pandas as pd, matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib import font_manager
from matplotlib.patches import Circle, Rectangle
F = UPLOADS + "/NV-Rep-baseline/_fonts"
for f in ["arial.ttf", "arialbd.ttf"]: font_manager.fontManager.addfont(f"{F}/{f}")
plt.rcParams.update({"font.family": "Arial", "font.size": 12, "text.color": "black"})
D = pd.read_csv("res_fm_plus_nvrep_allmetrics.csv")
MODELS = [("scVI", "scVI"), ("scGPT", "scGPT"), ("scFoundation", "scFoundation"), ("GenePT", "GenePT"), ("NV-Rep input", "NV-Rep")]
T = [("binary", "α MN vs. γ MN", "Blues"), ("4class", "MN 4-class", "Greens"), ("subtype", "RGC 6 subtypes", "Purples")]
MET = [("Accuracy", "Accuracy"), ("Macro_F1", "Macro F1"), ("AUROC", "AUROC")]
rows = []
for b, lab in MODELS:
    for v in ("alone", "+ NV-Rep"):
        r = {"model": lab, "variant": "alone" if v == "alone" else "+ NV-Rep"}
        if lab == "NV-Rep": r["variant"] = "stage 1 only" if v == "alone" else "stages 1 + 2"
        for t, _, _ in T:
            for m, _ in MET:
                r[(t, m)] = D[(D.base == b) & (D.variant == v) & (D.task == t)][m].mean()
        rows.append(r)
R = pd.DataFrame(rows); cols = [(t, m) for t, _, _ in T for m, _ in MET]
R["overall"] = R[cols].mean(axis=1)
R["delta"] = np.nan
for i in range(1, len(R), 2): R.loc[i, "delta"] = R.loc[i, "overall"] - R.loc[i - 1, "overall"]
R.to_csv("scib_table_abc.csv", index=False)


GMIN = {c: R[c].min() for c in cols}; GMAX = {c: R[c].max() for c in cols}
def draw(S, labels, paired, fname, title):
    S = S.reset_index(drop=True); n = len(S); cw = 1.0; x0 = 4.2 if paired else 5.0
    W = x0 + len(cols) * cw + (6.2 if paired else 3.6); H = n + 4.9; fig, ax = plt.subplots(figsize=(W * .62, H * .62))
    ax.set_xlim(0, W); ax.set_ylim(n + .9, -4.4); ax.set_aspect("equal"); ax.axis("off")
    ax.text(.1, -4.0, title, fontsize=14.5, fontweight="bold", va="center")
    for i in range(n):
        if (paired and i % 2 == 0) or (not paired and i % 2 == 0):
            ax.add_patch(Rectangle((0, i - .5), W - .4, 2 if paired else 1, color="#f4f4f4", lw=0, zorder=0))
        if paired:
            if i % 2 == 0: ax.text(.1, i + .5, S.model[i], va="center", fontsize=13, fontweight="bold")
            ax.text(1.95, i, S.variant[i], va="center", fontsize=11.5, color="#333333")
        else:
            ax.text(.1, i, labels[i], va="center", fontsize=13, fontweight="bold")
    for k, (t, m) in enumerate(cols):
        cx = x0 + k * cw + cw / 2; cmap = plt.get_cmap([c for tt, _, c in T if tt == t][0])
        v = S[(t, m)].values; sc = (v - GMIN[(t, m)]) / (GMAX[(t, m)] - GMIN[(t, m)] + 1e-12)
        for i in range(n):
            ax.add_patch(Circle((cx, i), .13 + .3 * sc[i], color=cmap(.3 + .65 * sc[i]), ec="none", zorder=2))
        ax.text(cx - .15, -.75, dict(MET)[m], rotation=50, ha="left", va="bottom", fontsize=11.5, rotation_mode="anchor")
    for g, (t, tl, c) in enumerate(T):
        xs, xe = x0 + g * 3 * cw + .1, x0 + (g + 1) * 3 * cw - .1
        ax.plot([xs, xe], [-2.75, -2.75], color=plt.get_cmap(c)(.8), lw=3, solid_capstyle="butt")
        ax.text((xs + xe) / 2, -2.95, tl, ha="center", va="bottom", fontsize=12.5, fontweight="bold")
    bx = x0 + len(cols) * cw + .3; bw = 2.2; lo = .5
    ax.text(bx, -.75, "Mean score", rotation=50, ha="left", va="bottom", fontsize=11.5, rotation_mode="anchor")
    ax.plot([bx, bx + bw], [-2.75, -2.75], color="#555555", lw=3, solid_capstyle="butt"); ax.text(bx + bw / 2, -2.95, "Aggregate", ha="center", va="bottom", fontsize=12.5, fontweight="bold")
    for i in range(n):
        L = (S.overall[i] - lo) / (1 - lo) * bw
        ax.add_patch(Rectangle((bx, i - .3), L, .6, color="#8c8c8c", lw=0))
        ax.text(bx + L + .05, i, f"{S.overall[i]:.3f}", va="center", fontsize=11)
    note = "Circle size and shade, score scaled to the range of all ten rows in the full table, so circles match across figures.\nMean score, average of the nine columns (bar axis starts at 0.5).  Each value is the mean of five random splits."
    if paired:
        dx = bx + bw + .9; dw = 1.6
        ax.plot([dx, dx + dw], [-2.75, -2.75], color="#b2182b", lw=3, solid_capstyle="butt"); ax.text(dx + dw / 2, -2.95, "Effect", ha="center", va="bottom", fontsize=12.5, fontweight="bold")
        ax.text(dx, -.75, "Change with\nNV-Rep", rotation=50, ha="left", va="bottom", fontsize=11.5, rotation_mode="anchor")
        for i in range(1, n, 2):
            d = S.delta[i]; L = d / .3 * dw
            ax.add_patch(Rectangle((dx, i - .3), L, .6, color="#b2182b" if d > 0 else "#2166ac", lw=0))
            ax.text(dx + max(L, 0) + .05, i, f"{d:+.3f}", va="center", fontsize=11)
        ax.plot([dx, dx], [-.45, n - .55], color="#444444", lw=.8)
        note += "  Change, + NV-Rep minus alone."
    ax.text(.1, n + .1, note, fontsize=10.5, color="#333333", va="top")
    fig.savefig(f"slidefigs/{fname}.png", dpi=220, bbox_inches="tight", facecolor="white"); fig.savefig(f"slidefigs/{fname}.pdf", bbox_inches="tight")
ALONE = R.iloc[[0, 2, 4, 6, 9]]; PLUS = R.iloc[[1, 3, 5, 7, 9]]
draw(ALONE, ["scVI", "scGPT", "scFoundation", "GenePT", "NV-Rep"], False, "fig1_five_models", "1  Five models")
draw(PLUS, ["scVI + NV-Rep", "scGPT + NV-Rep", "scFoundation + NV-Rep", "GenePT + NV-Rep", "NV-Rep"], False, "fig2_models_plus_nvrep", "2  Each model + NV-Rep module")
draw(R, None, True, "fig3_before_after", "3  Before and after adding the NV-Rep module")
print(R[["model", "variant", "overall", "delta"]].round(3).to_string())
