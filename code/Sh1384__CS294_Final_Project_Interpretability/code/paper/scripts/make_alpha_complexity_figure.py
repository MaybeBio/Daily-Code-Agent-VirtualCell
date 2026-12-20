"""Gap between difference-of-means and each method as a function of model compute, one panel per steering strength.

For every alpha that all four models share, both difference-of-means and the compared method are evaluated at that
alpha. The layer of each direction is selected on one held-out donor and scored on the other (both ways, averaged).
Also writes the full per-alpha sweep (every model, layer, direction, alpha, donor) to paper/data/ as CSV.

Run from the repository root:  PYTHONPATH=src python paper/scripts/make_alpha_complexity_figure.py
"""
import os, sys
import numpy as np, pandas as pd

sys.path.insert(0, os.path.dirname(__file__))
from figstyle import *  # noqa
from layer_selected_table import RUNS, load, label
from matplotlib.lines import Line2D

OUT, DATA = "paper/figures", "paper/data"
MODELS = ["scGPT", "Geneformer", "TranscriptFormer", "UCE"]
# encoder trunk: (layers, width, feed-forward width), read from each checkpoint's config / weights
ARCH = {"scGPT": (12, 512, 512), "Geneformer": (18, 1152, 4608), "TranscriptFormer": (12, 2048, 2048), "UCE": (33, 1280, 5120)}


def gflops(layers, d, dff, n=1024):
    """Forward FLOPs of the transformer trunk for n tokens (1 multiply-add = 2 FLOPs; embeddings and heads excluded)."""
    macs = layers * (4 * n * d * d + 2 * n * n * d + 2 * n * d * dff)
    return 2 * macs / 1e9


FL = {m: gflops(*ARCH[m]) for m in MODELS}
METHODS = [("pca:combo10", "PCA top-10", "s", "-"), ("ica:combo10", "ICA top-10", "^", "-"), ("sae:combo10", "SAE top-10", "D", "-"),
           ("sae:top1", "SAE top-1", "D", ":"), ("sae:clamp10", "SAE clamp-10", "P", "--")]


def at_alpha(d, alpha=None):
    """Composite per method. alpha=None: strength selected per direction on the held-out donor (as in Table 1)."""
    if alpha is not None:
        d = d[np.isclose(d["alpha"], alpha)]
    out = []
    for sel, rep in (("val", "test"), ("test", "val")):
        s = d[d["split"] == sel].reset_index(drop=True)
        b = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "layer", "alpha"]]
        out.append(d[d["split"] == rep].merge(b, on=["name", "layer", "alpha"]))
    o = pd.concat(out)
    o["method"] = o["name"].map(label)
    per_dir = o.groupby(["method", "name"])[["composite", "alpha"]].mean().reset_index()
    g = per_dir.groupby("method")
    return pd.DataFrame({"composite": g["composite"].mean(), "sd": g["composite"].std(), "alpha_used": g["alpha"].mean()})


raw = {m: load(*RUNS[m]) for m in MODELS + ["scGPT (106 d.)"]}
sweep = pd.concat([v.assign(model=k, method=v["name"].map(label)) for k, v in raw.items()])
sweep = sweep.rename(columns={"split": "donor_split"})[["model", "layer", "method", "name", "alpha", "donor_split", "composite", "E", "S", "V"]]
os.makedirs(DATA, exist_ok=True)
sweep.round(5).to_csv(f"{DATA}/alpha_sweep_all_layers.csv", index=False)

common = sorted(set.intersection(*[set(np.round(raw[m]["alpha"].unique(), 3)) for m in MODELS]))
rows = []
for m in MODELS:
    for a in common + [None]:
        r = at_alpha(raw[m], a)
        dm = r.loc["diffmeans", "composite"]
        for mth in r.index:
            rows.append(dict(model=m, gflops_per_1024_tokens=FL[m], alpha="selected" if a is None else a, method=mth,
                             composite=r.loc[mth, "composite"], composite_sd_seeds=r.loc[mth, "sd"], diffmeans_composite=dm,
                             gap_diffmeans_minus_method=dm - r.loc[mth, "composite"], alpha_used=r.loc[mth, "alpha_used"]))
gap = pd.DataFrame(rows)
gap.round(5).to_csv(f"{DATA}/alpha_gap_vs_flops.csv", index=False)

fig, axs = plt.subplots(2, 4, figsize=(TEXTWIDTH, 3.6), sharex=True)
plt.subplots_adjust(left=0.085, right=0.995, top=0.93, bottom=0.27, wspace=0.42, hspace=0.3)
ORD = sorted(MODELS, key=lambda m: FL[m])  # models ordered by compute, evenly spaced (Geneformer and TranscriptFormer nearly coincide)
SHORT = {"scGPT": "scGPT", "Geneformer": "GF", "TranscriptFormer": "TF", "UCE": "UCE"}
XT = [f"{SHORT[m]}\n{FL[m]:,.0f}" for m in ORD]


def xaxis(ax):
    ax.set_xticks(range(4))
    ax.set_xticklabels(XT, fontsize=5.0)
    ax.set_xlim(-0.35, 3.35)
    ax.grid(axis="x", visible=False)


def draw(ax, key, title):
    q = gap[gap["alpha"] == key]
    for mth, lb, mk, ls in METHODS:
        z = q[q["method"] == mth].set_index("model").reindex(ORD)
        c = COL["sae"] if mth.startswith("sae") else COL[fam(mth)]
        ax.errorbar(range(4), z["gap_diffmeans_minus_method"], yerr=z["composite_sd_seeds"] if mth.startswith("sae") else None,
                    color=c, ls=ls, marker=mk, ms=3, mfc="white" if ls != "-" else c, mew=0.7, lw=0.9, elinewidth=0.5, capsize=1, zorder=3)
        dead = (z["composite"] < 0.05) & (z["diffmeans_composite"] < 0.05)  # both interventions fail: a zero gap is not parity
        ax.scatter(np.arange(4)[dead.values], z["gap_diffmeans_minus_method"][dead.values], marker="x", s=14, color=INK, lw=0.7, zorder=5)
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.set_ylim(-0.65, 0.65)
    ax.set_title(title, fontsize=6.2)
    xaxis(ax)


letters = "ABCDEFGH"
for i, a in enumerate(common):
    ax = axs.flat[i]
    draw(ax, a, f"$\\alpha$ = {a:g}")
    panel(ax, letters[i], dx=-0.2, dy=1.03)
ax = axs.flat[6]
draw(ax, "selected", "$\\alpha$ selected per method")
panel(ax, "G", dx=-0.2, dy=1.03)

# H: the strength each intervention selects
ax = axs.flat[7]
panel(ax, "H", dx=-0.2, dy=1.03)
q = gap[gap["alpha"] == "selected"]
for mth, lb, mk, ls, c in (("diffmeans", "Diff-of-means", "o", "-", COL["diffmeans"]), ("sae:combo10", "SAE top-10", "D", "-", COL["sae"]),
                           ("sae:clamp10", "SAE clamp-10", "P", "--", COL["sae"])):
    z = q[q["method"] == mth].set_index("model").reindex(ORD)
    ax.plot(range(4), z["alpha_used"], color=c, ls=ls, marker=mk, ms=3, mfc="white" if ls != "-" else c, mew=0.7, lw=0.9)
ax.set_yscale("log", base=2)
ax.set_yticks([0.5, 1, 2, 4, 8, 16])
ax.set_yticklabels(["0.5", "1", "2", "4", "8", "16"])
ax.set_ylim(0.4, 20)
ax.minorticks_off()
ax.set_title("Selected strength", fontsize=6.2)
ax.set_ylabel("Selected $\\alpha$")
xaxis(ax)

for ax in axs[:, 0]:
    ax.set_ylabel("Diff-of-means $-$ method\n(composite)")
fig.text(0.54, 0.165, "Model, ordered by compute (GFLOPs per 1,024 tokens, encoder forward pass)", ha="center", fontsize=6)
h = [Line2D([], [], color=COL["sae"] if k.startswith("sae") else COL[fam(k)], ls=ls, marker=mk, ms=3, mfc="white" if ls != "-" else (COL["sae"] if k.startswith("sae") else COL[fam(k)]), label=lb)
     for k, lb, mk, ls in METHODS] + [Line2D([], [], color=COL["diffmeans"], marker="o", ms=3, label="Diff-of-means (H)"),
        Line2D([], [], color=INK, marker="x", ls="", ms=3.5, label="both score < 0.05")]
fig.legend(handles=h, loc="lower center", ncol=7, fontsize=5.0, bbox_to_anchor=(0.54, 0.03), columnspacing=1.0, handlelength=2.2)
save(fig, f"{OUT}/fig_alpha_gap_vs_flops.pdf")
pd.set_option("display.width", 200)
print({k: round(v, 1) for k, v in FL.items()}, common)
print(gap[gap.method.isin([m[0] for m in METHODS])].pivot_table(index=["method", "alpha"], columns="model", values="gap_diffmeans_minus_method", sort=False).round(2).to_string())
print(gap[(gap.alpha == "selected")].pivot(index="method", columns="model", values="alpha_used").round(2).to_string())
