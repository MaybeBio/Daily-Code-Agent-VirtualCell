"""Figures of the report, drawn at their final size (6.75 in wide, 8 pt type).

Reads only result tables under results/ and results_bmmc/; writes PDF + PNG to --outdir.
  fig_layer_scores           Figure 1   probe scores per layer on both datasets (cell type, within-type protein, depth)
  fig_celltype_source        Figure 2   embedding-table swap; attention kept only in the first K blocks
  fig_protein                Figure 3   within-type protein against stronger baselines; label efficiency
  fig_similarity             Figure 4   CKA of each layer with HVG-2000 and with sequencing depth; agreement between models
  fig_supp_pooling           Figure S1  <cls> token against mean pooling
  fig_supp_label_efficiency  Figure S2  label efficiency on both datasets
  fig_supp_depth             Figure S3  count thinning and linear erasure of sequencing depth
  fig_supp_early_exit        Figure S4  early exit
"""
import argparse
import os

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import beta
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--outdir", default="report/figs")
args = p.parse_args()
os.makedirs(args.outdir, exist_ok=True)

INK, MUTED, GRID = "#1a1a19", "#6b6a63", "#e6e5df"
plt.rcParams.update({
    "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
    "legend.fontsize": 7, "font.family": "DejaVu Sans", "axes.edgecolor": MUTED, "axes.linewidth": 0.6,
    "axes.spines.top": False, "axes.spines.right": False, "xtick.color": MUTED, "ytick.color": MUTED,
    "axes.labelcolor": INK, "text.color": INK, "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.5,
    "axes.axisbelow": True, "legend.frameon": False, "pdf.fonttype": 42, "savefig.dpi": 300,
})
# colour follows the model in every figure; marker shape is the second encoding
MODELS = {"scgpt": ("scGPT", "#2a78d6", "o", 12), "geneformer": ("Geneformer", "#eb6834", "s", 12),
          "uce33": ("UCE", "#1baf7a", "^", 33)}
BASE = {"pca50": ("PCA-50", "#3d3d3a", (0, (4, 2))), "hvg2000": ("HVG-2000", "#8f8e86", (0, (1, 1.5)))}


def save(fig, name):
    fig.savefig(f"{args.outdir}/{name}.pdf", bbox_inches="tight", metadata={"CreationDate": None})  # reproducible bytes
    fig.savefig(f"{args.outdir}/{name}.png", bbox_inches="tight")
    plt.close(fig)
    print("wrote", name)


def panel_label(ax, s):
    ax.text(-0.02, 1.06, s, transform=ax.transAxes, fontweight="bold", fontsize=9, ha="right", va="bottom")


# ---- Figure 1: fig_layer_scores -----------------------------------------------------------------------------
TASKS = [("celltype_l2", "macro_f1", "Cell type macro-F1"), ("protein_resid", "pearson", "Within-type protein, mean $r$"),
         ("log_ncounts", "r2", "Sequencing depth $R^2$")]
SEEDS = ["_random", "_random_s1", "_random_s2"]  # untrained models: three initialisations
DATASETS = [("Blood\n2 held-out donors", "results"), ("Bone marrow\nheld-out site", "results_bmmc")]
fig, axes = plt.subplots(2, 3, figsize=(6.75, 3.3), sharex=True)
for r, (dname, root) in enumerate(DATASETS):
    d = pd.read_csv(f"{root}/probe_results.csv")
    d = d[(d.split == "test_ood") & d.pooling.isin(["mean", "none"])]
    for c, (task, metric, title) in enumerate(TASKS):
        ax = axes[r, c]
        q = d[(d.task == task) & (d.metric == metric)]
        for m, (lab, col, mk, L) in MODELS.items():
            s = q[q.model == m].sort_values("layer")
            lo, hi = [], []
            for l in s.layer:
                f = f"{root}/boot/{m}_mean_L{l}.npz"
                b = np.load(f)[f"{task}|test_ood|{metric}"] if os.path.exists(f) else np.array([np.nan])
                lo.append(np.percentile(b, 2.5)); hi.append(np.percentile(b, 97.5))
            x = s.layer.values / L
            ax.fill_between(x, lo, hi, color=col, alpha=0.18, lw=0)
            ax.plot(x, s.value, color=col, lw=1.4, marker=mk, ms=2.6, markevery=(1 if L == 12 else 3), label=lab)
            rs = [q[q.model == m + sd].sort_values("layer") for sd in SEEDS]
            rs = [t for t in rs if len(t)]
            if rs:
                y = np.mean([t.value.values for t in rs], 0)
                ax.plot(rs[0].layer.values / L, y, color=col, lw=0.9, ls=(0, (2, 1.2)), alpha=0.75)
        for bname, (lab, col, ls) in BASE.items():
            v = q[q.model == bname].value
            if len(v):
                ax.axhline(v.iloc[0], color=col, lw=1.0, ls=ls, label=lab, zorder=1)
        if r == 0:
            ax.set_title(title)
        if c == 0:
            ax.set_ylabel(dname)
        if r == 1:
            ax.set_xlabel("Relative layer (layer / blocks)")
        ax.set_xlim(-0.02, 1.02)
        if c == 2:
            ax.set_ylim(0, 1.03)
h, l = axes[0, 0].get_legend_handles_labels()
h.append(plt.Line2D([], [], color=MUTED, lw=0.9, ls=(0, (2, 1.2)))); l.append("same model, untrained")
fig.legend(h, l, loc="upper center", ncol=6, bbox_to_anchor=(0.5, 1.03), columnspacing=1.2, handlelength=2.2)
fig.tight_layout(rect=(0, 0, 1, 0.97), w_pad=0.8, h_pad=0.6)
save(fig, "fig_layer_scores")

# ---- Figure 2: fig_celltype_source --------------------------------------------------------------------------
e = pd.read_csv("results/embedding_table.csv")
ab = pd.read_csv("results/ablation_probes.csv")
ab = ab[(ab.split == "test_ood") & (ab.task == "celltype_l2") & (ab.metric == "macro_f1")]
main = pd.read_csv("results/probe_results.csv")
main = main[(main.split == "test_ood") & (main.pooling == "mean") & (main.task == "celltype_l2") & (main.metric == "macro_f1")]
fig, axes = plt.subplots(2, 2, figsize=(6.75, 4.1))
ax = axes[0, 0]
ROWS = [("random table (mean of 3)", "Random table"), ("PCA-loading table", "PCA-loading table"),
        ("pretrained table", "Pretrained table"), ("model layer 0", "Model, layer 0"), ("model last layer", "Model, last layer")]
yy = np.arange(len(ROWS))[::-1]
for m, off in [("geneformer", 0.26), ("scgpt", 0.0), ("uce33", -0.26)]:
    lab, col, mk, _ = MODELS[m]
    q = e[e.model == m].set_index("features").celltype_f1
    v = [q[k] for k, _ in ROWS]
    ax.barh(yy + off, v, height=0.24, color=col, label=lab, edgecolor="white", linewidth=0.5)
    for y, val in zip(yy + off, v):
        ax.text(val + 0.008, y, f"{val:.2f}", va="center", fontsize=5.2, color=INK, zorder=5,
                bbox=dict(facecolor="white", edgecolor="none", pad=0.3))
pc50 = e[e.features == "PCA-50 of cells"].celltype_f1.iloc[0]
ax.axvline(pc50, color=BASE["pca50"][1], lw=1.0, ls=BASE["pca50"][2], zorder=1)
ax.text(pc50 + 0.01, -0.72, "PCA-50 of cells", fontsize=6.3, color=MUTED, ha="left", va="center")
ax.set_yticks(yy); ax.set_yticklabels([r[1] for r in ROWS], color=INK)
ax.set_xlim(0, 1.0); ax.set_ylim(-0.95, len(ROWS) - 0.45); ax.set_xlabel("Cell type macro-F1"); ax.grid(axis="y", visible=False)
ax.legend(loc="lower center", bbox_to_anchor=(0.5, 1.0), ncol=3, handlelength=1, columnspacing=0.9, handletextpad=0.4)
panel_label(ax, "a")
KN = {"geneformer": ([("ctx8", "first 8"), ("ctx4", "first 4"), ("ctx2", "first 2"), ("nocontext", "none")], 12, "all 12 blocks", [0, 2, 4, 6, 8, 10, 12], 0.032),
      "scgpt": ([("ctx8", "first 8"), ("ctx4", "first 4"), ("ctx2", "first 2"), ("nocontext", "none")], 12, "all 12 blocks", [0, 2, 4, 6, 8, 10, 12], 0.040),
      "uce33": ([("ctx22", "first 22"), ("ctx11", "first 11"), ("ctx4", "first 4"), ("nocontext", "none")], 33, "all 33 blocks", [0, 4, 8, 11, 16, 22, 28, 33], 0.058)}
ALPHA = [1.0, 0.78, 0.56, 0.38, 0.22]
for ax, m, pl in [(axes[0, 1], "geneformer", "b"), (axes[1, 0], "scgpt", "c"), (axes[1, 1], "uce33", "d")]:
    lab, col, mk, L = MODELS[m]
    var, L, full_lab, layers, gap = KN[m]
    s = main[(main.model == m) & main.layer.isin(layers)].sort_values("layer")
    curves = [(s.layer.values, s.value.values, full_lab)]
    for v, vl in var:
        # up to block K a knockout run is the intact model (hidden states agree, cosine > 0.9999), so its curve
        # leaves the intact one at K. Re-fitted probes on those identical layers differ only by optimiser noise.
        K = 0 if v == "nocontext" else int(v[3:])
        t = ab[(ab.model == f"{m}_{v}") & ab.layer.isin(layers) & (ab.layer > K)].sort_values("layer")
        curves.append((np.r_[K, t.layer.values], np.r_[s.set_index("layer").value[K], t.value.values], vl))
    ends = []
    for (x, yv, vl), al in zip(curves, ALPHA):
        ax.plot(x, yv, color=col, alpha=al, lw=1.5, marker=mk, ms=2.8)
        ends.append([yv[-1], vl])
    for _ in range(200):  # spread overlapping end labels symmetrically (curves are listed top to bottom)
        for k in range(len(ends) - 1):
            d = gap - (ends[k][0] - ends[k + 1][0])
            if d > 0:
                ends[k][0] += d / 2; ends[k + 1][0] -= d / 2
    for yv, vl in ends:
        ax.text(L * 1.03, yv, vl, fontsize=6.3, va="center", color=INK)
    rs = [main[(main.model == m + sd) & main.layer.isin(layers)].sort_values("layer") for sd in SEEDS]
    rs = [t for t in rs if len(t) == len(layers)]
    yr = np.mean([t.value.values for t in rs], 0)
    ax.plot(layers, yr, color=MUTED, lw=1.0, ls=(0, (2, 1.2)))
    ax.text(L * 1.03, yr[-1], "untrained", fontsize=6.3, va="center", color=MUTED)
    ax.set_xticks(layers if L == 12 else [0, 4, 11, 22, 33]); ax.set_xlim(-0.03 * L, L * 1.48); ax.set_xlabel("Layer")
    ax.set_ylabel("Cell type macro-F1")
    ax.set_title(f"{lab}: attention kept in", loc="left")
    panel_label(ax, pl)
fig.tight_layout(w_pad=1.0, h_pad=0.9)
save(fig, "fig_celltype_source")

# ---- Figure 3: fig_protein ----------------------------------------------------------------------------------
tt = pd.read_csv("results/lodo_protein_tests.csv")
le = pd.read_csv("results/label_efficiency.csv")
fig, axes = plt.subplots(1, 3, figsize=(6.75, 2.4), gridspec_kw={"width_ratios": [1.1, 0.95, 1.05]})
LAD = [("pca50", "PCA-50"), ("hvg2000", "HVG-\n2000"), ("pca768_all", "PCA-\n768"), ("pca768_all+rnacov", "PCA-\n768+D")]
for ax, target, title, pl in [(axes[0], "resid_l2", "Within-type protein", "a"),
                              (axes[1], "resid_l3_tech", "Technical covariates removed", "b")]:
    for j, (m, (lab, col, mk, L)) in enumerate(MODELS.items()):
        q = tt[(tt.target == target) & (tt.model == m)].set_index("versus")
        x = np.arange(len(LAD)) + (j - 1) * 0.2
        y = np.array([q.loc[b, "mean_diff"] for b, _ in LAD])
        lo = np.array([q.loc[b, "ci_lo"] for b, _ in LAD]); hi = np.array([q.loc[b, "ci_hi"] for b, _ in LAD])
        ax.errorbar(x, y, yerr=[y - lo, hi - y], fmt=mk, color=col, ms=3.6, lw=1.0, capsize=0, label=lab,
                    markeredgecolor="white", markeredgewidth=0.4)
    ax.axhline(0, color=INK, lw=0.8)
    ax.set_xticks(range(len(LAD))); ax.set_xticklabels([l for _, l in LAD], color=INK, fontsize=6)
    ax.set_ylim(-0.02, 0.085); ax.set_title(title, fontsize=6.8, loc="left"); ax.grid(axis="x", visible=False)
    panel_label(ax, pl)
axes[0].set_ylabel("Last layer $-$ baseline, mean $r$")
axes[1].tick_params(labelleft=False)  # same scale as (a)
axes[0].legend(loc="upper right", handletextpad=0.2, borderaxespad=0.1)
axes[0].text(0.03, 0.04, "baseline gets stronger $\\rightarrow$", transform=axes[0].transAxes, fontsize=6.3, color=MUTED)
ax = axes[2]
LE = [(m, *MODELS[m][:3], "-") for m in MODELS] + [("pca50", "PCA-50", BASE["pca50"][1], "X", BASE["pca50"][2]),
                                                   ("hvg2000", "HVG-2000", BASE["hvg2000"][1], "D", BASE["hvg2000"][2])]
for m, lab, col, mk, ls in LE:
    g = le[le.rep == m].groupby("size").protein_resid_r.agg(["mean", "std"]).fillna(0)
    if m in MODELS:  # baselines are drawn as their mean only
        ax.fill_between(g.index, g["mean"] - g["std"], g["mean"] + g["std"], color=col, alpha=0.15, lw=0)
    ax.plot(g.index, g["mean"], color=col, marker=mk, ms=3, lw=1.3, ls=ls, label=lab, markeredgecolor="white", markeredgewidth=0.4)
ax.set_xscale("log"); ax.set_xlabel("Labelled training cells"); ax.set_ylabel("Within-type protein, mean $r$")
h, l = ax.get_legend_handles_labels()  # the models are identified by the legend of (a)
ax.legend([h[l.index(n)] for n in ("PCA-50", "HVG-2000")], ["PCA-50", "HVG-2000"], loc="upper left", handlelength=2.2,
          borderaxespad=0.1, fontsize=6.2, labelspacing=0.25)
panel_label(ax, "c")
fig.tight_layout(w_pad=1.8)
p0, p1 = axes[0].get_position(), axes[1].get_position()  # (b) has no tick labels: move it next to (a)
axes[1].set_position([p0.x1 + 0.04, p1.y0, p1.width, p1.height])
save(fig, "fig_protein")

# ---- Figure 4: fig_similarity -------------------------------------------------------------------------------
cr = pd.read_csv("results/cross_model_refs.csv")
cl = pd.read_csv("results/cross_model_layers.csv")
fig, axes = plt.subplots(1, 3, figsize=(6.75, 2.15), gridspec_kw={"width_ratios": [1, 1, 0.9]})
for ax, within, ref, yl, pl in [(axes[0], False, "hvg2000", "CKA with HVG-2000", "a"),
                                (axes[1], True, "depth", "Within-type CKA with\nsequencing depth", "b")]:
    for m, (lab, col, mk, L) in MODELS.items():
        s = cr[(cr.within_type == within) & (cr.model == m) & (cr.ref == ref)].sort_values("layer")
        ax.plot(s.layer / L, s.cka, color=col, lw=1.4, marker=mk, ms=2.8, label=lab)
    ax.set_ylim(0, 1.02); ax.set_xlabel("Relative layer"); ax.set_ylabel(yl)
    panel_label(ax, pl)
axes[0].legend(loc="lower right", handlelength=1.6, borderaxespad=0.1)
ax = axes[2]
PAIRS = [("scgpt", "geneformer", "scGPT–\nGeneformer"), ("scgpt", "uce33", "scGPT–\nUCE"), ("geneformer", "uce33", "Geneformer–\nUCE")]
for j, (within, lab, col) in enumerate([(False, "all variation", "#3d3d3a"), (True, "within cell type", "#a9a8a0")]):
    v = []
    for a, b, _ in PAIRS:
        q = cl[(cl.within_type == within) & (cl.model_a == a) & (cl.layer_a == MODELS[a][3]) & (cl.model_b == b) & (cl.layer_b == MODELS[b][3])]
        v.append(q.cka.iloc[0])
    xs = np.arange(3) + (j - 0.5) * 0.36
    ax.bar(xs, v, width=0.33, color=col, label=lab, edgecolor="white", linewidth=0.5)
    for x, val in zip(xs, v):
        ax.text(x, val + 0.015, f"{val:.2f}", ha="center", fontsize=5.8)
ax.set_xticks(range(3)); ax.set_xticklabels([p[2] for p in PAIRS], color=INK, fontsize=5.8)
ax.set_ylim(0, 1.18); ax.set_yticks([0, 0.5, 1.0]); ax.set_ylabel("CKA between last layers"); ax.grid(axis="x", visible=False)
ax.legend(loc="upper right", fontsize=6, handlelength=1, borderaxespad=0.0, ncol=2, columnspacing=0.7, handletextpad=0.3)
panel_label(ax, "c")
fig.tight_layout(w_pad=0.8)
save(fig, "fig_similarity")

# ---- Figures S1 and S2: fig_supp_pooling, fig_supp_label_efficiency -----------------------------------------
allp = pd.read_csv("results/probe_results.csv")
allp = allp[allp.split == "test_ood"]
fig, axes = plt.subplots(1, 3, figsize=(6.75, 2.2))
for ax, (task, metric, title) in zip(axes, TASKS):
    for m, (lab, col, mk, L) in MODELS.items():
        for pool, ls in [("mean", "-"), ("cls", (0, (3, 1.5)))]:
            s = allp[(allp.model == m) & (allp.pooling == pool) & (allp.task == task) & (allp.metric == metric) & (allp.layer > 0)].sort_values("layer")
            ci = np.array([np.percentile(np.load(f"results/boot/{m}_{pool}_L{l}.npz")[f"{task}|test_ood|{metric}"], [2.5, 97.5])
                           for l in s.layer])
            ax.fill_between(s.layer / L, ci[:, 0], ci[:, 1], color=col, alpha=0.15, lw=0)
            ax.plot(s.layer / L, s.value, color=col, lw=1.2, ls=ls, label=f"{lab}, {pool}" if pool == "mean" else None)
    lab, col, ls = BASE["pca50"]  # the reference the text compares both poolings with
    ax.axhline(allp[(allp.model == "pca50") & (allp.task == task) & (allp.metric == metric)].value.iloc[0], color=col, lw=1.0, ls=ls, zorder=1,
               label=lab if task == TASKS[0][0] else None)
    ax.set_title(title); ax.set_xlabel("Relative layer")
axes[0].plot([], [], color=MUTED, lw=1.2, ls=(0, (3, 1.5)), label="<cls> token")
axes[0].legend(fontsize=6, loc="lower right")
fig.tight_layout(w_pad=0.8)
save(fig, "fig_supp_pooling")

fig, axes = plt.subplots(1, 4, figsize=(6.75, 2.1))
for c, (root, dname) in enumerate([("results", "Blood"), ("results_bmmc", "Bone marrow")]):
    q = pd.read_csv(f"{root}/label_efficiency.csv")
    for k, (ycol, yl) in enumerate([("celltype_f1", "Cell type macro-F1"), ("protein_resid_r", "Within-type protein $r$")]):
        ax = axes[2 * c + k]
        for m, lab, col, mk, ls in LE:
            g = q[q.rep == m].groupby("size")[ycol].agg(["mean", "std"]).fillna(0)
            ax.fill_between(g.index, g["mean"] - g["std"], g["mean"] + g["std"], color=col, alpha=0.15, lw=0)  # s.d. over the five subsets
            ax.plot(g.index, g["mean"], color=col, marker=mk, ms=2.5, lw=1.1, ls=ls, label=lab, markeredgecolor="white", markeredgewidth=0.3)
        ax.set_xscale("log"); ax.set_title(f"{dname}: {yl}", fontsize=6.5); ax.set_xlabel("Labelled cells")
axes[0].legend(fontsize=5.5, loc="lower right", labelspacing=0.2)
fig.tight_layout(w_pad=0.5)
save(fig, "fig_supp_label_efficiency")

# ---- Figure S3: fig_supp_depth ------------------------------------------------------------------------------
t = pd.read_csv("results/thinning.csv")
er = pd.read_csv("results/erasure.csv")
fig, axes = plt.subplots(1, 3, figsize=(6.75, 2.3), gridspec_kw={"width_ratios": [1, 1, 1.15]})
series = [(m, *MODELS[m][:3]) for m in MODELS] + [("pca50", "PCA-50", BASE["pca50"][1], "X")]
for ax, ycol, yl in [(axes[0], "celltype_f1", "Cell type macro-F1"), (axes[1], "pred_shift", "Shift of probed log depth")]:
    for m, lab, col, mk in series:
        s = t[t.model == m]
        s = s[s.layer == s.layer.max()].sort_values("frac", ascending=False)
        ax.plot(range(len(s)), s[ycol], color=col, marker=mk, ms=4, lw=1.4, label=lab, markeredgecolor="white", markeredgewidth=0.5,
                ls=BASE["pca50"][2] if m == "pca50" else "-")
    ax.set_xticks(range(4)); ax.set_xticklabels(["100%", "50%", "25%", "10%"]); ax.set_xlabel("UMIs kept")
    ax.set_ylabel(yl)
s = t[t.model == "scgpt"]; s = s[s.layer == 12].sort_values("frac", ascending=False)
axes[1].plot(range(4), s.true_shift, color=INK, lw=0.8, ls=(0, (1, 1.5)))
axes[1].text(2.45, s.true_shift.iloc[-1] + 0.25, "true shift", fontsize=6.5, ha="right", va="top", color=INK)
axes[0].legend(loc="lower left", handlelength=1.8)
panel_label(axes[0], "a"); panel_label(axes[1], "b")
ax = axes[2]
names = [("geneformer", "Geneformer"), ("uce33", "UCE"), ("scgpt", "scGPT"), ("pca50", "PCA-50")]
for i, (m, lab) in enumerate(names):
    col = MODELS[m][1] if m in MODELS else BASE["pca50"][1]
    q = er[er.model == m].set_index("edit").protein_resid_r
    ax.plot([i, i], [q["leace"], q["none"]], color=col, lw=1.2)
    ax.scatter([i], [q["none"]], s=22, color=col, zorder=3, edgecolor="white", linewidth=0.5)
    ax.scatter([i], [q["leace"]], s=22, facecolor="white", edgecolor=col, linewidth=1.2, zorder=3)
pd_ = er[er.model == "pca50_plus_depth"].protein_resid_r.iloc[0]
ax.scatter([3], [pd_], s=24, marker="D", color=BASE["pca50"][1], zorder=3, edgecolor="white", linewidth=0.5)
ax.text(3.0, pd_ + 0.006, "+ depth\nfeatures", fontsize=6.5, ha="center", va="bottom")
ax.scatter([], [], s=22, color=MUTED, label="embedding"); ax.scatter([], [], s=22, facecolor="white", edgecolor=MUTED, linewidth=1.2, label="depth erased (LEACE)")
ax.legend(loc="upper right", handletextpad=0.2, borderaxespad=0.0)
ax.set_xticks(range(4)); ax.set_xticklabels([n[1] for n in names], color=INK, fontsize=6.2); ax.set_xlim(-0.6, 3.6)
ax.set_ylabel("Within-type protein, mean $r$"); ax.set_ylim(0.06, 0.2); ax.grid(axis="x", visible=False)
panel_label(ax, "c")
fig.tight_layout(w_pad=0.9)
save(fig, "fig_supp_depth")

# ---- Figure S4: fig_supp_early_exit -------------------------------------------------------------------------
cur = pd.read_csv("results/exit_policy_curves.csv")
risk = pd.read_csv("results/exit_risk_control.csv")
fig, axes = plt.subplots(1, 4, figsize=(6.75, 2.2), gridspec_kw={"width_ratios": [1, 1, 1.25, 1.1]})
for ax, (m, (lab, col, mk, L)), letter in zip(axes, MODELS.items(), "abc"):
    f = cur[(cur.model == m) & (cur.rule == "fixed")].sort_values("param")
    c = cur[(cur.model == m) & (cur.rule == "confidence")].sort_values("param")
    ax.plot(f.mean_exit_layer, f.accuracy, color=MUTED, lw=1.0, ls=(0, (3, 1.5)), label="fixed block")
    ax.plot(c.mean_exit_layer, c.accuracy, color=col, lw=1.3, marker=mk, ms=3, markeredgecolor="white", markeredgewidth=0.4,
            label="confidence exit")
    r = risk[(risk.model == m) & (risk.eval_set == "test_ood")].iloc[0]
    ax.scatter([r.mean_exit_layer], [r.accuracy], marker="*", s=80, color=INK, zorder=4, edgecolor="white", linewidth=0.5,
               label="calibrated threshold")
    ax.set_title(lab); ax.set_xlabel("Mean blocks run"); ax.set_xlim(-0.5, L + 0.5)
    panel_label(ax, letter)
axes[0].set_ylabel("Cell type accuracy")
axes[2].legend(handles=[plt.Line2D([], [], color=MUTED, lw=1.0, ls=(0, (3, 1.5)), label="fixed block"),
                        plt.Line2D([], [], color=INK, lw=1.3, label="confidence exit"),
                        plt.Line2D([], [], color=INK, marker="*", ms=8, lw=0, label="calibrated threshold")],
               loc="lower right", handlelength=1.8, fontsize=6, borderaxespad=0.3)
ax = axes[3]
for j, (m, (lab, col, mk, L)) in enumerate(MODELS.items()):
    r = risk[risk.model == m].set_index("eval_set").loc[["depth_100", "depth_050", "depth_025", "depth_010"]]
    n = r.n_cells.values  # thinned cells per set
    k = np.round(r.realised_risk.values * n)
    lo = np.where(k > 0, beta.ppf(0.025, k, n - k + 1), 0.0); hi = beta.ppf(0.975, k + 1, n - k)  # exact binomial 95 %
    x = np.arange(4) + (j - 1) * 0.07
    ax.errorbar(x, 100 * r.realised_risk, yerr=[100 * (r.realised_risk - lo), 100 * (hi - r.realised_risk)], fmt="none",
                ecolor=col, elinewidth=1.0, capsize=0)
    ax.plot(x, 100 * r.realised_risk, color=col, marker=mk, ms=4, lw=1.4, label=lab, markeredgecolor="white", markeredgewidth=0.5)
ax.axhline(2, color=INK, lw=0.8, ls=(0, (1, 1.5)))
ax.set_yscale("log"); ax.set_ylim(0.7, 45)  # log scale so that the 2 % target and the intervals near it are visible
ax.set_yticks([1, 2, 5, 10, 30]); ax.set_yticklabels(["1", "2", "5", "10", "30"]); ax.minorticks_off()
ax.set_xticks(range(4)); ax.set_xticklabels(["100%", "50%", "25%", "10%"]); ax.set_xlabel("UMIs kept")
ax.set_ylabel("Disagreement with all blocks (%)")
ax.legend(loc="upper left", handlelength=1.8, fontsize=6, borderaxespad=0.0, bbox_to_anchor=(0.0, 0.92))
panel_label(ax, "d")
fig.tight_layout(w_pad=0.6)
save(fig, "fig_supp_early_exit")
