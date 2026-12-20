# %% [markdown]
# # 01 — RQ1: How large is the pretext budget, and who gets it?
#
# For a masked token we know the gene. The best possible predictor that
# knows only the gene has some cross-entropy `CE(gene)`. Knowing the cell's
# depth, batch or type can lower it. The total drop, `CE(gene) − CE(all)`,
# is the **pretext budget**: the part of the loss that any cell
# representation could remove. A Shapley decomposition divides the budget
# between the three factors.
#
# **H1.** The budget is below 10 % of `CE(gene)`; cell type gets less than
# one third of it.

# %%
import sys, json, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import nbutils as nb
from lib import runlib as rl, budget as bg
nb.set_style(); pd.set_option("display.width", 160)

B = rl.read_jsonl(EXP / "results" / "budget.jsonl").set_index("name")
print("configurations measured:", list(B.index))

# %% [markdown]
# ## 1. Where the loss goes before any cell information
#
# Three reference levels on the default regime's validation tokens:
# uniform over the 22 classes, the overall bin frequencies, and the per-gene
# bin frequencies.

# %%
dm = rl.make_dm("default", seed=0)
ftr, edges = bg.cell_factors(dm, "train"); fva, _ = bg.cell_factors(dm, "val", edges)
tr = bg.attach(bg.collect_tokens(dm, "train"), ftr); va = bg.attach(bg.collect_tokens(dm, "val"), fva)
nbins = dm.n_value_bins
p = np.bincount(tr["bin"], minlength=nbins) + 1e-3; p = p / p.sum()
levels = {"uniform": np.log(nbins),
          "bin frequency": float(-np.log(p[va["bin"]]).mean()),
          "gene only (table)": bg.conditional_ce(tr, va, [], nbins)["ce"]}
print({k: round(v, 3) for k, v in levels.items()}, "| train tokens", len(tr), "| val tokens", len(va))

# %% [markdown]
# **Observation 1.** Uniform guessing costs 3.09 nats. Bin frequencies
# bring it to 2.92. Knowing the gene brings it to 2.39. Most of the
# "learnable" loss is learned by a per-gene lookup table. The 2.39 nats left
# is what a cell representation could reduce. Section 2 measures how much of
# it really can be reduced.

# %% [markdown]
# ## 2. The estimator, and its bias
#
# Two oracles: smoothed count tables (non-parametric) and a small MLP. The
# tables need a cell in the table for every (gene, depth, batch, type)
# combination, so with few tokens they underestimate what large factor sets
# explain. The MLP shares strength across genes. Convergence check: the MLP
# budget at 3k, 6k and 12k cells (same regime).

# %%
tab = bg.budget(tr, va, nbins)
rows = [{"estimator": "table, 3k cells", "reducible": tab["reducible"], **{f"share_{k}": v for k, v in tab["share"].items()},
         "min unique": min(tab["unique"].values())}]
for name, label in [("regime:default", "MLP, 3k cells"), ("conv:default:n6000", "MLP, 6k cells"),
                    ("conv:default:n12000", "MLP, 12k cells")]:
    if name in B.index:
        r = B.loc[name]
        rows.append({"estimator": label, "reducible": r["reducible"],
                     **{f"share_{k}": v for k, v in r["share"].items()}, "min unique": min(r["unique"].values())})
conv = pd.DataFrame(rows).set_index("estimator"); conv.round(3)

# %% [markdown]
# **Observation 2.** The table estimator gives 0.033 nats and a negative
# "unique" contribution (−0.011): adding a factor made held-out loss worse.
# A true oracle cannot do that; this is sparsity bias. The MLP gives 0.136
# nats at 3k cells, 0.157 at 6k and 0.152 at 12k. All unique contributions
# are positive. The total budget is stable within ~0.02 nats from 3k cells
# up. The *identity share* drifts upward with data (0.27 → 0.34 → 0.40),
# so at 3k cells the identity share is underestimated by up to ~0.1.
#
# **Decision.** Use the MLP oracle. Compare regimes at a fixed data size
# (3k cells), where the bias is the same for every regime. Report the
# identity share as a lower bound.

# %%
d = B.loc["regime:default"]
ce = pd.Series(d["ce"]); order = ["gene_only", "depth", "batch", "type", "depth+batch", "depth+type", "batch+type", "depth+batch+type"]
fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.8), gridspec_kw={"width_ratios": [1.6, 1]})
nfac = [0, 1, 1, 1, 2, 2, 2, 3]
fcol = {0: nb.NEUTRAL, 1: nb.BLUE, 2: nb.ORANGE, 3: nb.AQUA}
for i, (o, k) in enumerate(zip(order, nfac)):
    ax[0].scatter(i, ce[o], s=60, color=fcol[k], zorder=3, label=f"{k} factor(s)" if o in ("gene_only", "depth", "depth+batch", "depth+batch+type") else None)
    ax[0].annotate(f"{ce[o]:.3f}", (i, ce[o]), xytext=(0, 7), textcoords="offset points", ha="center", fontsize=8.5)
ax[0].set_ylim(ce.min() - 0.03, ce.max() + 0.03)
ax[0].set_xticks(range(len(order))); ax[0].set_xticklabels([o.replace("+", "+\n") for o in order], fontsize=8)
ax[0].set_ylabel("held-out CE (nats / token)"); ax[0].set_title("MLP oracle: loss given gene + factors (default regime)")
ax[0].legend(fontsize=8, loc="lower left")
sh = pd.Series(d["shapley"])
b2 = ax[1].bar(sh.index, sh.values, color=[nb.BLUE, nb.ORANGE, nb.AQUA], width=0.6)
nb.label_bars(ax[1], b2, fmt="{:.3f}")
ax[1].set_ylabel("Shapley share of budget (nats)"); ax[1].set_title(f"Budget {d['reducible']:.3f} nats = {100*d['context_ratio']:.1f}% of CE(gene)")
plt.tight_layout(); fig.savefig(EXP / "figures" / "01_default_budget.png", dpi=130); plt.show()
bg.shapley_table(d.to_dict()).round(4)

# %% [markdown]
# **Observation 3 (RQ1, simulated).** On the default regime the biological
# budget is 0.136 nats per token, **5.7 % of CE(gene)**. Shapley split: depth
# 0.061 nats (45 %), batch 0.037 (27 %), cell type 0.037 (27 %). Identity is
# worth ~1.6 % of the loss (≤ 2.6 % with the 12k-cell estimate).
#
# For comparison: in language modelling, context removes most of the loss
# of a masked word. Here the cell explains about one twentieth. The rest is
# count-sampling noise that no representation can predict.
#
# **Implication.** ~98 % of the loss a model sees is noise or nuisance.
# Depth alone offers more loss reduction than identity, and depth is easy to
# read (sequence length, ties; notebook 00). A loss-minimizing model should
# learn depth first. This matches the depth R² rise in Notebook 06.

# %% [markdown]
# ## 3. Which genes carry the identity budget?
#
# Per-gene drop in table CE when cell type is added (12 % of train tokens
# would be too few per gene × type cell, so this uses the simpler one-factor
# table, which has enough tokens). Simulator ground truth says which genes
# are programme markers.

# %%
def per_token_logp(train, test, cols, n_bins, alpha):
    ytr, yte = train["bin"].to_numpy(), test["bin"].to_numpy()
    gtr, gte = train["gene"].to_numpy(), test["gene"].to_numpy()
    G = int(max(gtr.max(), gte.max())) + 1
    pb = np.bincount(ytr, minlength=n_bins) + 1e-3; pb = pb / pb.sum()
    n_gb = np.bincount(gtr * n_bins + ytr, minlength=G * n_bins).reshape(G, n_bins)
    p0 = (n_gb + pb) / (n_gb.sum(1, keepdims=True) + 1)
    if not cols:
        return np.log(p0[gte, yte])
    ktr, kte, _ = bg._key(train, test, cols)
    uk, inv = np.unique(ktr, return_inverse=True)
    n_kb = np.bincount(inv * n_bins + ytr, minlength=uk.size * n_bins).reshape(uk.size, n_bins)
    pos = np.clip(np.searchsorted(uk, kte), 0, uk.size - 1); seen = uk[pos] == kte
    cb = np.where(seen, n_kb[pos, yte], 0); c = np.where(seen, n_kb.sum(1)[pos], 0)
    return np.log((cb + alpha * p0[gte, yte]) / (c + alpha))

a = bg.conditional_ce(tr, va, ["type"], nbins)["alpha"]
gain = pd.DataFrame({"gene": va["gene"], "d": per_token_logp(tr, va, ["type"], nbins, a) - per_token_logp(tr, va, [], nbins, 0)})
pg = gain.groupby("gene")["d"].agg(["mean", "size"])
var = dm.adata.var
pg["is_marker"] = var["is_marker"].to_numpy()[pg.index.to_numpy() - 3]
pg["total"] = pg["mean"] * pg["size"]
summary = pg.groupby("is_marker").agg(genes=("mean", "size"), mean_gain_per_token=("mean", "mean"),
                                      share_of_total=("total", "sum"))
summary["share_of_total"] /= pg["total"].sum(); summary.round(4)

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.6))
srt = pg.sort_values("total", ascending=False)
cum = srt["total"].clip(lower=0).cumsum() / srt["total"].clip(lower=0).sum()
ax.plot(np.arange(1, len(cum) + 1), cum.values, color=nb.BLUE)
mk = srt["is_marker"].to_numpy()
ax.scatter(np.flatnonzero(mk) + 1, cum.values[mk], s=10, color=nb.ORANGE, label="programme marker gene", zorder=3)
ax.set_xlabel("genes, ranked by identity information"); ax.set_ylabel("cumulative share of type budget")
ax.set_title("A minority of genes carries the identity signal"); ax.legend()
plt.tight_layout(); fig.savefig(EXP / "figures" / "01_identity_genes.png", dpi=130); plt.show()
print("genes needed for 80% of the type budget:", int((cum < 0.8).sum()) + 1, "of", len(cum))

# %% [markdown]
# **Observation 4.** The 138 programme-marker genes (46 % of the HVG panel)
# hold all of the identity budget (125 % of the total; the other 162 genes
# sum to −25 %, which is the smoothing penalty of the table estimator on
# genes with no type signal). 32 genes of 300 give 80 % of it. Every gene,
# marker or not, still carries depth and batch information.
#
# **Implication.** Two levers follow. (a) More information per marker token:
# pool counts (module tokens, RQ3). (b) Remove the nuisance channel
# (equalize depth by thinning, RQ3).

# %% [markdown]
# ## 4. Real data: PBMC3k
#
# One donor, one run: the factors are depth and cell type (no batch).

# %%
for name in ["real:binned"]:
    if name in B.index:
        r = B.loc[name]
        print(name, "| CE(gene) %.3f | budget %.4f nats = %.2f%% | shares %s | median depth %.0f"
              % (r["ce"]["gene_only"], r["reducible"], 100 * r["context_ratio"],
                 {k: round(v, 2) for k, v in r["share"].items()}, r["median_depth"]))
        print("CE by factor set:", {k: round(v, 4) for k, v in r["ce"].items()})

# %% [markdown]
# **Observation 5 (RQ1, real).** PBMC3k: CE(gene) 2.24 nats; biological
# budget 0.27 nats = **12.1 %**; depth 42 %, type 58 %. Identity is worth
# ~0.16 nats ≈ 7 % of the loss. That is about four times the simulator's
# value.
#
# **A falsified prediction.** Notebook 00 predicted a smaller budget on real
# data because real per-gene counts are noisier. The opposite happened. The
# PBMC types (T, B, NK, monocytes, megakaryocytes) differ far more than the
# simulator's types; that outweighs the extra noise. The simulator default
# under-represents identity strength relative to blood.

# %% [markdown]
# ## Summary
#
# - **H1 supported, with a nuance.** The cell explains 5.7–6.6 % of the
#   per-gene loss on simulated data and 12 % on PBMC3k. Identity gets 27–40 %
#   (sim) and 58 % (real) of that. Identity is therefore worth roughly
#   2 % (sim) to 7 % (real) of the pretext loss.
# - **Depth is the single largest factor on simulated data** and 42 % on
#   PBMC3k, although depth is a pure technical variable.
# - The identity budget sits in a few marker genes.
# - **Caveat that changed the study.** This budget assumes the model only
#   has access to (gene, depth, batch, type). The trained model reaches a
#   LOWER loss than this oracle (notebook 02). It uses another channel:
#   the histogram of the cell's visible bins. Notebook 02 measures it.
#
# **Next.** Notebook 02: vary the data, add the histogram oracle, and test
# whether the identity budget predicts the pretraining gain.
