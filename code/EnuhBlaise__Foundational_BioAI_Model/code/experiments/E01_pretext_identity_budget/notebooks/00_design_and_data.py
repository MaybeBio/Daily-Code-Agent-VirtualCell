# %% [markdown]
# # 00 — Research design and data
#
# **Experiment E01: the pretext budget.** Full design: `../README.md`.
#
# **Question.** Masked-value pretraining in this repository did not improve the
# cell embedding (Notebooks 06–09). Is the reason the training signal itself?
# A masked gene's value is mostly count-sampling noise. Only a small part of
# the loss can depend on the cell, and identity must share that part with
# depth and batch.
#
# **This notebook** generates the data for the study with the repo's
# simulator (`src/data/synthetic`) and loads the real PBMC3k counts. It
# checks that the regimes differ in the way the design needs, and that the
# simulator's count statistics are close to real 10x data. It also shows the
# mechanism by which depth enters the masked-value target.

# %%
import sys
import warnings
from pathlib import Path

EXP = Path.cwd().parent
ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")

import numpy as np
import pandas as pd
import scipy.sparse as sp
import matplotlib.pyplot as plt
import anndata as ad
import nbutils as nb
from lib import runlib as rl
from lib.regimes import BASE, REGIMES, DM_KW
from src.data.synthetic import make_synthetic

nb.set_style()
pd.set_option("display.width", 160)

# %% [markdown]
# ## 1. Generate every regime with the repo simulator
#
# Each regime moves one axis away from the default. Seed 0 is the data the
# budget is measured on; the sweep also uses seed 1.

# %%
def stats(X, label):
    X = sp.csr_matrix(X)
    lib = np.asarray(X.sum(1)).ravel()
    nz = X.data
    det = np.diff(X.indptr)
    return {"data": label, "cells": X.shape[0], "genes": X.shape[1],
            "sparsity_%": 100 * (1 - X.nnz / np.prod(X.shape)),
            "median_depth": np.median(lib), "depth_log_sd": np.log(lib).std(),
            "median_detected": np.median(det),
            "frac_nonzero_eq_1": (nz == 1).mean()}

adatas = {r: make_synthetic(**{**BASE, **ov, "seed": 0}) for r, ov in REGIMES.items()}
pbmc = ad.read_h5ad(EXP / "data" / "pbmc3k_counts.h5ad")
tab = pd.DataFrame([stats(a.X, r) for r, a in adatas.items()] + [stats(pbmc.X, "PBMC3k (real)")])
tab.round(3)

# %% [markdown]
# **Observation 1.** The regimes move the intended axes. `depth_log_sd` is
# 0.58 by default, 0.19 with no depth variation and 0.97 when the spread is
# doubled. The 0.19 that remains comes mostly from doublets (a second peak
# at ~2x depth, visible in the chart below) plus ambient RNA and NB noise.
# `shallow` and `deep` change the median depth from ~5,000 to ~1,500 and
# ~20,000 UMIs.
#
# **Observation 2 (unexpected).** PBMC3k (real) has median depth 2,213 and
# `depth_log_sd` 0.41, inside the simulated range. But 70 % of its non-zero
# entries are exactly 1. In every simulated regime this is 20-29 %. At equal
# depth, real cells have far more singleton counts.
#
# **Why.** The simulator spreads its UMIs over 1,000 genes. PBMC3k spreads a
# similar number over 13,714 genes, so the typical detected gene has a much
# lower count. Per token, real data carries more sampling noise than the
# simulator.
#
# **Implication.** The simulator is *optimistic* for the pretext task: its
# per-gene counts are larger, so its targets are less noisy. If the
# cell-dependent part of the loss is small on simulated data, we expect it
# to be smaller on real data. Notebook 01 tests this on PBMC3k directly.
# This is also a realism gap in the simulator worth recording (see
# LAB_NOTEBOOK): `n_genes=1000` is too small a transcriptome for realistic
# per-gene counts at 10x depth.

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
show = ["default", "no_depth_var", "high_depth_var", "shallow", "deep"]
bins = np.linspace(2.5, 5.2, 50)
for i, r in enumerate(show):
    lib = np.asarray(adatas[r].X.sum(1)).ravel()
    ax[0].hist(np.log10(lib), bins=bins, histtype="step", lw=1.8, color=nb.SERIES[i], label=r)
lib = np.asarray(pbmc.X.sum(1)).ravel()
ax[0].hist(np.log10(lib), bins=bins, histtype="step", lw=2.2, color=nb.INK, ls="--", label="PBMC3k (real)")
ax[0].set_xlabel("log10 UMIs per cell"); ax[0].set_ylabel("cells")
ax[0].set_title("Depth distribution per regime")
ax[0].legend(fontsize=8)

for i, r in enumerate(show):
    X = sp.csr_matrix(adatas[r].X); lib = np.asarray(X.sum(1)).ravel()
    f1 = np.array([(X.data[X.indptr[c]:X.indptr[c + 1]] == 1).mean() for c in range(X.shape[0])])
    ax[1].scatter(np.log10(lib), f1, s=3, alpha=0.25, color=nb.SERIES[i])
X = sp.csr_matrix(pbmc.X); lib = np.asarray(X.sum(1)).ravel()
f1 = np.array([(X.data[X.indptr[c]:X.indptr[c + 1]] == 1).mean() for c in range(X.shape[0])])
ax[1].scatter(np.log10(lib), f1, s=3, alpha=0.35, color=nb.INK, label="PBMC3k (real)")
ax[1].set_xlabel("log10 UMIs per cell"); ax[1].set_ylabel("fraction of detected genes with count = 1")
ax[1].set_title("Ties: shallow cells are mostly 1s")
ax[1].legend(fontsize=8, markerscale=4)
plt.tight_layout(); fig.savefig(EXP / "figures" / "00_depth_and_ties.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3.** Inside each dataset the fraction of singleton counts
# falls with depth. The simulated regimes lie on one curve (colors as in the
# left panel). PBMC3k lies on a separate, much higher curve (Observation 2).
#
# **Why this matters for the pretext task.** The binned tokenizer gives each
# detected gene a *within-cell* quantile bin. Tied values share one bin.
# In a shallow cell most detected genes tie at count 1, so most tokens fall
# into one low bin. In a deep cell the same genes spread over many bins. The
# target distribution of a masked token therefore depends on depth, for every
# gene, whatever the cell type. That is a channel through which the loss
# rewards a model for knowing depth.

# %% [markdown]
# ## 2. The depth channel, measured on tokens
#
# Tokenize the default regime with the study's settings (21 bins, up to 256
# tokens) and count, per cell, the tokens and the share of tokens in the
# single most common bin.

# %%
dm = rl.make_dm("default", seed=0)
ds = dm.datasets["train"].unmasked()
rows = []
for i in range(len(ds)):
    it = ds[i]
    b = it["target_bins"]
    rows.append({"library_size": float(ds.obs.iloc[i]["library_size"]), "tokens": b.size,
                 "top_bin_share": np.bincount(b).max() / b.size, "distinct_bins": np.unique(b).size,
                 "cell_type": ds.obs.iloc[i]["cell_type"]})
tok = pd.DataFrame(rows)
print({k: v.size for k, v in dm.splits.items()}, "| vocabulary", dm.vocab_size, "| value classes", dm.n_value_bins)
tok[["library_size", "tokens", "top_bin_share", "distinct_bins"]].corr(method="spearman").round(2)

# %%
fig, ax = plt.subplots(1, 2, figsize=(11, 3.6))
ld = np.log10(tok["library_size"])
ax[0].scatter(ld, tok["tokens"], s=5, alpha=0.4, color=nb.BLUE)
ax[0].set_xlabel("log10 UMIs (HVG panel)"); ax[0].set_ylabel("tokens per cell")
ax[0].set_title("Sequence length reveals depth")
ax[1].scatter(ld, tok["top_bin_share"], s=5, alpha=0.4, color=nb.ORANGE)
ax[1].set_xlabel("log10 UMIs (HVG panel)"); ax[1].set_ylabel("share of tokens in the commonest bin")
ax[1].set_title("Bin occupancy depends on depth")
plt.tight_layout(); fig.savefig(EXP / "figures" / "00_depth_channel.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 4.** With up to 256 tokens, every detected HVG is a token,
# so the sequence length tells the model the depth (Spearman ρ = 0.79 between
# UMIs and tokens). The share of tokens in the commonest bin falls with depth
# (ρ = −0.56), and the number of distinct bins used rises (ρ = +0.67).
#
# **Implication for RQ1.** Depth is visible to the model and it predicts the
# target. The question is how much loss it explains compared with cell type.
# Notebook 01 measures that directly.
#
# **Design note.** Earlier notebooks capped cells at 64 tokens, which hides
# sequence length (every cell had exactly 64). This study uses 256, which
# keeps every detected HVG, as scGPT-style models do with their gene budget.
# The depth channel through ties exists in both settings.
#
# **Next.** Notebook 01: estimate the budget and its decomposition.
