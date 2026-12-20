# %% [markdown]
# # 02 — RQ2: does a multimodal pretext task improve the embedding?
#
# Six arms (README §5), backbone `std2` (2 layers, d = 64), 2 seeds, on the
# calibrated simulator (3,000 cells, 12 donors) and on real ECCITE-seq (461
# cells, 4 samples). Scores on **validation** groups:
#
# - probe macro-F1 of the frozen embedding, pretrained and the same
#   architecture untrained; **gain** = difference;
# - real data: probes against the joint, RNA-only and protein-only labels;
# - masked-token CE per modality; RNA and ADT depth R².
#
# **H2.** Protein-masking arms (B–E) have a positive gain; RNA-only (A) is
# negative as in E01; per-cell protein bins (F) lower the gain.

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import nbutils as nb
from mmlib.runlib import read_jsonl, ARMS
nb.set_style(); pd.set_option("display.width", 200); pd.set_option("display.max_columns", 30)

W = read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["data", "arm", "backbone", "seed"], keep="last")
BL = read_jsonl(EXP / "results" / "baselines.jsonl").drop_duplicates(["data", "seed"], keep="last")
R2 = W[(W["backbone"] == "std2") & W["arm"].str[0].isin(list("ABCDEFGH"))]
agg = {"seeds": ("seed", "size"), "pre_f1": ("pre_probe_f1", "mean"), "untrained_f1": ("untrained_probe_f1", "mean"),
       "gain": ("gain", "mean"), "gain_min": ("gain", "min"), "gain_max": ("gain", "max"),
       "pre_depth_r2": ("pre_depth_r2", "mean"), "untr_depth_r2": ("untrained_depth_r2", "mean"),
       "pre_adt_depth_r2": ("pre_adt_depth_r2", "mean"), "untr_adt_depth_r2": ("untrained_adt_depth_r2", "mean"),
       "ce_rna": ("val_ce_rna", "mean"), "ce_adt": ("val_ce_adt", "mean")}
T = R2.groupby(["data", "arm"]).agg(**agg)
T.round(3)

# %%
def bl_row(data):
    b = BL[BL["data"] == data]
    return {k: np.mean([r["probe_f1"] for r in b[k]]) for k in ("pca_rna", "pca_adt", "pca_joint")}
BLT = pd.DataFrame({d: bl_row(d) for d in ("sim", "real")}).T
BLT.round(3)

# %%
arms = [a for a in ARMS if a[0] in "ABCDEFGH"]   # I/J (all-protein masking) are in notebook 03b
short = {a: a.split("_", 1)[0] + ": " + a.split("_", 1)[1].replace("_", " ") for a in arms}
fig, ax = plt.subplots(1, 2, figsize=(13, 4.2), sharey=True)
for j, data in enumerate(["sim", "real"]):
    sub = T.loc[data].reindex(arms)
    xx = np.arange(len(arms))
    ax[j].scatter(xx - 0.12, sub["untrained_f1"], color=nb.NEUTRAL, s=46, label="untrained", zorder=3)
    ax[j].scatter(xx + 0.12, sub["pre_f1"], color=nb.BLUE, s=46, marker="D", label="pretrained", zorder=3)
    for xi, (u, p_) in enumerate(zip(sub["untrained_f1"], sub["pre_f1"])):
        ax[j].plot([xi - 0.12, xi + 0.12], [u, p_], color=nb.MUTED, lw=1)
    for k, (bl, ls) in enumerate([("pca_rna", ":"), ("pca_adt", "--"), ("pca_joint", "-")]):
        ax[j].axhline(BLT.loc[data, bl], color=nb.ORANGE, lw=1.3, ls=ls, label=bl.replace("_", " ").upper().replace("PCA ", "PCA "))
    ax[j].set_xticks(xx); ax[j].set_xticklabels([short[a] for a in arms], rotation=25, ha="right", fontsize=8)
    ax[j].set_title(f"{data}: probe F1 (validation, mean of seeds)"); ax[j].set_ylim(0, 1)
ax[0].set_ylabel("linear-probe macro F1"); ax[0].legend(fontsize=7, loc="lower left", ncol=2)
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_probe_by_arm.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 1 (absolute levels).** On simulated data the transformer
# embeddings reach probe F1 0.28–0.53 for arms A–G and 0.76 for H, against
# PCA of RNA 0.80, of protein 0.96, joint 0.95. On real data the arms reach
# 0.35–0.75 against joint PCA 0.89. **No pretrained model reaches the
# matching PCA baseline.** The protein-only arm without binding (E) is the
# clearest failure (sim 0.36, real 0.35, while protein PCA is 0.96 / 0.85):
# the binding problem (LAB_NOTEBOOK 05:50). With binding (H) the untrained
# model already reaches 0.89 (sim) — pretraining then lowers it.

# %%
fig, ax = plt.subplots(figsize=(8.5, 3.8))
x = np.arange(len(arms)); w = 0.38
for j, (data, col) in enumerate([("sim", nb.BLUE), ("real", nb.ORANGE)]):
    sub = T.loc[data].reindex(arms)
    ax.bar(x + (j - 0.5) * (w + 0.02), sub["gain"], width=w, color=col, label=data)
    ax.errorbar(x + (j - 0.5) * (w + 0.02), sub["gain"], yerr=[sub["gain"] - sub["gain_min"], sub["gain_max"] - sub["gain"]],
                fmt="none", ecolor=nb.INK, lw=1)
ax.axhline(0, color=nb.MUTED, lw=0.8)
ax.set_xticks(x); ax.set_xticklabels([short[a] for a in arms], rotation=25, ha="right", fontsize=8)
ax.set_ylabel("pretrained − untrained probe F1"); ax.set_title("Pretraining gain by objective (bars: mean, lines: seed range)")
ax.legend()
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_gain_by_arm.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 2 (gains).** Mean gains (2 seeds; range in brackets in the
# table): A −0.09 sim / −0.10 real — E01's result reproduced on the RNA of a
# real multimodal dataset. B −0.06 / −0.02. C −0.04 / −0.07. **D +0.00 /
# +0.02** (the only arm ≥ 0 on both). E −0.04 / +0.03. **F −0.12 / −0.13**
# (worst of the protein arms, as predicted from its 0.33–0.63-nat
# shortcut). G +0.01 / −0.07. **H −0.13 / −0.20** (largest loss, from the
# highest starting point).
#
# **H2 is not supported.** No protein arm has a robust positive gain; the
# few positive means are within seed range. The F prediction holds.
#
# **Inference.** Adding a high-signal modality to the *input* and to the
# *target* does not by itself make masked-value pretraining improve the
# pooled embedding. The oracle (notebook 01) says the protein target is 2×
# richer and less shortcut-prone; the embedding does not reflect that.

# %% [markdown]
# ## Real data: does the answer depend on which labels are "truth"?

# %%
RL = R2[R2["data"] == "real"]
cols = {"joint": "probe_f1", "RNA-only": "probe_f1_label_rna", "protein-only": "probe_f1_label_adt"}
rows = []
for arm in arms:
    s = RL[RL["arm"] == arm]
    if not len(s):
        continue
    r = {"arm": arm}
    for nm, c in cols.items():
        r[f"pre {nm}"] = s[f"pre_{c}"].mean()
        r[f"gain {nm}"] = (s[f"pre_{c}"] - s[f"untrained_{c}"]).mean()
    rows.append(r)
LT = pd.DataFrame(rows).set_index("arm")
blr = BL[BL["data"] == "real"]
for bl in ("pca_rna", "pca_adt", "pca_joint"):
    LT.loc[bl.upper()] = {f"pre {nm}": np.mean([x[c] for x in blr[bl]]) for nm, c in cols.items()}
LT.round(3)

# %% [markdown]
# **Observation 3 (label sets, real).** The ranking of the baselines flips
# with the label set: RNA PCA is best on RNA-derived labels (0.81 vs 0.62
# for protein PCA), protein PCA is best on protein-derived labels (0.90 vs
# 0.81). Arm D is the only arm with a gain on all three label sets (+0.02
# joint, +0.04 RNA, +0.10 protein). Arm A loses on joint and RNA labels.
# Conclusions about which *modality* is "better" depend on how the labels
# were made; conclusions about *gain vs untrained* are the same in sign
# across label sets for every arm except B and E (small values).

# %% [markdown]
# ## Training dynamics (seed 0)

# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for j, data in enumerate(["sim", "real"]):
    for i, arm in enumerate(arms):
        w_ = R2[(R2["data"] == data) & (R2["arm"] == arm) & (R2["seed"] == 0)]
        if not len(w_) or not w_["curve"].iloc[0]:
            continue
        c = pd.DataFrame(w_["curve"].iloc[0]); u = float(w_["untrained_probe_f1"].iloc[0])
        ax[j].plot(c["epoch"] + 1, c["probe_f1"] - u, marker="o", ms=4, lw=1.5, color=nb.SERIES[i], label=short[arm])
    ax[j].axhline(0, color=nb.MUTED, lw=0.8, ls="--")
    ax[j].set_xlabel("epoch"); ax[j].set_ylabel("probe F1 − untrained"); ax[j].set_title(f"{data}: identity during training")
ax[0].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_dynamics.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 4 (dynamics).** Several protein arms gain identity early
# (sim: C +0.07 at epoch 4, H +0.07 at epoch 2, G +0.07 at epoch 6; real: H
# +0.05 and C +0.04 in the first 14–28 epochs) and lose it later while the
# loss keeps falling. This is E01's pattern: early training picks up some
# identity; later training spends the capacity on what lowers the loss.
# Early stopping on the *loss* would not catch this (the loss is still
# improving).
#
# ## Summary
#
# - The RNA-only result of E01 (negative gain) holds on real multimodal data.
# - Protein arms are better than RNA-only on average, but no arm has a robust
#   positive gain; H2 is not supported. Per-cell protein bins are worst.
# - Fixed-panel tokens need binding to reach the pooled embedding; with
#   binding the *untrained* model is strong (0.89 sim), and pretraining makes
#   it worse.
# - Identity peaks early in training, then falls.
#
# **Added after notebook 03b:** these are 10-epoch (~140-step) results. With
# 40 epochs, arm C gains +0.14 / +0.11 and RNA-only +0.03 (simulated). The
# 10-epoch numbers describe an under-trained regime.
#
# **Next.** Notebook 03 (does architecture — looping — change this?) and
# notebook 04 (test groups; readout of the imputed protein profile).
