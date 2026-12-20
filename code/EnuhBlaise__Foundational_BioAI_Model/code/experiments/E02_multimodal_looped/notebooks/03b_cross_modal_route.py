# %% [markdown]
# # 03b — Follow-up: force the cross-modal route
#
# **Why this notebook exists.** Notebook 04 found that after training with
# 25 % of proteins masked, the protein profile the model imputes from RNA
# alone is *worse* than before training. The model predicts a masked protein
# from the other proteins. The oracle (notebook 01) says the cell's RNA
# explains 62–67 % of the protein budget, but the model does not use that
# route.
#
# **Test.** Mask ALL 49 proteins in every cell during training. The only
# information about the proteins is then the RNA. Two arms (std2, 2 seeds,
# both datasets):
#
# | arm | RNA input | target |
# |---|---|---|
# | I_rnapres_to_all_adt | presence only (no RNA values) | all protein bins |
# | J_rnavals_to_all_adt | per-cell bins | all protein bins |
#
# Compared with the partial-masking arms C (presence, 25 % of proteins) and
# D (presence, 25 % proteins + RNA).
#
# **Pre-registered prediction (LAB_NOTEBOOK 08:12):** I and J have a
# positive gain and a readout above untrained, on both datasets.

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import nbutils as nb
from mmlib.runlib import read_jsonl
nb.set_style(); pd.set_option("display.width", 200); pd.set_option("display.max_columns", 30)

W = read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["data", "arm", "backbone", "seed"], keep="last")
BL = read_jsonl(EXP / "results" / "baselines.jsonl").drop_duplicates(["data", "seed"], keep="last")
B = read_jsonl(EXP / "results" / "budget.jsonl").drop_duplicates("name", keep="last").set_index("name")
ARMS = ["C_rnapres_maskadt", "D_rnapres_maskboth", "I_rnapres_to_all_adt", "J_rnavals_to_all_adt"]
S = W[(W["backbone"] == "std2") & W["arm"].isin(ARMS)]
cols = {"pre_f1": ("pre_probe_f1", "mean"), "untrained_f1": ("untrained_probe_f1", "mean"),
        "gain": ("gain", "mean"), "gain_min": ("gain", "min"), "gain_max": ("gain", "max"),
        "ce_adt": ("val_ce_adt", "mean"), "acc_adt": ("val_acc_adt", "mean"),
        "pre_depth_r2": ("pre_depth_r2", "mean"), "untr_depth_r2": ("untrained_depth_r2", "mean"), "n": ("seed", "size")}
if "readout_probe_f1" in S:
    cols.update({"readout_f1": ("readout_probe_f1", "mean"), "readout_untrained_f1": ("readout_untrained_probe_f1", "mean")})
T = S.groupby(["data", "arm"]).agg(**cols)
T.round(3)

# %%
pca = {d: {k: np.mean([r["probe_f1"] for r in BL[BL["data"] == d][k]]) for k in ("pca_rna", "pca_adt", "pca_joint")}
       for d in ("sim", "real")}
fig, ax = plt.subplots(1, 2, figsize=(12.5, 4), sharey=True)
for j, d in enumerate(["sim", "real"]):
    sub = T.loc[d].reindex(ARMS)
    x = np.arange(len(ARMS))
    ax[j].scatter(x - 0.15, sub["untrained_f1"], color=nb.NEUTRAL, s=45, label="embedding, untrained", zorder=3)
    ax[j].scatter(x - 0.05, sub["pre_f1"], color=nb.BLUE, s=45, marker="D", label="embedding, pretrained", zorder=3)
    if "readout_f1" in sub:
        ax[j].scatter(x + 0.05, sub["readout_untrained_f1"], color=nb.NEUTRAL, s=45, marker="s", label="imputed protein, untrained", zorder=3)
        ax[j].scatter(x + 0.15, sub["readout_f1"], color=nb.AQUA, s=55, marker="s", label="imputed protein, pretrained", zorder=3)
    ax[j].axhline(pca[d]["pca_adt"], color=nb.ORANGE, ls="--", lw=1.4, label="protein PCA (measured)")
    ax[j].axhline(pca[d]["pca_rna"], color=nb.ORANGE, ls=":", lw=1.4, label="RNA PCA")
    ax[j].set_xticks(x); ax[j].set_xticklabels([a.split("_")[0] + ": " + " ".join(a.split("_")[1:]) for a in ARMS], fontsize=8, rotation=12)
    ax[j].set_title(f"{d}: validation probe F1"); ax[j].set_ylim(0, 1)
ax[0].set_ylabel("macro F1"); ax[0].legend(fontsize=7, loc="lower left")
plt.tight_layout(); fig.savefig(EXP / "figures" / "03b_cross_modal_route.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 1 (10 epochs).** Simulated: I has a positive gain in both
# seeds (+0.065, +0.014; mean +0.04, the best of the 10-epoch arms); J (RNA
# values visible) is ≈ 0. Real: I −0.02, J −0.06. The readout of the imputed
# protein profile stays below untrained in every run (sim I 0.14 vs 0.33).
# The pre-registered prediction is only partly supported (sim I).

# %% [markdown]
# ## Ladder: masked-protein loss vs the oracle's RNA → protein level
#
# For arms I and J every protein token is masked, so the validation CE at
# masked positions is the CE over all protein tokens. Oracle levels from
# notebook 01 (all protein tokens, held-out cells): CE(protein id),
# CE(id + 10 RNA PCs), CE(id + 10 RNA PCs + depth + batch + type).

# %%
rows = []
for d in ("sim", "real"):
    a = B.loc[f"{d}:per_protein"]["adt"]
    r = {"data": d, "oracle: protein id only": a["ce_gene"], "oracle: + RNA PCs": a["ce_cross"],
         "oracle: + RNA PCs + factors": a["ce_cross_plus_factors"]}
    for arm in ("I_rnapres_to_all_adt", "J_rnavals_to_all_adt"):
        if (d, arm) in T.index:
            r[f"model {arm.split('_')[0]}"] = T.loc[(d, arm), "ce_adt"]
    rows.append(r)
pd.DataFrame(rows).set_index("data").round(3)

# %% [markdown]
# **Observation 2 (ladder).** With every protein masked, the models' CE over
# protein tokens is 2.386 (sim) and 2.180 (real): **no better than an oracle
# that knows only each protein's marginal distribution** (2.338 / 2.177), and
# far from what 10 RNA PCs allow (2.146 / 2.069). In 10 epochs (~140
# steps) the transformer has not learned the RNA → protein map that a small
# MLP on RNA PCs learns easily. Two explanations: too little optimization, or
# a model that cannot read the cell state from RNA tokens. The next section
# separates them.

# %% [markdown]
# ## Is it the training budget? 40 epochs (simulated)
#
# After the 10-epoch result, arm I was trained for 40 epochs (seeds 0, 1)
# and, as a length control, arm C (25 % of proteins masked) for 40 epochs.
# C improved more than I (falsifying the control prediction), so the RNA-only
# arm A was also run for 40 epochs: does longer training help everything?

# %%
LG = W[(W["data"] == "sim") & W["arm"].isin(["I_rnapres_to_all_adt", "C_rnapres_maskadt", "A_rna_only"]) &
       W["backbone"].isin(["std2", "std2@40ep"])].copy()
show = ["arm", "backbone", "seed", "pre_probe_f1", "untrained_probe_f1", "gain", "val_ce_adt",
        "readout_probe_f1", "readout_untrained_probe_f1", "pre_depth_r2", "pre_adt_depth_r2"]
LG[[c for c in show if c in LG]].sort_values(["arm", "backbone", "seed"]).round(3)

# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
for k, ((arm, bk, seed), g) in enumerate(LG.groupby(["arm", "backbone", "seed"])):
    r = g.iloc[0]
    if not r["curve"]:
        continue
    c = pd.DataFrame(r["curve"])
    lab = f"{arm.split('_')[0]} · {bk} · seed {seed}"
    col = {"I": nb.BLUE, "C": nb.ORANGE, "A": nb.INK}[arm[0]]
    ls = "-" if "40" in bk else ":"
    ax[0].plot(c["epoch"] + 1, c["probe_f1"] - r["untrained_probe_f1"], marker="o", color=col, ls=ls, label=lab)
    ax[1].plot(np.arange(1, len(r["val_loss_curve"]) + 1), r["val_loss_curve"], color=col, ls=ls, label=lab)
ax[0].axhline(0, color=nb.MUTED, lw=0.8, ls="--")
ax[0].set_xlabel("epoch"); ax[0].set_ylabel("probe F1 − untrained"); ax[0].set_title("Identity during longer training")
ax[1].set_xlabel("epoch"); ax[1].set_ylabel("validation masked-token CE"); ax[1].set_title("Pretext loss")
ax[1].set_ylim(1.95, 2.6); ax[1].set_title("Pretext loss (targets differ by arm: compare within an arm)"); ax[0].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "03b_long_training.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3 (40 epochs).**
#
# | arm (sim) | 10 epochs: gain (seeds) | 40 epochs: gain (seeds) | 40 ep masked-protein CE |
# |---|---|---|---|
# | A RNA only | −0.05, −0.13 | +0.03 (seed 0) | – |
# | C 25 % proteins masked | −0.01, −0.08 | **+0.14, +0.11** | 2.19 |
# | I all proteins masked | +0.07, +0.01 | +0.11, +0.03 | 2.27, 2.33 |
#
# 1. **Training length was the binding constraint for the protein arms.**
#    At 40 epochs both protein-masking arms gain identity; C gains the most
#    (+0.12 mean, both seeds), with the probe rising steadily with training
#    (0.40 → 0.52, seed 0) while the loss falls.
# 2. **Longer training also helps RNA-only, but 4× less** (+0.03). Its
#    curve dips below zero until epoch ~20, then recovers: E01's "identity
#    falls during training" was also, in part, a short-schedule effect. The
#    protein target is what makes the extra training useful.
# 3. **Forcing the cross-modal route (I) is not better than C.** My
#    hypothesis from the readout (the model must be forced through RNA) was
#    wrong: the 10-epoch readout collapse described an early stage of
#    training. With enough steps the partial-masking objective works better.
# 4. Even the best run (C, 0.585) remains far below RNA PCA (0.80) and
#    protein PCA (0.96).
#
# ## Summary
#
# - The readout finding was real at 10 epochs but transient.
# - The 10-epoch comparisons in notebooks 02–03 describe an under-trained
#   regime. At 40 epochs, a protein-masking objective gives the largest
#   pretraining gain seen in E01 + E02 (+0.11 to +0.14, two seeds).
# - The constraint moves from *the signal* (RNA: small budget + shortcut) to
#   *optimization* (protein: a learnable signal that needs more steps).
