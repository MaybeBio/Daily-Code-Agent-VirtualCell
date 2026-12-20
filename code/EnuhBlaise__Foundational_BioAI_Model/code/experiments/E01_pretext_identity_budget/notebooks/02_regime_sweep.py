# %% [markdown]
# # 02 — RQ2: Does the identity budget predict what pretraining learns?
#
# Nine data regimes from the repo simulator (`lib/regimes.py`), each moving
# one axis from the default. Per regime:
#
# - the biological budget and its Shapley split (MLP oracle, notebook 01),
# - the within-cell histogram shortcut (oracle at masked positions; found in
#   the lab notebook at 01:25 — the model beat the biological oracle),
# - a model pretrained for 10 epochs and the same model untrained, 2 seeds,
#   probe F1 on **validation** donors, with PCA beside them.
#
# **H2.** The pretraining gain (pretrained − untrained probe F1) rises with
# the identity budget (Spearman ρ > 0.6).

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
from scipy.stats import spearmanr
import nbutils as nb
from lib import runlib as rl
from lib.regimes import REGIMES
nb.set_style(); pd.set_option("display.width", 170)

B = rl.read_jsonl(EXP / "results" / "budget.jsonl").drop_duplicates("name", keep="last").set_index("name")
S = rl.read_jsonl(EXP / "results" / "shortcut.jsonl").drop_duplicates("name", keep="last").set_index("name")
W = rl.read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["name", "seed"], keep="last")
reg = [f"regime:{r}" for r in REGIMES]

rows = []
for n in reg:
    if n not in B.index:
        continue
    b = B.loc[n]; w = W[W["name"] == n]
    rows.append({"regime": n.split(":")[1], "budget_nats": b["reducible"], "context_ratio": b["context_ratio"],
                 "depth_nats": b["shapley"]["depth"], "batch_nats": b["shapley"]["batch"],
                 "type_nats": b["shapley"]["type"], "type_share": b["share"]["type"],
                 "seeds": len(w), "pre_f1": w["pre_probe_f1"].mean(), "untrained_f1": w["untrained_probe_f1"].mean(),
                 "pca_f1": w["pca_probe_f1"].mean(), "gain": w["gain"].mean(),
                 "gain_min": w["gain"].min(), "gain_max": w["gain"].max(),
                 "pre_depth_r2": w["pre_depth_r2"].mean(), "untrained_depth_r2": w["untrained_depth_r2"].mean(),
                 "val_loss": w["val_loss_final"].mean()})
T = pd.DataFrame(rows).set_index("regime")
T.round(3)

# %% [markdown]
# ## 1. How the budget moves with the data

# %%
fig, ax = plt.subplots(figsize=(11, 3.8))
x = np.arange(len(T)); w = 0.26
for i, (c, col) in enumerate([("depth_nats", nb.BLUE), ("batch_nats", nb.ORANGE), ("type_nats", nb.AQUA)]):
    ax.bar(x + (i - 1) * (w + 0.02), T[c], width=w, color=col, label=c.replace("_nats", ""))
ax.axhline(0, color=nb.MUTED, lw=0.8)
ax.set_xticks(x); ax.set_xticklabels(T.index, rotation=20, fontsize=8.5)
ax.set_ylabel("Shapley share of budget (nats / token)")
ax.set_title("Who gets the biological budget, per regime"); ax.legend(ncol=3)
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_budget_by_regime.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 1.** The decomposition responds to the data as designed.
# Removing depth variation drops the depth share to ~0.01 nats
# (`no_depth_var`, `ideal`); doubling it makes depth 0.14 nats, 68 % of the
# budget. Removing batch drops batch to ~0. Strong programmes double the
# type share (0.09 nats); `ideal` gives type 85 % of the budget. The total
# biological budget stays small in every regime: 0.11–0.20 nats, 4.6–8.2 %
# of CE(gene). **No data regime moves the cell-dependent part of the loss
# above ~8 %.** H1 holds across all nine regimes.

# %% [markdown]
# ## 2. Does the identity budget predict the pretraining gain?

# %%
fig, ax = plt.subplots(1, 2, figsize=(11.5, 4))
for i, r in enumerate(T.index):
    ax[0].errorbar(T.loc[r, "type_nats"], T.loc[r, "gain"],
                   yerr=[[T.loc[r, "gain"] - T.loc[r, "gain_min"]], [T.loc[r, "gain_max"] - T.loc[r, "gain"]]],
                   fmt="o", color=nb.BLUE, ms=6, capsize=0, lw=1)
    ax[0].annotate(r, (T.loc[r, "type_nats"], T.loc[r, "gain"]), fontsize=8, xytext=(4, 3), textcoords="offset points")
ax[0].axhline(0, color=nb.MUTED, lw=0.8, ls="--")
rho, pv = spearmanr(T["type_nats"], T["gain"])
ax[0].set_xlabel("identity budget (Shapley, nats / token)"); ax[0].set_ylabel("pretrained − untrained probe F1")
ax[0].set_title(f"Gain vs identity budget (ρ = {rho:.2f}, p = {pv:.2f})")
for i, r in enumerate(T.index):
    ax[1].scatter(T.loc[r, "type_share"], T.loc[r, "gain"], color=nb.ORANGE, s=36)
    ax[1].annotate(r, (T.loc[r, "type_share"], T.loc[r, "gain"]), fontsize=8, xytext=(4, 3), textcoords="offset points")
rho2, pv2 = spearmanr(T["type_share"], T["gain"])
ax[1].axhline(0, color=nb.MUTED, lw=0.8, ls="--")
ax[1].set_xlabel("identity SHARE of the biological budget"); ax[1].set_title(f"Gain vs identity share (ρ = {rho2:.2f}, p = {pv2:.2f})")
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_gain_vs_budget.png", dpi=130); plt.show()
print(f"Spearman gain~type_nats rho={rho:.2f} p={pv:.3f}; gain~type_share rho={rho2:.2f} p={pv2:.3f}; n={len(T)}")

# %% [markdown]
# **Observation 2.** The pretraining gain is **negative in all nine regimes**
# (means −0.09 to −0.20; both seeds negative everywhere). Spearman ρ between
# gain and identity budget is −0.33 (p = 0.38, n = 9). **H2 is not
# supported.** The regime with the largest identity budget besides `ideal`
# (`strong_identity`) loses the most (−0.20), because its untrained network
# starts highest (0.68) and there is more to lose.
#
# **Post-hoc (exploratory) result.** Retention (pretrained / untrained)
# correlates with the identity budget: ρ = 0.63, p = 0.07. `ideal` keeps
# 89 % of the untrained identity information, `default` keeps 64 %. The
# identity budget seems to set how much identity *survives* training, not
# whether training *adds* any. This needs a pre-registered test with more
# regimes before it is a result.
#
# **Implication.** The budget alone does not decide the outcome. Something
# drives the embedding away from identity in every regime, even where
# identity owns 85 % of the biological budget. Section 3 shows what.

# %% [markdown]
# **Post-hoc check (not pre-registered).** The absolute gain is bounded by
# how much the untrained network already has. The ratio pretrained /
# untrained probe F1 ("retention") removes that floor effect. Is retention
# related to the identity information the model cannot get from the
# shortcut (section 3)? Exploratory only: 9 points, chosen after seeing data.

# %%
from scipy.stats import spearmanr as _sp
T["retention"] = T["pre_f1"] / T["untrained_f1"]
_tbs = {}
for n in reg:
    if n in S.index:
        _tbs[n.split(":")[1]] = S.loc[n, "hist+len+depth+batch"] - S.loc[n, "hist+len+depth+batch+type"]
T["type_beyond_shortcut"] = pd.Series(_tbs)
r1 = _sp(T["type_nats"], T["retention"]); r2 = _sp(T["type_beyond_shortcut"], T["retention"])
print(f"retention ~ type_nats: rho={r1[0]:.2f} p={r1[1]:.3f} | retention ~ type beyond shortcut: rho={r2[0]:.2f} p={r2[1]:.3f}")
T[["type_nats", "type_beyond_shortcut", "retention", "gain"]].sort_values("retention").round(3)

# %% [markdown]
# ## 3. The ladder: where does the trained model sit?
#
# All values are cross-entropy at the **same masked validation positions**
# the runner scores (`val/loss`). Oracles: gene only; gene + depth + batch +
# type (biology); gene + histogram of the visible bins (+ sequence length);
# both together.

# %%
L = []
for n in reg:
    if n in S.index:
        s = S.loc[n]; w = W[(W["name"] == n) & (W["seed"] == 0)]
        L.append({"regime": n.split(":")[1], "gene only": s["gene_only"], "biology oracle": s["depth+batch+type"],
                  "trained model": float(w["val_loss_final"].iloc[0]) if len(w) else np.nan,
                  "histogram oracle": s["hist+len"], "histogram + biology": s["hist+len+depth+batch+type"]})
LD = pd.DataFrame(L).set_index("regime")
LD["shortcut_nats"] = LD["gene only"] - LD["histogram oracle"]
LD["biology_nats"] = LD["gene only"] - LD["biology oracle"]
LD["type_beyond_shortcut"] = np.nan
for n in reg:
    if n in S.index:
        LD.loc[n.split(":")[1], "type_beyond_shortcut"] = S.loc[n, "hist+len+depth+batch"] - S.loc[n, "hist+len+depth+batch+type"]
LD.round(3)

# %%
fig, ax = plt.subplots(figsize=(9, 3.8))
cols = ["gene only", "biology oracle", "trained model", "histogram oracle", "histogram + biology"]
colors = [nb.NEUTRAL, nb.AQUA, nb.INK, nb.ORANGE, nb.BLUE]
for j, (c, col) in enumerate(zip(cols, colors)):
    ax.scatter(np.arange(len(LD)) + (j - 2) * 0.08, LD[c], color=col, s=42 if c == "trained model" else 30,
               marker="D" if c == "trained model" else "o", label=c, zorder=3)
ax.set_xticks(range(len(LD))); ax.set_xticklabels(LD.index, fontsize=9)
ax.set_ylabel("masked-position CE (nats)"); ax.set_title("The model goes below the biology oracle: it uses the histogram")
ax.legend(fontsize=8, ncol=3, loc="upper right")
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_ladder.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3.** In 8 of 9 regimes the trained model's loss is
# **below the biology oracle** and above the histogram oracle. The
# histogram oracle (only the gene and the bins of the cell's other, visible
# tokens) removes 0.15–0.41 nats: 1.1× to 3.7× the entire biological budget.
# Cell type adds only 0.005–0.071 nats beyond the histogram and technical
# factors. The exception is `deep`: with fewer ties the shortcut is
# smallest (0.145) and the model does not get below the biology oracle.
#
# **Mechanism.** Per-cell equal-frequency bins give every cell nearly the
# same bin histogram, by construction. Ties at low counts make that
# histogram depth-dependent, but still predictable from the visible tokens.
# Masked tokens must fill the bins that the visible tokens leave
# under-filled. This is a counting puzzle about the cell's own values. It
# is cheap to learn, it is worth more than all biology together, and it
# does not need cell identity. It is a shortcut in the sense of Geirhos et
# al. (2020).
#
# **Implication.** Measured by its loss, the model is "learning". Measured
# by its embedding, it is learning bookkeeping. The pretext loss is not a
# proxy for representation quality under per-cell binning.

# %% [markdown]
# ## 4. Training dynamics (seed 0)

# %%
fig, ax = plt.subplots(1, 2, figsize=(11.5, 3.8))
for i, n in enumerate(reg):
    w = W[(W["name"] == n) & (W["seed"] == 0)]
    if not len(w):
        continue
    c = pd.DataFrame(w["curve"].iloc[0])
    u = float(w["untrained_probe_f1"].iloc[0])
    col, ls = (nb.SERIES[i], "-") if i < 8 else (nb.INK, "--")   # 9th series: ink, dashed (no hue cycling)
    ax[0].plot(c["epoch"] + 1, c["probe_f1"] - u, marker="o", ms=4, lw=1.5, color=col, ls=ls, label=n.split(":")[1])
    ax[1].plot(c["epoch"] + 1, c["depth_r2"], marker="o", ms=4, lw=1.5, color=col, ls=ls)
ax[0].axhline(0, color=nb.MUTED, lw=0.8, ls="--")
ax[0].set_xlabel("epoch"); ax[0].set_ylabel("probe F1 minus untrained"); ax[0].set_title("Identity information falls during training")
ax[1].set_xlabel("epoch"); ax[1].set_ylabel("depth R² of embedding"); ax[1].set_title("Depth information stays high")
ax[0].legend(fontsize=7, ncol=2); ax[1].set_title("Depth information stays high (colors as left)")
plt.tight_layout(); fig.savefig(EXP / "figures" / "02_dynamics.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 4.** At epoch 2 the gain is near zero or slightly positive
# in several regimes (up to +0.015). It then falls steadily for the rest of
# training while val loss keeps falling. Depth R² of the embedding is above
# the untrained network in every regime (+0.04 to +0.13). Early training
# picks up some identity; later training trades it for what lowers the
# loss most.
#
# **Competing explanation (must be tested).** The fall may be generic:
# an untrained transformer over gene embeddings is a strong random-feature
# encoder of the detected gene set, and *any* masked-value training may
# overwrite it, shortcut or not. Test: close the shortcut and keep
# everything else. The presence-only stem (`lib/presence_stem.py`) sees
# which genes are detected but no bins, so the histogram is invisible. If
# the shortcut drives the fall, the presence-only model should lose less.
# Result in notebook 03.
#
# ## Summary
#
# - The biological budget is 4.6–8.2 % of the per-gene loss in every
#   regime; identity gets 14–85 % of that (H1 holds).
# - Pretraining lowered identity information in all nine regimes (H2 not
#   supported). The identity budget relates to *retention* (exploratory).
# - The trained model beats the biology oracle by exploiting a
#   within-cell histogram shortcut worth up to 3.7× the biological budget.
# - Next: interventions on the target (notebook 03) and the causal
#   presence-only control.
