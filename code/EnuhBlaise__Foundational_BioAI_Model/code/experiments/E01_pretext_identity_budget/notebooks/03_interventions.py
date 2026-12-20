# %% [markdown]
# # 03 — RQ3: Can a different pretext target give identity a larger budget?
#
# Three interventions, each a registered component (no change to `src/`):
#
# | arm | component | idea |
# |---|---|---|
# | `thin_q10` | source `thinned` (`lib/thinning.py`) | binomially thin every cell to the 10th-percentile depth: removes depth variation |
# | `module32` | tokenizer `module_binned` (`lib/module_tokenizer.py`) | 32 gene modules (k-means on train); tokens are module sums: less sampling noise per token |
# | `global` | tokenizer `global_binned` (`lib/global_tokenizer.py`) | bin edges fitted once on pooled train values: the cell's bin histogram is no longer fixed by construction |
# | `presence` | stem `presence` (`lib/presence_stem.py`) | causal control: the model sees which genes are detected, but no bins, so the histogram shortcut is closed; target unchanged |
#
# Each arm is measured on the default simulated regime and on real PBMC3k
# (one donor, random split). For each arm: the biological budget, the
# histogram shortcut, and the pretraining gain (2 seeds).
#
# **Hypotheses.** H3a: thinning does not raise the identity budget in nats.
# H3b: module tokens raise it, and the gain. H3c (added after notebook 02's
# anomaly): global bins remove the counting shortcut and so improve the gain.

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import nbutils as nb
from lib import runlib as rl
nb.set_style(); pd.set_option("display.width", 170)

B = rl.read_jsonl(EXP / "results" / "budget.jsonl").drop_duplicates("name", keep="last").set_index("name")
S = rl.read_jsonl(EXP / "results" / "shortcut.jsonl").drop_duplicates("name", keep="last").set_index("name")
W = rl.read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["name", "seed"], keep="last")

ARMS = {"simulated (default)": {"per-cell bins (repo default)": "regime:default", "thinned": "arm:thin_q10:default",
                                "modules (32)": "arm:module32:default", "global bins": "arm:global:default",
                                "presence-only stem": "arm:presence:default"},
        "real (PBMC3k)": {"per-cell bins (repo default)": "real:binned", "thinned": "real:thin_q10",
                          "modules (32)": "real:module32", "global bins": "real:global",
                          "presence-only stem": "real:presence"}}
rows = []
for data, arms in ARMS.items():
    for arm, n in arms.items():
        r = {"data": data, "arm": arm}
        if n in B.index:
            b = B.loc[n]
            r.update(ce_gene=b["ce"]["gene_only"], bio_budget=b["reducible"], context_ratio=b["context_ratio"],
                     type_nats=b["shapley"]["type"], depth_nats=b["shapley"]["depth"], type_share=b["share"]["type"])
        if n in S.index:
            s = S.loc[n]
            r["shortcut_nats"] = s["gene_only"] - s["hist+len"]
            r["type_beyond_shortcut"] = s["hist+len+depth+batch"] - s["hist+len+depth+batch+type"]
        w = W[W["name"] == n]
        if len(w):
            r.update(seeds=len(w), pre_f1=w["pre_probe_f1"].mean(), untrained_f1=w["untrained_probe_f1"].mean(),
                     gain=w["gain"].mean(), gain_min=w["gain"].min(), gain_max=w["gain"].max(),
                     pca_f1=w["pca_probe_f1"].mean(), pre_depth_r2=w["pre_depth_r2"].mean(),
                     val_loss=w["val_loss_final"].mean())
        rows.append(r)
A = pd.DataFrame(rows).set_index(["data", "arm"])
A.round(3)

# %% [markdown]
# Note on `type_beyond_shortcut`: for PBMC3k there is no batch factor, so
# the oracle sets are (histogram + length + depth) vs (… + type).

# %% [markdown]
# **Observation 1 (budgets).**
#
# - **Thinning (H3a).** Depth share goes to ~0 as intended and the identity
#   *share* rises (0.27 → 0.57 sim; 0.58 → 0.84 real). But thinning removes
#   counts, so more genes tie at 1 and the histogram shortcut *grows*
#   (0.34 → 0.43 sim). Identity beyond the shortcut *falls* (0.015 → 0.007
#   sim; 0.072 → 0.040 real). H3a supported: a larger share of a smaller,
#   more shortcut-dominated budget.
# - **Modules (H3b).** The shortcut disappears (−0.004 / −0.002 nats). The
#   oracle finds identity beyond the shortcut doubles on simulated data
#   (0.015 → 0.034) but falls on PBMC3k (0.072 → 0.028). Caveat: module
#   tokens give only ~27 tokens per cell, so the oracle is fitted on ~6x
#   fewer masked tokens.
# - **Global bins (H3c).** The counting puzzle is gone, but a new channel
#   opens: with CP10K values, a count of 1 maps to a bin fixed by depth. The
#   biological budget triples, with depth taking 78–80 %. The histogram
#   oracle (now a depth readout) still gains 0.40 / 0.67 nats.
# - **Presence-only stem.** Same data as per-cell bins; no oracle row
#   (n/a in the first two panels). The model cannot see any bin.

# %%
# presence-only stem: same per-cell-bin data, so its oracle levels are the
# per-cell-bin row; only the model differs.
fig, ax = plt.subplots(1, 3, figsize=(13.5, 3.9))
arms = list(ARMS["simulated (default)"])
x = np.arange(len(arms)); w = 0.36
for j, (data, col) in enumerate([("simulated (default)", nb.BLUE), ("real (PBMC3k)", nb.ORANGE)]):
    sub = A.loc[data].reindex(arms)
    ax[0].bar(x + (j - 0.5) * (w + 0.02), sub["type_beyond_shortcut"], width=w, color=col, label=data)
    ax[1].bar(x + (j - 0.5) * (w + 0.02), sub["shortcut_nats"], width=w, color=col)
    ax[2].bar(x + (j - 0.5) * (w + 0.02), sub["gain"], width=w, color=col)
    ax[2].errorbar(x + (j - 0.5) * (w + 0.02), sub["gain"],
                   yerr=[sub["gain"] - sub["gain_min"], sub["gain_max"] - sub["gain"]], fmt="none", ecolor=nb.INK, lw=1)
for a, t, yl in zip(ax, ["Identity information beyond the shortcut", "Histogram shortcut", "Pretraining gain (2 seeds, range)"],
                    ["nats / masked token", "nats / masked token", "pretrained − untrained probe F1"]):
    a.set_xticks(x); a.set_xticklabels([s.replace(" (repo default)", "") for s in arms], rotation=15, fontsize=8.5)
    a.set_title(t); a.set_ylabel(yl); a.axhline(0, color=nb.MUTED, lw=0.8)
ax[0].legend(fontsize=8)
plt.tight_layout(); fig.savefig(EXP / "figures" / "03_interventions.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 2 (gains).** Only one arm has a positive gain on both
# datasets and both seeds: the **presence-only stem** (+0.039 sim, +0.038
# real; all four runs > 0). Every arm where the model can see a
# shortcut-bearing histogram (per-cell bins, thinned, global bins) loses
# 0.13–0.23. Modules, with no shortcut, are near zero (−0.004 sim, −0.052
# real) but start from a low untrained level: k-means modules discard
# information that PCA keeps (untrained 0.29 vs PCA 0.85).
#
# **Inference.** The sign of the gain follows the shortcut, not the
# biological budget. Thinning *raised* the identity share and still had the
# worst gain on PBMC3k (−0.23), because it also raised the shortcut. This is
# the causal evidence the regime sweep could not give: hold the data and
# target fixed, close the shortcut (presence stem), and the gain changes
# sign.

# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 3.9), sharey=True)
for j, data in enumerate(["simulated (default)", "real (PBMC3k)"]):
    sub = A.loc[data].reindex(arms)
    xx = np.arange(len(arms))
    ax[j].scatter(xx - 0.12, sub["untrained_f1"], color=nb.NEUTRAL, s=46, label="untrained", zorder=3)
    ax[j].scatter(xx + 0.12, sub["pre_f1"], color=nb.BLUE, s=46, marker="D", label="pretrained", zorder=3)
    for xi, (u, p_) in enumerate(zip(sub["untrained_f1"], sub["pre_f1"])):
        ax[j].plot([xi - 0.12, xi + 0.12], [u, p_], color=nb.MUTED, lw=1)
    ax[j].axhline(sub["pca_f1"].mean(), color=nb.ORANGE, lw=1.5, ls="--", label="PCA")
    ax[j].set_xticks(xx); ax[j].set_xticklabels([s_.replace(" (repo default)", "") for s_ in arms], rotation=15, fontsize=8.5)
    ax[j].set_title(f"{data}: probe F1 (validation, mean of 2 seeds)"); ax[j].set_ylim(0, 1)
ax[0].set_ylabel("linear-probe macro F1"); ax[0].legend(fontsize=8, loc="upper left")
plt.tight_layout(); fig.savefig(EXP / "figures" / "03_probe_by_arm.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3 (absolute levels).** On PBMC3k the presence-only model
# reaches probe F1 0.79, against 0.57 for the repo-default pretrained model
# and 0.89 for PCA. Removing information from the *input* (the bins) gave a
# better embedding than any change to the target. On simulated data the
# same arm reaches 0.47 (PCA 0.85). Its validation loss is the *worst* of
# all arms (2.37 sim, 2.24 real; near CE(gene)): the arm with the best
# embedding barely lowers the pretext loss.
#
# ## Summary
#
# - H3a (thinning does not help): supported. It removes depth but feeds
#   the shortcut.
# - H3b (modules raise the gain): not supported in this form. Modules close
#   the shortcut and stop the damage, but the k-means grouping loses too
#   much identity to be useful.
# - H3c (global bins remove the shortcut): not supported. They swap a
#   counting shortcut for a depth shortcut.
# - **Causal result:** closing the shortcut at the input (presence stem)
#   turns a −0.13 gain into +0.04 on both simulated and real data.
# - Lower pretext loss went with worse embeddings across arms. The pretext
#   loss is not a usable model-selection signal here.
#
# **Next.** Confirm on held-out test donors with the repo's evaluator
# (notebook 04).
