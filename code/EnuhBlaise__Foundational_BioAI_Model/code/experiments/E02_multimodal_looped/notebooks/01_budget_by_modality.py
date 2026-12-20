# %% [markdown]
# # 01 — RQ1: the pretext budget per modality
#
# Same estimator as E01 (MLP oracle, held-out tokens), applied separately to
# RNA tokens and protein tokens. For each modality:
#
# - **budget** = CE(token id) − CE(token id + depth + batch + type); Shapley
#   split between the factors (real data: depth and type only — one batch);
# - **cross** = CE drop from the 10 top PCs of the *other* modality
#   (how much RNA tells about a protein token, and the reverse);
# - **shortcut** = CE drop at masked positions from the histogram of the
#   cell's visible bins of the same modality (E01's shortcut) vs **bio** =
#   CE drop at the same positions from depth + batch + type.
#
# Two protein binnings: per-protein quantile bins (edges per antibody,
# fitted on train) and per-cell bins (scGPT-style, as in E01's RNA).
#
# **H1.** Protein tokens have a larger budget and identity share than RNA
# tokens; with per-protein bins the protein shortcut is smaller than the
# protein biology.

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
nb.set_style(); pd.set_option("display.width", 170)

B = read_jsonl(EXP / "results" / "budget.jsonl").drop_duplicates("name", keep="last").set_index("name")
rows = []
for name, r in B.iterrows():
    data, binning = name.split(":")
    for mod in ("rna", "adt"):
        x = r[mod]
        if mod == "rna" and binning == "per_cell":
            continue     # RNA tokens are identical in both configurations
        rows.append({"data": data, "tokens": "RNA" if mod == "rna" else f"protein ({binning.replace('_', '-')} bins)",
                     "CE(id)": x["ce_gene"], "budget": x["budget"], "budget %": 100 * x["context_ratio"],
                     "type nats": x["shapley"]["type"], "type share": x["share"]["type"],
                     "depth share": x["share"]["depth"], "cross-modal": x["cross_gain"],
                     "masked: biology": x["m_bio_gain"], "masked: shortcut": x["shortcut"],
                     "train tokens": x["n_train_tokens"]})
T = pd.DataFrame(rows).set_index(["data", "tokens"]).sort_index()
T.round(3)

# %% [markdown]
# **Observation 1 (budget).** With per-protein bins, a protein token has
# about twice the biological budget of an RNA token: 0.285 vs 0.138 nats
# (12.2 % vs 5.8 % of the per-token loss) on simulated data, 0.175 vs 0.118
# (8.0 % vs 5.1 %) on real data. The identity part grows more: 0.20 vs 0.04
# nats simulated (5×), 0.10 vs 0.07 real. Identity takes 70 % (sim) and 57 %
# (real) of the protein budget.
#
# **But the budget is still small.** Even for proteins, 88–92 % of the
# per-token loss is not explained by the cell. Most protein tokens in most
# cells are in the negative/background state, where the bin is background
# noise and capture depth. Only the few on-state proteins of a cell carry the
# identity signal.
#
# **Real vs simulated.** The real protein budget is smaller than the
# simulated one. The real panel has more weak antibodies (notebook 00), and
# the real oracle is fitted on 11k protein tokens (223 cells), so it is a
# looser lower bound.

# %%
fig, ax = plt.subplots(1, 2, figsize=(12, 4))
lab = [f"{d}\n{t}" for d, t in T.index]
x = np.arange(len(T)); w = 0.38
ax[0].bar(x - w / 2 - 0.01, T["type nats"], width=w, color=nb.AQUA, label="cell type (Shapley)")
ax[0].bar(x + w / 2 + 0.01, T["budget"] - T["type nats"], width=w, color=nb.BLUE, label="depth + batch")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=8); ax[0].set_ylabel("nats / token")
ax[0].set_title("Biological budget per token, split"); ax[0].legend(fontsize=8)
ax[1].bar(x - w / 2 - 0.01, T["masked: biology"], width=w, color=nb.AQUA, label="biology (depth+batch+type)")
ax[1].bar(x + w / 2 + 0.01, T["masked: shortcut"], width=w, color=nb.ORANGE, label="visible-bin histogram (shortcut)")
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=8); ax[1].set_ylabel("CE drop at masked positions (nats)")
ax[1].set_title("Biology vs shortcut at masked positions"); ax[1].legend(fontsize=8)
for a in ax:
    a.axhline(0, color=nb.MUTED, lw=0.8)
plt.tight_layout(); fig.savefig(EXP / "figures" / "01_budget_by_modality.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 2 (shortcut).** For RNA tokens with per-cell bins the
# shortcut is again larger than biology (sim 0.38 vs 0.11; real 0.13 vs
# 0.09), reproducing E01. For **protein tokens with per-protein bins the
# order reverses**: biology 0.25 vs shortcut 0.13 (sim), 0.14 vs 0.10 (real).
# What shortcut remains is the protein histogram as a readout of ADT capture
# depth and background, not a counting puzzle.
#
# **Per-cell protein bins bring the shortcut back, larger than ever:** 0.63
# nats (sim) and 0.33 (real), 3–5× the protein biology. With only 49 tokens
# per cell and equal-frequency bins, the visible bins almost determine the
# missing ones. Per-cell binning also removes almost all depth from the
# protein budget (depth share 0.02), which is why it can look attractive.
#
# **Implication for RQ2.** Predictions: arms with per-protein bins and
# protein masking should do better than RNA-only; arm F (per-cell protein
# bins) should do worst among the protein arms.

# %%
fig, ax = plt.subplots(figsize=(6.5, 3.6))
sub = T[[("protein" in t) and ("per-protein" in t) for _, t in T.index]]
for i, ((d, t), r) in enumerate(sub.iterrows()):
    ax.barh(i, r["budget"], color=nb.NEUTRAL, height=0.55, label="full biological budget" if i == 0 else None)
    ax.barh(i, r["cross-modal"], color=nb.BLUE, height=0.55, label="explained by the cell's RNA (10 PCs)" if i == 0 else None)
    ax.text(r["budget"] + 0.004, i, f"{100 * r['cross-modal'] / r['budget']:.0f}% from RNA", va="center", fontsize=9)
ax.set_yticks(range(len(sub))); ax.set_yticklabels([d for d, _ in sub.index])
ax.set_xlabel("nats / protein token"); ax.set_title("How much of a protein token can RNA predict?")
ax.legend(fontsize=8, loc="lower right"); ax.set_xlim(0, sub["budget"].max() * 1.45)
plt.tight_layout(); fig.savefig(EXP / "figures" / "01_cross_modal.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3 (cross-modal).** The cell's RNA (10 PCs, no protein
# information) explains 67 % (sim) and 62 % (real) of the protein budget.
# The reverse is smaller: protein PCs explain 0.05 (sim) and 0.04 (real) nats
# of an RNA token, about a third of the RNA budget.
#
# **Implication.** Predicting proteins from RNA (arm C) is a pretext task
# whose cell-dependent part is mostly *learnable from the other modality*
# and mostly identity. It is the closest thing to a supervised identity
# signal that needs no labels.
#
# ## Summary
#
# - **H1 supported.** Per-protein-binned protein tokens: budget 2× RNA,
#   identity 1.4–5× RNA, shortcut smaller than biology.
# - Per-cell protein bins recreate the shortcut at 3–5× biology.
# - Even protein tokens are ~90 % noise per token. Proteins raise the ceiling;
#   they do not remove it.
#
# **Next.** Notebook 02: do protein-masking objectives improve the embedding?
