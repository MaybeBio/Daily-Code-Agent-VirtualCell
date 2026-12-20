# %% [markdown]
# # 05 — Synthesis
#
# One figure for the three research questions, then conclusions, limits and
# future studies.

# %%
import sys, json, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt
import nbutils as nb
from mmlib.runlib import read_jsonl
nb.set_style(); pd.set_option("display.width", 200)

B = read_jsonl(EXP / "results" / "budget.jsonl").drop_duplicates("name", keep="last").set_index("name")
W = read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["data", "arm", "backbone", "seed"], keep="last")
conf = json.loads((EXP / "results" / "confirmation.json").read_text())

fig, ax = plt.subplots(1, 3, figsize=(15, 4.2))
# RQ1: identity information per token, and shortcut
rows = []
for d in ("sim", "real"):
    r = B.loc[f"{d}:per_protein"]; c = B.loc[f"{d}:per_cell"]
    rows += [(d, "RNA", r["rna"]["shapley"]["type"], r["rna"]["shortcut"]),
             (d, "protein\nper-protein", r["adt"]["shapley"]["type"], r["adt"]["shortcut"]),
             (d, "protein\nper-cell", c["adt"]["shapley"]["type"], c["adt"]["shortcut"])]
Q = pd.DataFrame(rows, columns=["data", "tokens", "identity", "shortcut"])
x = np.arange(len(Q)); w = 0.38
ax[0].bar(x - w / 2 - 0.01, Q["identity"], width=w, color=nb.AQUA, label="identity (Shapley, nats)")
ax[0].bar(x + w / 2 + 0.01, Q["shortcut"], width=w, color=nb.ORANGE, label="visible-bin shortcut (nats)")
ax[0].set_xticks(x); ax[0].set_xticklabels([f"{a}\n{b}" for a, b in zip(Q["data"], Q["tokens"])], fontsize=7)
ax[0].set_title("RQ1: what a masked token rewards"); ax[0].legend(fontsize=7)

# RQ2: gain by arm
R2 = W[W["backbone"] == "std2"].groupby(["data", "arm"])["gain"].agg(["mean", "min", "max"])   # 10-epoch sweep
arms = sorted(W["arm"].unique())
for j, (d, col) in enumerate([("sim", nb.BLUE), ("real", nb.ORANGE)]):
    s = R2.loc[d].reindex(arms)
    xx = np.arange(len(arms)) + (j - 0.5) * 0.4
    ax[1].bar(xx, s["mean"], width=0.38, color=col, label=d)
    ax[1].errorbar(xx, s["mean"], yerr=[s["mean"] - s["min"], s["max"] - s["mean"]], fmt="none", ecolor=nb.INK, lw=1)
ax[1].axhline(0, color=nb.MUTED, lw=0.8)
ax[1].set_xticks(range(len(arms))); ax[1].set_xticklabels([a.split("_")[0] for a in arms])
LONG = W[(W["data"] == "sim") & W["backbone"].str.contains("@40ep")].groupby("arm")["gain"].mean()
for a_, g_ in LONG.items():
    xi = arms.index(a_)
    ax[1].scatter(xi - 0.2, g_, marker="*", s=160, color=nb.INK, zorder=4, label="sim, 40 epochs" if a_ == LONG.index[0] else None)
ax[1].set_ylabel("pretrained − untrained probe F1"); ax[1].set_title("RQ2: gain by objective (bars: 10 epochs)"); ax[1].legend(fontsize=8)

# RQ3: probe vs backbone
BK = ["std1", "looped1x4", "std2", "std4"]
k = 0
for (d, arm), g in W[W["backbone"].isin(BK) & W["arm"].isin(["B_both_values", "C_rnapres_maskadt"])].groupby(["data", "arm"]):
    m = g.groupby("backbone")["pre_probe_f1"].mean().reindex(BK)
    ax[2].plot(range(4), m.values, marker="o", color=nb.SERIES[k], ls="-" if d == "sim" else "--", label=f"{d} · {arm.split('_')[0]}")
    k += 1
ax[2].set_xticks(range(4)); ax[2].set_xticklabels(["std1\n50k", "looped1×4\n50k", "std2\n100k", "std4\n199k"])
ax[2].set_ylabel("probe F1 (pretrained)"); ax[2].set_title("RQ3: backbone barely matters"); ax[2].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "05_synthesis.png", dpi=130); plt.show()

# %%
pd.DataFrame(conf["sim"]).set_index(["arm", "backbone"]).drop(columns="verdict").round(3)

# %%
pd.DataFrame(conf["real"]).set_index(["arm", "backbone"]).round(3)

# %% [markdown]
# ## Conclusions
#
# 1. **Protein tokens carry a larger, cleaner pretext signal than RNA
#    tokens (RQ1, H1 supported).** With per-protein bins, a masked protein
#    token's biological budget is ~2× an RNA token's (sim 0.29 vs 0.14 nats;
#    real 0.18 vs 0.12), identity takes 57–70 % of it, and biology exceeds the
#    histogram shortcut. The cell's RNA explains 62–67 % of it.
# 2. **The tokenization detail decides the shortcut.** Per-cell protein bins
#    (the scGPT-style default) recreate E01's shortcut at 3–5× the biology,
#    and give the worst protein arm in training (−0.12/−0.13).
# 3. **Fixed panels create a binding problem.** When every cell has the same
#    tokens, additive gene + value embeddings and mean pooling lose which
#    protein is high. A value-scaled embedding fixes it at initialization
#    (protein-only: 0.36 → 0.89 sim).
# 4. **At the short schedule (~140 steps), no objective improved the
#    embedding (H2 not supported);** RNA-only masking removed identity, on
#    simulated test donors (−0.114, interval excludes 0) and on real data.
# 5. **With 4× more training, protein masking works.** Arm C (25 % of
#    proteins masked, RNA presence): +0.14 and +0.11 (two seeds) — the
#    largest pretraining gains in E01 + E02 — with probe F1 rising as the loss
#    falls. RNA-only gains +0.03 under the same schedule. The protein target
#    is what makes extra optimization pay off.
# 6. **The looped transformer did not improve any outcome (RQ3).** Looped ≈
#    1-layer ≈ 4-layer on identity, protein prediction and depth leakage, on
#    validation and on test donors; it gives nearly the same output at 1 and
#    12 loops. At this scale, depth is not the bottleneck: the information is
#    a simple function of a few cell factors that one pass can read.
# 7. **No model reached PCA** (best transformer 0.59 sim vs protein PCA
#    0.96; real 0.78 vs joint PCA 0.94).
#
# ## Limits
#
# - Real data: 461 cells, 4 samples (1 val, 1 test sample); probes noisy;
#   depth R² on 116–122 test cells is in-sample and inflated.
# - The 40-epoch results are simulated only, 2 seeds (1 seed for A).
# - RQ3 was run at the 10-epoch schedule; looping might behave differently
#   once the model is trained long enough to need refinement.
# - Labels on real data are clusterings; they disagree between modalities.
# - Small models (d = 64); no model selection on embedding quality.
#
# ## Future studies
#
# 1. **Training-length curve for every arm** (10–160 epochs), with the
#    embedding probe as the primary curve, then the looped comparison at the
#    length where gains saturate.
# 2. **Looping where iteration may matter:** train with random loop counts
#    (Geiping et al. 2025) and test on harder targets (rare-type proteins,
#    perturbation response), not only masked bins.
# 3. **Count-likelihood protein targets** (NB / background-foreground, as in
#    totalVI) with per-protein background from isotypes, instead of bins.
# 4. **Larger real CITE-seq** (Hao et al. 2021, 160k cells; many donors) once
#    data hosts are reachable — the real-data arm here is under-powered.
# 5. **Binding by design:** compare value-scaled embeddings, attention
#    pooling and a [CLS] token for fixed-panel modalities.
# 6. **Readout as a standard diagnostic:** report the imputed-profile probe
#    beside the pooled-embedding probe for every cross-modal objective.
