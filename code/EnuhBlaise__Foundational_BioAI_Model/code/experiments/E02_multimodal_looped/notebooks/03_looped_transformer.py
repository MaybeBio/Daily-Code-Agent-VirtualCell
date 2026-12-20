# %% [markdown]
# # 03 — RQ3: does a looped transformer improve the outcome?
#
# Backbones (d = 64, 4 heads), trained on two objectives — B (mask both
# modalities, values visible) and C (predict proteins from RNA presence and
# the other proteins) — 2 seeds, simulated and real data:
#
# | backbone | structure | backbone params | passes |
# |---|---|---|---|
# | std1 | 1 layer | 49.9k | 1 |
# | looped1x4 | 1 shared layer × 4, input injection | 49.9k | 4 |
# | std2 | 2 layers (from notebook 02) | 99.7k | 2 |
# | std4 | 4 layers | 199.3k | 4 |
#
# `looped1x4` vs `std1` = **iso-parameter** comparison; vs `std4` =
# **iso-compute** comparison (Saunshi et al. 2025 call these iso-param and
# iso-FLOP). Outcomes: identity (probe F1 and gain), masked-protein CE
# (cross-modal prediction quality), depth R². After training, the looped
# model is also run with 1–12 loops (it was trained with 4).
#
# **H3a** looped > std1 (equal parameters). **H3b** looped ≈ std4 with 1/4
# of the parameters. **H3c** more loops at test time do not help.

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
BK = ["std1", "looped1x4", "std2", "std4"]
ARMS3 = sorted(set(W[W["backbone"] == "looped1x4"]["arm"]))
R3 = W[W["arm"].isin(ARMS3) & W["backbone"].isin(BK)]
T = R3.groupby(["data", "arm", "backbone"]).agg(
    seeds=("seed", "size"), params=("params_backbone", "first"), pre_f1=("pre_probe_f1", "mean"),
    untrained_f1=("untrained_probe_f1", "mean"), gain=("gain", "mean"), gain_min=("gain", "min"),
    gain_max=("gain", "max"), ce_adt=("val_ce_adt", "mean"), ce_rna=("val_ce_rna", "mean"),
    acc_adt=("val_acc_adt", "mean"), depth_r2=("pre_depth_r2", "mean"), adt_depth_r2=("pre_adt_depth_r2", "mean"),
    seconds=("seconds", "mean"))
T = T.reindex(pd.MultiIndex.from_tuples([(d, a, b) for d in ("sim", "real") for a in ARMS3 for b in BK
                                         if (d, a, b) in T.index]))
T.round(3)

# %%
fig, ax = plt.subplots(2, 2, figsize=(12, 7.5))
for i, data in enumerate(["sim", "real"]):
    for j, (metric, lab) in enumerate([("pre_f1", "probe F1 (pretrained)"), ("ce_adt", "masked-protein CE (lower = better)")]):
        a = ax[i, j]
        for k, arm in enumerate(ARMS3):
            sub = T.loc[(data, arm)] if (data, arm) in T.index.droplevel(2) else None
            if sub is None:
                continue
            sub = sub.reindex(BK)
            a.plot(range(len(BK)), sub[metric], marker="o", ms=6, lw=1.8, color=nb.SERIES[k], label=arm)
            if metric == "pre_f1":
                a.plot(range(len(BK)), sub["untrained_f1"], marker="o", ms=4, lw=1, ls="--", color=nb.SERIES[k],
                       alpha=0.7, label=f"{arm} (untrained)")
        a.set_xticks(range(len(BK))); a.set_xticklabels([f"{b}\n{int(T['params'].dropna().loc[(data, ARMS3[0], b)] / 1000) if (data, ARMS3[0], b) in T.index else ''}k" for b in BK], fontsize=8)
        a.set_title(f"{data}: {lab}")
        if j == 0:
            a.set_ylabel("macro F1")
ax[0, 0].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "03_backbones.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 1.** On both objectives and both datasets the four
# backbones are within a few points of each other on every outcome. Probe
# F1 (pretrained): sim B 0.31–0.35, sim C 0.39–0.43, real B 0.68–0.72, real
# C 0.63–0.67. Masked-protein CE moves by ≤ 0.02 nats across a 4× range of
# parameters. **Depth and parameters are not the bottleneck at this scale.**
# Where there is a trend, it is the E01 pattern: the deepest model (std4)
# has the *lowest* masked-protein CE on real data and the *lowest* probe F1.

# %% [markdown]
# ## Iso-parameter and iso-compute contrasts (paired by data, arm, seed)

# %%
P = R3.pivot_table(index=["data", "arm", "seed"], columns="backbone", values=["pre_probe_f1", "val_ce_adt", "gain"])
rows = []
for (data, arm), g in P.groupby(level=[0, 1]):
    for metric in ("pre_probe_f1", "gain", "val_ce_adt"):
        d1 = g[(metric, "looped1x4")] - g[(metric, "std1")]
        d4 = g[(metric, "looped1x4")] - g[(metric, "std4")]
        rows.append({"data": data, "arm": arm, "metric": metric,
                     "looped − std1 (iso-param)": d1.mean(), "range1": f"[{d1.min():+.3f}, {d1.max():+.3f}]",
                     "looped − std4 (iso-compute)": d4.mean(), "range4": f"[{d4.min():+.3f}, {d4.max():+.3f}]",
                     "n": int(d1.notna().sum())})
C = pd.DataFrame(rows).set_index(["data", "arm", "metric"])
C.round(3)

# %% [markdown]
# **Observation 2 (contrasts).** Iso-parameter (looped − std1): probe F1
# −0.016 to +0.002; masked-protein CE −0.002 to +0.007 nats (looped
# slightly worse on sim). **H3a not supported:** four passes of one block
# do not beat one pass of the same block. Iso-compute (looped − std4): probe
# F1 +0.01 to +0.04, CE −0.002 to +0.021. Looped "matches" std4 (**H3b
# formally supported**), but only because std4 is no better than std1 —
# the extra depth is not used by either model. Cost: looped and std4 took
# 3–4× the wall time of std1 for no gain.

# %% [markdown]
# ## Loops at test time (model trained with 4 loops)

# %%
LP = []
for _, r in W[W["backbone"] == "looped1x4"].iterrows():
    for L, s in (r["loop_eval"] or {}).items():
        LP.append({"data": r["data"], "arm": r["arm"], "seed": r["seed"], "loops": int(L),
                   "probe_f1": s["probe_f1"], "ce_adt": s.get("ce_adt", np.nan), "depth_r2": s["depth_r2"]})
LP = pd.DataFrame(LP)
fig, ax = plt.subplots(1, 3, figsize=(14, 3.8))
for k, ((data, arm), g) in enumerate(LP.groupby(["data", "arm"])):
    m = g.groupby("loops").mean(numeric_only=True)
    col, ls = nb.SERIES[k % 8], "-" if data == "sim" else "--"
    ax[0].plot(m.index, m["probe_f1"], marker="o", color=col, ls=ls, label=f"{data} · {arm}")
    ax[1].plot(m.index, m["ce_adt"], marker="o", color=col, ls=ls)
    ax[2].plot(m.index, m["depth_r2"], marker="o", color=col, ls=ls)
for a, t in zip(ax, ["probe F1", "masked-protein CE", "RNA depth R²"]):
    a.axvline(4, color=nb.MUTED, lw=1, ls=":"); a.set_xlabel("loops at evaluation (trained: 4)"); a.set_title(t)
ax[0].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "03_loops_at_test.png", dpi=130); plt.show()
LP.groupby(["data", "arm", "loops"]).mean(numeric_only=True).drop(columns="seed").round(3)

# %% [markdown]
# **Observation 3 (loops at test time).** The trained looped model gives
# almost the same output with 1 loop as with 12: probe F1 within ±0.02,
# masked-protein CE within 0.01 nats (sim B: 2.412 at 1 loop, 2.404 at 4,
# 2.402 at 12). The block has learned a map whose first pass does nearly all
# the work; further passes are close to a fixed point. **H3c supported**
# (more loops do not help), for a stronger reason than predicted: the
# model barely uses the loops it was trained with.
#
# **Inference.** Looping helps when a task needs iterative computation
# (Yang et al. 2024; Saunshi et al. 2025). Masked-value prediction on these
# data does not: the oracle shows that most of the reducible loss is a
# simple function of a few cell-level factors (depth, type) that one
# attention pass can read. There is nothing for later passes to refine.
# Architecture cannot add information the pretext signal does not contain.
#
# ## Summary
#
# - Looped ≈ 1-layer ≈ 4-layer on identity, protein prediction and depth
#   leakage (H3a not supported; H3b only trivially; H3c supported).
# - The looped model converges in about one pass.
# - Deeper → slightly lower pretext loss, slightly worse embedding (E01
#   pattern, now across depth).
# - Test-group check of looping on the bound arm: notebook 04.
# - Caveat (added after notebook 03b): RQ3 was run at the 10-epoch
#   schedule, which notebook 03b shows is under-trained for the protein arms.
#   Looping might matter once the model is trained long enough.
