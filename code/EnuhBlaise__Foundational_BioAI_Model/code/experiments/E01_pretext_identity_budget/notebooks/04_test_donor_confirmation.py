# %% [markdown]
# # 04 — Confirmation on held-out TEST donors (run once)
#
# Notebooks 02–03 used validation donors only. Here the repo's own
# `src.runners.evaluate.evaluate` scores each arm on the **test** donors of
# the default simulated regime: mandatory baselines (PCA, scaled PCA, HVG,
# random projection), the untrained-architecture control, donor-level
# intervals and a paired donor-level test that drives the verdict.
#
# The arms were chosen before this notebook was run, from the validation
# results (see LAB_NOTEBOOK, 02:40): the repo default, the only arm with a
# non-negative validation gain (modules), and the causal control
# (presence-only stem). Nothing here feeds back into a design choice.

# %%
import sys, json, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import logging; logging.basicConfig(level=logging.ERROR)
import numpy as np, pandas as pd, matplotlib.pyplot as plt, torch
import nbutils as nb
from lib import runlib as rl
from lib.regimes import source_cfg
from src.runners.evaluate import evaluate
nb.set_style(); pd.set_option("display.width", 170)
torch.set_num_threads(1)

from lib import presence_stem  # registers stem 'presence'
ARMS = {"per-cell bins (repo default)": dict(tokenizer="binned"),
        "presence-only stem": dict(tokenizer="binned", stem="presence"),
        "modules (32)": dict(tokenizer="module_binned", n_modules=32)}
SEED = 0

# %%
reports, rows = {}, []
for arm, kw in ARMS.items():
    kw = dict(kw); stem = kw.pop("stem", "expression")
    dm = rl.make_dm("default", seed=SEED, **kw)
    mcfg = rl.model_cfg(stem=stem)
    model, hist = rl.train(dm, mcfg, epochs=10, seed=SEED)
    cfg = {"seed": SEED, "model": mcfg,
           "data": {"splitter": rl.splitter(SEED)},
           "eval": {"untrained_control": True,
                    "baselines": [{"name": "pca", "n_components": 50}, {"name": "scaled_pca", "n_components": 50},
                                  {"name": "hvg", "n_genes": 50}, {"name": "random_projection", "n_components": 50}]}}
    rep = evaluate(model, dm, cfg, torch.device("cpu"), split="test")
    reports[arm] = rep
    fm = rep.rows["foundation_model"]; un = rep.rows["control:untrained_model"]
    best_bl = max((k for k in rep.rows if k.startswith("baseline:")), key=lambda k: rep.rows[k]["probe_macro_f1"])
    rows.append({"arm": arm, "model_f1": fm["probe_macro_f1"], "untrained_f1": un["probe_macro_f1"],
                 "delta_vs_untrained": fm.get("delta_vs_control:untrained_model"),
                 "lo": fm.get("delta_vs_control:untrained_model_lo"), "hi": fm.get("delta_vs_control:untrained_model_hi"),
                 "best_baseline": best_bl, "best_baseline_f1": rep.rows[best_bl]["probe_macro_f1"],
                 "model_depth_r2": fm.get("library_size_r2"), "untrained_depth_r2": un.get("library_size_r2"),
                 "verdict": rep.verdict()})
R = pd.DataFrame(rows).set_index("arm")
(EXP / "results" / "confirmation.json").write_text(R.to_json(indent=1))
R.drop(columns="verdict").round(3)

# %%
for arm, rep in reports.items():
    print("=" * 30, arm, "=" * 30)
    print(rep.to_text()[:3000])
    print("VERDICT:", rep.verdict(), "\n")

# %%
fig, ax = plt.subplots(figsize=(8, 3.6))
x = np.arange(len(R))
ax.bar(x - 0.2, R["untrained_f1"], width=0.38, color=nb.NEUTRAL, label="same architecture, untrained")
ax.bar(x + 0.2, R["model_f1"], width=0.38, color=nb.BLUE, label="pretrained")
ax.scatter(x, R["best_baseline_f1"], color=nb.ORANGE, marker="_", s=900, lw=2.5, label="best mandatory baseline", zorder=3)
ax.set_xticks(x); ax.set_xticklabels(R.index, fontsize=9); ax.set_ylim(0, 1)
ax.set_ylabel("linear-probe macro F1 (test donors)"); ax.set_title("Test donors: pretrained vs untrained vs best baseline")
ax.legend(fontsize=8, loc="upper left")
plt.tight_layout(); fig.savefig(EXP / "figures" / "04_test_confirmation.png", dpi=130); plt.show()

# %% [markdown]
# **Observation (test donors, seed 0, 3 held-out donors).**
#
# | arm | pretrained − untrained probe F1 | donor-level 95 % interval |
# |---|---|---|
# | per-cell bins (repo default) | −0.105 | −0.141 to −0.055 |
# | presence-only stem (shortcut closed) | −0.002 | −0.017 to +0.028 |
# | modules (32) | −0.003 | −0.016 to +0.028 |
#
# 1. The repo default **loses** identity information during pretraining on
#    held-out test donors; the interval excludes zero. Depth R² rises from
#    0.59 to 0.70. This confirms the validation finding with the repo's own
#    evaluation and paired donor-level test.
# 2. Closing the histogram shortcut (presence-only stem) **removes the loss**:
#    the difference to untrained is −0.002 with an interval around zero.
#    Module tokens, where the oracle found no shortcut, behave the same.
# 3. **No arm gains.** Every arm trails scaled PCA (0.869) by 0.45 to 0.63;
#    every verdict line says "does NOT beat".
#
# **Inference.** Two constraints act together. The **shortcut** in per-cell
# binning is what makes pretraining *destructive*: remove it and the damage
# goes. The **small identity budget** is what keeps pretraining from being
# *useful*: with the shortcut gone, the remaining cell-dependent loss is a few
# percent of the total and identity is a fraction of that, and the embedding
# does not move. Removing the shortcut is necessary but not sufficient.
#
# **Limits.** One seed, three test donors (the report warns that few groups
# make intervals optimistic), small model, 10 epochs, simulated data.
