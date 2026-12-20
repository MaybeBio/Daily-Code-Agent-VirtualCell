# %% [markdown]
# # 04 — Confirmation on held-out TEST groups (run once)
#
# Arms and backbones were fixed in the lab notebook (06:50) before the
# remaining validation results were seen. Simulated data: the repo's own
# `src.runners.evaluate.evaluate` on **test donors** — mandatory baselines,
# untrained-architecture control, donor-level intervals and the paired
# verdict. Real data: probe F1 on the held-out **test sample** (one sample,
# so no donor-level interval), with RNA, protein and joint PCA beside it.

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
from mmlib import runlib as rl
from src.runners.evaluate import evaluate
nb.set_style(); pd.set_option("display.width", 200)
torch.set_num_threads(2)

RUNS = [("A_rna_only", "std2"), ("D_rnapres_maskboth", "std2"), ("G_bound_maskadt", "std2"),
        ("G_bound_maskadt", "looped1x4"), ("G_bound_maskadt", "std1")]
SEED = 0


def build(arm, bk, real):
    spec = dict(rl.ARMS[arm])
    rv, av, bind = spec.pop("rna_values", True), spec.pop("adt_values", True), spec.pop("bind_values", False)
    dm = rl.make_dm(real=real, seed=SEED, **spec)
    return dm, rl.model_cfg(dm, bk, rna_values=rv, adt_values=av, bind_values=bind)

# %% [markdown]
# ## Simulated: repo evaluator on test donors

# %%
rows, reports = [], {}
for arm, bk in RUNS:
    dm, mcfg = build(arm, bk, real=False)
    model, _ = rl.train(dm, mcfg, epochs=10, seed=SEED)
    cfg = {"seed": SEED, "model": mcfg, "data": {"splitter": rl.splitter(SEED)},
           "eval": {"untrained_control": True,
                    "baselines": [{"name": "pca", "n_components": 50}, {"name": "scaled_pca", "n_components": 50},
                                  {"name": "hvg", "n_genes": 50}, {"name": "random_projection", "n_components": 50}]}}
    rep = evaluate(model, dm, cfg, torch.device("cpu"), split="test")
    reports[(arm, bk)] = rep
    fm, un = rep.rows["foundation_model"], rep.rows["control:untrained_model"]
    best = max((k for k in rep.rows if k.startswith("baseline:")), key=lambda k: rep.rows[k]["probe_macro_f1"])
    prot = rl.baseline_scores(dm, score="test", seed=SEED)
    ro = ro_u = {}
    if rl.ARMS[arm].get("mask_modality") in ("adt", "both") and rl.ARMS[arm].get("include_rna", True):
        # readout of the imputed protein profile (added after 06:50; a metric,
        # not a design choice): RNA only in, 49 predicted protein levels out
        ro = rl.readout_scores(model, dm, score="test", seed=SEED)
        ro_u = rl.readout_scores(rl.untrained(dm, mcfg, seed=SEED), dm, score="test", seed=SEED)
    rows.append({"arm": arm, "backbone": bk, "readout_f1": ro.get("probe_f1", np.nan),
                 "readout_untrained_f1": ro_u.get("probe_f1", np.nan), "model_f1": fm["probe_macro_f1"], "untrained_f1": un["probe_macro_f1"],
                 "delta_vs_untrained": fm.get("delta_vs_control:untrained_model"),
                 "lo": fm.get("delta_vs_control:untrained_model_lo"), "hi": fm.get("delta_vs_control:untrained_model_hi"),
                 "best_rna_baseline": best, "best_rna_baseline_f1": rep.rows[best]["probe_macro_f1"],
                 "pca_protein_f1": prot["pca_adt"]["probe_f1"], "pca_joint_f1": prot["pca_joint"]["probe_f1"],
                 "depth_r2": fm.get("library_size_r2"), "verdict": rep.verdict()})
S = pd.DataFrame(rows).set_index(["arm", "backbone"])
S.drop(columns="verdict").round(3)

# %%
for k, rep in reports.items():
    print("=" * 20, k, "=" * 20); print("VERDICT:", rep.verdict())

# %% [markdown]
# ## Real: held-out test sample

# %%
rrows = []
for arm, bk in RUNS:
    dm, mcfg = build(arm, bk, real=True)
    model, _ = rl.train(dm, mcfg, epochs=70, seed=SEED)
    pre = rl.scores(model, dm, score="test", seed=SEED)
    un = rl.scores(rl.untrained(dm, mcfg, seed=SEED), dm, score="test", seed=SEED)
    ro = ro_u = {}
    if rl.ARMS[arm].get("mask_modality") in ("adt", "both") and rl.ARMS[arm].get("include_rna", True):
        ro = rl.readout_scores(model, dm, score="test", seed=SEED)
        ro_u = rl.readout_scores(rl.untrained(dm, mcfg, seed=SEED), dm, score="test", seed=SEED)
    rrows.append({"arm": arm, "backbone": bk, **{f"pre_{k}": v for k, v in pre.items() if k.startswith("probe")},
                  **{f"untr_{k}": v for k, v in un.items() if k.startswith("probe")},
                  "readout_f1": ro.get("probe_f1", np.nan), "readout_untrained_f1": ro_u.get("probe_f1", np.nan)})
bl = rl.baseline_scores(dm, score="test", seed=SEED)
Rt = pd.DataFrame(rrows).set_index(["arm", "backbone"])
for b in ("pca_rna", "pca_adt", "pca_joint"):
    Rt.loc[(b, "-"), [c for c in Rt.columns if c.startswith("pre_")]] = [bl[b][c[4:]] for c in Rt.columns if c.startswith("pre_")]
# note: the readout is probed against the same labels as the embedding
Rt.round(3)

# %%
out = {"sim": json.loads(S.reset_index().to_json(orient="records")),
       "real": json.loads(Rt.reset_index().to_json(orient="records"))}
(EXP / "results" / "confirmation.json").write_text(json.dumps(out, indent=1))

fig, ax = plt.subplots(1, 2, figsize=(13, 3.9))
lab = [f"{a.split('_')[0]}·{b}" for a, b in S.index]
x = np.arange(len(S))
ax[0].bar(x - 0.2, S["untrained_f1"], width=0.38, color=nb.NEUTRAL, label="untrained")
ax[0].bar(x + 0.2, S["model_f1"], width=0.38, color=nb.BLUE, label="pretrained")
ax[0].axhline(S["pca_protein_f1"].iloc[0], color=nb.ORANGE, ls="--", lw=1.5, label="protein PCA")
ax[0].axhline(S["best_rna_baseline_f1"].iloc[0], color=nb.ORANGE, ls=":", lw=1.5, label="best RNA baseline")
ax[0].set_xticks(x); ax[0].set_xticklabels(lab, fontsize=8); ax[0].set_ylim(0, 1)
ax[0].set_title("Simulated, test donors"); ax[0].set_ylabel("probe macro F1"); ax[0].legend(fontsize=7)
sub = Rt.loc[[i for i in Rt.index if i[1] != "-"]]
ax[1].bar(x - 0.2, sub["untr_probe_f1"], width=0.38, color=nb.NEUTRAL, label="untrained")
ax[1].bar(x + 0.2, sub["pre_probe_f1"], width=0.38, color=nb.BLUE, label="pretrained")
ax[1].axhline(bl["pca_joint"]["probe_f1"], color=nb.ORANGE, lw=1.5, label="joint PCA")
ax[1].axhline(bl["pca_adt"]["probe_f1"], color=nb.ORANGE, ls="--", lw=1.5, label="protein PCA")
ax[1].set_xticks(x); ax[1].set_xticklabels(lab, fontsize=8); ax[1].set_ylim(0, 1)
ax[1].set_title("Real ECCITE-seq, test sample (joint labels)"); ax[1].legend(fontsize=7)
plt.tight_layout(); fig.savefig(EXP / "figures" / "04_test_confirmation.png", dpi=130); plt.show()

# %% [markdown]
# **Observation (test groups, seed 0).**
#
# *Simulated test donors (repo evaluator, donor-level 95 % intervals):*
#
# | arm · backbone | pretrained − untrained | interval | probe F1 | readout of imputed protein (trained / untrained) |
# |---|---|---|---|---|
# | A · std2 (RNA only) | −0.114 | −0.177 to −0.069 | 0.277 | – |
# | D · std2 | +0.016 | −0.010 to +0.027 | 0.451 | 0.105 / 0.318 |
# | G · std2 (bound) | +0.003 | −0.024 to +0.025 | 0.503 | 0.130 / 0.299 |
# | G · looped1×4 | +0.006 | −0.039 to +0.044 | 0.509 | 0.099 / 0.315 |
# | G · std1 | +0.007 | −0.004 to +0.020 | 0.510 | 0.121 / 0.308 |
#
# Baselines: scaled PCA (RNA) 0.869, protein PCA 0.951, joint PCA 0.966. Every
# verdict: "does NOT beat".
#
# *Real test sample (joint labels):* A 0.626 vs 0.702 untrained; D 0.778 vs
# 0.783; G 0.69–0.72 vs 0.76–0.77. Joint PCA 0.944, RNA PCA 0.917, protein
# PCA 0.861.
#
# 1. **E01 reproduced on test donors**: RNA-only masked-value pretraining
#    removes identity information (interval excludes zero).
# 2. **Protein objectives stop the damage but do not add**: D and G are
#    within ±0.02 of untrained, intervals span zero.
# 3. **Looping, confirmed on the test donors**: looped ≈ std1 ≈ std2 on the
#    bound arm (0.509 / 0.510 / 0.503).
# 4. **The readout result.** The protein profile the model imputes from RNA
#    alone is *worse* after training (sim 0.10–0.13 vs 0.30–0.32 untrained;
#    real D 0.33 vs 0.74). The model learned to predict a masked protein from
#    the other proteins, not from RNA. The cross-modal route, worth 62–67 % of
#    the protein budget in the oracle, was not learned. (Caveat: masking all
#    proteins at readout is outside the 25 % training regime.)
#
# **Next (done, notebook 03b):** train with ALL proteins masked, so RNA is the
# only route.
