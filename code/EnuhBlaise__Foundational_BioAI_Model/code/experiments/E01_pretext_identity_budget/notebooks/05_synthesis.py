# %% [markdown]
# # 05 — Synthesis: where the masked-value loss goes
#
# One picture for the whole study. For each tokenization and each dataset,
# the reducible part of the masked-position loss (relative to knowing the
# gene only) is split into what an oracle gets from:
#
# 1. **the cell's visible values alone** (histogram of visible bins +
#    sequence length): no biology, no labels;
# 2. **technical factors beyond that** (depth, batch);
# 3. **cell type beyond all of the above**.
#
# The rest of the loss (printed on the right) is count noise that no
# representation can remove.

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import numpy as np, pandas as pd, matplotlib.pyplot as plt, json
import nbutils as nb
from lib import runlib as rl
nb.set_style(); pd.set_option("display.width", 170)

S = rl.read_jsonl(EXP / "results" / "shortcut.jsonl").drop_duplicates("name", keep="last").set_index("name")
W = rl.read_jsonl(EXP / "results" / "sweep.jsonl").drop_duplicates(["name", "seed"], keep="last")
conf = json.loads((EXP / "results" / "confirmation.json").read_text()) if (EXP / "results" / "confirmation.json").exists() else None

items = [("sim · per-cell bins", "regime:default"), ("sim · thinned", "arm:thin_q10:default"),
         ("sim · global bins", "arm:global:default"), ("sim · modules (32)", "arm:module32:default"),
         ("PBMC3k · per-cell bins", "real:binned"), ("PBMC3k · thinned", "real:thin_q10"),
         ("PBMC3k · global bins", "real:global"), ("PBMC3k · modules (32)", "real:module32")]
rows = []
for label, n in items:
    if n not in S.index:
        continue
    s = S.loc[n]
    tech = s["hist+len+depth+batch"]
    full = s["hist+len+depth+batch+type"]
    w = W[W["name"] == n]
    rows.append({"arm": label, "ce_gene": s["gene_only"],
                 "self_shortcut": max(s["gene_only"] - s["hist+len"], 0),
                 "technical_beyond": max(s["hist+len"] - tech, 0),
                 "type_beyond": max(tech - full, 0), "irreducible": full,
                 "type_beyond_pct": 100 * max(tech - full, 0) / s["gene_only"],
                 "gain": w["gain"].mean() if len(w) else np.nan, "seeds": len(w)})
D = pd.DataFrame(rows).set_index("arm"); D.round(3)

# %%
fig, ax = plt.subplots(figsize=(10, 4.4))
y = np.arange(len(D))[::-1]
left = np.zeros(len(D))
for c, col, lab in [("self_shortcut", nb.ORANGE, "cell's own visible values (no biology)"),
                    ("technical_beyond", nb.BLUE, "depth + batch, beyond that"),
                    ("type_beyond", nb.AQUA, "cell type, beyond all of that")]:
    ax.barh(y, D[c], left=left, color=col, height=0.62, label=lab, edgecolor=nb.SURFACE, linewidth=2)
    left = left + D[c].to_numpy()
for yi, (a, r) in zip(y, D.iterrows()):
    ax.text(left[list(D.index).index(a)] + 0.006, yi, f"type {r['type_beyond_pct']:.1f}% of loss · noise {r['irreducible']:.2f} nats",
            va="center", fontsize=8, color=nb.INK)
ax.set_yticks(y); ax.set_yticklabels(D.index, fontsize=9)
ax.set_xlabel("reducible masked-position loss (nats / token), relative to knowing only the gene")
ax.set_title("What the pretext loss rewards"); ax.legend(fontsize=8, loc="upper right")
ax.set_xlim(0, D[["self_shortcut", "technical_beyond", "type_beyond"]].sum(1).max() * 1.75)
plt.tight_layout(); fig.savefig(EXP / "figures" / "05_where_the_loss_goes.png", dpi=130); plt.show()

# %% [markdown]
# **Observation.** In every tokenization that lets the model see value
# bins, the largest reducible part of the loss comes from the cell's own
# visible values, with no biology (orange): 0.34–0.67 nats. Cell type
# beyond everything else (green) is 0.3–1.6 % of the loss on simulated data
# and 1.3–3.3 % on PBMC3k. Count noise (right-hand numbers) is 1.6–2.1
# nats, 75–95 % of the per-gene loss, in every arm.
#
# ## Conclusions
#
# 1. **The pretext signal for identity is tiny.** Knowing the cell explains
#    5–8 % of the per-gene masked-value loss on simulated data and 12 % on
#    PBMC3k. Identity gets a part of that. No simulated regime moved the
#    biological budget above ~8 %. Count noise dominates the target. (RQ1,
#    H1 supported.)
# 2. **Per-cell quantile binning creates a shortcut that is larger than all
#    biology.** Because every cell's bin histogram is fixed by construction
#    (up to depth-dependent ties), the visible bins predict the masked bins.
#    This is worth 0.15–0.44 nats, 1.1–3.7× the full biological budget. The
#    trained model's loss falls below the biology oracle: it learns the
#    shortcut. (Found while testing RQ2.)
# 3. **The shortcut, not the budget, decides the sign of the gain.** In all
#    nine simulated regimes, and on PBMC3k, pretraining with per-cell bins
#    *removed* identity information (−0.09 to −0.20 probe F1; confirmed on
#    test donors: −0.105, interval excludes 0). The identity budget did not
#    predict the gain (ρ = −0.33; H2 not supported). Closing the shortcut at
#    the input (presence-only stem), with the same data and target, turned
#    the gain positive on all four validation runs (+0.04 sim, +0.04 real)
#    and neutral on test donors (−0.002, interval spans 0).
# 4. **Fixing the target is harder than it looks.** Thinning removes depth
#    but strengthens the shortcut. Global bins remove the counting puzzle
#    but open a depth channel. Module tokens remove the shortcut but, built
#    with k-means, discard identity. (H3a supported; H3b, H3c not supported.)
# 5. **The pretext loss is not a proxy for representation quality.** Across
#    arms, lower loss went with worse embeddings; the best embedding came
#    from the arm with the highest loss. Model selection on validation loss
#    would choose the wrong model.
# 6. **Even without the shortcut, no arm approached PCA** (0.42–0.47 vs 0.87
#    on simulated test donors; 0.79 vs 0.89 on PBMC3k validation). The small
#    identity budget remains a ceiling: necessary condition removed,
#    sufficient condition not met.
#
# **What this means for the repository.** The default
# `binned` tokenizer + `masked_value` head is not a neutral choice: on this
# data it trains a shortcut. The earlier result "pretraining does not help"
# (Notebooks 06–09) is partly a result of this design, not only of scale.
#
# ## Limits
#
# - Small models (d = 64, 2 layers, 10 epochs). A larger model or longer
#   training may extract more identity *or* exploit the shortcut more.
#   Partial check: the repo's own reference run (`pretrain_synthetic`:
#   d = 128, 4 layers, 512 tokens, 20 epochs, ~1M parameters) shows the same
#   pattern on test donors: pretrained 0.203 vs untrained 0.350 probe F1,
#   depth R² 0.92 vs 0.83 (`results/repo_runs/pretrain_synthetic`).
# - The simulator's per-gene counts are higher than real 10x data
#   (notebook 00); the shortcut was *larger* on PBMC3k, so this probably
#   understates the problem.
# - PBMC3k has one donor: random split, no donor-level uncertainty.
# - The oracle is usable (V-)information for one MLP family: a lower bound,
#   and the identity share grows with data (notebook 01).
# - Two seeds per arm; test donors evaluated once with one seed and 3
#   donors.
#
# ## Future studies
#
# 1. **Shortcut-free targets by design.** Targets whose distribution is not
#    fixed per cell and not tied to depth: e.g. a count likelihood (NB) on
#    raw counts with depth as a known offset (as in scVI), which the repo's
#    `zinb` head supports, with *masked inputs that hide all values of the
#    masked genes*. Measure with the same oracle ladder.
# 2. **Depth as a given, not a target.** Feed log depth as an input token
#    (scFoundation-style) so the loss has no reason to reward inferring it;
#    check that depth R² of the embedding falls.
# 3. **Better pooling than k-means.** Modules from NMF or from known
#    pathways (metagenes); vary module count 16–256 and plot the trade-off
#    between shortcut-free signal and lost resolution.
# 4. **Scale test.** Does the presence-only gain grow with model size and
#    corpus size (Census, many donors) while the binned model's loss keeps
#    falling? A scaling curve of *embedding quality*, not loss, is the
#    decisive experiment.
# 5. **Audit published checkpoints.** Apply the oracle ladder to scGPT- and
#    Geneformer-style objectives on real corpora: is the model's pretext
#    loss below the biology oracle? If yes, it is using a shortcut.
# 6. **Make the oracle ladder a standard diagnostic** in `src/eval`: report
#    CE(gene), CE(biology oracle), CE(histogram oracle) next to every
#    training curve.
