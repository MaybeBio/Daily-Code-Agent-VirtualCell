# %% [markdown]
# # 00 — Data: real ECCITE-seq and the calibrated CITE-seq simulator
#
# **Experiment E02.** Design: `../README.md`. This notebook (1) describes the
# real multimodal data and its three label sets, (2) checks the simulator
# against the real data, statistic by statistic, and (3) shows the property
# that motivates the study: protein tokens are far less noisy than RNA tokens
# for the same marker.

# %%
import sys, warnings
from pathlib import Path
EXP = Path.cwd().parent; ROOT = EXP.parents[1]
for p in (ROOT, ROOT / "Notebooks", EXP):
    sys.path.insert(0, str(p))
warnings.filterwarnings("ignore")
import logging; logging.basicConfig(level=logging.ERROR)
import numpy as np, pandas as pd, matplotlib.pyplot as plt, anndata as ad
from sklearn.metrics import adjusted_rand_score as ARI
import nbutils as nb
from mmlib import runlib as rl
from mmlib.citeseq_sim import make_citeseq
nb.set_style(); pd.set_option("display.width", 170)

real = ad.read_h5ad(EXP / "data" / "eccite_pbmc.h5ad")
sim = make_citeseq(**rl.SIM_BASE, seed=0)
print(real); print(sim.obsm["adt"].shape)

# %% [markdown]
# ## 1. Real data: samples and label sets

# %%
print("cells per sample:", real.obs["sample"].value_counts().to_dict())
print("cells per joint-label population:", real.obs["cell_type"].value_counts().to_dict())
L = ["label_rna", "label_adt", "label_joint"]
pd.DataFrame([[ARI(real.obs[a], real.obs[b]) for b in L] for a in L], index=L, columns=L).round(2)

# %%
ct = pd.crosstab(real.obs["label_rna"], real.obs["label_adt"])
fig, ax = plt.subplots(figsize=(5.5, 4))
im = ax.imshow(ct.values / ct.values.sum(1, keepdims=True), cmap="Blues", vmin=0, vmax=1)
ax.set_xticks(range(ct.shape[1])); ax.set_xticklabels(ct.columns); ax.set_yticks(range(ct.shape[0])); ax.set_yticklabels(ct.index)
ax.set_xlabel("protein-only cluster"); ax.set_ylabel("RNA-only cluster"); ax.set_title("Where RNA and protein clusterings disagree")
for i in range(ct.shape[0]):
    for j in range(ct.shape[1]):
        if ct.values[i, j]:
            ax.text(j, i, ct.values[i, j], ha="center", va="center", fontsize=7,
                    color="white" if ct.values[i, j] / ct.values[i].sum() > 0.5 else nb.INK)
plt.colorbar(im, ax=ax, label="row fraction"); plt.tight_layout()
fig.savefig(EXP / "figures" / "00_label_agreement.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 1.** The 461 singlet cells come from 4 hashtagged samples of
# 93–130 cells. The population is T-cell rich (CD8 T 255, CD4 T 105) with
# small NK/γδ (50), myeloid (33) and B (18) groups. RNA-only and
# protein-only clusterings agree only partly (ARI 0.43). The crosstab shows
# where: the RNA clusters split the CD8/NK cytotoxic continuum differently
# from the protein clusters.
#
# **Implication.** "Cell type" is not a single ground truth here. A model
# that uses protein will look better against protein-derived labels, and
# vice versa. Every probe in this study is therefore reported against all
# three label sets; the joint set is the headline.

# %% [markdown]
# ## 2. Simulator vs real data

# %%
def adt_stats(A, names, classes=None):
    lib = A.sum(1)
    out = {"ADT lib p5": np.percentile(lib, 5), "p25": np.percentile(lib, 25), "p50": np.percentile(lib, 50),
           "p75": np.percentile(lib, 75), "p95": np.percentile(lib, 95), "zero frac": (A == 0).mean()}
    return out

ra, rn = real.obsm["adt"], [str(x) for x in real.uns["adt_names"]]
sa, sn = sim.obsm["adt"], [str(x) for x in sim.uns["adt_names"]]
cls = np.array(sim.uns["adt_meta"]["class"])
iso_r = np.array([n.startswith("IgG") for n in rn])
tab = pd.DataFrame({"real": adt_stats(ra, rn), "simulated": adt_stats(sa, sn)})
tab.loc["isotype p99"] = [np.percentile(ra[:, iso_r], 99), np.percentile(sa[:, cls == "isotype"], 99)]
tab.loc["corr(log RNA depth, log ADT depth)"] = [
    np.corrcoef(np.log(real.X.sum(1).A1), np.log(ra.sum(1) + 1))[0, 1],
    np.corrcoef(np.log(sim.obs["observed_library_size"]), np.log(sa.sum(1) + 1))[0, 1]]
tab.round(3)

# %%
fig, ax = plt.subplots(1, 3, figsize=(13, 3.6))
bins = np.linspace(2, 4.3, 40)
ax[0].hist(np.log10(ra.sum(1)), bins=bins, histtype="step", lw=2, color=nb.INK, density=True, label="real")
ax[0].hist(np.log10(sa.sum(1)), bins=bins, histtype="step", lw=2, color=nb.BLUE, density=True, label="simulated")
ax[0].set_xlabel("log10 ADT counts per cell"); ax[0].set_title("ADT library size"); ax[0].legend()
# a strong marker in each: real CD4, simulated type marker 1
for a_, x, col, lab in [(ax[1], ra[:, rn.index("CD4")], nb.INK, "real CD4"),
                        (ax[1], sa[:, 1], nb.BLUE, f"sim {sn[1]}")]:
    a_.hist(np.log1p(x), bins=40, histtype="step", lw=2, color=col, density=True, label=lab)
ax[1].set_xlabel("log1p(ADT count)"); ax[1].set_title("A marker is bimodal"); ax[1].legend(fontsize=8)
wk = [i for i, n in enumerate(rn) if n in ("CD3", "CD45")]
ax[2].hist(np.log1p(ra[:, wk].ravel()), bins=30, histtype="step", lw=2, color=nb.INK, density=True, label="real CD3, CD45")
ax[2].hist(np.log1p(sa[:, cls == "weak"].ravel()), bins=30, histtype="step", lw=2, color=nb.BLUE, density=True, label="sim weak")
ax[2].set_xlabel("log1p(ADT count)"); ax[2].set_title("Weak antibodies"); ax[2].legend(fontsize=8)
plt.tight_layout(); fig.savefig(EXP / "figures" / "00_sim_vs_real.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 2.** After calibration, the simulator matches the real data
# on the ADT library distribution (median 1,476 vs 1,450; 5th–95th
# percentile within 21 %), the zero fraction (0.16 vs 0.19), isotype levels, the
# bimodal shape of strong markers and the low, unimodal shape of weak
# antibodies. RNA–ADT depth correlation is 0.45 (simulated) vs 0.37 (real,
# after removing hashtag doublets; 0.42 before).
#
# **Remaining differences (recorded, not fixed).** The real panel has more
# weak or unused antibodies (e.g. CD14 stays low even on myeloid cells in
# this sample); the simulator has 8 balanced types, the real sample is
# T-cell dominated. The simulator's RNA has the E01 realism gap (1,000
# genes → fewer singleton counts than real data).

# %% [markdown]
# ## 3. Why proteins: the same marker in two modalities

# %%
rows = []
X = real.X.tocsc(); genes = list(real.var_names)
lib = real.X.sum(1).A1
for g, p in [("CD8A", "CD8"), ("CD4", "CD4"), ("CD19", "CD19"), ("MS4A1", "B220 (CD45R)"), ("CD14", "CD14")]:
    gx = X[:, genes.index(g)].toarray().ravel(); px = ra[:, rn.index(p)]
    rows.append({"gene/protein": f"{g}/{p}", "mRNA detected (frac cells)": (gx > 0).mean(),
                 "mRNA mean count": gx.mean(), "protein median": np.median(px),
                 "protein p90": np.percentile(px, 90),
                 "spearman(log mRNA, log protein)": pd.Series(np.log1p(gx / lib * 1e4)).corr(pd.Series(np.log1p(px)), method="spearman")})
pd.DataFrame(rows).set_index("gene/protein").round(2)

# %%
fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
for a_, g, p in [(ax[0], "CD8A", "CD8"), (ax[1], "CD4", "CD4")]:
    gx = X[:, genes.index(g)].toarray().ravel(); px = ra[:, rn.index(p)]
    jit = np.random.default_rng(0).uniform(-0.25, 0.25, gx.size)
    a_.scatter(gx + jit, np.log1p(px), s=8, alpha=0.5, color=nb.BLUE)
    a_.set_xlabel(f"{g} mRNA UMIs (jittered)"); a_.set_ylabel(f"log1p {p} protein counts")
    a_.set_title(f"{g}: mRNA counts vs protein")
plt.tight_layout(); fig.savefig(EXP / "figures" / "00_mrna_vs_protein.png", dpi=130); plt.show()

# %% [markdown]
# **Observation 3.** For CD4, mRNA is detected in 11 % of cells (mean 0.16
# UMIs) while the protein separates two populations by ~100-fold (median 4,
# 90th percentile 398). Most CD4-protein-high cells have **zero** CD4 mRNA.
# CD8 is the best case for RNA (detected in 44 %) and still much clearer as
# protein. A masked CD4 RNA token is mostly a 0-or-1 count draw; a masked
# CD4 protein token is close to a deterministic readout of the cell's state.
#
# The B-cell and monocyte antibodies (CD19, B220, CD14) are weak in this
# sample (90th percentile ≤ 8 counts), so not every protein is informative.
#
# **Implication for RQ1.** Protein tokens should carry a larger identity
# budget per token. But only a few antibodies are strong; many are weak
# or uninformative in a given sample. The budget per protein token
# averaged over the whole panel may be modest. Notebook 01 measures it.
#
# **Next.** Notebook 01: the budget per modality.
