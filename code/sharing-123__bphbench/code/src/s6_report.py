"""Step 6: figures from benchmark outputs (UMAPs by lineage/study, metric bars, perturbation plot)."""
import anndata as ad
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc

from .common import H5AD, OUT

N_UMAP = 15000


def umaps():
    a = ad.read_h5ad(H5AD / "combined.h5ad", backed="r")
    z = np.load(OUT / "embeddings_all.npz")
    obs = a.obs.iloc[: z[z.files[0]].shape[0]].copy()
    rng = np.random.default_rng(0)
    idx = np.sort(rng.choice(len(obs), size=min(N_UMAP, len(obs)), replace=False))
    names = z.files
    fig, ax = plt.subplots(2, len(names), figsize=(4.6 * len(names), 9))
    for j, n in enumerate(names):
        b = ad.AnnData(X=np.zeros((len(idx), 1), dtype=np.float32), obs=obs.iloc[idx][["lineage", "study"]].copy())
        b.obsm["X_e"] = z[n][idx]
        sc.pp.neighbors(b, use_rep="X_e", n_neighbors=15, metric="cosine", random_state=0)
        sc.tl.umap(b, random_state=0)
        for i, col in enumerate(("lineage", "study")):
            sc.pl.umap(b, color=col, ax=ax[i, j], show=False, s=3, legend_loc="right margin" if j == len(names) - 1 else None,
                       title=f"{n.replace('_', ' ')} - {col}", frameon=False)
    fig.tight_layout()
    fig.savefig(OUT / "fig_umaps.png", dpi=150)


def bars():
    s = pd.read_csv(OUT / "benchmark_summary.csv", index_col=0)
    cols = [("macro_f1_lineage", "LOSO macro-F1 (lineage)"), ("macro_f1_epi_subtype", "LOSO macro-F1 (epithelial subtype)"),
            ("study_mixing", "Study mixing (0-1)"), ("leiden_ARI", "Leiden ARI vs lineage")]
    fig, ax = plt.subplots(1, len(cols), figsize=(4.2 * len(cols), 4), sharey=True)
    for a_, (c, t) in zip(ax, cols):
        a_.barh(range(len(s)), s[c].values, color="#4c72b0")
        a_.set_title(t, fontsize=10)
        a_.set_xlim(0, 1)
        a_.invert_yaxis()
    ax[0].set_yticks(range(len(s)))
    ax[0].set_yticklabels(s.index, fontsize=8)
    fig.tight_layout()
    fig.savefig(OUT / "fig_benchmark_bars.png", dpi=150)


def perturb():
    p = OUT / "perturbation_deletion.csv"
    if not p.exists():
        return
    d = pd.read_csv(p).dropna(subset=["excess_shift"]).sort_values("excess_shift")
    fig, ax = plt.subplots(figsize=(6, 0.35 * len(d) + 1.5))
    ax.barh(d.gene, d.excess_shift, color=np.where(d.fdr_bh < 0.05, "#c44e52", "#999999"))
    ax.axvline(0, color="k", lw=0.8)
    ax.set_xlabel("Excess cosine shift vs rank-matched random deletion (red: FDR<0.05)")
    fig.tight_layout()
    fig.savefig(OUT / "fig_perturbation.png", dpi=150)


if __name__ == "__main__":
    umaps()
    bars()
    perturb()
    print("figures written to", OUT)
