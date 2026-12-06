"""Evaluate spatial integration, cross-slide transfer, and expression-module autocorrelation."""
import sys
import json
import time
import traceback
import zlib
from pathlib import Path

import numpy as np
import pandas as pd
import anndata as ad
import scanpy as sc
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy import sparse
from sklearn.neighbors import NearestNeighbors, KNeighborsClassifier
from sklearn.metrics import balanced_accuracy_score
from statsmodels.stats.multitest import multipletests

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from rigorous_common import evaluate_embedding, leiden_labels

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision1_final/spatial")
FIGS = BASE / "figures"
FIGS.mkdir(exist_ok=True)
PROGRAMS = ["SPP1_TAM", "C1QC_TAM", "CAF_Remodeling", "T_Cell_Exhaustion"]


def spatial_coherence(labels, obs, coords, k=6):
    rows = []
    for slide in obs["slide"].unique():
        mask = (obs["slide"].values == slide)
        xy = coords[mask]
        lab = labels[mask]
        nn = NearestNeighbors(n_neighbors=min(k + 1, len(xy))).fit(xy)
        _, ind = nn.kneighbors(xy)
        same = (lab[ind[:, 1:]] == lab[:, None]).mean()
        rows.append({"slide": slide, "coherence": float(same), "n_spots": len(xy)})
    return pd.DataFrame(rows)


def cross_slide_transfer(X, meta):
    rows = []
    rng = np.random.default_rng(0)
    for cancer in meta["Cancer_Type"].unique():
        slides = meta.loc[meta["Cancer_Type"] == cancer, "slide"].unique()
        if len(slides) != 2:
            continue
        for source, target in [(slides[0], slides[1]), (slides[1], slides[0])]:
            src = np.where((meta["slide"].values == source))[0]
            dst = np.where((meta["slide"].values == target))[0]
            if len(src) > 5000:
                src = rng.choice(src, 5000, replace=False)
            if len(dst) > 5000:
                dst = rng.choice(dst, 5000, replace=False)
            common = sorted(set(meta["Reference_CellType"].iloc[src]) & set(meta["Reference_CellType"].iloc[dst]))
            dst = dst[meta["Reference_CellType"].iloc[dst].isin(common).values]
            clf = KNeighborsClassifier(n_neighbors=15, weights="distance")
            clf.fit(X[src], meta["Reference_CellType"].iloc[src])
            pred = clf.predict(X[dst])
            score = balanced_accuracy_score(meta["Reference_CellType"].iloc[dst], pred)
            rows.append({"cancer_type": cancer, "source": source, "target": target,
                         "balanced_accuracy": score, "n_train": len(src), "n_test": len(dst)})
    return pd.DataFrame(rows)


def morans_i(score, xy, k=6, permutations=199, seed=0):
    n = len(score)
    nn = NearestNeighbors(n_neighbors=min(k + 1, n)).fit(xy)
    _, ind = nn.kneighbors(xy)
    rows = np.repeat(np.arange(n), ind.shape[1] - 1)
    cols = ind[:, 1:].ravel()
    W = sparse.csr_matrix((np.ones(len(rows)), (rows, cols)), shape=(n, n))
    z = np.asarray(score, float) - np.mean(score)
    denom = float(z @ z)
    if denom <= 1e-12:
        return np.nan, np.nan
    def calc(v):
        return float((n / W.sum()) * (v @ (W @ v)) / (v @ v))
    observed = calc(z)
    rng = np.random.default_rng(seed)
    perm = np.array([calc(rng.permutation(z)) for _ in range(permutations)])
    p = (1 + np.sum(np.abs(perm) >= abs(observed))) / (permutations + 1)
    return observed, p


def plot_domains(adata, X, labels, method):
    coords = np.asarray(adata.obsm["spatial_raw"])
    fig, axes = plt.subplots(2, 4, figsize=(16, 8))
    for ax, slide in zip(axes.ravel(), adata.obs["slide"].unique()):
        mask = (adata.obs["slide"].values == slide)
        codes = pd.factorize(labels[mask])[0]
        ax.scatter(coords[mask, 0], coords[mask, 1], c=codes, s=3, cmap="tab20", rasterized=True)
        ax.set_title(slide, fontsize=11)
        ax.invert_yaxis(); ax.set_aspect("equal"); ax.set_xticks([]); ax.set_yticks([])
    fig.tight_layout()
    fig.savefig(FIGS / f"spatial_domains_{method}.pdf", dpi=300, bbox_inches="tight")
    fig.savefig(FIGS / f"spatial_domains_{method}.png", dpi=300, bbox_inches="tight")
    plt.close(fig)


def main():
    adata = ad.read_h5ad(BASE / "spatial_adata.h5ad")
    meta = adata.obs.copy()
    meta["Reference_CellType"] = meta["Marker_Compartment"].astype(str)
    coords = np.asarray(adata.obsm["spatial_raw"])

    # Expression-only spatial-program evidence; independent of all embeddings.
    moran_rows = []
    for slide in adata.obs["slide"].unique():
        mask = np.where(adata.obs["slide"].values == slide)[0]
        for program in PROGRAMS:
            observed, p = morans_i(adata.obs[program].values[mask], coords[mask],
                                   seed=zlib.crc32(f"{slide}|{program}".encode()))
            moran_rows.append({"slide": slide, "cancer_type": adata.obs["Cancer_Type"].iloc[mask[0]],
                               "program": program, "Morans_I": observed, "permutation_p": p,
                               "n_spots": len(mask), "n_permutations": 199})
    moran = pd.DataFrame(moran_rows)
    moran["BH_q"] = multipletests(moran["permutation_p"], method="fdr_bh")[1]
    moran.to_csv(BASE / "spatial_program_morans_i.csv", index=False)

    for program in PROGRAMS:
        fig, axes = plt.subplots(2, 4, figsize=(16, 8))
        values = adata.obs[program].values
        vmin, vmax = np.percentile(values, [2, 98])
        for ax, slide in zip(axes.ravel(), adata.obs["slide"].unique()):
            mask = (adata.obs["slide"].values == slide)
            im = ax.scatter(coords[mask, 0], coords[mask, 1], c=values[mask], s=3,
                            cmap="viridis", vmin=vmin, vmax=vmax, rasterized=True)
            ax.set_title(slide, fontsize=11); ax.invert_yaxis(); ax.set_aspect("equal")
            ax.set_xticks([]); ax.set_yticks([])
        fig.colorbar(im, ax=axes.ravel().tolist(), shrink=0.6, label="Module score")
        fig.savefig(FIGS / f"spatial_program_{program}.pdf", dpi=300, bbox_inches="tight")
        fig.savefig(FIGS / f"spatial_program_{program}.png", dpi=300, bbox_inches="tight")
        plt.close(fig)

    rows, transfer_rows, coherence_rows, strata = [], [], [], []
    files = sorted((BASE / "runs").glob("emb_*.npy"))
    seurat = BASE / "seurat_input/seurat_rpca_embedding.csv"
    for path in files + ([seurat] if seurat.exists() else []):
        method = "Seurat-RPCA" if path == seurat else path.stem[4:]
        try:
            X = pd.read_csv(path, index_col=0).loc[meta.index].values if path == seurat else np.load(path)
            result, per = evaluate_embedding(X, meta, "spatial", method, k=15)
            labels = leiden_labels(X, resolution=1.0, k=15)
            coh = spatial_coherence(labels, meta, coords)
            coh["method"] = method
            transfer = cross_slide_transfer(X, meta)
            transfer["method"] = method
            result["spatial_coherence"] = coh["coherence"].mean()
            result["cross_slide_balanced_accuracy"] = transfer["balanced_accuracy"].mean()
            rows.append(result); coherence_rows.append(coh); transfer_rows.append(transfer); strata.append(per)
            plot_domains(adata, X, labels, method)
            pd.DataFrame(rows).to_csv(BASE / "spatial_metrics.csv", index=False)
            pd.concat(coherence_rows, ignore_index=True).to_csv(BASE / "spatial_coherence_per_slide.csv", index=False)
            pd.concat(transfer_rows, ignore_index=True).to_csv(BASE / "spatial_cross_slide_transfer.csv", index=False)
            pd.concat(strata, ignore_index=True).to_csv(BASE / "spatial_stratified_batch_metrics.csv", index=False)
            print(json.dumps(result, indent=2), flush=True)
        except Exception:
            print("FAILED", method, flush=True); traceback.print_exc()
    print("SPATIAL EVALUATION DONE", flush=True)


if __name__ == "__main__":
    main()
