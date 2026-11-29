import scanpy as sc
import numpy as np
import matplotlib.pyplot as plt
from sklearn.decomposition import PCA
import umap

path = "/home/ananyar7/orcd/pool/optimuskg/results/hao_pbmc/uce33/hao_30k_uce_input_uce_adata.h5ad"
outdir = "/home/ananyar7/orcd/pool/optimuskg/results/hao_pbmc/uce33"

print("Loading UCE embeddings...")
adata = sc.read_h5ad(path)

X = np.asarray(adata.obsm["X_uce"])

print("UCE shape:", X.shape)

# --------------------------------------------------
# PCA: UCE embedding -> 256D
# --------------------------------------------------
print("Running PCA -> 256D...")
X256 = PCA(
    n_components=256,
    random_state=42
).fit_transform(X)

print("PCA shape:", X256.shape)

# --------------------------------------------------
# UMAP: PCA 256D -> 2D
# Same settings as TranscriptFormer
# --------------------------------------------------
print("Running UMAP 256D -> 2D...")

reducer = umap.UMAP(
    n_components=2,
    n_neighbors=30,
    min_dist=0.3,
    metric="euclidean",
    random_state=42
)

X_umap = reducer.fit_transform(X256)

print("UMAP shape:", X_umap.shape)

# Save coordinates so we don't need to recompute UMAP
np.save(f"{outdir}/uce_PCA256_UMAP.npy", X_umap)
print("Saved UMAP coordinates")

# --------------------------------------------------
# Plot L1 / L2 / L3
# --------------------------------------------------
def make_umap_plot(level):
    labels = adata.obs[f"celltype.{level.lower()}"].astype(str).to_numpy()

    plt.figure(figsize=(10, 7))

    for label in sorted(np.unique(labels)):
        mask = labels == label

        plt.scatter(
            X_umap[mask, 0],
            X_umap[mask, 1],
            s=3,
            alpha=0.6,
            label=label
        )

    plt.xlabel("UMAP1")
    plt.ylabel("UMAP2")
    plt.title(f"Hao PBMC — UCE-33 — PCA256 → UMAP — {level} cell types")

    plt.legend(
        markerscale=3,
        fontsize=7,
        bbox_to_anchor=(1.02, 1),
        loc="upper left"
    )

    plt.tight_layout()

    outfile = f"{outdir}/uce_PCA256_UMAP_{level}.png"

    plt.savefig(
        outfile,
        dpi=300,
        bbox_inches="tight"
    )

    plt.close()

    print("Saved:", outfile)


make_umap_plot("L1")
make_umap_plot("L2")
make_umap_plot("L3")

print("DONE")
