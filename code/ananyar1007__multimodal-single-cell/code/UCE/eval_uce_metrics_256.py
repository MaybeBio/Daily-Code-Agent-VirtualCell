import scanpy as sc
import numpy as np
from sklearn.decomposition import PCA
from sklearn.neighbors import NearestNeighbors
from sklearn.metrics import silhouette_score

path = "/home/ananyar7/orcd/pool/optimuskg/results/hao_pbmc/uce33/hao_30k_uce_input_uce_adata.h5ad"

print("Loading UCE output...")
adata = sc.read_h5ad(path)

X = np.asarray(adata.obsm["X_uce"])
print("UCE embeddings:", X.shape)

print("Running PCA -> 256D...")
X256 = PCA(n_components=256, random_state=42).fit_transform(X)

print("Finding 30 nearest neighbors...")
nn = NearestNeighbors(n_neighbors=31, metric="euclidean")
nn.fit(X256)
indices = nn.kneighbors(return_distance=False)[:, 1:]

for level in ["celltype.l1", "celltype.l2", "celltype.l3"]:

    labels = adata.obs[level].astype(str).to_numpy()

    # Neighbor purity
    neighbor_labels = labels[indices]
    purity = np.mean(neighbor_labels == labels[:, None])

    # Silhouette
    sil = silhouette_score(X256, labels, metric="euclidean")

    print(
        f"{level}: "
        f"neighbor_purity={purity:.6f}, "
        f"silhouette={sil:.6f}"
    )
