"""WGCNA modules from a context's own control cells.

Three forms of the module idea have already been scored and lost: curated sets
(pds 0.594 against the lookup's 0.801), a rank-100 SVD of the K562 response
matrix, and covariation across CCLE lines (pds 0.123). What none of them had is
WGCNA's actual construction -- a soft-thresholded adjacency chosen for
scale-free topology, then topological overlap, which groups genes that share
neighbours rather than genes that merely correlate.

Built here on the line's own control cells, so the modules are line-specific,
and then used exactly as the earlier bases were: project the K562 response onto
the modules and reconstruct, which is the step that decides whether module
structure carries the response or destroys it.
"""
import sys
import numpy as np
import anndata as ad
import scipy.sparse as sp
from pathlib import Path
from scipy.cluster.hierarchy import linkage, fcluster
from scipy.spatial.distance import squareform

PROC = Path("data/proc")
NGENE = int(sys.argv[1]) if len(sys.argv) > 1 else 5000
LINE = sys.argv[2] if len(sys.argv) > 2 else "jurkat"


def soft_threshold_beta(C: np.ndarray, betas=(1, 2, 3, 4, 6, 8, 10, 12)) -> int:
    """WGCNA's criterion: the smallest power whose connectivity distribution is
    closest to scale-free, measured as the R^2 of log10(p(k)) on log10(k)."""
    best, bb = -1.0, betas[0]
    for b in betas:
        k = (np.abs(C) ** b).sum(1) - 1.0
        k = k[k > 0]
        if len(k) < 100:
            continue
        hist, edges = np.histogram(np.log10(k), bins=20)
        m = hist > 0
        x = ((edges[:-1] + edges[1:]) / 2)[m]
        y = np.log10(hist[m] / hist.sum())
        if len(x) < 5:
            continue
        r = np.corrcoef(x, y)[0, 1] ** 2
        slope = np.polyfit(x, y, 1)[0]
        score = r if slope < 0 else 0.0
        print(f"    beta {b:2d}: scale-free R2 {r:.3f}, slope {slope:+.2f}")
        if score > best:
            best, bb = score, b
    return bb


def main() -> None:
    A = ad.read_h5ad(f"data/proc/submission/real_{LINE}_k100_ce2_s1.0.h5ad")
    X = sp.csr_matrix(A[A.obs.target_gene == "non-targeting"].X).toarray().astype(np.float32)
    genes = A.var_names.astype(str).to_numpy()
    lib = X.sum(1, keepdims=True)
    Y = np.log1p(X * (1e4 / np.maximum(lib, 1)))
    v = Y.var(0)
    keep = np.argsort(-v)[:NGENE]
    genes = genes[keep]
    Y = Y[:, keep]
    Y = Y - Y.mean(0)
    Y /= (Y.std(0) + 1e-9)
    print(f"{LINE}: {Y.shape[0]} control cells, {len(genes)} most variable genes")

    C = (Y.T @ Y) / len(Y)
    np.fill_diagonal(C, 1.0)
    beta = soft_threshold_beta(C)
    print(f"  chosen soft-threshold power: {beta}")
    Adj = np.abs(C) ** beta
    np.fill_diagonal(Adj, 0.0)

    k = Adj.sum(1)
    L = Adj @ Adj                       # shared-neighbour counts
    denom = np.minimum.outer(k, k) + 1.0 - Adj
    TOM = (L + Adj) / np.maximum(denom, 1e-9)
    np.fill_diagonal(TOM, 1.0)
    d = 1.0 - TOM
    np.fill_diagonal(d, 0.0)
    d = (d + d.T) / 2
    print("  topological overlap built; clustering")

    Z = linkage(squareform(d, checks=False), method="average")
    for cut in (0.985, 0.99, 0.995):
        lab = fcluster(Z, t=cut, criterion="distance")
        sizes = np.bincount(lab)
        big = (sizes >= 20).sum()
        print(f"    cut {cut}: {lab.max()} clusters, {big} with >=20 genes, "
              f"largest {sizes.max()}")
    lab = fcluster(Z, t=0.99, criterion="distance")
    np.savez(PROC / f"wgcna_{LINE}_{NGENE}.npz", genes=genes, labels=lab, beta=beta)
    sizes = np.bincount(lab)
    print(f"  wrote wgcna_{LINE}_{NGENE}.npz: {(sizes >= 20).sum()} modules of >=20 genes, "
          f"{(sizes[lab] >= 20).sum()}/{len(genes)} genes assigned")


if __name__ == "__main__":
    main()
