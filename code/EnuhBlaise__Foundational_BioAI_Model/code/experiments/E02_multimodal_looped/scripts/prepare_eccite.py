#!/usr/bin/env python3
"""Real multimodal data: ECCITE-seq PBMC (Mimitou et al. 2019), CiteFuse subset.

Source file
    https://raw.githubusercontent.com/SydneyBioX/CiteFuse/master/data/CITEseq_example.rda
    A list of three integer count matrices for the same 500 cells:
    RNA (19,521 genes), ADT (49 antibodies incl. 2 isotype controls),
    HTO (4 sample hashtags).

Steps (all unsupervised; written down so they can be audited)
    1. Parse the R sparse matrices (``rdata``; no R needed).
    2. Hashtag demultiplexing: CLR across cells per hashtag; a hashtag is
       positive in a cell when its CLR exceeds the Otsu threshold of that
       hashtag's distribution.  Singlets (exactly one positive) keep their
       hashtag as ``sample``; doublets and negatives are removed.
    3. RNA QC: >= 200 detected genes.
    4. Three label sets from Leiden clustering (resolution 0.8, 15-NN):
       ``label_rna``  RNA only (log CP10K, 2,000 HVGs, 20 PCs);
       ``label_adt``  protein only (CLR, isotypes removed, 15 PCs);
       ``label_joint`` both, each block scaled to unit total variance.
       ``cell_type`` = ``label_joint`` with cluster names assigned from
       protein and RNA marker means (table printed; mapping chosen by
       inspection and frozen in ``JOINT_NAMES`` after the first run).

Usage:  python -I prepare_eccite.py <CITEseq_example.rda> <out.h5ad>
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp

# Frozen after inspecting the marker table of the first run (protein CLR and
# RNA means per joint cluster; see notebook 00):
#   0 CD11b/CD11c/HLA-DR protein high, LYZ/CD14 RNA      -> myeloid
#   1 CD4 protein, IL7R, CD27, CD62L                      -> CD4 T
#   2 CD8 protein, NKG7/GNLY high, CD45RA                 -> CD8 T cytotoxic
#   3 CD8 intermediate, IL7R + NKG7/GNLY, CD27            -> CD8 T IL7R+ (memory-like)
#   4 CD8, CCR7, IL7R, CD27/CD62L high, no NKG7          -> CD8 T naive
#   5 CD11b+, NKG7/GNLY high, TRDC, low CD8               -> NK / gd T
#   6 CD19 / HLA-DR protein, MS4A1/CD79A RNA              -> B
JOINT_NAMES = {"0": "myeloid", "1": "CD4_T", "2": "CD8_T_cytotoxic", "3": "CD8_T_IL7R",
               "4": "CD8_T_naive", "5": "NK_gdT", "6": "B"}


def load_rda(path):
    import rdata
    conv = rdata.conversion.convert(rdata.parser.parse_file(path))["CITEseq_example"]
    out = {}
    for k, v in conv.items():
        a = vars(v)
        M = sp.csc_matrix((np.asarray(a["x"]), np.asarray(a["i"]), np.asarray(a["p"])),
                          shape=tuple(np.asarray(a["Dim"])))
        out[k] = (M.T.tocsr().astype(np.float32), [str(s) for s in a["Dimnames"][0]],
                  [str(s) for s in a["Dimnames"][1]])
    return out


def otsu(x):
    xs = np.sort(x)
    best, thr = -1, xs[0]
    for t in np.unique(np.quantile(xs, np.linspace(0.05, 0.95, 91))):
        a, b = xs[xs <= t], xs[xs > t]
        if a.size and b.size:
            v = a.size * b.size * (a.mean() - b.mean()) ** 2
            if v > best:
                best, thr = v, t
    return thr


def clr_cells(Y):
    L = np.log1p(Y)
    return L - L.mean(1, keepdims=True)


def leiden_labels(Z, seed=0, res=0.8):
    a = ad.AnnData(np.asarray(Z, dtype=np.float32))
    sc.pp.neighbors(a, n_neighbors=15, use_rep="X", random_state=seed)
    sc.tl.leiden(a, resolution=res, random_state=seed, flavor="igraph", n_iterations=2, directed=False)
    return a.obs["leiden"].astype(str).to_numpy()


def main(src, dst):
    d = load_rda(src)
    R, genes, cells = d["RNA"]
    A, prots, _ = d["ADT"]
    H, htos, _ = d["HTO"]
    genes = [g.replace("hg19_", "") for g in genes]
    A, H = A.toarray(), H.toarray()

    # 2. hashtags (CLR across cells, per hashtag)
    Lh = np.log1p(H)
    Hc = Lh - Lh.mean(0, keepdims=True)
    pos = np.stack([Hc[:, j] > otsu(Hc[:, j]) for j in range(H.shape[1])], 1)
    npos = pos.sum(1)
    sample = np.where(npos == 1, np.array(htos)[pos.argmax(1)], np.where(npos == 0, "negative", "doublet"))
    print("hashtag calls:", pd.Series(sample).value_counts().to_dict())

    keep = (npos == 1) & (np.diff(R.indptr) >= 200)
    R, A, H, sample = R[keep], A[keep], H[keep], sample[keep]
    cells = list(np.array(cells)[keep])
    print("cells kept:", keep.sum())

    # 4. three label sets
    rna = ad.AnnData(R.copy())
    sc.pp.normalize_total(rna, target_sum=1e4); sc.pp.log1p(rna)
    sc.pp.highly_variable_genes(rna, n_top_genes=2000)
    Zr = sc.pp.pca(rna[:, rna.var.highly_variable].X.toarray(), n_comps=20, random_state=0)
    iso = np.array([p.startswith("IgG") for p in prots])
    Ac = clr_cells(A[:, ~iso])
    Ac = (Ac - Ac.mean(0)) / (Ac.std(0) + 1e-6)
    Za = sc.pp.pca(Ac, n_comps=15, random_state=0)
    sc_r, sc_a = Zr / np.sqrt((Zr ** 2).sum(1).mean()), Za / np.sqrt((Za ** 2).sum(1).mean())
    lab = {"label_rna": leiden_labels(Zr), "label_adt": leiden_labels(Za),
           "label_joint": leiden_labels(np.concatenate([sc_r, sc_a], 1))}
    from sklearn.metrics import adjusted_rand_score as ari
    for a_ in lab:
        for b_ in lab:
            if a_ < b_:
                print(f"ARI {a_} vs {b_}: {ari(lab[a_], lab[b_]):.2f}")

    # marker table for naming joint clusters
    show_p = ["CD4", "CD8", "CD3", "CD19", "B220 (CD45R)", "CD14", "CD11b", "CD11c", "CD16", "CD56",
              "MHCII (HLA-DR)", "CD45RA", "CD45RO", "CCR7", "CD62L", "IL7Ralpha (CD127)", "CD27", "TCRg"]
    show_g = ["CD8A", "CD4", "IL7R", "CCR7", "MS4A1", "CD79A", "LYZ", "CD14", "FCGR3A", "NKG7", "GNLY", "FOXP3", "TRDC"]
    Acl = clr_cells(A)
    rn = np.asarray(rna.X.todense())
    tab = pd.DataFrame({p: pd.Series(Acl[:, prots.index(p)]).groupby(lab["label_joint"]).mean() for p in show_p})
    tg = pd.DataFrame({g: pd.Series(rn[:, genes.index(g)]).groupby(lab["label_joint"]).mean() for g in show_g if g in genes})
    tab["n"] = pd.Series(lab["label_joint"]).value_counts()
    pd.set_option("display.width", 250); pd.set_option("display.max_columns", 40)
    print(tab.round(2)); print(tg.round(2))

    names = JOINT_NAMES or {}
    ct = np.array([names.get(c, f"cluster_{c}") for c in lab["label_joint"]])
    obs = pd.DataFrame({"cell_type": ct, **lab, "sample": sample, "donor_id": sample,
                        "batch_id": "eccite_control", "study_id": "mimitou2019", "assay": "ECCITE-seq",
                        "tissue": "blood"}, index=cells)
    out = ad.AnnData(X=R, obs=obs, var=pd.DataFrame(index=pd.Index(genes).astype(str)))
    out.var_names_make_unique()
    out.obsm["adt"] = A.astype(np.float32)
    out.obsm["hto"] = H.astype(np.float32)
    out.uns["adt_names"] = np.array(prots)
    out.uns["hto_names"] = np.array(htos)
    out.uns["provenance"] = ("ECCITE-seq PBMC control (Mimitou et al. 2019, Nat Methods), CiteFuse "
                             "CITEseq_example; labels: Leiden on RNA/ADT/joint, names by markers")
    out.write_h5ad(dst, compression="gzip")
    print("wrote", dst, out)


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
