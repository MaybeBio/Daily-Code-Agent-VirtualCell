#!/usr/bin/env python3
"""Prepare a CELLxGENE h5ad for UCE: raw counts in X, gene symbols as var_names.

usage: gb_prep_cellxgene.py <in.h5ad> <out.h5ad> [max_cells]
"""
import sys
import numpy as np
import scanpy as sc


def main():
    if len(sys.argv) < 3:
        print(__doc__)
        return 2
    src, dst = sys.argv[1], sys.argv[2]
    max_cells = int(sys.argv[3]) if len(sys.argv) > 3 else 0

    ad = sc.read_h5ad(src)
    print("loaded:", ad.shape, "| var cols:", list(ad.var.columns)[:6])

    # raw counts: prefer .raw when X looks normalised
    def looks_counts(m):
        d = m[:50].toarray() if hasattr(m, "toarray") else np.asarray(m[:50])
        return float(np.nanmax(d)) > 30 or np.allclose(d, np.round(d))

    src_layer = "X"
    if ad.raw is not None and looks_counts(ad.raw.X) and not looks_counts(ad.X):
        ad = sc.AnnData(X=ad.raw.X.copy(), obs=ad.obs.copy(),
                        var=ad.raw.var.copy())
        src_layer = "raw.X"
    elif "counts" in ad.layers and not looks_counts(ad.X):
        ad.X = ad.layers["counts"].copy()
        src_layer = "layers['counts']"

    # gene symbols
    for col in ("feature_name", "gene_symbol", "gene_symbols", "symbol"):
        if col in ad.var.columns:
            sym = ad.var[col].astype(str).values
            ad.var["ensembl_id"] = ad.var.index.astype(str)
            ad.var.index = sym
            break
    ad.var_names_make_unique()

    if max_cells and ad.n_obs > max_cells:
        sc.pp.subsample(ad, n_obs=max_cells, random_state=0)

    print("using:", src_layer, "| shape:", ad.shape,
          "| example vars:", list(ad.var_names[:5]))
    ad.write_h5ad(dst, compression="gzip")
    print("wrote", dst)


if __name__ == "__main__":
    sys.exit(main())
