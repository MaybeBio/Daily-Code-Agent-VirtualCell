#!/usr/bin/env python3
"""Real data: recover raw UMI counts for 10x PBMC 3k.

Source file
    https://raw.githubusercontent.com/chanzuckerberg/cellxgene/main/example-dataset/pbmc3k.h5ad
    (the processed scanpy PBMC3k tutorial object, shipped as cellxgene's
    example dataset; original data: 10x Genomics, "3k PBMCs from a Healthy
    Donor", Chromium v1).

That file stores log1p(CP10K) values in ``.raw.X`` for 2,638 QC-passed cells
and 13,714 genes, and the Louvain cell-type annotation of the scanpy tutorial.
Each cell's smallest non-zero value corresponds to exactly one UMI, so

    counts = expm1(raw) / min_nonzero(expm1(raw))   (per cell)

recovers the integer counts.  The script checks integrality (max deviation
must be < 1e-3) and refuses to write the file otherwise.

Usage:  python prepare_pbmc3k.py <downloaded.h5ad> <out.h5ad>
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp


def main(src: str, dst: str) -> None:
    a = ad.read_h5ad(src)
    R = a.raw.X
    R = R.toarray() if sp.issparse(R) else np.asarray(R)
    E = np.expm1(R.astype(np.float64))
    unit = np.where(E > 0, E, np.inf).min(1)
    C = E / unit[:, None]
    dev = float(np.abs(C - np.round(C)).max())
    if dev > 1e-3:
        raise SystemExit(f"counts not recoverable: max deviation from integer {dev}")
    C = np.round(C).astype(np.float32)
    obs = pd.DataFrame({
        "cell_type": a.obs["louvain"].astype(str).to_numpy(),
        "donor_id": "pbmc3k_donor",          # one healthy donor (10x)
        "batch_id": "pbmc3k_run",            # one Chromium run
        "study_id": "10x_pbmc3k",
        "assay": "10x_3p_v1",
        "tissue": "blood",
    }, index=a.obs_names.astype(str))
    var = pd.DataFrame(index=a.raw.var_names.astype(str))
    out = ad.AnnData(X=sp.csr_matrix(C), obs=obs, var=var)
    out.uns["provenance"] = ("10x Genomics PBMC 3k (Chromium v1), counts recovered from "
                             "cellxgene example-dataset/pbmc3k.h5ad; labels = scanpy tutorial Louvain")
    out.uns["count_recovery_max_deviation"] = dev
    out.write_h5ad(dst, compression="gzip")
    lib = C.sum(1)
    print(f"wrote {dst}: {out.n_obs} cells x {out.n_vars} genes | max dev {dev:.2e} | "
          f"median depth {np.median(lib):.0f} | sparsity {100 * (1 - (C > 0).mean()):.1f}%")


if __name__ == "__main__":
    main(sys.argv[1], sys.argv[2])
