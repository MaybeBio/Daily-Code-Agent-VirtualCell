"""A1 recon: describe the atlas and write the raw facts to docs/recon_raw.md.

Usage:
    python3 src/00_recon.py [path/to/atlas.h5ad]

The human summary (which column is which) lives in docs/recon.md.
"""
from __future__ import annotations

import sys

import h5py
import numpy as np
import scanpy as sc

PATH = sys.argv[1] if len(sys.argv) > 1 else "data/IBDverse_TI_atlas_300k_cells.h5ad"
OUT = "docs/recon_raw.md"


def block(title: str, body: object) -> str:
    return f"\n## {title}\n```\n{body}\n```\n"


def describe_matrix(x) -> str:
    sample = x[:2000]
    data = sample.data if hasattr(sample, "data") else np.asarray(sample)
    data = np.asarray(data)
    is_int = bool(np.all(np.mod(data, 1) == 0))
    head = x[:5, :10]
    head = head.toarray() if hasattr(head, "toarray") else np.asarray(head)
    return (f"type={type(sample).__name__} dtype={data.dtype} min={data.min():.4g} "
            f"max={data.max():.4g} integers={is_int} (first 2000 cells)\n{head}")


def write_subsets(adata) -> None:
    """data/{fibroblasts,macrophages,monocytes}.h5ad, raw counts kept."""
    label = adata.obs["label"].astype(str)
    for name, mask in {"fibroblasts": label == "Fibroblasts",
                       "macrophages": label.str.startswith("Macrophages"),
                       "monocytes": label.str.startswith("Monocytes")}.items():
        sub = adata[mask.values].to_memory()
        sub.write_h5ad(f"data/{name}.h5ad", compression="gzip")
        print(f"data/{name}.h5ad: {sub.shape}")


def main() -> None:
    adata = sc.read_h5ad(PATH, backed="r")
    out = ["# Recon (raw output of src/00_recon.py)\n"]
    out.append(block("1. shape", adata.shape))

    cols = "\n".join(f"{c}: {adata.obs[c].dtype}, {adata.obs[c].nunique()} unique"
                     for c in adata.obs.columns)
    out.append(block("2. obs columns", cols))
    for c in adata.obs.columns:
        if adata.obs[c].nunique() < 60:
            out.append(block(f"value_counts: {c}", adata.obs[c].value_counts(dropna=False).to_string()))

    out.append(block("6. var.head()", adata.var.head(10).T.to_string()))
    out.append(block("var_names / var columns",
                     f"{list(adata.var_names[:10])}\n{list(adata.var.columns)}"))

    with h5py.File(PATH, "r") as f:
        out.append(block("7. file keys", {k: list(f[k].keys()) if hasattr(f[k], "keys") else "dataset"
                                          for k in f.keys()}))
    out.append(block("7. X", describe_matrix(adata.X)))
    for name in adata.layers.keys():
        out.append(block(f"7. layer {name}", describe_matrix(adata.layers[name])))
    if adata.raw is not None:
        out.append(block("7. raw.X", describe_matrix(adata.raw.X)))
    else:
        out.append(block("7. raw", "adata.raw is None"))

    text = "".join(out)
    with open(OUT, "w") as fh:
        fh.write(text)
    print(text)
    write_subsets(adata)


if __name__ == "__main__":
    main()
