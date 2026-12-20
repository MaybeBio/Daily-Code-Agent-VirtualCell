"""Packet C (Finn): % of cells expressing each gene, per cell-type group x CONDITION, on Modal.

    modal run src/71_pct_by_condition.py      # -> ref/pct_expressing_group_condition.csv

Same definition as data/pct_expressing.parquet in src/20_pseudobulk.py (fraction of the group's
cells with count > 0), split by condition. Cells are mapped to the 12 groups with
ref/celltype_groups.csv (category, label -> group), which 20_pseudobulk.py wrote, so the grouping
is identical. Reads the atlas already on the `biohack` volume; nothing is downloaded locally.
Used by the circuit experiment (b): expression filter on % of INFLAMED cells.
"""
import io

import modal

VOL_DIR = "/vol"
ATLAS_PATH = f"{VOL_DIR}/atlas/IBDverse_TI_atlas_300k_cells.h5ad"
OUT = "ref/pct_expressing_group_condition.csv"

app = modal.App("biohack-c-pct")
vol = modal.Volume.from_name("biohack")
image = (
    modal.Image.debian_slim(python_version="3.11")
    .pip_install("anndata", "pandas", "numpy", "scipy")
    .add_local_file("ref/celltype_groups.csv", "/root/ref/celltype_groups.csv")
)


@app.function(image=image, volumes={VOL_DIR: vol}, timeout=1800, cpu=4, memory=49152)
def pct_by_condition() -> str:
    import anndata as ad
    import numpy as np
    import pandas as pd

    a = ad.read_h5ad(ATLAS_PATH)
    grp = pd.read_csv("/root/ref/celltype_groups.csv")
    key = dict(zip(zip(grp.category.astype(str), grp.label.astype(str)), grp.group))
    obs = a.obs
    group = pd.Series([key.get(k) for k in zip(obs["category"].astype(str),
                                                obs["label"].astype(str))], index=obs.index)
    assert group.notna().all(), "cells with unmapped (category, label)"
    cond = obs["condition"].astype(str).values
    X = a.X.tocsr()
    X.data = (X.data > 0).astype(np.float32)
    genes = a.var["gene_ids"].astype(str).values
    rows, idx = [], []
    for g in sorted(group.unique()):
        for c in ("Healthy", "CD_uninflamed", "CD_inflamed"):
            m = ((group.values == g) & (cond == c))
            n = int(m.sum())
            v = np.asarray(X[m].mean(axis=0)).ravel() if n else np.zeros(len(genes))
            rows.append(v)
            idx.append((g, c, n))
    df = pd.DataFrame(np.vstack(rows), columns=genes)
    df.insert(0, "n_cells", [i[2] for i in idx])
    df.insert(0, "condition", [i[1] for i in idx])
    df.insert(0, "group", [i[0] for i in idx])
    print(df[["group", "condition", "n_cells"]].to_string(index=False))
    buf = io.StringIO()
    df.to_csv(buf, index=False, float_format="%.5g")
    return buf.getvalue()


@app.local_entrypoint()
def main():
    txt = pct_by_condition.remote()
    with open(OUT, "w", newline="") as f:
        f.write(txt)
    print("wrote", OUT)
