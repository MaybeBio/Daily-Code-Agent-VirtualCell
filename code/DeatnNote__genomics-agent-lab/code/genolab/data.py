"""Real datasets (all downloaded from GitHub mirrors, see README):

  airway     bulk RNA-seq of human airway smooth-muscle cells from 4 donors, each untreated and treated
             with dexamethasone (Himes et al., PLoS One 2014; GEO GSE52778). 8 samples x 38,694 genes.
  pbmc3k     10x Genomics single-cell RNA-seq of 2,700 peripheral blood mononuclear cells from a healthy
             donor, filtered to 2,638 cells and annotated into 8 cell types by Louvain clustering
             (the standard Scanpy tutorial object, mirrored in the cellxgene repository).
  annotation Ensembl GRCh38 gene annotation (symbol, chromosome, biotype, description).
"""
from __future__ import annotations

from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"


@lru_cache(maxsize=1)
def annotation() -> pd.DataFrame:
    g = pd.read_csv(RAW / "annotables_grch38.csv", dtype={"chr": str})
    return g.drop_duplicates("ensgene")


@lru_cache(maxsize=1)
def airway() -> tuple[pd.DataFrame, pd.DataFrame]:
    counts = pd.read_csv(RAW / "airway_scaledcounts.csv").set_index("ensgene")
    meta = pd.read_csv(RAW / "airway_metadata.csv").set_index("id").rename(columns={"celltype": "donor"})
    return counts.round().astype(int), meta.loc[counts.columns]


@lru_cache(maxsize=1)
def pbmc():
    import anndata as ad
    import warnings
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        a = ad.read_h5ad(RAW / "pbmc3k.h5ad")
    # .raw holds log-normalised expression for all 13,714 genes; .X is the scaled 1,838-gene matrix
    full = a.raw.to_adata()
    full.obs = a.obs.copy()
    full.obs["cell_type"] = full.obs["louvain"].astype(str)
    return full
