"""Differential expression on the airway data: dexamethasone vs control, paired by donor (PyDESeq2)."""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

from .data import ROOT, airway, annotation

CACHE = ROOT / "results" / "airway_de.csv"


def run_de(force: bool = False) -> pd.DataFrame:
    if CACHE.exists() and not force:
        return pd.read_csv(CACHE)
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats
    counts, meta = airway()
    keep = counts.sum(axis=1) >= 10
    dds = DeseqDataSet(counts=counts[keep].T, metadata=meta[["dex", "donor"]], design="~donor + dex", quiet=True)
    dds.deseq2()
    st = DeseqStats(dds, contrast=["dex", "treated", "control"], quiet=True)
    st.summary()
    res = st.results_df.reset_index().rename(columns={"index": "ensgene", "log2FoldChange": "log2fc"})
    res = res.rename(columns={res.columns[0]: "ensgene"})
    ann = annotation()[["ensgene", "symbol", "chr", "biotype"]]
    res = res.merge(ann, on="ensgene", how="left")
    CACHE.parent.mkdir(exist_ok=True)
    res.to_csv(CACHE, index=False)
    return res
