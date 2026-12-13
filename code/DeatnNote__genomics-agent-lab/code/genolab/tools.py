"""Read-only analysis tools over the real datasets. These are what the agent can call (via MCP).

Every tool returns plain JSON-able data and says explicitly when something is not in the data,
so an agent has no reason to guess.
"""
from __future__ import annotations

from functools import lru_cache

import numpy as np
import pandas as pd

from .data import ROOT, airway, annotation, pbmc
from .de import run_de

MARKERS_CACHE = ROOT / "results" / "pbmc_markers.csv"
PRIMARY_CHR = [str(i) for i in range(1, 23)] + ["X", "Y", "MT"]


# ---------- gene annotation ----------
def gene_info(symbol: str) -> dict:
    """Chromosome, position, strand, biotype and description of a gene (GRCh38)."""
    a = annotation()
    hit = a[a.symbol.str.upper() == str(symbol).upper()]
    if hit.empty:
        return {"found": False, "symbol": symbol}
    primary = hit.chr.isin(PRIMARY_CHR)  # prefer the primary assembly over patch/alt scaffolds
    r = hit[primary].iloc[0] if primary.any() else hit.iloc[0]
    return {"found": True, "symbol": r.symbol, "ensembl_id": r.ensgene, "chromosome": str(r.chr),
            "start": int(r.start), "end": int(r.end), "strand": int(r.strand), "biotype": r.biotype,
            "description": str(r.description).split(" [Source")[0], "n_ensembl_ids": int(len(hit))}


def search_genes(query: str, limit: int = 10) -> list[dict]:
    """Genes whose symbol starts with, or description contains, the query."""
    a = annotation()
    q = str(query).upper()
    m = a[a.symbol.fillna("").str.upper().str.startswith(q) | a.description.fillna("").str.upper().str.contains(q, regex=False)]
    return [{"symbol": r.symbol, "chromosome": str(r.chr), "biotype": r.biotype} for r in m.head(limit).itertuples()]


# ---------- airway bulk RNA-seq ----------
def airway_design() -> dict:
    """Samples of the airway experiment (dexamethasone vs control, 4 donors)."""
    _, meta = airway()
    return {"samples": meta.reset_index().rename(columns={"id": "sample"}).to_dict("records"),
            "contrast": "dexamethasone-treated vs control, paired by donor (DESeq2 design ~ donor + dex)",
            "drug": "dexamethasone", "cell_type": "airway smooth muscle cells"}


@lru_cache(maxsize=1)
def _de():
    """One row per gene symbol (its most-expressed Ensembl ID); unannotated IDs kept as-is."""
    d = run_de().sort_values("baseMean", ascending=False)
    named = d[d.symbol.notna()].drop_duplicates("symbol")
    return pd.concat([named, d[d.symbol.isna()]]).reset_index(drop=True)


def airway_de_gene(symbol: str) -> dict:
    """Differential-expression result (dexamethasone vs control) for one gene."""
    d = _de()
    hit = d[d.symbol.fillna("").str.upper() == str(symbol).upper()]
    if hit.empty:
        return {"found": False, "symbol": symbol, "note": "not tested (absent from the annotation or fewer than 10 total counts)"}
    r = hit.sort_values("baseMean", ascending=False).iloc[0]
    if pd.isna(r.padj):
        return {"found": False, "symbol": r.symbol, "base_mean": float(r.baseMean),
                "note": "not tested: no adjusted p-value (removed by DESeq2 independent filtering for low counts)"}
    return {"found": True, "symbol": r.symbol, "base_mean": float(r.baseMean), "log2_fold_change": float(r.log2fc),
            "pvalue": None if pd.isna(r.pvalue) else float(r.pvalue), "padj": None if pd.isna(r.padj) else float(r.padj)}


def airway_de_table(direction: str = "up", padj_max: float = 0.05, min_abs_log2fc: float = 0.0,
                    min_base_mean: float = 0.0, sort_by: str = "padj", top_n: int = 20) -> dict:
    """Filter the DE results. direction: up | down | both. sort_by: padj | log2fc | base_mean."""
    d = _de().dropna(subset=["padj"])
    d = d[(d.padj < padj_max) & (d.log2fc.abs() >= min_abs_log2fc) & (d.baseMean >= min_base_mean)]
    if direction == "up":
        d = d[d.log2fc > 0]
    elif direction == "down":
        d = d[d.log2fc < 0]
    key = {"padj": ("padj", True), "log2fc": ("log2fc", direction == "down"), "base_mean": ("baseMean", False)}[sort_by]
    if sort_by == "log2fc" and direction == "both":
        d = d.reindex(d.log2fc.abs().sort_values(ascending=False).index)
    else:
        d = d.sort_values(key[0], ascending=key[1])
    rows = [{"symbol": r.symbol if isinstance(r.symbol, str) else r.ensgene, "log2_fold_change": float(r.log2fc),
             "padj": float(r.padj), "base_mean": float(r.baseMean)} for r in d.head(top_n).itertuples()]
    return {"total_matching": int(len(d)), "total_matching_with_gene_symbol": int(d.symbol.notna().sum()), "rows": rows}


# ---------- PBMC3k single-cell ----------
def pbmc_cell_types() -> dict:
    """Cell types in PBMC3k and how many cells each has."""
    vc = pbmc().obs.cell_type.value_counts()
    return {"n_cells": int(vc.sum()), "counts": {k: int(v) for k, v in vc.items()}}


@lru_cache(maxsize=1)
def _pbmc_means():
    a = pbmc()
    X = a.X.toarray() if hasattr(a.X, "toarray") else np.asarray(a.X)
    ct = a.obs.cell_type.values
    types = sorted(set(ct))
    mean = pd.DataFrame({t: X[ct == t].mean(0) for t in types}, index=a.var_names)
    frac = pd.DataFrame({t: (X[ct == t] > 0).mean(0) for t in types}, index=a.var_names)
    return mean, frac


def pbmc_expression(symbol: str) -> dict:
    """Mean log-normalised expression and share of expressing cells for a gene, per cell type."""
    mean, frac = _pbmc_means()
    idx = {g.upper(): g for g in mean.index}
    g = idx.get(str(symbol).upper())
    if g is None:
        return {"found": False, "symbol": symbol, "note": "gene not measured in PBMC3k"}
    return {"found": True, "symbol": g, "by_cell_type": {t: {"mean": round(float(mean.loc[g, t]), 4),
                                                          "fraction_expressing": round(float(frac.loc[g, t]), 4)}
                                                      for t in mean.columns}}


@lru_cache(maxsize=1)
def _markers() -> pd.DataFrame:
    if MARKERS_CACHE.exists():
        return pd.read_csv(MARKERS_CACHE)
    import scanpy as sc
    a = pbmc().copy()
    sc.tl.rank_genes_groups(a, "cell_type", method="wilcoxon", use_raw=False)
    rows = []
    for t in a.obs.cell_type.unique():
        df = sc.get.rank_genes_groups_df(a, group=t)
        df["cell_type"] = t
        df["rank"] = np.arange(1, len(df) + 1)
        rows.append(df.head(100))
    m = pd.concat(rows, ignore_index=True)
    MARKERS_CACHE.parent.mkdir(exist_ok=True)
    m.to_csv(MARKERS_CACHE, index=False)
    return m


def pbmc_markers(cell_type: str, top_n: int = 10) -> dict:
    """Top marker genes of a cell type vs all other cells (Wilcoxon rank-sum)."""
    m = _markers()
    types = {t.upper(): t for t in m.cell_type.unique()}
    t = types.get(str(cell_type).upper())
    if t is None:
        return {"found": False, "cell_type": cell_type, "available": sorted(types.values())}
    sub = m[m.cell_type == t].sort_values("rank").head(top_n)
    return {"found": True, "cell_type": t, "markers": [{"symbol": r.names, "log2_fold_change": round(float(r.logfoldchanges), 3),
                                                       "padj": float(r.pvals_adj)} for r in sub.itertuples()]}


TOOLS = {f.__name__: f for f in (gene_info, search_genes, airway_design, airway_de_gene, airway_de_table,
                                  pbmc_cell_types, pbmc_expression, pbmc_markers)}
