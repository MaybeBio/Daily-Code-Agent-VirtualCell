"""Gene symbol -> Ensembl ID mapping (human: HGNC, mouse: MGI).

Tables are downloaded once into ``data/ref/`` and reused afterwards.
Priority for human symbols: approved symbol > previous symbol > alias
(previous/alias names are only used when they point to exactly one gene).
"""
from __future__ import annotations

import urllib.request
from functools import lru_cache
from pathlib import Path

import numpy as np
import pandas as pd

from .config import data_dir

HGNC_URL = "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt"
MGI_URL = "https://www.informatics.jax.org/downloads/reports/MRK_ENSEMBL.rpt"


def _ref_dir() -> Path:
    p = data_dir() / "ref"
    p.mkdir(parents=True, exist_ok=True)
    return p


def _download(url: str, dest: Path) -> Path:
    if not dest.exists() or dest.stat().st_size == 0:
        print(f"Downloading {url} -> {dest}")
        tmp = dest.with_suffix(dest.suffix + ".part")
        req = urllib.request.Request(url, headers={"User-Agent": "cgbench/1.0"})
        with urllib.request.urlopen(req, timeout=600) as r, open(tmp, "wb") as f:
            while chunk := r.read(1 << 20):
                f.write(chunk)
        tmp.replace(dest)
    return dest


def _unique_map(pairs: pd.DataFrame, key: str, val: str) -> dict[str, str]:
    pairs = pairs.dropna(subset=[key, val])
    pairs = pairs[(pairs[key] != "") & (pairs[val] != "")].drop_duplicates([key, val])
    counts = pairs[key].value_counts()
    ok = pairs[pairs[key].isin(counts[counts == 1].index)]
    return dict(zip(ok[key], ok[val]))


@lru_cache(maxsize=1)
def human_symbol_to_ensembl() -> dict[str, str]:
    path = _download(HGNC_URL, _ref_dir() / "hgnc_complete_set.txt")
    df = pd.read_csv(path, sep="\t", dtype=str, usecols=["symbol", "alias_symbol", "prev_symbol",
                                                       "ensembl_gene_id", "status"])
    df = df[(df["status"] == "Approved") & df["ensembl_gene_id"].notna()]
    approved = dict(zip(df["symbol"], df["ensembl_gene_id"]))

    def explode(col: str) -> pd.DataFrame:
        s = df[[col, "ensembl_gene_id"]].dropna()
        s = s.assign(**{col: s[col].str.split("|")}).explode(col)
        s[col] = s[col].str.strip()
        return s

    prev = _unique_map(explode("prev_symbol"), "prev_symbol", "ensembl_gene_id")
    alias = _unique_map(explode("alias_symbol"), "alias_symbol", "ensembl_gene_id")
    out: dict[str, str] = {}
    out.update(alias)
    out.update(prev)
    out.update(approved)  # approved symbols always win
    return out


@lru_cache(maxsize=1)
def mouse_symbol_to_ensembl() -> dict[str, str]:
    path = _download(MGI_URL, _ref_dir() / "MRK_ENSEMBL.rpt")
    df = pd.read_csv(path, sep="\t", header=None, dtype=str, usecols=[1, 5])
    df.columns = ["symbol", "ensembl_gene_id"]
    df = df[df["ensembl_gene_id"].str.startswith("ENSMUSG", na=False)]
    return _unique_map(df, "symbol", "ensembl_gene_id")


def map_symbols(symbols, species: str = "human", existing=None) -> pd.Series:
    """Return Ensembl IDs aligned to ``symbols``; ``existing`` IDs (if given and non-empty) win."""
    table = human_symbol_to_ensembl() if species == "human" else mouse_symbol_to_ensembl()
    symbols = pd.Index(symbols).astype(str)
    mapped = pd.Series([table.get(s, table.get(s.upper() if species == "human" else s, ""))
                        for s in symbols], index=symbols, dtype=object)
    if existing is not None:
        ex = pd.Series(list(existing), index=symbols, dtype=object).fillna("").astype(str)
        good = ex.str.startswith("ENS").values
        mapped = pd.Series(np.where(good, ex.values, mapped.values), index=symbols, dtype=object)
    return mapped
