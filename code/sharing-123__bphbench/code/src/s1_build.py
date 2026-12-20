"""Step 1: extract GEO downloads and build one QC'd AnnData (raw counts) per series.

Usage: python -m src.s1_build GSE290213 [GSE... | all]
"""
import gzip
import re
import sys
import tarfile
from pathlib import Path

import numpy as np
import pandas as pd
import scanpy as sc
import scipy.io
import scipy.sparse as sp
import anndata as ad

from .common import DATA, H5AD, STUDY_OF_SERIES

MIN_GENES, MAX_MITO = 200, 20.0
_EXT = re.compile(r"\.(tsv|mtx|csv|txt)(\.gz)?$")


def _extract(gse: str) -> Path:
    raw = DATA / gse / "raw"
    tar = DATA / gse / f"{gse}_RAW.tar"
    if tar.exists() and not raw.exists():
        raw.mkdir(parents=True)
        with tarfile.open(tar) as t:
            t.extractall(raw, filter="data")
    return raw if raw.exists() else DATA / gse


def _read_tsv(p: Path, **kw):
    return pd.read_csv(p, sep="\t", header=None, compression="gzip" if p.suffix == ".gz" else None, **kw)


def _load_mtx_triplet(barcodes: Path, d: Path) -> ad.AnnData:
    stem = _EXT.sub("", barcodes.name)
    key = stem.replace("barcodes", "@@")
    sib = {}
    for f in d.iterdir():
        s = _EXT.sub("", f.name)
        for kind in ("features", "genes", "matrix"):
            if kind in s and s.replace(kind, "@@") == key:
                sib[kind if kind != "genes" else "features"] = f
    feat = _read_tsv(sib["features"])
    mat = scipy.io.mmread(str(sib["matrix"])).tocsr().T.tocsr().astype(np.float32)
    bc = _read_tsv(barcodes)[0].astype(str).values
    if feat.shape[1] >= 3:
        keep = (feat[2] == "Gene Expression").values
        feat, mat = feat[keep], mat[:, np.flatnonzero(keep)]
    a = ad.AnnData(mat, obs=pd.DataFrame(index=bc), var=pd.DataFrame(index=feat[1].astype(str).values))
    return a


def _load_h5(p: Path) -> ad.AnnData:
    a = sc.read_10x_h5(p)
    a.var_names_make_unique()
    return a


def _load_dge(p: Path) -> ad.AnnData:
    df = pd.read_csv(p, sep="\t", index_col=0, compression="gzip")
    a = ad.AnnData(sp.csr_matrix(df.values.T.astype(np.float32)),
                   obs=pd.DataFrame(index=df.columns.astype(str)), var=pd.DataFrame(index=df.index.astype(str)))
    return a


def _meta(gse: str, name: str):
    """Return (donor, condition, fraction) from a file name, or None to skip the library."""
    if gse == "GSE172357":
        m = re.search(r"(BPH\d+|D\d+)", name)
        d = m.group(1)
        return d, ("normal" if d.startswith("D") else "BPH"), "tissue"
    if gse == "GSE145928":  # only BPH342 is new; the rest duplicates GSE172357 libraries
        return ("BPH342", "BPH", "tissue") if "BPH342" in name else None
    if gse == "GSE183676":
        return re.search(r"_(\d{4})_all", name).group(1), "BPH", "all_cells"
    if gse == "GSE164695":
        return re.search(r"_(\d+)\.tsv", name).group(1).lstrip("0") or "0", "BPH", "leukocytes"
    if gse == "GSE269205":
        return re.search(r"_(\d{4})_barcodes", name).group(1).lstrip("0"), "BPH", "leukocytes"
    if gse == "GSE226237":
        return re.search(r"BPH_([LS]\d)", name).group(1), "BPH", "tissue"
    if gse == "GSE330752":
        return re.search(r"Pro_([LS]\d+)", name).group(1), "BPH", "tissue"
    if gse == "GSE290213":
        return "HoLEP" + re.search(r"HoLEP_?(\d+)", name).group(1), "BPH", "tissue"
    raise ValueError(gse)


def _libraries(gse: str, raw: Path):
    if gse in ("GSE172357", "GSE145928"):
        for f in sorted(raw.glob("*filtered_feature_bc_matrix.h5")):
            yield f, _load_h5
    elif gse == "GSE290213":
        for f in sorted(raw.glob("*_dge.txt.gz")):
            yield f, _load_dge
    else:
        for f in sorted(raw.glob("*barcodes*")):
            yield f, lambda p, d=raw: _load_mtx_triplet(p, d)


def build(gse: str) -> Path:
    out = H5AD / f"{gse}.h5ad"
    if out.exists():
        print("exists", out)
        return out
    raw = _extract(gse)
    parts = []
    for f, loader in _libraries(gse, raw):
        meta = _meta(gse, f.name)
        if meta is None:
            continue
        a = loader(f)
        a.var_names_make_unique()
        a.var_names = a.var_names.astype(str)
        lib = f.name.split("_")[0] if f.name.startswith("GSM") else f.name
        if gse == "GSE269205":
            lib = f"{gse}_{meta[0]}"
        a.obs_names = [f"{lib}:{b}" for b in a.obs_names]
        mt = a.var_names.str.upper().str.startswith("MT-")
        a.obs["n_genes"] = np.asarray((a.X > 0).sum(1)).ravel()
        a.obs["pct_mito"] = 100 * np.asarray(a[:, mt].X.sum(1)).ravel() / np.maximum(np.asarray(a.X.sum(1)).ravel(), 1)
        n0 = a.n_obs
        a = a[(a.obs.n_genes >= MIN_GENES) & (a.obs.pct_mito <= MAX_MITO)].copy()
        a.obs["series"], a.obs["study"] = gse, STUDY_OF_SERIES[gse]
        a.obs["donor"] = f"{STUDY_OF_SERIES[gse]}_{meta[0]}"
        a.obs["condition"], a.obs["fraction"], a.obs["library"] = meta[1], meta[2], lib
        print(f"{gse} {lib} donor={a.obs.donor.iloc[0]} cells {n0}->{a.n_obs}", flush=True)
        parts.append(a)
    adata = ad.concat(parts, join="outer", fill_value=0) if len(parts) > 1 else parts[0]
    adata.X = sp.csr_matrix(adata.X)
    adata.write_h5ad(out, compression="gzip")
    print("wrote", out, adata.shape)
    return out


if __name__ == "__main__":
    targets = sys.argv[1:]
    if targets == ["all"]:
        targets = list(STUDY_OF_SERIES)
    for g in targets:
        build(g)
