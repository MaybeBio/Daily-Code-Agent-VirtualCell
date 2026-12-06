"""
DepMap gene-effect features (Chronos, Public 26Q1).

Stage 8 measured that the response MAGNITUDE is carried by the two scalar
features (control expression, cells recovered) and not by the 11,000 curated
membership columns -- cross-line log-norm correlation 0.433 from the scalars
alone against 0.272 from everything. "Cells recovered" is an essentiality
proxy built out of the screen itself; DepMap measures the same thing properly,
across ~1,900 cell lines, and is available for genes this screen never
perturbed. That makes it the right feature for the magnitude head.

Source: figshare 31660582, "Chronos parameters (Public 26Q1)", `gene_effect.csv`
(cell lines x genes, columns named "SYMBOL (ENTREZ)"). A Chronos score of 0 is
no effect and -1 is the median common-essential gene.

Features per gene:
  mean        average gene effect across lines -- how essential in general
  sd          spread across lines -- selective vs pan-essential
  k562        the score in K562 itself (ACH-000551), the line Stage 1c fits
  frac_dep    fraction of lines with effect < -0.5, a dependency-rate view
  n_lines     how many lines scored it (coverage, so missing is not silent)

Run once to build the cache: python -m src.features.essentiality
"""
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw/depmap")
PROC = Path("data/proc")
SOURCE = RAW / "gene_effect_26Q1.csv"
CACHE = PROC / "depmap_gene_features.npz"
K562_ACH = "ACH-000551"
DEP_THRESHOLD = -0.5


def build_cache() -> None:
    df = pd.read_csv(SOURCE, index_col=0)
    symbols = np.array([c.split(" (")[0] for c in df.columns])
    X = df.to_numpy(dtype=np.float32)
    mean = np.nanmean(X, axis=0)
    sd = np.nanstd(X, axis=0)
    frac = np.nanmean((X < DEP_THRESHOLD).astype(np.float32), axis=0)
    n_lines = np.sum(~np.isnan(X), axis=0)
    k562 = (X[df.index.get_loc(K562_ACH)] if K562_ACH in df.index
            else np.full(len(symbols), np.nan, dtype=np.float32))
    # a repeated symbol cannot be resolved, so it is dropped rather than guessed
    uniq, counts = np.unique(symbols, return_counts=True)
    keep = np.isin(symbols, uniq[counts == 1])
    PROC.mkdir(exist_ok=True)
    np.savez_compressed(CACHE, symbols=symbols[keep], mean=mean[keep], sd=sd[keep],
                        k562=k562[keep], frac_dep=frac[keep], n_lines=n_lines[keep],
                        n_cell_lines=np.int64(len(df)), has_k562=np.bool_(K562_ACH in df.index))
    print(f"cached {keep.sum()} genes from {len(df)} cell lines "
          f"(K562 present: {K562_ACH in df.index}) -> {CACHE}")


def gene_features(genes: np.ndarray) -> tuple[np.ndarray, list[str], np.ndarray]:
    """(X, names, found) aligned to `genes`; missing genes get the column median."""
    if not CACHE.exists():
        build_cache()
    z = np.load(CACHE, allow_pickle=True)
    pos = {g: i for i, g in enumerate(z["symbols"].astype(str))}
    cols = ["mean", "sd", "k562", "frac_dep"]
    M = np.stack([z[c] for c in cols], 1).astype(np.float32)
    found = np.array([g in pos for g in genes])
    out = np.tile(np.nanmedian(M, axis=0), (len(genes), 1)).astype(np.float32)
    idx = np.array([pos[g] for g in genes if g in pos])
    if len(idx):
        out[found] = M[idx]
    out = np.nan_to_num(out, nan=0.0)
    # the missingness itself is informative: a gene absent from DepMap is
    # usually one nobody has screened, which is not the same as a zero effect
    out = np.concatenate([out, found.astype(np.float32)[:, None]], 1)
    return out, [f"depmap_{c}" for c in cols] + ["depmap_present"], found


if __name__ == "__main__":
    build_cache()
    z = np.load(CACHE, allow_pickle=True)
    print(f"genes {len(z['symbols'])}, cell lines {int(z['n_cell_lines'])}, "
          f"K562 present {bool(z['has_k562'])}")
    print(f"mean effect: median {np.median(z['mean']):.3f}, "
          f"1% most essential below {np.quantile(z['mean'], 0.01):.3f}")
