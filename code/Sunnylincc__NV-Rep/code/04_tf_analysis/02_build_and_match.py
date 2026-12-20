"""Step 2. Convert the GEO count matrices to .h5ad and find the 351 Fig. 6 cells.

What it does
  a) Reads each GSE137398_*_count_mat.csv.gz (genes x cells, raw UMI counts),
     stores it as a sparse AnnData (.h5ad) in data/h5ad/. Much faster to reload.
  b) Matches the 351 cells of RGC_43283633.h5ad to the control matrix by
     sample + barcode, and checks that total UMI per cell equals nCount_RNA.
  c) Saves those 351 cells with ALL genes (raw counts) plus the Fig. 6 metadata
     as data/h5ad/RGC351_allgenes_counts.h5ad.

Usage (PowerShell, nvrep environment):
    cd NV-Rep/04_tf_analysis
    python 02_build_and_match.py
Nothing in the Fig. 6 folder is modified (it is only read).
"""
import _paths as _P  # shared folders, see _paths.py
import re
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

warnings.filterwarnings("ignore")

DATA = (_P.ROOT / "data")
FIG6_H5AD = (_P.HANDOFF / "RGC_43283633.h5ad")
GEO_DIR = DATA / "GSE137398"
H5_DIR = DATA / "h5ad"
H5_DIR.mkdir(parents=True, exist_ok=True)


def key(name: str) -> str:
    """Normalise a cell name to SAMPLE_BARCODE (drops '.1', '-1' suffixes)."""
    name = str(name).strip().strip('"')
    name = re.sub(r"[.\-]\d+$", "", name)
    return name.upper()


def csv_to_h5ad(csv_path: Path) -> ad.AnnData:
    out = H5_DIR / (csv_path.name.replace("_count_mat.csv.gz", ".h5ad"))
    if out.exists():
        print(f"  load cached {out.name}")
        return ad.read_h5ad(out)
    print(f"  reading {csv_path.name} (this can take a few minutes) ...")
    chunks, genes = [], []
    for ch in pd.read_csv(csv_path, index_col=0, chunksize=2000):
        genes.extend(ch.index.astype(str))
        chunks.append(sparse.csr_matrix(ch.to_numpy(dtype=np.float32)))
    cells = list(ch.columns.astype(str))
    X = sparse.vstack(chunks).T.tocsr()          # cells x genes
    a = ad.AnnData(X=X, obs=pd.DataFrame(index=cells), var=pd.DataFrame(index=genes))
    a.var_names_make_unique()
    a.obs["timepoint"] = re.search(r"ONCRGCs_(.+?)_", csv_path.name + "_").group(1)
    a.obs["sample"] = [c.split("_")[0] for c in a.obs_names]
    a.obs["total_counts"] = np.asarray(X.sum(1)).ravel()
    a.write_h5ad(out, compression="gzip")
    print(f"  saved {out.name}: {a.n_obs:,} cells x {a.n_vars:,} genes")
    return a


if __name__ == "__main__":
    files = sorted(GEO_DIR.glob("*_count_mat.csv.gz"))
    assert files, f"No count matrices found in {GEO_DIR}. Run 01_download_GEO.py --download first."

    print("\n[a] Converting count matrices")
    mats = {}
    for f in files:
        a = csv_to_h5ad(f)
        mats[a.obs["timepoint"].iloc[0]] = a
    print("\n  Summary")
    for tp, a in mats.items():
        print(f"    {tp:18s} {a.n_obs:7,d} cells   median UMI {np.median(a.obs.total_counts):8,.0f}"
              f"   example cell name: {a.obs_names[0]}")

    print("\n[b] Matching the 351 Fig. 6 cells to the control matrix")
    fig6 = ad.read_h5ad(FIG6_H5AD)
    ctrl = mats["control"]
    ctrl_keys = pd.Series(np.arange(ctrl.n_obs), index=[key(c) for c in ctrl.obs_names])
    ctrl_keys = ctrl_keys[~ctrl_keys.index.duplicated()]
    fig_keys = [key(c) for c in fig6.obs_names]
    hit = [k in ctrl_keys.index for k in fig_keys]
    print(f"  matched {sum(hit)} / {fig6.n_obs} cells")
    if sum(hit) < fig6.n_obs:
        print("  first unmatched Fig. 6 names:", [n for n, h in zip(fig6.obs_names, hit) if not h][:5])
        print("  first control names:        ", list(ctrl.obs_names[:5]))

    if sum(hit) > 0:
        idx = ctrl_keys.loc[[k for k, h in zip(fig_keys, hit) if h]].to_numpy()
        sub = ctrl[idx].copy()
        sub.obs_names = fig6.obs_names[np.array(hit)]
        sub.obs = pd.concat([sub.obs, fig6.obs.loc[sub.obs_names]], axis=1)
        diff = (sub.obs["total_counts"] - sub.obs["nCount_RNA"]).abs()
        print(f"  UMI check (GEO total vs Fig. 6 nCount_RNA): exact match for "
              f"{(diff < 0.5).sum()} / {len(diff)} cells, max difference {diff.max():.0f}")
        hvg_missing = set(fig6.var_names) - set(sub.var_names)
        print(f"  Fig. 6 HVGs missing from the GEO gene list: {len(hvg_missing)}")
        out = H5_DIR / "RGC351_allgenes_counts.h5ad"
        sub.write_h5ad(out, compression="gzip")
        print(f"  saved {out}  ({sub.n_obs} cells x {sub.n_vars:,} genes)")
        print("\n  Cells per cluster:")
        print(pd.crosstab(sub.obs["cell_cluster"], sub.obs["susceptibility"]))
