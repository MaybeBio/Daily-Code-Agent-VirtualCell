"""Step 6a (Windows, nvrep environment). Export the control RGCs for pySCENIC.

Writes data/scenic/rgc_control.loom : raw UMI counts, genes detected in >= 1% of
cells, the same 12,037 control RGCs (43 types) used in steps 4-5.

Usage (PowerShell):
    conda activate nvrep
    python -m pip install loompy        # first time only
    cd NV-Rep/04_tf_analysis
    python 06a_prepare_scenic.py
"""
import _paths as _P  # shared folders, see _paths.py
import warnings
from pathlib import Path

import anndata as ad
import loompy
import numpy as np
import pandas as pd
from scipy import sparse

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data" / "processed"
OUT = ROOT / "data" / "scenic"
OUT.mkdir(parents=True, exist_ok=True)
MIN_CELLS, GENE_PCT = 20, 0.01

lab = pd.read_csv(DATA / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned") & (lab["timepoint"] == "control")]
keep_types = lab["type"].value_counts()
keep_types = keep_types.index[keep_types >= MIN_CELLS]

a = ad.read_h5ad(DATA / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(keep_types)].copy()
X = a.X if sparse.issparse(a.X) else sparse.csr_matrix(a.X)
pct = np.asarray((X > 0).mean(0)).ravel()
a = a[:, pct >= GENE_PCT].copy()
a.var_names_make_unique()
print(f"{a.n_obs:,} cells x {a.n_vars:,} genes (detected in >= {GENE_PCT:.0%} of cells), {len(keep_types)} types")

X = a.X.T.tocsr() if sparse.issparse(a.X) else sparse.csr_matrix(a.X.T)      # genes x cells
out = OUT / "rgc_control.loom"
if out.exists():
    out.unlink()
loompy.create(str(out), X.astype(np.float32),
              row_attrs={"Gene": np.array(a.var_names, dtype=str)},
              col_attrs={"CellID": np.array(a.obs_names, dtype=str),
                         "type": np.array(a.obs["type"].astype(str), dtype=str)})
a.obs[["type", "total_counts"]].to_csv(OUT / "rgc_control_cells.csv")
print(f"saved {out}")
print("Next: open Ubuntu (WSL) and run   bash 06b_run_pyscenic.sh   (from this folder)")
