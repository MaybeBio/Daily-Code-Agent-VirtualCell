"""Step 3. Attach the SCP509 RGC type labels to every GEO cell, and estimate
how well each RGC type survives optic nerve crush.

Inputs (made by steps 1-2 and the SCP509 download)
    data/h5ad/GSE137398_ONCRGCs_<timepoint>.h5ad   (7 files, raw counts)
    data/SCP509/**/RGC_ONC_metadata.txt
    Fig. 6 h5ad (read only, to cross-check labels of the 351 cells)

Outputs (all in data/processed/)
    cell_labels_all_timepoints.csv   one row per cell: timepoint, sample, type, UMI
    type_counts_by_timepoint.csv     number of cells per type per timepoint
    type_survival_estimate.csv       relative survival of each type at each timepoint
    control_all_types_counts.h5ad    all labelled control cells, all genes, raw counts
    fig6_4types_all_timepoints.h5ad  C28, C33, C36, C43 cells at all 7 timepoints

Usage (PowerShell, nvrep environment):
    cd NV-Rep/04_tf_analysis
    python 03_attach_labels.py
"""
import _paths as _P  # shared folders, see _paths.py
import re
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")

DATA = (_P.ROOT / "data")
FIG6_H5AD = (_P.HANDOFF / "RGC_43283633.h5ad")
H5_DIR = DATA / "h5ad"
OUT = DATA / "processed"
OUT.mkdir(parents=True, exist_ok=True)

TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
FIG6_TYPES = ["28_FmidiOFF", "36_Novel", "33_M1", "43_AlphaONS"]


def key(name: str) -> str:
    name = str(name).strip().strip('"')
    name = re.sub(r"[.\-]\d+$", "", name)
    return name.upper()


# ---------------------------------------------------------------- metadata
meta_path = next(DATA.joinpath("SCP509").rglob("RGC_ONC_metadata.txt"))
meta = pd.read_csv(meta_path, sep="\t", skiprows=[1], dtype=str)   # row 2 is the TYPE row
meta.columns = [c.strip() for c in meta.columns]
print(f"\n[1] Metadata: {len(meta):,} cells, columns = {list(meta.columns)}")
for c in meta.columns[1:]:
    vc = meta[c].value_counts()
    print(f"    {c:12s} {len(vc):3d} distinct values, e.g. {dict(vc.head(4))}")
meta["key"] = meta["NAME"].map(key)
meta = meta.drop_duplicates("key").set_index("key")

# ---------------------------------------------------------------- attach labels
print("\n[2] Matching GEO cells to metadata")
files = {}
for f in sorted(H5_DIR.glob("GSE137398_ONCRGCs_*.h5ad")):
    tp = re.search(r"ONCRGCs_([^_.]+)", f.name).group(1)
    files[tp] = f
missing = [t for t in TIMEPOINTS if t not in files]
assert not missing, f"missing converted files for: {missing} (run step 2 again)"
adatas, rows = {}, []
for tp in TIMEPOINTS:
    a = ad.read_h5ad(files[tp])
    k = pd.Index([key(n) for n in a.obs_names])
    hit = k.isin(meta.index)
    a.obs["type"] = pd.Series(meta["Cluster"].reindex(k).to_numpy(), index=a.obs_names)
    print(f"    {tp:8s} {hit.sum():6,d} / {a.n_obs:6,d} cells labelled ({hit.mean():.1%})")
    a = a[hit].copy()
    adatas[tp] = a
    rows.append(pd.DataFrame({"cell": a.obs_names, "timepoint": tp, "sample": a.obs["sample"].values,
                              "type": a.obs["type"].values, "total_counts": a.obs["total_counts"].values}))
labels = pd.concat(rows, ignore_index=True)
labels.to_csv(OUT / "cell_labels_all_timepoints.csv", index=False)

# ---------------------------------------------------------------- cross-check with Fig. 6
fig6 = ad.read_h5ad(FIG6_H5AD)
ctrl_types = pd.Series(adatas["control"].obs["type"].values,
                       index=[key(n) for n in adatas["control"].obs_names])
f6 = pd.DataFrame({"fig6": fig6.obs["cell_cluster"].astype(str).values,
                   "scp": ctrl_types.reindex([key(n) for n in fig6.obs_names]).values})
agree = (f6.fig6 == f6.scp).sum()
print(f"\n[3] Fig. 6 cells: SCP509 type agrees with Fig. 6 cell_cluster for {agree} / {len(f6)}")
if agree < len(f6):
    print(pd.crosstab(f6.fig6, f6.scp.fillna("unlabelled")))

# ---------------------------------------------------------------- counts and survival
counts = pd.crosstab(labels["type"], labels["timepoint"]).reindex(columns=TIMEPOINTS, fill_value=0)
counts.to_csv(OUT / "type_counts_by_timepoint.csv")
frac = counts / counts.sum(0)
# Relative survival = type's share at time t / its share in control.
# >1: the type is over-represented among surviving RGCs (resilient),
# <1: under-represented (susceptible). Multiply by overall RGC survival at t
# (from Tran et al. 2019) to get an absolute survival fraction.
rel = frac.div(frac["control"], axis=0)
rel.columns = [f"rel_{c}" for c in rel.columns]
surv = pd.concat([counts.add_prefix("n_"), rel.round(3)], axis=1)
surv["n_control"] = counts["control"]
surv = surv.sort_values("rel_2w")
surv.to_csv(OUT / "type_survival_estimate.csv")
print("\n[4] Relative survival at 2 weeks (share at 2w / share in control), lowest to highest")
print(surv[["n_control", "n_2w", "rel_2w"]].to_string())
print("\n    The four Fig. 6 types:")
print(surv.loc[[t for t in FIG6_TYPES if t in surv.index],
               ["n_control"] + [f"rel_{t}" for t in TIMEPOINTS[1:]]].to_string())

# ---------------------------------------------------------------- save analysis sets
ctrl = adatas["control"]
ctrl.write_h5ad(OUT / "control_all_types_counts.h5ad", compression="gzip")
print(f"\n[5] saved control_all_types_counts.h5ad  ({ctrl.n_obs:,} cells)")

sub = ad.concat([a[a.obs["type"].isin(FIG6_TYPES)] for a in adatas.values()],
                join="outer", merge="same")
sub.obs["susceptibility"] = np.where(sub.obs["type"].isin(["28_FmidiOFF", "36_Novel"]),
                                     "Susceptible", "Resilient")
sub.write_h5ad(OUT / "fig6_4types_all_timepoints.h5ad", compression="gzip")
print(f"    saved fig6_4types_all_timepoints.h5ad ({sub.n_obs:,} cells)")
print(pd.crosstab(sub.obs["type"], sub.obs["timepoint"]).reindex(columns=TIMEPOINTS).to_string())
