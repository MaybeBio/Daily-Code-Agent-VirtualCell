"""Select a fixed, donor-by-cell-type-stratified Kang benchmark sample."""

from pathlib import Path
import hashlib
import json
import sys

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "work" / "pilot_deps")]

import anndata as ad
import numpy as np
import pandas as pd


ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
SOURCE = DATA / "kang_2018.h5ad"
HGNC = DATA / "hgnc_complete_set.txt"
OUTPUT = DATA / "kang_benchmark_2000.h5ad"
MANIFEST = ROOT / "work" / "kang_benchmark_2000_manifest.csv"
SUMMARY = ROOT / "work" / "kang_benchmark_2000_summary.json"
SAMPLE_SIZE = 2000
SEED = 20261110


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


adata = ad.read_h5ad(SOURCE)
if adata.shape != (24673, 15706):
    raise ValueError(f"Unexpected Kang data shape: {adata.shape}")
for key in ("cell_type", "replicate"):
    if key not in adata.obs:
        raise ValueError(f"Missing metadata: {key}")

values = adata.X.data if hasattr(adata.X, "data") else np.asarray(adata.X).ravel()
if np.min(values) < 0 or not np.all(values == np.floor(values)):
    raise ValueError("The input matrix must contain raw nonnegative integer counts")

# Megakaryocytes are almost entirely from one donor (111/132 cells); leaving
# that donor out would leave too few examples to evaluate the class reliably.
eligible = adata.obs["cell_type"].astype(str) != "Megakaryocytes"
eligible_adata = adata[eligible].copy()
group_counts = (
    eligible_adata.obs.groupby(["replicate", "cell_type"], observed=True)
    .size()
    .sort_index()
)
quotas = group_counts / group_counts.sum() * SAMPLE_SIZE
allocation = np.floor(quotas).astype(int)
remaining = SAMPLE_SIZE - int(allocation.sum())
fractional = (quotas - allocation).sort_values(ascending=False, kind="stable")
for key in fractional.index[:remaining]:
    allocation.loc[key] += 1
if int(allocation.sum()) != SAMPLE_SIZE or (allocation > group_counts).any():
    raise ValueError("Stratified allocation failed")

selected_names = []
for position, ((donor, cell_type), count) in enumerate(allocation.items()):
    cells = eligible_adata.obs.index[
        (eligible_adata.obs["replicate"].astype(str) == str(donor))
        & (eligible_adata.obs["cell_type"].astype(str) == str(cell_type))
    ]
    selected_names.extend(cells.to_series().sample(n=int(count), random_state=SEED + position).tolist())

# Preserve source cell order in the saved matrix; the manifest identifies the
# exact sampled IDs and is the shared input for every model.
selected_set = set(selected_names)
ordered_names = [name for name in eligible_adata.obs_names if name in selected_set]
benchmark = eligible_adata[ordered_names, :].copy()
if benchmark.n_obs != SAMPLE_SIZE:
    raise ValueError(f"Expected {SAMPLE_SIZE} selected cells, got {benchmark.n_obs}")

hgnc = pd.read_csv(
    HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str
).dropna()
mapping = hgnc.drop_duplicates("symbol").set_index("symbol")["ensembl_gene_id"]
benchmark.var["ensembl_id"] = pd.Index(benchmark.var_names).map(mapping).to_numpy()
benchmark.obs["n_counts"] = np.asarray(benchmark.X.sum(axis=1)).ravel().astype("int64")
benchmark.write_h5ad(OUTPUT, compression="gzip")

manifest = benchmark.obs[["cell_type", "replicate", "label", "n_counts"]].rename(
    columns={"replicate": "donor", "label": "condition"}
)
manifest.to_csv(MANIFEST, index_label="cell_id")

summary = {
    "source": "Kang et al. 2018 processed AnnData, Figshare file 34464122",
    "source_url": "https://ndownloader.figshare.com/files/34464122",
    "source_sha256": sha256(SOURCE),
    "hgnc_url": "https://storage.googleapis.com/public-download-files/hgnc/tsv/tsv/hgnc_complete_set.txt",
    "hgnc_sha256": sha256(HGNC),
    "selection": "Exclude Megakaryocytes; proportional largest-remainder sampling in each donor x cell-type stratum",
    "sample_size": SAMPLE_SIZE,
    "seed": SEED,
    "source_shape": list(adata.shape),
    "benchmark_shape": list(benchmark.shape),
    "donor_counts": benchmark.obs["replicate"].value_counts().sort_index().to_dict(),
    "cell_type_counts": benchmark.obs["cell_type"].value_counts().to_dict(),
    "donor_by_cell_type_counts": benchmark.obs.groupby(
        ["replicate", "cell_type"], observed=True
    ).size().unstack(fill_value=0).to_dict(),
    "excluded_cell_type_reason": "Megakaryocytes have 111/132 cells from one donor, preventing a donor-held-out test for that class.",
    "output": str(OUTPUT),
    "manifest": str(MANIFEST),
}
SUMMARY.write_text(json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8")
print(json.dumps(summary, indent=2, ensure_ascii=False))
