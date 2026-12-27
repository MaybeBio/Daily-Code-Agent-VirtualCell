"""Create deterministic stratified 2,000-cell benchmarks for Pancreas and Lung."""

import hashlib
import json
from pathlib import Path
import sys

sys.path[:0] = [str(Path(__file__).resolve().parents[1] / "work" / "pilot_deps")]

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
WORK = ROOT / "work"
HGNC = DATA / "hgnc_complete_set.txt"
SAMPLE_SIZE = 2000
SEED = 20261124


def sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(block)
    return digest.hexdigest()


def stratified_sample(obs: pd.DataFrame, batch_col: str, label_col: str, n_sample: int, seed: int):
    group_counts = obs.groupby([batch_col, label_col], observed=True).size().sort_index()
    quotas = group_counts / group_counts.sum() * n_sample
    allocation = np.floor(quotas).astype(int)
    remaining = n_sample - int(allocation.sum())
    fractional = (quotas - allocation).sort_values(ascending=False, kind="stable")
    for key in fractional.index[:remaining]:
        allocation.loc[key] += 1
    if int(allocation.sum()) != n_sample or (allocation > group_counts).any():
        raise ValueError("Stratified allocation failed")

    selected_names = []
    for pos, ((batch_val, label_val), count) in enumerate(allocation.items()):
        if count == 0:
            continue
        cells = obs.index[
            (obs[batch_col].astype(str) == str(batch_val))
            & (obs[label_col].astype(str) == str(label_val))
        ]
        selected_names.extend(cells.to_series().sample(n=int(count), random_state=seed + pos).tolist())
    selected_set = set(selected_names)
    return [name for name in obs.index if name in selected_set]


def prepare_pancreas(hgnc_map: pd.Series):
    src_path = DATA / "pancreas_raw.h5ad"
    adata = ad.read_h5ad(src_path)
    counts = adata.layers["counts"]
    if sparse.issparse(counts):
        counts = counts.tocsr().astype(np.float32)
    else:
        counts = sparse.csr_matrix(np.asarray(counts, dtype=np.float32))

    # Exclude ultra-rare cell types (<50 cells in the full 16,382-cell compendium)
    # so every evaluated class has stable support across multi-batch folds.
    ct_counts = adata.obs["celltype"].value_counts()
    excluded = ct_counts[ct_counts < 50].index.tolist()
    keep_mask = ~adata.obs["celltype"].isin(excluded)
    eligible_idx = np.where(keep_mask.to_numpy())[0]

    sub_obs = adata.obs.iloc[eligible_idx].copy()
    ordered_names = stratified_sample(sub_obs, "tech", "celltype", SAMPLE_SIZE, SEED)
    sel_pos = adata.obs_names.get_indexer(ordered_names)

    out_obs = adata.obs.iloc[sel_pos][["celltype", "tech"]].copy()
    out_obs["cell_type"] = out_obs["celltype"].astype(str)
    out_obs["batch"] = out_obs["tech"].astype(str)
    out_X = counts[sel_pos, :]
    out_obs["n_counts"] = np.asarray(out_X.sum(axis=1)).ravel().astype(np.float64)

    out_var = pd.DataFrame(index=adata.var_names.copy())
    out_var["ensembl_id"] = pd.Index(out_var.index).map(hgnc_map).to_numpy()

    bench = ad.AnnData(X=out_X, obs=out_obs, var=out_var)
    out_path = DATA / "pancreas_benchmark_2000.h5ad"
    bench.write_h5ad(out_path, compression="gzip")

    manifest_path = WORK / "pancreas_benchmark_2000_manifest.csv"
    bench.obs[["cell_type", "batch", "n_counts"]].to_csv(manifest_path, index_label="cell_id")

    summary = {
        "source": "scIB human pancreas integration benchmark (Zenodo 18336458 / human_pancreas_norm_complexBatch.h5ad)",
        "source_url": "https://zenodo.org/api/records/18336458/files/human_pancreas_norm_complexBatch.h5ad/content",
        "source_sha256": sha256(src_path),
        "selection": "Exclude cell types with <50 cells total (t_cell, schwann, epsilon, mast); proportional largest-remainder sampling across tech x celltype",
        "excluded_cell_types": {k: int(ct_counts[k]) for k in excluded},
        "sample_size": SAMPLE_SIZE,
        "seed": SEED,
        "source_shape": list(adata.shape),
        "benchmark_shape": list(bench.shape),
        "ensembl_mapped_genes": int(bench.var["ensembl_id"].notna().sum()),
        "batch_counts": bench.obs["batch"].value_counts().sort_index().to_dict(),
        "cell_type_counts": bench.obs["cell_type"].value_counts().to_dict(),
        "output": str(out_path),
    }
    (WORK / "pancreas_benchmark_2000_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("PANCREAS SUMMARY:", json.dumps({k: summary[k] for k in ("benchmark_shape", "ensembl_mapped_genes", "excluded_cell_types", "cell_type_counts")}, indent=2))


def prepare_lung():
    src_path = DATA / "lung_raw.h5ad"
    adata = ad.read_h5ad(src_path)
    raw_X = adata.raw.X.tocsr().astype(np.float32)

    # Deduplicate gene_symbols by keeping the Ensembl gene with highest total counts
    # so var_names are unique symbols (for scGPT/scFoundation/scBERT) while preserving ensembl_id (for Geneformer).
    symbols = adata.var["gene_symbols"].astype(str).to_numpy()
    gene_totals = np.asarray(raw_X.sum(axis=0)).ravel()
    order = np.argsort(-gene_totals, kind="stable")
    seen = set()
    keep_cols = []
    for idx in order:
        sym = symbols[idx]
        if not sym or sym == "nan" or sym in seen:
            continue
        seen.add(sym)
        keep_cols.append(idx)
    keep_cols = np.sort(np.asarray(keep_cols, dtype=np.int64))

    ordered_names = stratified_sample(adata.obs, "donor_id", "cell_type", SAMPLE_SIZE, SEED + 1000)
    sel_pos = adata.obs_names.get_indexer(ordered_names)

    out_X = raw_X[sel_pos, :][:, keep_cols]
    out_obs = adata.obs.iloc[sel_pos][["cell_type", "donor_id", "smoking", "sex", "assay"]].copy()
    out_obs["cell_type"] = out_obs["cell_type"].astype(str)
    out_obs["batch"] = out_obs["donor_id"].astype(str)
    out_obs["n_counts"] = np.asarray(out_X.sum(axis=1)).ravel().astype(np.int64)

    out_var = pd.DataFrame(index=pd.Index(symbols[keep_cols], name="gene_symbol"))
    out_var["ensembl_id"] = adata.var_names[keep_cols].to_numpy()

    bench = ad.AnnData(X=out_X, obs=out_obs, var=out_var)
    if not bench.var_names.is_unique:
        raise ValueError("Lung var_names are not unique")
    out_path = DATA / "lung_benchmark_2000.h5ad"
    bench.write_h5ad(out_path, compression="gzip")

    manifest_path = WORK / "lung_benchmark_2000_manifest.csv"
    bench.obs[["cell_type", "batch", "smoking", "n_counts"]].to_csv(manifest_path, index_label="cell_id")

    summary = {
        "source": "CZ CELLxGENE normal adult human lung dataset (a9453b13-b3ce-4c57-acc3-438f9ea7d4d8)",
        "source_url": "https://datasets.cellxgene.cziscience.com/a9453b13-b3ce-4c57-acc3-438f9ea7d4d8.h5ad",
        "source_sha256": sha256(src_path),
        "selection": "Proportional largest-remainder sampling across donor_id x cell_type; raw integer counts from .raw.X; duplicate gene_symbols resolved by highest total count",
        "sample_size": SAMPLE_SIZE,
        "seed": SEED + 1000,
        "source_shape": list(adata.shape),
        "benchmark_shape": list(bench.shape),
        "ensembl_mapped_genes": int(bench.var["ensembl_id"].str.startswith("ENSG").sum()),
        "batch_counts": bench.obs["batch"].value_counts().sort_index().to_dict(),
        "cell_type_counts": bench.obs["cell_type"].value_counts().to_dict(),
        "smoking_counts": bench.obs["smoking"].astype(str).value_counts().to_dict(),
        "output": str(out_path),
    }
    (WORK / "lung_benchmark_2000_summary.json").write_text(
        json.dumps(summary, indent=2, ensure_ascii=False), encoding="utf-8"
    )
    print("LUNG SUMMARY:", json.dumps({k: summary[k] for k in ("benchmark_shape", "ensembl_mapped_genes", "cell_type_counts")}, indent=2))


def main():
    hgnc = pd.read_csv(HGNC, sep="\t", usecols=["symbol", "ensembl_gene_id"], dtype=str).dropna()
    hgnc_map = hgnc.drop_duplicates("symbol").set_index("symbol")["ensembl_gene_id"]
    prepare_pancreas(hgnc_map)
    prepare_lung()


if __name__ == "__main__":
    main()
