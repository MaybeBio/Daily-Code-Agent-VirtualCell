"""Prepare extended benchmark datasets (Phase 4):
1. PBMC 68k (Zheng et al., 2017): Full 65,877 cells + 10,000-cell stratified subset.
2. Tabula Sapiens Liver (Tabula Sapiens Consortium, 2022): 2,000-cell stratified subset
   over donor x cell_type using raw integer counts (`layers['raw_counts']`).
3. scIB Human Immune (Luecken et al., 2022): 2,000-cell stratified subset over
   batch x cell_type using raw integer counts (when Immune_ALL_human.h5ad is present).
"""

import argparse
import hashlib
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]


def sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with open(path, "rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def largest_remainder_quotas(counts: pd.Series, target: int) -> dict:
    total = int(counts.sum())
    exact = counts.astype(float) * (target / total)
    floors = np.floor(exact).astype(int)
    rem = target - int(floors.sum())
    if rem > 0:
        frac = exact - floors
        order = frac.sort_values(ascending=False).index.tolist()
        for k in order[:rem]:
            floors[k] += 1
    return floors.to_dict()


def stratified_sample_indices(obs: pd.DataFrame, group_cols: list[str], target_n: int, seed: int = 42) -> np.ndarray:
    rng = np.random.default_rng(seed)
    strata = obs[group_cols].astype(str).agg("||".join, axis=1)
    counts = strata.value_counts()
    quotas = largest_remainder_quotas(counts, min(target_n, len(obs)))
    selected = []
    for key, q in quotas.items():
        if q <= 0:
            continue
        idx = np.where(strata.to_numpy() == key)[0]
        chosen = rng.choice(idx, size=min(q, len(idx)), replace=False)
        selected.append(chosen)
    out = np.sort(np.concatenate(selected))
    return out


def dedup_var_names(adata: ad.AnnData) -> ad.AnnData:
    if not adata.var_names.duplicated().any():
        return adata
    counts = np.asarray(adata.X.sum(axis=0)).ravel()
    df = pd.DataFrame({"gene": adata.var_names.astype(str), "idx": np.arange(adata.n_vars), "total": counts})
    keep = df.sort_values("total", ascending=False).drop_duplicates("gene", keep="first")["idx"].sort_values().to_numpy()
    return adata[:, keep].copy()


def prepare_pbmc68k(raw_path: Path, seed: int = 42):
    print(f"[PBMC 68k] Loading {raw_path}...", flush=True)
    a = ad.read_h5ad(raw_path)
    X = a.X.tocsr().astype(np.float32) if sparse.issparse(a.X) else sparse.csr_matrix(a.X, dtype=np.float32)
    obs = pd.DataFrame(index=a.obs_names)
    obs["cell_type"] = a.obs["celltype"].astype(str).to_numpy()
    obs["batch"] = "donor_1"
    obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    var = pd.DataFrame(index=a.var_names.astype(str))
    clean = ad.AnnData(X=X, obs=obs, var=var)
    clean = dedup_var_names(clean)

    # Full 65,877-cell benchmark
    out_full = ROOT / "data" / "pbmc68k_benchmark_full.h5ad"
    clean.write_h5ad(out_full)
    print(f"  Saved full PBMC 68k: {out_full} ({clean.shape})", flush=True)

    # 10,000-cell stratified subset for fast multi-model comparison
    idx_10k = stratified_sample_indices(clean.obs, ["cell_type"], 10000, seed=seed)
    sub_10k = clean[idx_10k].copy()
    out_10k = ROOT / "data" / "pbmc68k_benchmark_10000.h5ad"
    sub_10k.write_h5ad(out_10k)
    summary = {
        "dataset": "PBMC 68k (Zheng et al., 2017)",
        "source_url": "https://ndownloader.figshare.com/files/27686886",
        "source_shape": list(a.shape),
        "full_shape": list(clean.shape),
        "subset_10k_shape": list(sub_10k.shape),
        "seed": seed,
        "class_counts_full": clean.obs["cell_type"].value_counts().to_dict(),
        "class_counts_10k": sub_10k.obs["cell_type"].value_counts().to_dict(),
        "note": "Single-donor dataset; evaluated via Stratified 5-Fold CV (no batch correction applicable).",
    }
    (ROOT / "work" / "pbmc68k_benchmark_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"  Saved 10k subset: {out_10k} ({sub_10k.shape})", flush=True)


def prepare_ts_liver(raw_path: Path, target_n: int = 2000, seed: int = 42):
    print(f"[Tabula Sapiens Liver] Loading {raw_path}...", flush=True)
    a = ad.read_h5ad(raw_path)
    X_raw = a.layers["raw_counts"] if "raw_counts" in a.layers else a.X
    X = X_raw.tocsr().astype(np.float32) if sparse.issparse(X_raw) else sparse.csr_matrix(X_raw, dtype=np.float32)

    obs = pd.DataFrame(index=a.obs_names)
    obs["cell_type"] = a.obs["cell_ontology_class"].astype(str).to_numpy()
    obs["donor"] = a.obs["donor"].astype(str).to_numpy()
    obs["method"] = a.obs["method"].astype(str).to_numpy()
    obs["batch"] = (obs["donor"] + "_" + obs["method"]).astype(str)
    obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)

    # Filter out classes with < 50 cells total (same protocol as Pancreas)
    ct_counts = obs["cell_type"].value_counts()
    excluded = ct_counts[ct_counts < 50].index.tolist()
    keep_mask = ~obs["cell_type"].isin(excluded).to_numpy()

    # Keep only batches with >= 50 cells
    b_counts = obs.loc[keep_mask, "batch"].value_counts()
    valid_batches = b_counts[b_counts >= 50].index.tolist()
    keep_mask = keep_mask & obs["batch"].isin(valid_batches).to_numpy()

    var = pd.DataFrame(index=a.var_names.astype(str))
    clean = ad.AnnData(X=X[keep_mask], obs=obs.loc[keep_mask].copy(), var=var)
    clean = dedup_var_names(clean)
    # Drop zero-count genes to keep file compact while preserving all expressed genes
    gene_nz = np.asarray(clean.X.sum(axis=0)).ravel() > 0
    clean = clean[:, gene_nz].copy()

    idx = stratified_sample_indices(clean.obs, ["batch", "cell_type"], target_n, seed=seed)
    sub = clean[idx].copy()
    out_path = ROOT / "data" / f"ts_liver_benchmark_{target_n}.h5ad"
    sub.write_h5ad(out_path)
    sub.obs.to_csv(ROOT / "work" / f"ts_liver_benchmark_{target_n}_manifest.csv")
    summary = {
        "dataset": "Tabula Sapiens Liver (Tabula Sapiens Consortium, 2022)",
        "source_url": "https://ndownloader.figshare.com/files/34701985",
        "source_shape": list(a.shape),
        "filtered_shape": list(clean.shape),
        "benchmark_shape": list(sub.shape),
        "excluded_classes": excluded,
        "batch_key": "batch",
        "batch_counts": sub.obs["batch"].value_counts().to_dict(),
        "class_counts": sub.obs["cell_type"].value_counts().to_dict(),
        "seed": seed,
    }
    (ROOT / "work" / f"ts_liver_benchmark_{target_n}_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"  Saved TS Liver: {out_path} ({sub.shape}), batches={summary['batch_counts']}", flush=True)


def prepare_immune_human(raw_path: Path, target_n: int = 2000, seed: int = 42):
    print(f"[scIB Human Immune] Loading {raw_path}...", flush=True)
    a = ad.read_h5ad(raw_path)
    X_raw = a.layers["counts"] if "counts" in a.layers else (a.raw.X if a.raw is not None else a.X)
    X = X_raw.tocsr().astype(np.float32) if sparse.issparse(X_raw) else sparse.csr_matrix(X_raw, dtype=np.float32)

    label_col = "final_annotation" if "final_annotation" in a.obs else ("cell_type" if "cell_type" in a.obs else "celltype")
    batch_col = "batch" if "batch" in a.obs else "study"

    obs = pd.DataFrame(index=a.obs_names)
    obs["cell_type"] = a.obs[label_col].astype(str).to_numpy()
    obs["batch"] = a.obs[batch_col].astype(str).to_numpy()
    obs["n_counts"] = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)

    ct_counts = obs["cell_type"].value_counts()
    excluded = ct_counts[ct_counts < 100].index.tolist()
    keep_mask = ~obs["cell_type"].isin(excluded).to_numpy()

    var_names = a.raw.var_names.astype(str) if (a.raw is not None and "counts" not in a.layers) else a.var_names.astype(str)
    var = pd.DataFrame(index=var_names)
    clean = ad.AnnData(X=X[keep_mask], obs=obs.loc[keep_mask].copy(), var=var)
    clean = dedup_var_names(clean)

    idx = stratified_sample_indices(clean.obs, ["batch", "cell_type"], target_n, seed=seed)
    sub = clean[idx].copy()
    out_path = ROOT / "data" / f"immune_human_benchmark_{target_n}.h5ad"
    sub.write_h5ad(out_path)
    sub.obs.to_csv(ROOT / "work" / f"immune_human_benchmark_{target_n}_manifest.csv")
    summary = {
        "dataset": "scIB Human Immune (Luecken et al., 2022)",
        "source_url": "https://ndownloader.figshare.com/files/25717328",
        "source_shape": list(a.shape),
        "filtered_shape": list(clean.shape),
        "benchmark_shape": list(sub.shape),
        "excluded_classes": excluded,
        "batch_key": "batch",
        "batch_counts": sub.obs["batch"].value_counts().to_dict(),
        "class_counts": sub.obs["cell_type"].value_counts().to_dict(),
        "seed": seed,
    }
    (ROOT / "work" / f"immune_human_benchmark_{target_n}_summary.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"  Saved scIB Human Immune: {out_path} ({sub.shape}), batches={len(summary['batch_counts'])}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--seed", type=int, default=42)
    args = parser.parse_args()

    pbmc_raw = ROOT / "work" / "raw_downloads" / "pbmc68k.h5ad"
    if pbmc_raw.exists():
        prepare_pbmc68k(pbmc_raw, seed=args.seed)

    ts_raw = ROOT / "work" / "raw_downloads" / "ts_liver" / "TS_Liver.h5ad"
    if ts_raw.exists():
        prepare_ts_liver(ts_raw, target_n=2000, seed=args.seed)

    imm_raw = ROOT / "work" / "raw_downloads" / "Immune_ALL_human.h5ad"
    if imm_raw.exists() and imm_raw.stat().st_size > 1_900_000_000:
        prepare_immune_human(imm_raw, target_n=2000, seed=args.seed)


if __name__ == "__main__":
    main()
