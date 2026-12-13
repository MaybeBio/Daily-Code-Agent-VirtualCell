"""Assemble data/burkina/burkina_pbmc.h5ad from GEO tarballs and Zenodo metadata.

Reads GSE273781_RAW.tar (Batch 1), GSE273785_RAW.tar (Batch 2), and the Zenodo 14719257 zip
directly without cluttering disk with 93 extracted files. Verifies the pool-to-Zenodo mapping
by exact barcode overlap, subsets to the 64,922 QC-filtered singlets across 126 donors, and
writes a compressed sparse CSR AnnData object to data/burkina/burkina_pbmc.h5ad.

Usage:
    python scripts/build_burkina_h5ad.py
"""

from __future__ import annotations

import gzip
import io
import tarfile
import zipfile
from collections import defaultdict
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import io as spio
from scipy import sparse

ROOT = Path(__file__).resolve().parents[1]
BURKINA_DIR = ROOT / "data" / "burkina"
OUT_PATH = BURKINA_DIR / "burkina_pbmc.h5ad"

ZENODO_PREFIX = (
    "Yidaghdour-Single-cell-Transcriptomics-Reveals-Inter-ethnic-Variation-in-Immune-Response-to-Falciparum-Malaria-f9aff29/"
)


def load_zenodo_metadata(zip_path: Path) -> pd.DataFrame:
    """Load and join the 64,922 QC-filtered cell-type assignments with donor demultiplexing."""
    with zipfile.ZipFile(zip_path) as zf:
        cl = pd.read_csv(
            io.BytesIO(zf.read(ZENODO_PREFIX + "Output/Harmony_0.8_40Dims_common_cluster_assignments_Filtered_0.7.csv"))
        )
        raw = zf.read(ZENODO_PREFIX + "Output/results_Final_all_Pools_Assignment.txt.tar.gz")
        with tarfile.open(fileobj=io.BytesIO(raw), mode="r:gz") as tf:
            member = next(m for m in tf.getmembers() if m.name == "results_Final_all_Pools_Assignment.txt")
            asgn = pd.read_csv(tf.extractfile(member), sep=r"\s+")

    merged = cl.merge(
        asgn[["Barcode", "Assignment", "DropletType", "Pool"]],
        left_on="cell",
        right_on="Barcode",
        how="inner",
    )
    merged["raw_barcode"] = merged["cell"].str.split("_").str[0]
    merged = merged.rename(
        columns={
            "Assignment": "donor_id",
            "harmony_clusters": "cell_type",
            "Pool": "pool",
            "DropletType": "droplet_type",
        }
    )
    return merged[["cell", "raw_barcode", "donor_id", "cell_type", "pool", "droplet_type"]]


def _read_gz_lines(raw_bytes: bytes) -> list[str]:
    with gzip.GzipFile(fileobj=io.BytesIO(raw_bytes)) as gz:
        return [line.decode("utf-8").strip() for line in gz]


def _group_tar_pools(tf: tarfile.TarFile) -> dict[str, dict[str, tarfile.TarInfo]]:
    pools: dict[str, dict[str, tarfile.TarInfo]] = defaultdict(dict)
    for m in tf.getmembers():
        if not m.isfile():
            continue
        name = Path(m.name).name
        parts = name.split("_")
        if len(parts) < 3:
            continue
        pool_key = parts[1]
        if name.endswith("barcodes.tsv.gz"):
            pools[pool_key]["barcodes"] = m
        elif name.endswith("features.tsv.gz"):
            pools[pool_key]["features"] = m
        elif name.endswith("matrix.mtx.gz"):
            pools[pool_key]["matrix"] = m
    return dict(pools)


def build_h5ad(burkina_dir: Path = BURKINA_DIR, out_path: Path = OUT_PATH) -> ad.AnnData:
    zip_path = next(burkina_dir.glob("*.zip"))
    meta = load_zenodo_metadata(zip_path)
    print(f"Loaded Zenodo metadata: {len(meta):,} cells, {meta['donor_id'].nunique()} donors, {meta['pool'].nunique()} pools")

    # Index expected raw barcodes per Zenodo pool for exact barcode-overlap matching.
    pool_to_meta = {p: df.set_index("raw_barcode") for p, df in meta.groupby("pool")}
    pool_barcode_sets = {p: set(df.index) for p, df in pool_to_meta.items()}

    matrices: list[sparse.csr_matrix] = []
    obs_frames: list[pd.DataFrame] = []
    ref_genes: list[str] | None = None
    ref_gene_ids: list[str] | None = None
    matched_pools: set[str] = set()

    for batch_idx, tar_name in enumerate(("GSE273781_RAW.tar", "GSE273785_RAW.tar"), start=1):
        tar_path = burkina_dir / tar_name
        print(f"\nReading Batch {batch_idx}: {tar_name}")
        with tarfile.open(tar_path, "r") as tf:
            pools = _group_tar_pools(tf)
            for geo_pool in sorted(pools):
                entry = pools[geo_pool]
                raw_bcs = _read_gz_lines(tf.extractfile(entry["barcodes"]).read())
                # Strip trailing '-1' suffix if present to match Zenodo barcodes.
                clean_bcs = [b.split("-")[0] for b in raw_bcs]
                bc_set = set(clean_bcs)

                # Find the unique Zenodo pool with maximum barcode overlap.
                best_pool, best_overlap = max(
                    ((p, len(bc_set & s)) for p, s in pool_barcode_sets.items()),
                    key=lambda kv: kv[1],
                )
                expected_n = len(pool_barcode_sets[best_pool])
                if best_overlap < 0.9 * expected_n:
                    print(f"  [skip] {geo_pool}: best overlap {best_overlap}/{expected_n} ({best_pool}) too low")
                    continue
                if best_pool in matched_pools:
                    raise RuntimeError(f"Duplicate pool match for {best_pool} at {tar_name}:{geo_pool}")
                matched_pools.add(best_pool)

                # Read features (gene_id, gene_symbol, feature_type).
                feat_lines = _read_gz_lines(tf.extractfile(entry["features"]).read())
                feat_cols = [l.split("\t") for l in feat_lines]
                gene_ids = [c[0] for c in feat_cols]
                gene_symbols = [c[1] if len(c) > 1 else c[0] for c in feat_cols]
                if ref_genes is None:
                    ref_genes = gene_symbols
                    ref_gene_ids = gene_ids
                elif gene_ids != ref_gene_ids:
                    raise RuntimeError(f"Feature list mismatch in {tar_name}:{geo_pool}")

                # Read sparse matrix (genes x cells) and transpose to (cells x genes).
                mtx_bytes = tf.extractfile(entry["matrix"]).read()
                with gzip.GzipFile(fileobj=io.BytesIO(mtx_bytes)) as gz:
                    mat = spio.mmread(gz).T.tocsr()

                meta_df = pool_to_meta[best_pool]
                keep_rows = []
                keep_bcs = []
                for idx, bc in enumerate(clean_bcs):
                    if bc in meta_df.index:
                        keep_rows.append(idx)
                        keep_bcs.append(bc)

                sub_mat = mat[keep_rows, :].astype(np.float32)
                sub_obs = meta_df.loc[keep_bcs].copy()
                sub_obs.index = sub_obs["cell"].astype(str)
                sub_obs["batch"] = f"Batch{batch_idx}"
                sub_obs["geo_pool"] = geo_pool
                sub_obs["condition"] = "all"

                matrices.append(sub_mat)
                obs_frames.append(sub_obs[["donor_id", "cell_type", "pool", "batch", "geo_pool", "condition", "droplet_type"]])
                print(f"  {geo_pool} -> {best_pool}: kept {len(keep_rows):,}/{expected_n:,} cells")

    X = sparse.vstack(matrices, format="csr")
    obs = pd.concat(obs_frames, axis=0)
    var = pd.DataFrame({"gene_id": ref_gene_ids, "feature_name": ref_genes}, index=pd.Index(ref_gene_ids, name="gene_id"))

    adata = ad.AnnData(X=X, obs=obs, var=var)
    adata.write_h5ad(out_path, compression="gzip")
    print(f"\nWrote {out_path} -> shape={adata.shape}, donors={adata.obs['donor_id'].nunique()}, pools={len(matched_pools)}")
    return adata


if __name__ == "__main__":
    build_h5ad()
