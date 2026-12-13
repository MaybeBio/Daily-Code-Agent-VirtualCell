from pathlib import Path
import hashlib

import anndata as ad
import cellxgene_census as census
import numpy as np
import pandas as pd
from scipy import sparse

OUT = Path("results/03_Census_Embeddings")
OUT.mkdir(parents=True, exist_ok=True)

VERSION = "2023-12-15"
DATASET = "8c42cfd0-0b0a-46d5-910c-fc833d83c45e"

print("Loading local benchmark", flush=True)

local = ad.read_h5ad(
    "data/Lung_Atlas_Benchmark.h5ad"
)

with census.open_soma(census_version=VERSION) as cx:

    print("Reading Census feature metadata", flush=True)

    genes = (
        cx["census_data"]["homo_sapiens"]
        .ms["RNA"].var
        .read(
            column_names=["soma_joinid", "feature_id"]
        )
        .concat()
        .to_pandas()
    )

    selected = genes[
        genes["feature_id"].isin(local.var_names)
    ]

    missing = local.var_names.difference(
        selected["feature_id"]
    )

    print("Shared genes:", len(selected))
    print("Missing genes:", len(missing))

    shared = local.var_names[
        local.var_names.isin(selected["feature_id"])
    ]

    if len(missing):
        excluded_counts = np.asarray(
            local[:, missing.tolist()].X.sum(axis=1)
        ).ravel()

        print("Cells with counts in missing genes:",
              (excluded_counts > 0).sum())

    print("Matching using shared genes:", len(shared))

    print("Downloading counts and embeddings", flush=True)

    remote = census.get_anndata(
        cx,
        organism="homo_sapiens",
        obs_value_filter=(
            f"dataset_id == '{DATASET}' "
            "and disease == 'normal'"
        ),
        var_coords=selected[
            "soma_joinid"
        ].to_numpy(dtype=np.int64),
        obs_embeddings=["scgpt", "geneformer", "uce"]
    )

print(remote, flush=True)

remote.var_names = remote.var[
    "feature_id"
].astype(str)

remote = remote[:, shared].copy()

def fingerprints(adata):

    X = sparse.csr_matrix(adata.X).copy()
    X.eliminate_zeros()
    X.sort_indices()

    assert np.all(X.data >= 0)
    assert np.allclose(X.data, np.round(X.data))

    hashes = []

    for i in range(X.shape[0]):

        start = X.indptr[i]
        end = X.indptr[i + 1]

        pairs = np.column_stack((
            X.indices[start:end],
            X.data[start:end]
        )).astype("<i8")

        hashes.append(
            hashlib.sha256(pairs.tobytes()).hexdigest()
        )

    return pd.DataFrame({
        "fingerprint": hashes,
        "donor_id": adata.obs[
            "donor_id"
        ].astype(str).to_numpy(),
        "row": np.arange(adata.n_obs)
    })

print("Verifying cell identities", flush=True)

left = fingerprints(local[:, shared])
right = fingerprints(remote)

keys = ["fingerprint", "donor_id"]

left = left.drop_duplicates(keys, keep=False)
right = right.drop_duplicates(keys, keep=False)

matched = left.merge(
    right,
    on=keys,
    suffixes=("_local", "_census"),
    validate="one_to_one"
).sort_values("row_local")

print("\n===== CELL MATCHING =====")
print("Local benchmark cells:", local.n_obs)
print("Census cells:", remote.n_obs)
print("Exactly matched cells:", len(matched))

matched.to_csv(
    OUT / "03_Cell_matching.csv",
    index=False
)

if len(matched) != local.n_obs:
    raise RuntimeError(
        "Not all benchmark cells matched uniquely. "
        "Review matching before comparing models."
    )

indices = matched["row_census"].to_numpy()

embeddings = {
    "cell_id": np.asarray(local.obs_names, dtype=str)
}

print("\n===== EMBEDDING QUALITY =====")

for method in ["scgpt", "geneformer", "uce"]:

    Z = np.asarray(
        remote.obsm[method][indices]
    )

    valid = np.isfinite(Z).all(axis=1)

    print(
        method,
        "Dimensions:", Z.shape,
        "Valid cells:", valid.sum(),
        "Missing cells:", (~valid).sum(),
        flush=True
    )

    embeddings[method] = Z

np.savez_compressed(
    "data/Hosted_Embeddings.npz",
    **embeddings
)

print("\n===== COMPLETED =====")
