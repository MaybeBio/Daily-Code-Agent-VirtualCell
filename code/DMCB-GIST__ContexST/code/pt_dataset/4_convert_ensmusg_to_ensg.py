import os
import json
import argparse
import numpy as np
import pandas as pd
import scipy.sparse as sp
import anndata as ad
import requests
from io import StringIO
from tqdm import tqdm
from multiprocessing import Pool, cpu_count
from functools import partial


def load_vocab_genes(vocab_path):
    """Load ordered ENSG gene list from vocab.json."""
    with open(vocab_path) as f:
        vocab = json.load(f)
    return [k for k in vocab if k.startswith("ENSG")]


def fetch_mouse_human_orthologs(cache_path: str = None) -> pd.DataFrame:
    """Fetch ENSMUSG -> ENSG ortholog mapping from Ensembl BioMart REST API."""
    if cache_path and os.path.exists(cache_path):
        print(f"Loading cached ortholog mapping from {cache_path}")
        return pd.read_csv(cache_path, sep="\t")

    print("Fetching mouse-human ortholog mapping from Ensembl BioMart...")
    xml_query = """<?xml version="1.0" encoding="UTF-8"?>
<!DOCTYPE Query>
<Query virtualSchemaName="default" formatter="TSV" header="1" uniqueRows="1" count="" datasetConfigVersion="0.6">
    <Dataset name="mmusculus_gene_ensembl" interface="default">
        <Attribute name="ensembl_gene_id"/>
        <Attribute name="external_gene_name"/>
        <Attribute name="hsapiens_homolog_ensembl_gene"/>
        <Attribute name="hsapiens_homolog_orthology_type"/>
        <Attribute name="hsapiens_homolog_orthology_confidence"/>
    </Dataset>
</Query>"""

    url = "http://www.ensembl.org/biomart/martservice"
    response = requests.get(url, params={"query": xml_query}, timeout=300)
    response.raise_for_status()

    df = pd.read_csv(StringIO(response.text), sep="\t") # Cover
    print(f"Retrieved {len(df)} ortholog entries")

    if cache_path:
        os.makedirs(os.path.dirname(cache_path), exist_ok=True)
        df.to_csv(cache_path, sep="\t", index=False)
        print(f"Cached ortholog mapping to {cache_path}")

    return df


def build_mapping(orthologs: pd.DataFrame, one2one_only: bool = True) -> dict:
    
    col_mouse = "Gene stable ID"
    col_human = "Human gene stable ID"
    col_type = "Human homology type"
    col_conf = "Human orthology confidence [0 low, 1 high]"

    df = orthologs.dropna(subset=[col_mouse, col_human])
    df = df[df[col_human].str.startswith("ENSG")]

    if one2one_only:
        df = df[df[col_type] == "ortholog_one2one"]
        print(f"One-to-one orthologs: {len(df)}")
    else:
        df = df.sort_values([col_type, col_conf], ascending=[True, False])
        df = df.drop_duplicates(subset=[col_mouse], keep="first")
        print(f"Total orthologs (deduplicated): {len(df)}")

    mapping = dict(zip(df[col_mouse], df[col_human]))
    print(f"Final mapping size: {len(mapping)} mouse -> human gene pairs")
    return mapping


def _get_ensg_ids(adata, mouse_to_human: dict):

    idx = adata.var.index.astype(str)
    if idx.str.startswith("ENSG").any():
        return idx.tolist(), "index_ensg"

    if idx.str.startswith("ENSMUSG").any():
        mapped = [mouse_to_human.get(x) for x in idx]
        return mapped, "index_ensmusg"

    for col in ["ensembl_id", "ensembl_gene_id"]:
        if col not in adata.var.columns:
            continue
        vals = adata.var[col].astype(str)
        if vals.str.startswith("ENSG").any():
            return vals.tolist(), f"{col}_ensg"
        if vals.str.startswith("ENSMUSG").any():
            mapped = [mouse_to_human.get(x) for x in vals]
            return mapped, f"{col}_ensmusg"

    return None, None


def convert_file(filepath, vocab_genes, vocab_set, vocab_idx, mouse_to_human, output_dir):
    fname = os.path.basename(filepath)
    adata = ad.read_h5ad(filepath)

    n_cells = adata.n_obs
    n_genes_orig = adata.n_vars

    ensg_ids, source = _get_ensg_ids(adata, mouse_to_human)
    if ensg_ids is None:
        return {"file": fname, "status": "skipped_no_ensg", "n_cells": n_cells, "n_genes_orig": n_genes_orig}

    seen = set()
    orig_idx_to_vocab_pos = {} 
    for i, eid in enumerate(ensg_ids):
        if eid is None or eid not in vocab_set or eid in seen:
            continue
        seen.add(eid)
        orig_idx_to_vocab_pos[i] = vocab_idx[eid]

    n_mapped = len(orig_idx_to_vocab_pos)
    if n_mapped == 0:
        return {"file": fname, "status": "no_vocab_genes", "source": source,
                "n_cells": n_cells, "n_genes_orig": n_genes_orig, "n_mapped": 0}

    n_vocab = len(vocab_genes)
    orig_indices = sorted(orig_idx_to_vocab_pos.keys())  
    vocab_positions = np.array([orig_idx_to_vocab_pos[i] for i in orig_indices]) 

    X_old = adata.X
    if sp.issparse(X_old):
        X_subset = X_old.tocsc()[:, orig_indices].tocoo() 
        new_col = vocab_positions[X_subset.col] 
        X_new = sp.csr_matrix(
            (X_subset.data.astype(np.float32), (X_subset.row, new_col)),
            shape=(n_cells, n_vocab), 
        )
    else:
        X_subset = X_old[:, orig_indices] 
        rows, cols = np.nonzero(X_subset)
        vals = np.array([X_subset[r, c] for r, c in zip(rows, cols)], dtype=np.float32)
        new_col = vocab_positions[cols]
        X_new = sp.csr_matrix(
            (vals, (rows, new_col)),
            shape=(n_cells, n_vocab),
        )

    if fname.startswith("human_bowel") \
            and "CenterX_global_px" in adata.obs.columns \
            and "CenterY_global_px" in adata.obs.columns:
        spatial = np.column_stack([
            adata.obs["CenterX_global_px"].values.astype(np.float64),
            adata.obs["CenterY_global_px"].values.astype(np.float64),
        ])
    else:
        spatial = adata.obsm.get("spatial", None)
        if spatial is None:
            x_candidates = ["center_x", "x_centroid", "x"]
            y_candidates = ["center_y", "y_centroid", "y"]
            x_col = next((c for c in x_candidates if c in adata.obs.columns), None) 
            y_col = next((c for c in y_candidates if c in adata.obs.columns), None) 
            if x_col and y_col:
                spatial = np.column_stack([
                    adata.obs[x_col].values.astype(np.float64), 
                    adata.obs[y_col].values.astype(np.float64), 
                ])

    obs = pd.DataFrame(index=adata.obs.index)
    var = pd.DataFrame(index=vocab_genes)
    adata_new = ad.AnnData(X=X_new, obs=obs, var=var)
    if spatial is not None:
        adata_new.obsm["spatial"] = spatial

    out_path = os.path.join(output_dir, fname)
    adata_new.write_h5ad(out_path)

    return {
        "file": fname,
        "status": "converted",
        "source": source,
        "n_cells": n_cells,
        "n_genes_orig": n_genes_orig,
        "n_mapped": n_mapped,
        "n_vocab": n_vocab,
        "has_spatial": spatial is not None,
    }


def _process_one(fname, input_dir, vocab_genes, vocab_set, vocab_idx, mouse_to_human, output_dir):
    filepath = os.path.join(input_dir, fname)
    out_path = os.path.join(output_dir, fname)
    if os.path.exists(out_path):
        return {"file": fname, "status": "skipped_exists"}
    try:
        return convert_file(filepath, vocab_genes, vocab_set, vocab_idx, mouse_to_human, output_dir)
    except Exception as e:
        return {"file": fname, "status": f"error: {e}"}


def main():
    parser = argparse.ArgumentParser(description="Standardize ST h5ad files to vocab gene set")
    parser.add_argument("--input_dir", default="pt_dataset/st")
    parser.add_argument("--output_dir", default="pt_dataset/st_vocab")
    parser.add_argument("--vocab_path", default="vocab.json")
    parser.add_argument("--meta_path", default="pt_dataset/full_meta.xlsx")
    parser.add_argument("--cache_path", default="pt_dataset/biomart_mouse_human_orthologs.tsv") 
    parser.add_argument("--one2one_only", action="store_true", default=True) 
    parser.add_argument("--workers", type=int, default=0, help="Number of parallel workers (0=auto, 1=sequential)")
    args = parser.parse_args()

    vocab_genes = load_vocab_genes(args.vocab_path)
    vocab_set = set(vocab_genes)
    vocab_idx = {g: i for i, g in enumerate(vocab_genes)}
    print(f"Vocab genes: {len(vocab_genes)}")

    orthologs = fetch_mouse_human_orthologs(cache_path=args.cache_path)
    mouse_to_human = build_mapping(orthologs, one2one_only=args.one2one_only)

    files = sorted([f for f in os.listdir(args.input_dir) if f.endswith(".h5ad")])
    print(f"Total files: {len(files)}")

    os.makedirs(args.output_dir, exist_ok=True)

    n_workers = args.workers if args.workers > 0 else min(cpu_count(), 16)
    worker_fn = partial(
        _process_one,
        input_dir=args.input_dir,
        vocab_genes=vocab_genes,
        vocab_set=vocab_set,
        vocab_idx=vocab_idx,
        mouse_to_human=mouse_to_human,
        output_dir=args.output_dir,
    )

    results = []
    if n_workers == 1:
        for fname in tqdm(files, desc="Converting"):
            result = worker_fn(fname)
            results.append(result)
            if result["status"].startswith("error"):
                tqdm.write(f"ERROR {fname}: {result['status']}")
    else:
        print(f"Using {n_workers} workers")
        with Pool(n_workers) as pool:
            for result in tqdm(
                pool.imap_unordered(worker_fn, files),
                total=len(files),
                desc="Converting",
            ):
                results.append(result)
                if result["status"].startswith("error"):
                    tqdm.write(f"ERROR {result['file']}: {result['status']}")

    results_df = pd.DataFrame(results)
    print("\n=== Summary ===")
    print(results_df["status"].value_counts().to_string())
    print(f"\nTotal processed: {len(results_df)}")

    converted = results_df[results_df["status"] == "converted"]
    if len(converted) > 0:
        print(f"Avg genes mapped to vocab: {converted['n_mapped'].mean():.0f} / {len(vocab_genes)}")
        print(f"Files with spatial: {converted['has_spatial'].sum()} / {len(converted)}")

    log_candidates = [
        os.path.join(os.path.dirname(args.input_dir), "convert_to_vocab_log.csv"),
        os.path.join(os.path.dirname(os.path.abspath(__file__)), "convert_to_vocab_log.csv"),
        "/tmp/convert_to_vocab_log.csv",
    ]
    for log_path in log_candidates:
        try:
            results_df.to_csv(log_path, index=False)
            print(f"\nLog saved to {log_path}")
            break
        except (PermissionError, OSError) as e:
            print(f"Failed to save to {log_path}: {e}")


if __name__ == "__main__":
    main()