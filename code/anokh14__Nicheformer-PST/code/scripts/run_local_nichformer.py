#!/usr/bin/env python3

import argparse
import warnings
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch
from huggingface_hub import snapshot_download
from scipy import sparse
from transformers import AutoModelForMaskedLM, AutoTokenizer
from numpy.lib.format import open_memmap


DEFAULT_MODEL_ID = "theislab/Nicheformer"
DEFAULT_MODEL_DIR = Path("models") / "Nicheformer"


def ensure_obs_metadata(adata, species="human", assay="cosmx", modality="spatial"):
    """
    Nicheformer expects `specie`, `assay`, and `modality` in adata.obs.
    Fill them from existing metadata when possible, otherwise use fallbacks.
    """
    def filled_string_series(series, fallback):
        series = series.astype("string")
        return series.fillna(fallback).astype(str)

    if "specie" not in adata.obs.columns:
        if "organism" in adata.obs.columns:
            adata.obs["specie"] = adata.obs["organism"].astype(str)
        else:
            adata.obs["specie"] = species
    else:
        adata.obs["specie"] = filled_string_series(adata.obs["specie"], species)

    if "assay" not in adata.obs.columns:
        adata.obs["assay"] = assay
    else:
        adata.obs["assay"] = filled_string_series(adata.obs["assay"], assay)

    if "modality" not in adata.obs.columns:
        adata.obs["modality"] = modality
    else:
        adata.obs["modality"] = filled_string_series(adata.obs["modality"], modality)

    return adata


def choose_counts_layer(adata, preferred_layer=None):
    """
    Prefer raw-ish counts because tokenization ranks nonzero genes.
    """
    if preferred_layer is not None:
        if preferred_layer not in adata.layers:
            raise ValueError(
                f"Requested layer '{preferred_layer}' not found. "
                f"Available layers: {list(adata.layers.keys())}"
            )
        print(f"[info] using layer: {preferred_layer}")
        return adata.layers[preferred_layer], preferred_layer

    for candidate in ["counts", "raw_counts", "raw", "umi_counts"]:
        if candidate in adata.layers:
            print(f"[info] using layer: {candidate}")
            return adata.layers[candidate], candidate

    print("[info] using adata.X")
    return adata.X, "X"


def maybe_make_var_names_unique(adata):
    if not adata.var_names.is_unique:
        warnings.warn("var_names were not unique; making them unique.")
        adata.var_names_make_unique()
    return adata


def prepare_matrix(matrix):
    if sparse.issparse(matrix):
        return matrix.tocsr()
    return np.asarray(matrix)


def compute_technology_mean(matrix, n_obs=None, chunk_size=2048):
    if hasattr(matrix, "shape") and matrix.shape[0] == 0:
        return np.array([], dtype=np.float32)

    if sparse.issparse(matrix) or isinstance(matrix, np.ndarray):
        mean = matrix.mean(axis=0)
        if sparse.issparse(mean):
            mean = mean.A1
        elif hasattr(mean, "A1"):
            mean = mean.A1
        else:
            mean = np.asarray(mean).ravel()
        return mean.astype(np.float32, copy=False)

    if n_obs is None:
        n_obs = matrix.shape[0]

    total = None
    for start in range(0, n_obs, chunk_size):
        end = min(start + chunk_size, n_obs)
        batch = matrix[start:end]
        if sparse.issparse(batch):
            batch_sum = np.asarray(batch.sum(axis=0)).ravel()
        else:
            batch_sum = np.asarray(batch, dtype=np.float64).sum(axis=0)

        if total is None:
            total = batch_sum.astype(np.float64, copy=False)
        else:
            total += batch_sum

    if total is None:
        return np.array([], dtype=np.float32)

    return (total / float(n_obs)).astype(np.float32, copy=False)


def resolve_model_path(model_id, model_dir, local_files_only=False):
    model_dir = Path(model_dir)
    if model_dir.exists():
        print(f"[info] using local model directory: {model_dir}")
        return model_dir

    if local_files_only:
        raise FileNotFoundError(
            f"Local model directory '{model_dir}' was not found and local-only mode is enabled."
        )

    print(f"[info] downloading model snapshot '{model_id}' to {model_dir}")
    snapshot_path = snapshot_download(
        repo_id=model_id,
        local_dir=str(model_dir),
        local_dir_use_symlinks=False,
    )
    return Path(snapshot_path)


def run_in_batches(
    model,
    input_ids,
    attention_mask,
    batch_size=32,
    device="cpu",
    layer=-1,
    with_context=False,
    progress_offset=0,
    progress_total=None,
):
    outputs = []
    n_cells = input_ids.shape[0]
    if progress_total is None:
        progress_total = n_cells

    model.eval()
    with torch.no_grad():
        for start in range(0, n_cells, batch_size):
            end = min(start + batch_size, n_cells)
            batch_input_ids = input_ids[start:end].to(device)
            batch_attention_mask = attention_mask[start:end].to(device)

            embeddings = model.get_embeddings(
                input_ids=batch_input_ids,
                attention_mask=batch_attention_mask,
                layer=layer,
                with_context=with_context,
            )
            outputs.append(embeddings.detach().cpu())
            print(f"[info] processed {progress_offset + end}/{progress_total} cells")

    return torch.cat(outputs, dim=0).numpy()


def choose_device(requested_device):
    if requested_device != "auto":
        return requested_device

    if torch.cuda.is_available():
        return "cuda"

    if getattr(torch.backends, "mps", None) is not None and torch.backends.mps.is_available():
        return "mps"

    return "cpu"


def load_reference_var_names(model_path):
    reference_h5ad = Path(model_path) / "model.h5ad"
    if not reference_h5ad.exists():
        raise FileNotFoundError(f"Reference model AnnData not found at: {reference_h5ad}")

    reference_adata = ad.read_h5ad(reference_h5ad, backed="r")
    try:
        return reference_adata.var_names.to_numpy(copy=True)
    finally:
        reference_adata.file.close()


def build_gene_alignment(data_var_names, reference_var_names):
    reference_index = {gene: idx for idx, gene in enumerate(reference_var_names)}
    source_indices = []
    target_indices = []

    for src_idx, gene in enumerate(data_var_names):
        target_idx = reference_index.get(gene)
        if target_idx is not None:
            source_indices.append(src_idx)
            target_indices.append(target_idx)

    if not source_indices:
        raise ValueError("No overlapping genes found between input dataset and Nicheformer reference model.")

    print(
        "[info] aligned genes: "
        f"{len(source_indices)}/{len(data_var_names)} input genes matched "
        f"{len(reference_var_names)} reference genes"
    )
    return np.asarray(source_indices), np.asarray(target_indices), len(reference_var_names)


def get_obs_series(adata, column, fallback):
    if column in adata.obs.columns:
        return adata.obs[column].astype(str).to_numpy(copy=True)
    return np.full(adata.n_obs, str(fallback), dtype=object)


def encode_metadata_tokens(values, token_dict, pad_token_id):
    return np.asarray([token_dict.get(value, pad_token_id) for value in values], dtype=np.int64)


def align_matrix_batch(batch_matrix, source_indices, target_indices, n_reference_genes):
    if sparse.issparse(batch_matrix):
        batch_matrix = batch_matrix[:, source_indices].toarray()
    else:
        batch_matrix = np.asarray(batch_matrix)[:, source_indices]

    aligned = np.zeros((batch_matrix.shape[0], n_reference_genes), dtype=np.float32)
    aligned[:, target_indices] = np.asarray(batch_matrix, dtype=np.float32)
    return aligned


def tokenize_batch(tokenizer, batch_matrix, species_tokens, technology_tokens, modality_tokens):
    token_ids = tokenizer._tokenize_gene_expression(batch_matrix)

    special_tokens = np.stack(
        [species_tokens, technology_tokens, modality_tokens],
        axis=1,
    ).astype(np.int64, copy=False)

    token_ids = np.concatenate(
        [special_tokens, token_ids[:, :(tokenizer.max_length - special_tokens.shape[1])]],
        axis=1,
    )
    attention_mask = token_ids != tokenizer.pad_token_id

    return (
        torch.tensor(token_ids, dtype=torch.long),
        torch.tensor(attention_mask),
    )


def build_output_adata(adata, embeddings, embedding_key, model_path, matrix_name, model_id, layer):
    slim_adata = ad.AnnData(obs=adata.obs.copy())
    slim_adata.obsm[embedding_key] = embeddings
    slim_adata.uns[f"{embedding_key}_model_id"] = model_id
    slim_adata.uns[f"{embedding_key}_model_dir"] = str(model_path)
    slim_adata.uns[f"{embedding_key}_layer"] = layer
    slim_adata.uns[f"{embedding_key}_counts_layer"] = matrix_name
    slim_adata.uns[f"{embedding_key}_note"] = (
        "Slim embedding output: original expression matrix/layers were omitted to reduce memory usage."
    )

    if "spatial" in adata.obsm:
        slim_adata.obsm["spatial"] = np.asarray(adata.obsm["spatial"])

    return slim_adata


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True, help="Path to input .h5ad")
    parser.add_argument("--output-prefix", default="nicheformer_output", help="Prefix for output files")
    parser.add_argument("--model-id", default=DEFAULT_MODEL_ID, help="Hugging Face model id")
    parser.add_argument("--model-dir", default=str(DEFAULT_MODEL_DIR), help="Local directory for the model snapshot")
    parser.add_argument("--download-only", action="store_true", help="Only download the model repo locally and exit")
    parser.add_argument("--local-files-only", action="store_true", help="Fail if the local model directory is missing")
    parser.add_argument("--technology-mean-out", default=None, help="Optional .npy path to save the computed technology mean")
    parser.add_argument("--technology-mean-in", default=None, help="Optional .npy path to load instead of recomputing")
    parser.add_argument("--layer", type=int, default=-1, help="Transformer layer to extract; -1 = last")
    parser.add_argument("--batch-size", type=int, default=32, help="Batch size for embedding inference")
    parser.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda", "mps"], help="Compute device")
    parser.add_argument("--counts-layer", default=None, help="Optional layer to use instead of adata.X")
    parser.add_argument("--species", default="human", help="Fallback specie label")
    parser.add_argument("--assay", default="cosmx", help="Fallback assay label")
    parser.add_argument("--modality", default="spatial", help="Fallback modality label")
    parser.add_argument("--embedding-key", default="X_nicheformer", help="obsm key to store embeddings")
    parser.add_argument("--save-csv", action="store_true", help="Also save embeddings as CSV")
    parser.add_argument(
        "--h5ad-output",
        default="auto",
        choices=["auto", "full", "slim", "none"],
        help="How to write the .h5ad output. 'auto' uses slim mode for large datasets.",
    )
    args = parser.parse_args()

    model_path = resolve_model_path(
        model_id=args.model_id,
        model_dir=args.model_dir,
        local_files_only=args.local_files_only,
    )

    if args.download_only:
        print(f"[done] model available locally at: {model_path}")
        return

    device = choose_device(args.device)
    print(f"[info] device = {device}")

    adata = ad.read_h5ad(args.input, backed="r")
    print(f"[info] loaded: {adata}")

    if not adata.var_names.is_unique:
        raise ValueError("Input var_names must be unique for streaming mode.")

    matrix, matrix_name = choose_counts_layer(adata, preferred_layer=args.counts_layer)

    if args.technology_mean_in is not None:
        technology_mean = np.load(args.technology_mean_in)
        print(f"[info] loaded technology mean from: {args.technology_mean_in}")
    else:
        technology_mean = compute_technology_mean(matrix, n_obs=adata.n_obs)
        print(f"[info] computed technology mean from matrix: {matrix_name}")

    if args.technology_mean_out is not None:
        np.save(args.technology_mean_out, technology_mean)
        print(f"[done] wrote technology mean to: {args.technology_mean_out}")

    print("[info] loading tokenizer/model from local files...")
    tokenizer = AutoTokenizer.from_pretrained(
        str(model_path),
        trust_remote_code=True,
        local_files_only=True,
    )
    model = AutoModelForMaskedLM.from_pretrained(
        str(model_path),
        trust_remote_code=True,
        local_files_only=True,
    )
    model.to(device)

    source_gene_idx, target_gene_idx, n_reference_genes = build_gene_alignment(
        adata.var_names.to_numpy(copy=True),
        load_reference_var_names(model_path),
    )

    species_values = get_obs_series(adata, "specie", args.species)
    assay_values = get_obs_series(adata, "assay", args.assay)
    modality_values = get_obs_series(adata, "modality", args.modality)

    species_tokens = encode_metadata_tokens(species_values, tokenizer.species_dict, tokenizer.pad_token_id)
    technology_tokens = encode_metadata_tokens(assay_values, tokenizer.technology_dict, tokenizer.pad_token_id)
    modality_tokens = encode_metadata_tokens(modality_values, tokenizer.modality_dict, tokenizer.pad_token_id)

    if hasattr(tokenizer, "_load_technology_mean"):
        tokenizer._load_technology_mean(technology_mean)
        print("[info] tokenizer technology mean loaded")
    else:
        print("[warn] tokenizer has no _load_technology_mean method; continuing without it")

    print("[info] generating embeddings...")
    out_h5ad = f"{args.output_prefix}.h5ad"
    out_npy = f"{args.output_prefix}.npy"
    embedding_dim = model.config.dim_model
    embeddings = open_memmap(out_npy, mode="w+", dtype=np.float32, shape=(adata.n_obs, embedding_dim))

    for start in range(0, adata.n_obs, args.batch_size):
        end = min(start + args.batch_size, adata.n_obs)
        batch_matrix = align_matrix_batch(
            matrix[start:end],
            source_gene_idx,
            target_gene_idx,
            n_reference_genes,
        )
        batch_input_ids, batch_attention_mask = tokenize_batch(
            tokenizer,
            batch_matrix,
            species_tokens[start:end],
            technology_tokens[start:end],
            modality_tokens[start:end],
        )
        batch_embeddings = run_in_batches(
            model=model,
            input_ids=batch_input_ids,
            attention_mask=batch_attention_mask,
            batch_size=args.batch_size,
            device=device,
            layer=args.layer,
            with_context=False,
            progress_offset=start,
            progress_total=adata.n_obs,
        )
        embeddings[start:end] = batch_embeddings.astype(np.float32, copy=False)
        embeddings.flush()

    print(f"[info] embedding shape = {embeddings.shape}")

    h5ad_output_mode = args.h5ad_output
    if h5ad_output_mode == "auto":
        h5ad_output_mode = "slim" if adata.n_obs > 200_000 else "full"
        print(f"[info] h5ad output mode auto-selected: {h5ad_output_mode}")

    if h5ad_output_mode == "full":
        full_adata = ad.read_h5ad(args.input)
        full_adata = maybe_make_var_names_unique(full_adata)
        full_adata = ensure_obs_metadata(
            full_adata,
            species=args.species,
            assay=args.assay,
            modality=args.modality,
        )
        full_adata.obsm[args.embedding_key] = np.asarray(embeddings)
        full_adata.uns[f"{args.embedding_key}_model_id"] = args.model_id
        full_adata.uns[f"{args.embedding_key}_model_dir"] = str(model_path)
        full_adata.uns[f"{args.embedding_key}_layer"] = args.layer
        full_adata.uns[f"{args.embedding_key}_counts_layer"] = matrix_name
        full_adata.write_h5ad(out_h5ad)
        print(f"[done] wrote: {out_h5ad}")
    elif h5ad_output_mode == "slim":
        slim_adata = build_output_adata(
            adata=adata,
            embeddings=np.asarray(embeddings),
            embedding_key=args.embedding_key,
            model_path=model_path,
            matrix_name=matrix_name,
            model_id=args.model_id,
            layer=args.layer,
        )
        slim_adata.write_h5ad(out_h5ad)
        print(f"[done] wrote: {out_h5ad}")
    else:
        print("[info] skipping .h5ad output")

    print(f"[done] wrote: {out_npy}")

    if args.save_csv:
        columns = [f"NF_{i}" for i in range(embeddings.shape[1])]
        df = pd.DataFrame(np.asarray(embeddings), index=adata.obs_names, columns=columns)
        out_csv = f"{args.output_prefix}.csv"
        df.to_csv(out_csv)
        print(f"[done] wrote: {out_csv}")

    if adata.isbacked:
        adata.file.close()


if __name__ == "__main__":
    main()
