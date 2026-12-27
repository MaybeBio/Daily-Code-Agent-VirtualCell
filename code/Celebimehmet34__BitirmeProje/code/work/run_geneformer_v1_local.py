"""Zero-shot Geneformer V1 (gf-6L-30M-i2048) cell embedding extractor on local NVIDIA GPU."""

import argparse
import json
import pickle
import time
from pathlib import Path

import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch
from huggingface_hub import snapshot_download
from transformers import BertForMaskedLM

ROOT = Path(__file__).resolve().parents[1]
MODEL_DIR = ROOT / "work" / "geneformer_v1_30m"


def ensure_v1_assets() -> Path:
    model_sub = MODEL_DIR / "Geneformer-V1-10M"
    tok_path = MODEL_DIR / "geneformer" / "gene_dictionaries_30m" / "token_dictionary_gc30M.pkl"
    if not (model_sub.exists() and tok_path.exists()):
        print("[Geneformer V1 10M] Downloading model and 30M dictionaries from HuggingFace...", flush=True)
        MODEL_DIR.mkdir(parents=True, exist_ok=True)
        snapshot_download(
            repo_id="ctheodoris/Geneformer",
            local_dir=str(MODEL_DIR),
            allow_patterns=[
                "Geneformer-V1-10M/config.json",
                "Geneformer-V1-10M/model.safetensors",
                "geneformer/gene_dictionaries_30m/token_dictionary_gc30M.pkl",
                "geneformer/gene_dictionaries_30m/gene_median_dictionary_gc30M.pkl",
                "geneformer/gene_dictionaries_30m/ensembl_mapping_dict_gc30M.pkl",
                "geneformer/gene_dictionaries_30m/gene_name_id_dict_gc30M.pkl",
            ],
        )
    return MODEL_DIR


def get_ensembl_ids(adata: ad.AnnData, name_to_id: dict) -> list[str | None]:
    # 1. Already ENSG in var_names
    sample = [str(g) for g in adata.var_names[:50]]
    if sum(g.startswith("ENSG") for g in sample) > 25:
        return [str(g).split(".")[0] for g in adata.var_names]

    # 2. Existing Ensembl column in var
    for col in ("ensembl_id", "feature_id", "gene_ids", "ensembl_gene_id", "gene_id"):
        if col in adata.var.columns:
            vals = ["" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v) for v in adata.var[col].tolist()]
            if sum(v.startswith("ENSG") for v in vals[:50]) > 25:
                return [v.split(".")[0] if v.startswith("ENSG") else None for v in vals]

    # 3. Fast local mapping via official Geneformer gene_name_id_dict_gc30M.pkl
    upper_map = {str(k).upper(): v for k, v in name_to_id.items()}
    return [name_to_id.get(str(g)) or upper_map.get(str(g).upper()) for g in adata.var_names]


def prepare_tokens_v1(adata: ad.AnnData, dict_dir: Path):
    with (dict_dir / "token_dictionary_gc30M.pkl").open("rb") as f:
        tokens = pickle.load(f)
    with (dict_dir / "gene_median_dictionary_gc30M.pkl").open("rb") as f:
        medians = pickle.load(f)
    with (dict_dir / "ensembl_mapping_dict_gc30M.pkl").open("rb") as f:
        mapping = pickle.load(f)
    with (dict_dir / "gene_name_id_dict_gc30M.pkl").open("rb") as f:
        name_to_id = pickle.load(f)

    original_ids = get_ensembl_ids(adata, name_to_id)
    canonical = [mapping.get(g, g) if isinstance(g, str) else None for g in original_ids]
    selected = [i for i, g in enumerate(canonical) if g in tokens and g in medians]
    unique_ids = list(dict.fromkeys(canonical[i] for i in selected))
    new_index = {g: i for i, g in enumerate(unique_ids)}
    old_to_new = np.full(adata.n_vars, -1, dtype=np.int32)
    for i in selected:
        old_to_new[i] = new_index[canonical[i]]

    X = adata.X.tocoo() if sp.issparse(adata.X) else sp.coo_matrix(adata.X)
    keep = old_to_new[X.col] >= 0
    collapsed = sp.coo_matrix(
        (X.data[keep], (X.row[keep], old_to_new[X.col[keep]])),
        shape=(adata.n_obs, len(unique_ids)),
    ).tocsr()
    collapsed.sum_duplicates()

    token_ids = np.asarray([tokens[g] for g in unique_ids], dtype=np.int64)
    median_values = np.asarray([medians[g] for g in unique_ids], dtype=np.float64)
    total_counts = np.asarray(X.tocsr().sum(axis=1)).ravel().astype(np.float64)
    total_counts = np.where(total_counts > 0, total_counts, 1.0)

    sequences = []
    pad_id = tokens["<pad>"]
    for i in range(adata.n_obs):
        row = collapsed.getrow(i)
        if row.nnz == 0:
            sequences.append(np.array([pad_id], dtype=np.int64))
            continue
        values = row.data / total_counts[i] * 10_000.0 / median_values[row.indices]
        ranked = token_ids[row.indices[np.argsort(-values)]][:2048]
        sequences.append(ranked)

    stats = {
        "source_genes": int(adata.n_vars),
        "matched_genes": int(len(unique_ids)),
        "min_seq_len": int(min(map(len, sequences))),
        "max_seq_len": int(max(map(len, sequences))),
    }
    return sequences, pad_id, stats


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--batch-size", type=int, default=16)
    args = parser.parse_args()

    t0 = time.perf_counter()
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    model_root = ensure_v1_assets()
    print(f"[Geneformer V1 30M] Loading {args.input} | device={device}", flush=True)
    adata = ad.read_h5ad(args.input)
    sequences, pad_id, stats = prepare_tokens_v1(adata, model_root / "geneformer" / "gene_dictionaries_30m")
    print(f"  Tokenization: {stats}", flush=True)

    model = BertForMaskedLM.from_pretrained(
        model_root / "Geneformer-V1-10M",
        output_hidden_states=True,
    ).eval().to(device)

    order = sorted(range(len(sequences)), key=lambda idx: len(sequences[idx]))
    embed_dim = model.config.hidden_size
    embeddings = np.zeros((len(sequences), embed_dim), dtype=np.float32)

    use_amp = device.type == "cuda"
    with torch.inference_mode():
        for start in range(0, len(order), args.batch_size):
            batch_idx = order[start : start + args.batch_size]
            max_len = max(len(sequences[i]) for i in batch_idx)
            b_ids = np.full((len(batch_idx), max_len), pad_id, dtype=np.int64)
            b_mask = np.zeros((len(batch_idx), max_len), dtype=np.int64)
            for r, orig_i in enumerate(batch_idx):
                s = sequences[orig_i]
                b_ids[r, : len(s)] = s
                b_mask[r, : len(s)] = 1
            ids_t = torch.as_tensor(b_ids, dtype=torch.long, device=device)
            mask_t = torch.as_tensor(b_mask, dtype=torch.long, device=device)
            if use_amp:
                with torch.amp.autocast("cuda", dtype=torch.float16):
                    out = model.bert(input_ids=ids_t, attention_mask=mask_t, output_hidden_states=True)
            else:
                out = model.bert(input_ids=ids_t, attention_mask=mask_t, output_hidden_states=True)
            # Penultimate layer mean-pooling over non-pad tokens (official Geneformer V1 protocol)
            h = out.hidden_states[-2].float()
            m = mask_t.unsqueeze(-1).float()
            pooled = (h * m).sum(dim=1) / m.sum(dim=1).clamp(min=1.0)
            pooled_np = pooled.cpu().numpy()
            for r, orig_i in enumerate(batch_idx):
                embeddings[orig_i] = pooled_np[r]

    if not np.isfinite(embeddings).all():
        raise ValueError("Non-finite values in Geneformer V1 30M embeddings.")

    elapsed = round(time.perf_counter() - t0, 2)
    out_adata = ad.AnnData(X=embeddings, obs=adata.obs.copy())
    out_adata.uns["geneformer_v1_meta"] = json.dumps({
        "model": "ctheodoris/Geneformer/gf-6L-30M-i2048",
        "embed_dim": int(embed_dim),
        "device": str(device),
        "elapsed_seconds": elapsed,
        **stats,
    })
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_adata.write_h5ad(out_path)
    print(f"Saved {out_path}: shape={out_adata.shape}, elapsed={elapsed}s", flush=True)


if __name__ == "__main__":
    main()
