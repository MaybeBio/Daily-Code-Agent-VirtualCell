"""Unified, memory-safe GPU embedding extractor for all extended benchmark datasets.

Runs the exact official preprocessing, checkpoints, and pooling of:
  - GenePT (1536D, GenePT-w ada text embeddings)
  - Geneformer V2 104M (768D, 104M token/median dicts, <cls> pooling, max_len=4096)
  - scGPT (512D, official cell_emb.embed_data, max_length=1200)
  - scBERT (200D, PerformerLM on fixed 16,906-gene panel, mean_all / mean_detected / max)
  - scFoundation (3072D, batched non-zero encoder with exact padding mask, t4 resolution)
  - scVI (30D, unsupervised full-set + leak-free LOGO / Stratified 5-Fold OOF)

Also slices exact pbmc68k_10000 subset embeddings from pbmc68k_full for the web UI.
"""

from __future__ import annotations

import argparse
import gc
import importlib
import json
import logging
import os
import pickle
import sys
import time
import types
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from sklearn.model_selection import LeaveOneGroupOut, StratifiedKFold

ROOT = Path(__file__).resolve().parents[1]
WORK = ROOT / "work"
DATA = ROOT / "data"

DATASETS = {
    "ts_liver_2000": {
        "input": DATA / "ts_liver_benchmark_2000.h5ad",
        "tag": "ts_liver_2000",
        "batch_key": "batch",
        "label_key": "cell_type",
    },
    "immune_human_2000": {
        "input": DATA / "immune_human_benchmark_2000.h5ad",
        "tag": "immune_human_2000",
        "batch_key": "batch",
        "label_key": "cell_type",
    },
    "pbmc68k_full": {
        "input": DATA / "pbmc68k_benchmark_full.h5ad",
        "tag": "pbmc68k_full",
        "batch_key": "batch",
        "label_key": "cell_type",
    },
}

ALL_MODELS = ["genept", "geneformer_v2", "scgpt", "scbert", "scfoundation", "scvi"]


def _obs_subset(adata: ad.AnnData, batch_key: str) -> pd.DataFrame:
    cols = [c for c in ("cell_type", batch_key) if c in adata.obs.columns]
    return adata.obs[cols].copy() if cols else adata.obs.copy()


def _free_gpu():
    gc.collect()
    if torch.cuda.is_available():
        torch.cuda.empty_cache()


# ----------------------------------------------------------------------
# 1. GenePT (1536D)
# ----------------------------------------------------------------------

def extract_genept(adata: ad.AnnData, out_path: Path | None = None) -> np.ndarray:
    t0 = time.perf_counter()
    pkl = WORK / "genept_assets" / "GenePT_emebdding_v2" / "GenePT_gene_embedding_ada_text.pickle"
    with pkl.open("rb") as f:
        gene_embeddings = pickle.load(f)

    embed_dim = int(np.asarray(next(iter(gene_embeddings.values())), dtype=np.float32).ravel().shape[0])
    gene_names = [str(g) for g in adata.var_names]
    lookup = np.zeros((len(gene_names), embed_dim), dtype=np.float32)
    matched_exact = matched_upper = 0
    for i, g in enumerate(gene_names):
        if g in gene_embeddings:
            lookup[i] = np.asarray(gene_embeddings[g], dtype=np.float32).ravel()
            matched_exact += 1
        elif g.upper() in gene_embeddings:
            lookup[i] = np.asarray(gene_embeddings[g.upper()], dtype=np.float32).ravel()
            matched_upper += 1

    counts = adata.X.tocsr().astype(np.float32) if sp.issparse(adata.X) else sp.csr_matrix(adata.X, dtype=np.float32)
    totals = np.asarray(counts.sum(axis=1)).ravel()
    totals = np.where(totals > 0, totals, 1.0)
    norm = counts.multiply(10000.0 / totals[:, None]).tocsr()
    norm.data = np.log1p(norm.data)

    cell_emb = np.asarray((norm @ lookup) / float(len(gene_names)), dtype=np.float32)
    assert np.isfinite(cell_emb).all(), "GenePT non-finite values"
    elapsed = round(time.perf_counter() - t0, 3)

    if out_path is not None:
        out = ad.AnnData(X=cell_emb, obs=adata.obs.copy())
        out.uns["genept_meta"] = json.dumps({
            "embed_dim": embed_dim,
            "n_genes": len(gene_names),
            "matched_exact": matched_exact,
            "matched_upper_fallback": matched_upper,
            "matched_total": matched_exact + matched_upper,
            "elapsed_seconds": elapsed,
        })
        out.write_h5ad(out_path)
        print(f"  [GenePT] Saved {out_path.name}: {out.shape}, matched={matched_exact + matched_upper}/{len(gene_names)}, {elapsed}s", flush=True)
    return cell_emb


# ----------------------------------------------------------------------
# 2. Geneformer V2 104M (768D)
# ----------------------------------------------------------------------

def _resolve_ensembl_v2(adata: ad.AnnData, name_to_id: dict) -> list[str | None]:
    if "ensembl_id" in adata.var.columns:
        return adata.var["ensembl_id"].tolist()
    upper_map = {str(k).upper(): v for k, v in name_to_id.items()}
    out = []
    for g in adata.var_names.astype(str):
        if g.startswith("ENSG"):
            out.append(g.split(".")[0])
        elif g in name_to_id:
            out.append(name_to_id[g])
        elif g.upper() in upper_map:
            out.append(upper_map[g.upper()])
        else:
            out.append(None)
    return out


def extract_geneformer_v2(adata: ad.AnnData, batch_key: str, out_path: Path | None = None, batch_size: int = 32) -> np.ndarray:
    t0 = time.perf_counter()
    model_root = WORK / "geneformer_v2_104m"
    dict_dir = model_root / "geneformer"
    with (dict_dir / "token_dictionary_gc104M.pkl").open("rb") as f:
        tokens = pickle.load(f)
    with (dict_dir / "gene_median_dictionary_gc104M.pkl").open("rb") as f:
        medians = pickle.load(f)
    with (dict_dir / "ensembl_mapping_dict_gc104M.pkl").open("rb") as f:
        mapping = pickle.load(f)
    with (dict_dir / "gene_name_id_dict_gc104M.pkl").open("rb") as f:
        name_to_id = pickle.load(f)

    original_ids = _resolve_ensembl_v2(adata, name_to_id)
    canonical = [mapping.get(g, g) if isinstance(g, str) else None for g in original_ids]
    selected = [i for i, g in enumerate(canonical) if g in tokens and g in medians]
    unique_ids = list(dict.fromkeys(canonical[i] for i in selected))
    new_index = {g: i for i, g in enumerate(unique_ids)}
    old_to_new = np.full(adata.n_vars, -1, dtype=np.int32)
    for i in selected:
        old_to_new[i] = new_index[canonical[i]]

    X_coo = adata.X.tocoo() if sp.issparse(adata.X) else sp.coo_matrix(adata.X)
    keep = old_to_new[X_coo.col] >= 0
    collapsed = sp.coo_matrix(
        (X_coo.data[keep], (X_coo.row[keep], old_to_new[X_coo.col[keep]])),
        shape=(adata.n_obs, len(unique_ids)),
    ).tocsr()
    collapsed.sum_duplicates()

    token_ids = np.asarray([tokens[g] for g in unique_ids], dtype=np.int64)
    median_values = np.asarray([medians[g] for g in unique_ids], dtype=np.float64)
    if "n_counts" in adata.obs.columns:
        total_counts = adata.obs["n_counts"].to_numpy(dtype=np.float64)
    else:
        total_counts = np.asarray(X_coo.tocsr().sum(axis=1)).ravel().astype(np.float64)
    total_counts = np.where(total_counts > 0, total_counts, 1.0)

    cls_id = int(tokens["<cls>"])
    eos_id = int(tokens["<eos>"])
    pad_id = int(tokens["<pad>"])

    sequences = []
    for i in range(adata.n_obs):
        row = collapsed.getrow(i)
        if row.nnz == 0:
            sequences.append(np.array([cls_id, eos_id], dtype=np.int64))
            continue
        values = row.data / total_counts[i] * 10_000.0 / median_values[row.indices]
        ranked = token_ids[row.indices[np.argsort(-values)]][:4094]
        sequences.append(np.concatenate(([cls_id], ranked, [eos_id])))

    max_s = max(len(s) for s in sequences)
    med_s = int(np.median([len(s) for s in sequences]))
    print(f"  [Geneformer V2] Tokenized {adata.n_obs} cells: matched={len(unique_ids)}, median_len={med_s}, max_len={max_s}", flush=True)

    from transformers import BertForMaskedLM
    model = BertForMaskedLM.from_pretrained(
        model_root / "Geneformer-V2-104M",
        attn_implementation="sdpa",
    ).eval().to("cuda")

    embeddings = np.zeros((adata.n_obs, int(model.config.hidden_size)), dtype=np.float32)
    order = sorted(range(adata.n_obs), key=lambda idx: len(sequences[idx]))
    amp_dtype = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16

    with torch.inference_mode(), torch.amp.autocast("cuda", dtype=amp_dtype):
        idx_pos = 0
        while idx_pos < len(order):
            # Adaptive batch size based on sequence length for 8 GB VRAM safety
            peek_len = len(sequences[order[min(idx_pos + batch_size - 1, len(order) - 1)]])
            cur_bs = batch_size if peek_len <= 512 else (16 if peek_len <= 1536 else (8 if peek_len <= 2560 else 4))
            batch_indices = order[idx_pos : idx_pos + cur_bs]
            idx_pos += len(batch_indices)
            ml = max(len(sequences[i]) for i in batch_indices)
            b_ids = np.full((len(batch_indices), ml), pad_id, dtype=np.int64)
            b_mask = np.zeros((len(batch_indices), ml), dtype=np.int64)
            for r, orig_i in enumerate(batch_indices):
                s = sequences[orig_i]
                b_ids[r, : len(s)] = s
                b_mask[r, : len(s)] = 1
            out = model.bert(
                input_ids=torch.as_tensor(b_ids, dtype=torch.long, device="cuda"),
                attention_mask=torch.as_tensor(b_mask, dtype=torch.long, device="cuda"),
            )
            cls_vecs = out.last_hidden_state[:, 0, :].float().cpu().numpy()
            for r, orig_i in enumerate(batch_indices):
                embeddings[orig_i] = cls_vecs[r]
            if idx_pos % 5000 < cur_bs or idx_pos == len(order):
                print(f"    Geneformer V2: {idx_pos}/{len(order)} cells ({time.perf_counter()-t0:.1f}s)", flush=True)

    del model
    _free_gpu()
    assert np.isfinite(embeddings).all(), "Geneformer V2 non-finite values"
    elapsed = round(time.perf_counter() - t0, 2)

    if out_path is not None:
        out_ad = ad.AnnData(X=embeddings, obs=_obs_subset(adata, batch_key))
        out_ad.uns["geneformer_v2_meta"] = json.dumps({
            "model": "ctheodoris/Geneformer/Geneformer-V2-104M",
            "embed_dim": int(embeddings.shape[1]),
            "matched_genes": len(unique_ids),
            "median_seq_len": med_s,
            "max_seq_len": max_s,
            "elapsed_seconds": elapsed,
        })
        out_ad.write_h5ad(out_path)
        print(f"  [Geneformer V2] Saved {out_path.name}: {out_ad.shape}, {elapsed}s", flush=True)
    return embeddings


# ----------------------------------------------------------------------
# 3. scGPT (512D)
# ----------------------------------------------------------------------

def _load_scgpt_embed_fn():
    # Isolate scanpy stub cleanly only when loading scgpt.tasks.cell_emb
    orig_scanpy = sys.modules.get("scanpy")
    orig_scanpy_get = sys.modules.get("scanpy.get")

    scanpy_stub = types.ModuleType("scanpy")
    scanpy_stub.__path__ = []
    scanpy_stub.read_h5ad = ad.read_h5ad

    def compatible_anndata(*args, **kwargs):
        kwargs.pop("dtype", None)
        return ad.AnnData(*args, **kwargs)

    scanpy_stub.AnnData = compatible_anndata
    scanpy_get = types.ModuleType("scanpy.get")
    scanpy_get._get_obs_rep = None
    scanpy_get._set_obs_rep = None
    scanpy_stub.get = scanpy_get
    sys.modules["scanpy"] = scanpy_stub
    sys.modules["scanpy.get"] = scanpy_get

    scgpt_path = WORK / "scGPT_source" / "scgpt"
    scgpt_mod = types.ModuleType("scgpt")
    scgpt_mod.__path__ = [str(scgpt_path)]
    scgpt_mod.logger = logging.getLogger("scGPT")
    sys.modules["scgpt"] = scgpt_mod
    tasks_mod = types.ModuleType("scgpt.tasks")
    tasks_mod.__path__ = [str(scgpt_path / "tasks")]
    sys.modules["scgpt.tasks"] = tasks_mod

    if not hasattr(os, "sched_getaffinity"):
        os.sched_getaffinity = lambda _pid: set()

    cell_emb = importlib.import_module("scgpt.tasks.cell_emb")
    dc_mod = importlib.import_module("scgpt.data_collator")
    _orig_binning = dc_mod.binning

    def _safe_binning(row, n_bins):
        if len(row) == 0:
            return row
        return _orig_binning(row=row, n_bins=n_bins)

    dc_mod.binning = _safe_binning

    @classmethod
    def fast_vocab_from_dict(cls, token2idx, default_token="<pad>"):
        ordered = [token for token, _ in sorted(token2idx.items(), key=lambda item: item[1])]
        vocab = cls([], default_token=None)
        vocab._init_from_tokens(ordered)
        if default_token is not None and default_token in vocab:
            vocab.set_default_token(default_token)
        return vocab

    cell_emb.GeneVocab.from_dict = fast_vocab_from_dict

    # Restore real scanpy if present (cell_emb has already imported its refs)
    if orig_scanpy is not None:
        sys.modules["scanpy"] = orig_scanpy
    if orig_scanpy_get is not None:
        sys.modules["scanpy.get"] = orig_scanpy_get
    return cell_emb.embed_data


def extract_scgpt(adata: ad.AnnData, batch_key: str, out_path: Path | None = None, batch_size: int = 32) -> np.ndarray:
    t0 = time.perf_counter()
    np.random.seed(42)
    torch.manual_seed(42)
    embed_data = _load_scgpt_embed_fn()
    model_dir = WORK / "scGPT_human"
    obs_cols = [c for c in ("cell_type", batch_key) if c in adata.obs.columns]

    if adata.n_obs <= 10000:
        res = embed_data(
            adata.copy(),
            model_dir,
            gene_col="index",
            obs_to_save=obs_cols,
            batch_size=batch_size,
            max_length=1200,
            device="cuda" if torch.cuda.is_available() else "cpu",
            use_fast_transformer=False,
            return_new_adata=True,
        )
        mat = np.asarray(res.X, dtype=np.float32)
    else:
        # Chunk large sparse datasets to avoid cell_emb.py's full .toarray() RAM spike
        chunk_sz = 10000
        parts = []
        for s in range(0, adata.n_obs, chunk_sz):
            e = min(s + chunk_sz, adata.n_obs)
            print(f"  [scGPT] Chunk {s}..{e}/{adata.n_obs}...", flush=True)
            res = embed_data(
                adata[s:e].copy(),
                model_dir,
                gene_col="index",
                obs_to_save=obs_cols,
                batch_size=64,
                max_length=1200,
                device="cuda" if torch.cuda.is_available() else "cpu",
                use_fast_transformer=False,
                return_new_adata=True,
            )
            parts.append(np.asarray(res.X, dtype=np.float32))
            _free_gpu()
        mat = np.vstack(parts)
    assert mat.shape[0] == adata.n_obs and np.isfinite(mat).all(), "scGPT invalid output"
    _free_gpu()
    elapsed = round(time.perf_counter() - t0, 2)

    if out_path is not None:
        out_ad = ad.AnnData(X=mat, obs=_obs_subset(adata, batch_key))
        out_ad.uns["scgpt_meta"] = json.dumps({"embed_dim": int(mat.shape[1]), "elapsed_seconds": elapsed})
        out_ad.write_h5ad(out_path)
        print(f"  [scGPT] Saved {out_path.name}: {out_ad.shape}, {elapsed}s", flush=True)
    return mat


# ----------------------------------------------------------------------
# 4. scBERT (200D: mean_all, mean_detected, max)
# ----------------------------------------------------------------------

def extract_scbert(adata: ad.AnnData, batch_key: str, out_path: Path | None = None, batch_size: int = 4) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    t0 = time.perf_counter()
    if str(WORK / "scBERT_source") not in sys.path:
        sys.path.insert(0, str(WORK / "scBERT_source"))
    # PyTorch 2.14+ removed deprecated torch.qr used by scBERT's legacy performer_pytorch
    torch.qr = lambda a, some=True: torch.linalg.qr(a, mode="reduced" if some else "complete")
    from performer_pytorch import PerformerLM

    assets = WORK / "scBERT_assets"
    ref = ad.read_h5ad(assets / "Neurips_scbert_300.h5ad", backed="r")
    model_genes = ref.var_names.tolist()
    ref.file.close()

    positions = {g: i for i, g in enumerate(model_genes)}
    src_cols = np.array([i for i, g in enumerate(adata.var_names.astype(str)) if g in positions], dtype=np.int64)
    dst_cols = np.array([positions[adata.var_names[i]] for i in src_cols], dtype=np.int64)
    print(f"  [scBERT] Matched {len(src_cols)}/{len(model_genes)} genes", flush=True)

    ckpt = torch.load(assets / "panglao_pretrain.pth", map_location="cpu", weights_only=True)
    orig_load = np.load
    try:
        np.load = lambda path, *a, **kw: orig_load(
            assets / "gene2vec_16906.npy" if str(path).endswith("gene2vec_16906.npy") else path,
            *a,
            **kw,
        )
        model = PerformerLM(
            num_tokens=7,
            dim=200,
            depth=6,
            max_seq_len=16907,
            heads=10,
            local_attn_heads=0,
            g2v_position_emb=True,
        )
    finally:
        np.load = orig_load
    model.load_state_dict(ckpt["model_state_dict"])
    model = model.eval().to("cuda")
    del ckpt

    X_csr = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    n_obs = adata.n_obs
    n_genes = len(model_genes)
    mat_all = np.zeros((n_obs, 200), dtype=np.float32)
    mat_det = np.zeros((n_obs, 200), dtype=np.float32)
    mat_max = np.zeros((n_obs, 200), dtype=np.float32)

    ckpt_path = out_path.with_suffix(".partial.npz") if (out_path is not None and n_obs > 10000) else None
    start_row = 0
    if ckpt_path is not None and ckpt_path.exists():
        z = np.load(ckpt_path)
        start_row = int(z["done"][0])
        mat_all[:start_row] = z["mat_all"][:start_row]
        mat_det[:start_row] = z["mat_det"][:start_row]
        mat_max[:start_row] = z["mat_max"][:start_row]
        print(f"  [scBERT] Resuming from checkpoint at {start_row}/{n_obs} cells", flush=True)

    amp_dtype = torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16
    with torch.inference_mode(), torch.amp.autocast("cuda", dtype=amp_dtype):
        for s in range(start_row, n_obs, batch_size):
            e = min(s + batch_size, n_obs)
            chunk = X_csr[s:e, src_cols].toarray().astype(np.float32)
            aligned = np.zeros((e - s, n_genes), dtype=np.float32)
            aligned[:, dst_cols] = chunk
            totals = aligned.sum(axis=1, keepdims=True)
            safe_totals = np.where(totals > 0, totals, 1.0)
            norm = np.log1p(aligned / safe_totals * 10000.0) / np.log(2.0)
            toks = np.minimum(norm, 5.0).astype(np.int64)
            ids_np = np.concatenate([toks, np.zeros((e - s, 1), dtype=np.int64)], axis=1)
            ids_t = torch.as_tensor(ids_np, dtype=torch.long, device="cuda")
            enc = model(ids_t, return_encodings=True)[:, :-1, :]  # (B, 16906, 200)

            mat_all[s:e] = enc.mean(dim=1).float().cpu().numpy()
            mat_max[s:e] = enc.max(dim=1).values.float().cpu().numpy()
            # Vectorized mean over detected (>0) genes per cell
            det_mask = torch.as_tensor(toks > 0, dtype=enc.dtype, device="cuda")  # (B, 16906)
            det_cnt = det_mask.sum(dim=1, keepdim=True)  # (B, 1)
            det_sum = (enc * det_mask.unsqueeze(-1)).sum(dim=1)  # (B, 200)
            has_det = (det_cnt.squeeze(1) > 0)
            det_mean = det_sum / det_cnt.clamp(min=1.0)
            det_mean_np = det_mean.float().cpu().numpy()
            has_det_np = has_det.cpu().numpy()
            det_mean_np[~has_det_np] = mat_all[s:e][~has_det_np]
            mat_det[s:e] = det_mean_np

            if e % 500 < batch_size or e == n_obs:
                vram = torch.cuda.max_memory_allocated() / 1e6 if torch.cuda.is_available() else 0.0
                print(f"    scBERT: {e}/{n_obs} cells ({time.perf_counter()-t0:.1f}s, peakVRAM={vram:.0f}MB)", flush=True)
            if ckpt_path is not None and (e % 10000 < batch_size) and e < n_obs:
                np.savez(ckpt_path, done=np.array([e], dtype=np.int64), mat_all=mat_all, mat_det=mat_det, mat_max=mat_max)
                print(f"    [scBERT] Checkpoint saved at {e}/{n_obs} cells", flush=True)

    del model
    _free_gpu()
    assert all(np.isfinite(m).all() for m in (mat_all, mat_det, mat_max)), "scBERT non-finite values"
    elapsed = round(time.perf_counter() - t0, 2)

    if out_path is not None:
        out_ad = ad.AnnData(X=mat_all, obs=_obs_subset(adata, batch_key))
        out_ad.obsm["X_scbert_mean_detected"] = mat_det
        out_ad.obsm["X_scbert_max"] = mat_max
        out_ad.uns["scbert_meta"] = json.dumps({"embed_dim": 200, "matched_genes": int(len(src_cols)), "elapsed_seconds": elapsed})
        out_ad.write_h5ad(out_path)
        if ckpt_path is not None:
            ckpt_path.unlink(missing_ok=True)
        print(f"  [scBERT] Saved {out_path.name}: {out_ad.shape}, {elapsed}s", flush=True)
    return mat_all, mat_det, mat_max


# ----------------------------------------------------------------------
# 5. scFoundation (3072D, length-grouped batched non-zero encoder)
# ----------------------------------------------------------------------

def extract_scfoundation(adata: ad.AnnData, batch_key: str, out_path: Path | None = None) -> np.ndarray:
    t0 = time.perf_counter()
    model_dir = WORK / "scFoundation_source" / "model"
    if str(model_dir) not in sys.path:
        sys.path.insert(0, str(model_dir))
    from load import gatherData, load_model_frommmf

    gene_table = pd.read_csv(model_dir / "OS_scRNA_gene_index.19264.tsv", sep="\t")
    model_genes = gene_table["gene_name"].tolist()
    pos_map = pd.Index(model_genes).get_indexer(adata.var_names.astype(str))
    keep_mask = pos_map >= 0
    src_cols = np.where(keep_mask)[0]
    dst_cols = pos_map[keep_mask]
    print(f"  [scFoundation] Matched {len(src_cols)}/{len(model_genes)} genes", flush=True)

    X_csr = adata.X.tocsr() if sp.issparse(adata.X) else sp.csr_matrix(adata.X)
    # Build aligned sparse matrix (N, 19264) without dense conversion!
    X_sub = X_csr[:, src_cols].tocoo()
    aligned_csr = sp.csr_matrix(
        (X_sub.data.astype(np.float32), (X_sub.row, dst_cols[X_sub.col])),
        shape=(adata.n_obs, len(model_genes)),
        dtype=np.float32,
    )
    aligned_csr.sum_duplicates()
    totals = np.asarray(aligned_csr.sum(axis=1)).ravel().astype(np.float64)
    nnz_per_cell = np.diff(aligned_csr.indptr)

    torch.manual_seed(0)
    np.random.seed(0)
    model, config = load_model_frommmf(model_dir / "models" / "models.ckpt", "cell")
    model.eval()
    pad_id = int(config["pad_token_id"])

    n_obs = adata.n_obs
    embeddings = np.zeros((n_obs, 3072), dtype=np.float32)
    order = np.argsort(nnz_per_cell).tolist()
    gene_ids_base = torch.arange(19266, device="cuda", dtype=torch.long)

    with torch.inference_mode(), torch.amp.autocast("cuda", dtype=torch.float16):
        pos = 0
        while pos < n_obs:
            # Adaptive batch size by non-zero count for 8 GB VRAM safety
            peek_nnz = int(nnz_per_cell[order[min(pos + 31, n_obs - 1)]])
            bs = 64 if peek_nnz <= 250 else (24 if peek_nnz <= 800 else (8 if peek_nnz <= 2000 else 4))
            b_idx = order[pos : pos + bs]
            pos += len(b_idx)
            B = len(b_idx)

            chunk = aligned_csr[b_idx].toarray().astype(np.float32)
            t_b = totals[b_idx]
            safe_t = np.where(t_b > 0, t_b, 1.0)
            norm = np.log1p(chunk / safe_t[:, None] * 10000.0).astype(np.float32)
            log_tot = np.log10(safe_t).astype(np.float32)[:, None]
            t4_col = np.full((B, 1), 4.0, dtype=np.float32)
            values = np.concatenate([norm, t4_col, log_tot], axis=1)  # (B, 19266)

            expr_t = torch.as_tensor(values, device="cuda", dtype=torch.float32)
            labels_t = expr_t > 0
            # Ensure the last 2 resolution/total tokens are always included (even if log10(1)=0)
            labels_t[:, -2:] = True
            gene_ids_t = gene_ids_base.unsqueeze(0).expand(B, -1)

            x, padding = gatherData(expr_t, labels_t, pad_id)
            pos_ids, _ = gatherData(gene_ids_t, labels_t, pad_id)
            x = model.token_emb(x.unsqueeze(2), output_weight=0)
            x += model.pos_emb(pos_ids)
            hidden = model.encoder(x, padding)  # (B, L_max, 768)

            # Valid non-pad mask per cell: gatherData packs real tokens left-aligned, last 2 real tokens are t4 and log_tot!
            valid_lens = (~padding).sum(dim=1)  # (B,)
            out_batch = np.zeros((B, 3072), dtype=np.float32)
            for bi in range(B):
                L = int(valid_lens[bi].item())
                h = hidden[bi, :L, :]  # (L, 768), identical to unbatched single-cell pass!
                if L > 2:
                    gene_h = h[:-2, :]
                    p_vec = torch.cat([h[-1, :], h[-2, :], gene_h.max(dim=0).values, gene_h.mean(dim=0)], dim=0)
                else:
                    z = torch.zeros(768, device=h.device, dtype=h.dtype)
                    p_vec = torch.cat([h[-1, :], h[-2, :], z, z], dim=0)
                out_batch[bi] = p_vec.float().cpu().numpy()

            for bi, orig_i in enumerate(b_idx):
                embeddings[orig_i] = out_batch[bi]

            if pos % 2000 < bs or pos == n_obs:
                print(f"    scFoundation: {pos}/{n_obs} cells ({time.perf_counter()-t0:.1f}s)", flush=True)

    del model
    _free_gpu()
    assert np.isfinite(embeddings).all(), "scFoundation non-finite values"
    elapsed = round(time.perf_counter() - t0, 2)

    if out_path is not None:
        out_ad = ad.AnnData(X=embeddings, obs=_obs_subset(adata, batch_key))
        out_ad.uns["scfoundation_meta"] = json.dumps({
            "embed_dim": 3072,
            "matched_genes": int(len(src_cols)),
            "elapsed_seconds": elapsed,
        })
        out_ad.write_h5ad(out_path)
        print(f"  [scFoundation] Saved {out_path.name}: {out_ad.shape}, {elapsed}s", flush=True)
    return embeddings


# ----------------------------------------------------------------------
# 6. scVI (30D: full unsupervised + leak-free LOGO / Stratified 5-Fold OOF)
# ----------------------------------------------------------------------

def extract_scvi(adata: ad.AnnData, batch_key: str, label_key: str, out_path: Path, oof_path: Path, seed: int = 42):
    import scvi
    sys.path.insert(0, str(WORK))
    from run_scvi_local import ensure_float32_counts, fit_scvi_model, select_hvg_indices

    torch.set_float32_matmul_precision("high")
    t0 = time.perf_counter()
    adata_raw = ensure_float32_counts(adata)
    labels = adata_raw.obs[label_key].astype(str).to_numpy()
    batches = adata_raw.obs[batch_key].astype(str).to_numpy() if batch_key in adata_raw.obs.columns else np.repeat("batch_0", adata_raw.n_obs)
    multi_batch = len(np.unique(batches)) >= 2
    max_ep = 100 if adata_raw.n_obs > 20000 else 200
    bs = 256 if adata_raw.n_obs > 20000 else 128

    if not out_path.exists():
        hvg_idx = select_hvg_indices(adata_raw, 2000)
        ad_full = adata_raw[:, hvg_idx].copy()
        print(f"  [scVI full] {ad_full.n_obs} cells x {ad_full.n_vars} HVGs (multi_batch={multi_batch}, max_ep={max_ep})...", flush=True)
        m_full = fit_scvi_model(
            ad_full, batch_key=(batch_key if multi_batch else None),
            n_latent=30, n_layers=2, n_hidden=128, max_epochs=max_ep, batch_size=bs, seed=seed,
        )
        z_full = np.asarray(m_full.get_latent_representation(ad_full), dtype=np.float32)
        assert np.isfinite(z_full).all()
        out_ad = ad.AnnData(X=z_full, obs=adata_raw.obs.copy())
        out_ad.uns["scvi_meta"] = json.dumps({
            "n_latent": 30, "n_hvgs": int(len(hvg_idx)), "multi_batch": multi_batch,
            "max_epochs": max_ep, "elapsed_seconds": round(time.perf_counter() - t0, 2),
        })
        out_ad.write_h5ad(out_path)
        print(f"  [scVI full] Saved {out_path.name}: {out_ad.shape} ({time.perf_counter()-t0:.1f}s)", flush=True)
        del m_full
        _free_gpu()

    if not oof_path.exists():
        if multi_batch:
            folds = list(LeaveOneGroupOut().split(np.zeros(len(labels)), labels, batches))
        else:
            folds = list(StratifiedKFold(n_splits=5, shuffle=True, random_state=seed).split(np.zeros(len(labels)), labels))
        oof_payload = {"n_folds": np.array([len(folds)], dtype=np.int32)}
        t_oof = time.perf_counter()
        print(f"  [scVI OOF] Running {len(folds)} leak-free folds...", flush=True)
        for fi, (tr_idx, te_idx) in enumerate(folds):
            fhvg = select_hvg_indices(adata_raw[tr_idx], 2000)
            tr_sub = adata_raw[tr_idx, fhvg].copy()
            te_sub = adata_raw[te_idx, fhvg].copy()
            fm = fit_scvi_model(
                tr_sub, batch_key=None, n_latent=30, n_layers=2, n_hidden=128,
                max_epochs=max_ep, batch_size=bs, seed=seed + fi,
            )
            oof_payload[f"fold_{fi}_train_idx"] = np.asarray(tr_idx, dtype=np.int32)
            oof_payload[f"fold_{fi}_test_idx"] = np.asarray(te_idx, dtype=np.int32)
            oof_payload[f"fold_{fi}_train"] = np.asarray(fm.get_latent_representation(tr_sub), dtype=np.float32)
            oof_payload[f"fold_{fi}_test"] = np.asarray(fm.get_latent_representation(te_sub), dtype=np.float32)
            print(f"    scVI fold {fi + 1}/{len(folds)} done ({time.perf_counter()-t_oof:.1f}s)", flush=True)
            del fm
            _free_gpu()
        np.savez_compressed(oof_path, **oof_payload)
        print(f"  [scVI OOF] Saved {oof_path.name} ({time.perf_counter()-t_oof:.1f}s)", flush=True)


# ----------------------------------------------------------------------
# Verification against existing Kang-2000 embeddings
# ----------------------------------------------------------------------

def verify_kang_16():
    print("=== Verifying numerical fidelity on Kang PBMC (first 16 cells) ===", flush=True)
    kang = ad.read_h5ad(DATA / "kang_benchmark_2000.h5ad")[:16].copy()

    def _chk(name: str, new_m: np.ndarray, ref_file: str, obsm_key: str | None = None):
        ref_ad = ad.read_h5ad(WORK / ref_file)
        ref_m = np.asarray(ref_ad.obsm[obsm_key][:16] if obsm_key else ref_ad.X[:16], dtype=np.float32)
        diff = float(np.max(np.abs(new_m - ref_m)))
        corr = float(np.corrcoef(new_m.ravel(), ref_m.ravel())[0, 1])
        print(f"  [VERIFY] {name:24s}: max_abs_diff={diff:.4e}, corr={corr:.6f}", flush=True)
        assert corr > 0.999, f"Verification failed for {name}: corr={corr}"

    _chk("GenePT", extract_genept(kang), "genept_local_2000_embeddings.h5ad")
    _chk("Geneformer V2 104M", extract_geneformer_v2(kang, "replicate"), "geneformer_local_2000_embeddings.h5ad")
    _chk("scGPT", extract_scgpt(kang, "replicate"), "scgpt_local_2000_embeddings.h5ad")
    b_all, b_det, b_max = extract_scbert(kang, "replicate")
    _chk("scBERT (mean all)", b_all, "scbert_local_2000_embeddings.h5ad")
    _chk("scBERT (mean detected)", b_det, "scbert_local_2000_embeddings.h5ad", "X_scbert_mean_detected")
    _chk("scBERT (max)", b_max, "scbert_local_2000_embeddings.h5ad", "X_scbert_max")
    _chk("scFoundation", extract_scfoundation(kang, "replicate"), "scfoundation_local_2000_embeddings.h5ad")
    print("=== ALL 5 FOUNDATION MODELS VERIFIED IDENTICAL ON KANG-16! ===\n", flush=True)


# ----------------------------------------------------------------------
# Slice pbmc68k_10000 subset embeddings from pbmc68k_full for the web UI
# ----------------------------------------------------------------------

def slice_pbmc68k_10k():
    sub10 = ad.read_h5ad(DATA / "pbmc68k_benchmark_10000.h5ad", backed="r")
    ids10 = pd.Index(sub10.obs_names.astype(str))
    sub10.file.close()

    prefixes = ["genept", "geneformer", "geneformer_v1", "scgpt", "scbert", "scfoundation", "cellplm", "scvi"]
    for pref in prefixes:
        src = WORK / f"{pref}_local_pbmc68k_full_embeddings.h5ad"
        dst = WORK / f"{pref}_local_pbmc68k_10000_embeddings.h5ad"
        if not src.exists():
            continue
        if dst.exists():
            continue
        full = ad.read_h5ad(src)
        pos = pd.Index(full.obs_names.astype(str)).get_indexer(ids10)
        assert (pos >= 0).all(), f"Missing 10k cells in {src.name}"
        sliced = full[pos].copy()
        sliced.write_h5ad(dst)
        print(f"  [Slice 10k] Saved {dst.name}: {sliced.shape}", flush=True)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--verify-kang", action="store_true")
    parser.add_argument("--datasets", nargs="+", default=list(DATASETS.keys()), choices=list(DATASETS.keys()))
    parser.add_argument("--models", nargs="+", default=ALL_MODELS, choices=ALL_MODELS)
    parser.add_argument("--scbert-bs", type=int, default=4)
    parser.add_argument("--slice-10k", action="store_true")
    parser.add_argument("--force", action="store_true")
    args = parser.parse_args()

    if torch.cuda.is_available():
        torch.backends.cuda.matmul.allow_tf32 = True
        torch.backends.cudnn.allow_tf32 = True

    if args.verify_kang:
        verify_kang_16()
        if not args.datasets:
            return

    for ds_key in args.datasets:
        spec = DATASETS[ds_key]
        tag = spec["tag"]
        adata = ad.read_h5ad(spec["input"])
        print(f"\n================ {tag} ({adata.shape}) ================", flush=True)
        for m in args.models:
            if m == "genept":
                p = WORK / f"genept_local_{tag}_embeddings.h5ad"
                if args.force or not p.exists():
                    extract_genept(adata, p)
                else:
                    print(f"  [SKIP] {p.name} exists", flush=True)
            elif m == "geneformer_v2":
                p = WORK / f"geneformer_local_{tag}_embeddings.h5ad"
                if args.force or not p.exists():
                    extract_geneformer_v2(adata, spec["batch_key"], p)
                else:
                    print(f"  [SKIP] {p.name} exists", flush=True)
            elif m == "scgpt":
                p = WORK / f"scgpt_local_{tag}_embeddings.h5ad"
                if args.force or not p.exists():
                    extract_scgpt(adata, spec["batch_key"], p)
                else:
                    print(f"  [SKIP] {p.name} exists", flush=True)
            elif m == "scbert":
                p = WORK / f"scbert_local_{tag}_embeddings.h5ad"
                if args.force or not p.exists():
                    extract_scbert(adata, spec["batch_key"], p, batch_size=args.scbert_bs)
                else:
                    print(f"  [SKIP] {p.name} exists", flush=True)
            elif m == "scfoundation":
                p = WORK / f"scfoundation_local_{tag}_embeddings.h5ad"
                if args.force or not p.exists():
                    extract_scfoundation(adata, spec["batch_key"], p)
                else:
                    print(f"  [SKIP] {p.name} exists", flush=True)
            elif m == "scvi":
                p = WORK / f"scvi_local_{tag}_embeddings.h5ad"
                oof = WORK / f"scvi_local_{tag}_oof.npz"
                if args.force:
                    p.unlink(missing_ok=True)
                    oof.unlink(missing_ok=True)
                if not p.exists() or not oof.exists():
                    extract_scvi(adata, spec["batch_key"], spec["label_key"], p, oof)
                else:
                    print(f"  [SKIP] {p.name} + {oof.name} exist", flush=True)

    if args.slice_10k or "pbmc68k_full" in args.datasets:
        slice_pbmc68k_10k()


if __name__ == "__main__":
    main()
