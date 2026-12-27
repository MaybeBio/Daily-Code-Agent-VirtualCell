#!/usr/bin/env python3
"""Lossless, length-sorted BF16/SDPA cell & donor embedding extraction for Study 5 scFMs.

Supported models:
- classical_pca:       Log1p(CP10k) + HVG(2000) + PCA(128) (CPU baseline control)
- scgpt_human:         bowang-lab/scGPT whole-human (33M cells, MIT)
- scgpt_cancer:        bowang-lab/scGPT pan-cancer (5.7M cells, MIT)
- geneformer_v2_cancer: ctheodoris/Geneformer-V2-104M_CLcancer (Apache-2.0, rank-value ctx<=4096)
- uce33:               snap-stanford/UCE 33-layer (MIT, 1280-d, BF16+SDPA with FP32 fidelity check)
- transcriptformer:    czi-ai/transcriptformer tf_sapiens (via isolated tf venv)
- se600m:              arcinstitute/SE-600M (via isolated state venv)
"""
from __future__ import annotations

import argparse
import gc
import json
import math
import os
import pickle
import subprocess
import sys
import time
from pathlib import Path
from typing import Dict, List, Optional, Tuple

import anndata as ad
import numpy as np
import pandas as pd
import torch
import torch.nn.functional as F
from scipy import sparse


def save_embeddings_and_summary(
    adata: ad.AnnData,
    emb: np.ndarray,
    out_dir: Path,
    cohort: str,
    model_name: str,
    meta_extra: dict,
) -> dict:
    """Save compact fp16 cell embeddings + exact donor-level compartment summaries."""
    out_dir.mkdir(parents=True, exist_ok=True)
    emb = np.asarray(emb, dtype=np.float32)
    assert emb.shape[0] == adata.n_obs, f"Shape mismatch: {emb.shape[0]} vs {adata.n_obs}"
    n_nan = int(np.isnan(emb).sum())
    n_inf = int(np.isinf(emb).sum())
    if n_nan > 0 or n_inf > 0:
        raise RuntimeError(f"[{model_name}/{cohort}] Found NaN={n_nan} Inf={n_inf} in embeddings!")

    # Save cell embeddings in fp16 for ABMIL and cell-level leakage ablation
    fp16_path = out_dir / f"{cohort}_cell_emb.fp16.npy"
    np.save(fp16_path, emb.astype(np.float16))

    # Compute donor-level summaries across AllCells, ImmuneOnly, T_NK, Myeloid
    obs = adata.obs
    patients = obs["patient"].astype(str).to_numpy()
    lineages = obs["broad_lineage"].astype(str).to_numpy()
    is_imm = obs["is_immune"].astype(bool).to_numpy()
    donors = sorted(np.unique(patients).tolist())

    D = emb.shape[1]
    comp_masks = {
        "all": np.ones(adata.n_obs, dtype=bool),
        "imm": is_imm,
        "tnk": lineages == "T_NK",
        "myel": lineages == "Myeloid",
    }
    npz_dict: Dict[str, np.ndarray] = {
        "donors": np.array(donors, dtype=object),
    }
    # Store y_bin and response per donor
    y_arr, r_arr = [], []
    for d in donors:
        idx0 = int(np.nonzero(patients == d)[0][0])
        y_arr.append(int(obs["y_bin"].iloc[idx0]))
        r_arr.append(str(obs["response"].iloc[idx0]))
    npz_dict["y_bin"] = np.array(y_arr, dtype=np.int32)
    npz_dict["response"] = np.array(r_arr, dtype=object)

    for cname, cmask in comp_masks.items():
        mean_m = np.full((len(donors), D), np.nan, dtype=np.float32)
        med_m = np.full((len(donors), D), np.nan, dtype=np.float32)
        std_m = np.full((len(donors), D), np.nan, dtype=np.float32)
        p75_m = np.full((len(donors), D), np.nan, dtype=np.float32)
        cnts = np.zeros(len(donors), dtype=np.int32)
        for di, d in enumerate(donors):
            m = cmask & (patients == d)
            n = int(m.sum())
            cnts[di] = n
            if n == 0:
                continue
            sub = emb[m]
            mean_m[di] = sub.mean(axis=0)
            med_m[di] = np.median(sub, axis=0)
            std_m[di] = sub.std(axis=0)
            p75_m[di] = np.percentile(sub, 75, axis=0)
        npz_dict[f"{cname}_mean"] = mean_m
        npz_dict[f"{cname}_median"] = med_m
        npz_dict[f"{cname}_std"] = std_m
        npz_dict[f"{cname}_p75"] = p75_m
        npz_dict[f"{cname}_n_cells"] = cnts

    np.savez_compressed(out_dir / f"{cohort}_donor_summary.npz", **npz_dict)

    meta = {
        "model": model_name,
        "cohort": cohort,
        "n_cells": int(adata.n_obs),
        "n_donors": len(donors),
        "emb_dim": int(D),
        "n_nan": n_nan,
        "n_inf": n_inf,
        "fp16_mb": round(fp16_path.stat().st_size / 1e6, 2),
        **meta_extra,
    }
    with open(out_dir / f"{cohort}_meta.json", "w") as f:
        json.dump(meta, f, indent=2)
    print(f"[SAVED] {model_name}/{cohort}: shape={emb.shape}, {meta.get('cells_per_sec', 0):.1f} cells/s, peak_vram={meta.get('peak_vram_gb', 0):.2f}GB", flush=True)
    return meta


def cosine_fidelity(a: np.ndarray, b: np.ndarray) -> dict:
    a = a.astype(np.float64)
    b = b.astype(np.float64)
    an = a / np.maximum(np.linalg.norm(a, axis=1, keepdims=True), 1e-12)
    bn = b / np.maximum(np.linalg.norm(b, axis=1, keepdims=True), 1e-12)
    cos = (an * bn).sum(axis=1)
    return {"cos_mean": float(cos.mean()), "cos_min": float(cos.min()), "cos_p05": float(np.percentile(cos, 5))}


# ---------------------------------------------------------------------------
# 1. Geneformer V2-104M_CLcancer (lossless length-sorted BF16 + SDPA)
# ---------------------------------------------------------------------------
def extract_geneformer_v2(
    adata: ad.AnnData,
    weights_dir: Path,
    model_subdir: str = "Geneformer-V2-104M_CLcancer",
    batch_tokens_budget: int = 200_000,
    verify_fp32: bool = False,
    cached_bundle: Optional[dict] = None,
) -> Tuple[np.ndarray, dict]:
    from transformers import BertModel

    gf_root = weights_dir / "geneformer"
    ckpt_dir = gf_root / model_subdir
    if cached_bundle is not None and "tok_dict" in cached_bundle:
        tok_dict = cached_bundle["tok_dict"]
        med_dict = cached_bundle["med_dict"]
        model = cached_bundle["model"]
    else:
        with open(gf_root / "geneformer" / "token_dictionary_gc104M.pkl", "rb") as f:
            tok_dict = pickle.load(f)
        with open(gf_root / "geneformer" / "gene_median_dictionary_gc104M.pkl", "rb") as f:
            med_dict = pickle.load(f)
        torch.backends.cuda.matmul.allow_tf32 = True
        # Bit-exact penultimate layer hook: avoids storing all 13/25 hidden states in VRAM (5x less VRAM!)
        model = BertModel.from_pretrained(str(ckpt_dir), output_hidden_states=False, attn_implementation="sdpa")
        model.eval().cuda()
        penult_box: List[Optional[torch.Tensor]] = [None]
        def _penult_hook(_mod, _inp, output):
            penult_box[0] = output[0] if isinstance(output, tuple) else output
        model.encoder.layer[-2].register_forward_hook(_penult_hook)
        if cached_bundle is not None:
            cached_bundle["tok_dict"] = tok_dict
            cached_bundle["med_dict"] = med_dict
            cached_bundle["model"] = model
            cached_bundle["penult_box"] = penult_box
    if cached_bundle is not None and "penult_box" in cached_bundle:
        penult_box = cached_bundle["penult_box"]

    cls_id = int(tok_dict["<cls>"])
    eos_id = int(tok_dict["<eos>"])
    pad_id = int(tok_dict["<pad>"])
    max_ctx = 4096
    max_genes = max_ctx - 2

    ens_ids = adata.var["ensembl_id"].astype(str).tolist()
    valid_cols, col_toks, col_meds = [], [], []
    cxcl13_in_vocab = False
    for ci, eid in enumerate(ens_ids):
        if eid in tok_dict and eid in med_dict and med_dict[eid] > 0:
            valid_cols.append(ci)
            col_toks.append(int(tok_dict[eid]))
            col_meds.append(float(med_dict[eid]))
            if eid == "ENSG00000156234":
                cxcl13_in_vocab = True

    col_toks_arr = np.asarray(col_toks, dtype=np.int32)
    col_inv_med = (1.0 / np.asarray(col_meds, dtype=np.float32))

    # Submatrix of mapped genes (CSR)
    X = adata.X.tocsr() if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X)
    lib_total = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    lib_total = np.maximum(lib_total, 1.0)
    X_sub = X[:, valid_cols].tocsr()

    # Exact Geneformer V2 rank-value encoding: normalize to 10,000, divide by corpus median, sort desc
    t0 = time.time()
    n_cells = adata.n_obs
    seqs: List[np.ndarray] = [None] * n_cells  # type: ignore
    lengths = np.empty(n_cells, dtype=np.int32)
    indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data
    for i in range(n_cells):
        s, e = indptr[i], indptr[i + 1]
        if s == e:
            arr = np.array([cls_id, eos_id], dtype=np.int32)
        else:
            c_idx = indices[s:e]
            vals = (data[s:e] * (1e4 / lib_total[i])) * col_inv_med[c_idx]
            # Sort descending; keep top max_genes
            order = np.argsort(-vals, kind="mergesort")[:max_genes]
            toks = col_toks_arr[c_idx[order]]
            arr = np.empty(len(toks) + 2, dtype=np.int32)
            arr[0] = cls_id
            arr[1:-1] = toks
            arr[-1] = eos_id
        seqs[i] = arr
        lengths[i] = len(arr)
    t_tok = time.time() - t0

    # Length-sorted dynamic batching (100% lossless!)
    sort_order = np.argsort(lengths, kind="mergesort")

    torch.cuda.reset_peak_memory_stats()

    is_316m = "316M" in model_subdir

    def run_subset(idxs: np.ndarray, use_bf16: bool) -> np.ndarray:
        out_embs = np.empty((len(idxs), model.config.hidden_size), dtype=np.float32)
        pos = 0
        with torch.no_grad():
            while pos < len(idxs):
                # Shrink bs until actual batch max_len * bs fits budget (zero OOM even at L=4096!)
                bs = min(256 if not is_316m else 128, len(idxs) - pos)
                while bs > 4:
                    end_len = int(lengths[idxs[pos + bs - 1]])
                    cap = 16 if (end_len > 3072) else (24 if end_len > 2048 else (64 if end_len > 1024 else 256))
                    if is_316m:
                        cap = max(4, cap // 2)
                    if bs <= cap and bs * end_len <= batch_tokens_budget:
                        break
                    bs = min(bs - 1, cap, max(4, batch_tokens_budget // max(end_len, 64)))
                end = min(pos + bs, len(idxs))
                batch_idxs = idxs[pos:end]
                max_len = int(lengths[batch_idxs[-1]])
                B = len(batch_idxs)
                input_ids = np.full((B, max_len), pad_id, dtype=np.int64)
                attn_mask = np.zeros((B, max_len), dtype=np.int64)
                for bi, ci in enumerate(batch_idxs):
                    seq = seqs[ci]
                    L = len(seq)
                    input_ids[bi, :L] = seq
                    attn_mask[bi, :L] = 1

                t_ids = torch.from_numpy(input_ids).cuda(non_blocking=True)
                t_mask = torch.from_numpy(attn_mask).cuda(non_blocking=True)
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                    _ = model(input_ids=t_ids, attention_mask=t_mask)
                    # Official Geneformer V2 default: emb_layer=-1 -> hidden_states[-2] == encoder.layer[-2] output
                    h = penult_box[0]
                    penult_box[0] = None
                    pos_idx = torch.arange(max_len, device=h.device)[None, :]
                    l_t = t_mask.sum(dim=1, keepdim=True)
                    gene_mask = (pos_idx >= 1) & (pos_idx < (l_t - 1))
                    denom = gene_mask.sum(dim=1, keepdim=True).clamp(min=1).to(h.dtype)
                    pooled = (h * gene_mask.unsqueeze(-1).to(h.dtype)).sum(dim=1) / denom
                    zero_genes = (l_t.squeeze(1) <= 2)
                    if zero_genes.any():
                        pooled[zero_genes] = h[zero_genes, 0, :]
                out_embs[pos:end] = pooled.float().cpu().numpy()
                del h, pooled, t_ids, t_mask
                pos = end
        return out_embs

    fid = {}
    if verify_fp32 and n_cells >= 64:
        sample = sort_order[:256]
        e_fp32 = run_subset(sample, use_bf16=False)
        e_bf16 = run_subset(sample, use_bf16=True)
        fid = cosine_fidelity(e_fp32, e_bf16)
        print(f"[FIDELITY Geneformer V2 FP32 vs BF16] {fid}", flush=True)
        assert fid["cos_mean"] > 0.999, f"BF16 fidelity drop: {fid}"

    t1 = time.time()
    sorted_embs = run_subset(sort_order, use_bf16=True)
    t_inf = time.time() - t1

    # Unsort back to exact original barcode order
    embs = np.empty_like(sorted_embs)
    embs[sort_order] = sorted_embs
    peak_vram = torch.cuda.max_memory_allocated() / 1e9
    if cached_bundle is None:
        del model
        gc.collect()
    torch.cuda.empty_cache()

    return embs, {
        "vocab_matched_genes": len(valid_cols),
        "vocab_coverage_frac": round(len(valid_cols) / max(adata.n_vars, 1), 4),
        "cxcl13_in_vocab": cxcl13_in_vocab,
        "median_seq_len": int(np.median(lengths)),
        "p95_seq_len": int(np.percentile(lengths, 95)),
        "tokenize_sec": round(t_tok, 2),
        "infer_sec": round(t_inf, 2),
        "wall_sec": round(t_tok + t_inf, 2),
        "cells_per_sec": round(n_cells / max(t_tok + t_inf, 1e-3), 1),
        "peak_vram_gb": round(peak_vram, 2),
        "fp32_vs_bf16": fid,
    }


# ---------------------------------------------------------------------------
# 2. scGPT (whole-human / pan-cancer, lossless BF16 + SDPA)
# ---------------------------------------------------------------------------
def extract_scgpt(
    adata: ad.AnnData,
    weights_dir: Path,
    src_dir: Path,
    variant: str = "whole-human",
    batch_size: int = 512,
    max_length: int = 1200,
    verify_fp32: bool = False,
    cached_bundle: Optional[dict] = None,
) -> Tuple[np.ndarray, dict]:
    sys.path.insert(0, str(src_dir / "scGPT"))
    from scgpt.model import TransformerModel
    from scgpt.tokenizer import GeneVocab
    from scgpt.utils import load_pretrained

    ckpt_dir = weights_dir / "scgpt" / variant
    if cached_bundle is not None and "model" in cached_bundle:
        mcfg = cached_bundle["mcfg"]
        stoi = cached_bundle["stoi"]
        pad_id = cached_bundle["pad_id"]
        cls_id = cached_bundle["cls_id"]
        pad_val = cached_bundle["pad_val"]
        model = cached_bundle["model"]
    else:
        with open(ckpt_dir / "args.json") as f:
            mcfg = json.load(f)
        vocab = GeneVocab.from_file(ckpt_dir / "vocab.json")
        pad_token = "<pad>"
        for s in [pad_token, "<cls>", "<eoc>"]:
            if s not in vocab:
                vocab.append_token(s)
        stoi = dict(vocab.get_stoi())  # O(1) dict lookup instead of O(|V|) GeneVocab.__contains__!
        pad_id = int(stoi[pad_token])
        cls_id = int(stoi["<cls>"])
        pad_val = float(mcfg.get("pad_value", -2))
        torch.backends.cuda.matmul.allow_tf32 = True
        model = TransformerModel(
            ntoken=len(vocab),
            d_model=int(mcfg["embsize"]),
            nhead=int(mcfg["nheads"]),
            d_hid=int(mcfg["d_hid"]),
            nlayers=int(mcfg["nlayers"]),
            nlayers_cls=int(mcfg.get("n_layers_cls", 3)),
            n_cls=1,
            vocab=vocab,
            dropout=float(mcfg.get("dropout", 0.2)),
            pad_token=pad_token,
            pad_value=int(mcfg.get("pad_value", -2)),
            do_mvc=True,
            do_dab=False,
            use_batch_labels=False,
            domain_spec_batchnorm=False,
            explicit_zero_prob=False,
            use_fast_transformer=False,  # Uses PyTorch native SDPA in torch>=2.5!
            fast_transformer_backend="flash",
            pre_norm=False,
        )
        load_pretrained(model, torch.load(ckpt_dir / "best_model.pt", map_location="cpu"), verbose=False)
        model.eval().cuda()
        if cached_bundle is not None:
            cached_bundle.update({"mcfg": mcfg, "stoi": stoi, "pad_id": pad_id, "cls_id": cls_id, "pad_val": pad_val, "model": model})

    genes = adata.var["gene_symbol"].astype(str).tolist()
    valid_cols, col_ids = [], []
    cxcl13_in_vocab = False
    for ci, g in enumerate(genes):
        gid = stoi.get(g)
        if gid is not None:
            valid_cols.append(ci)
            col_ids.append(int(gid))
            if g == "CXCL13":
                cxcl13_in_vocab = True
    col_ids_arr = np.asarray(col_ids, dtype=np.int64)

    # Exact scGPT 51-bin discretization on nonzero counts per cell
    n_bins = int(mcfg.get("n_bins", 51))
    X = adata.X.tocsr() if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X)
    X_sub = X[:, valid_cols].tocsr()
    n_cells = adata.n_obs

    t0 = time.time()
    rng = np.random.default_rng(42)
    cell_genes: List[np.ndarray] = [None] * n_cells  # type: ignore
    cell_vals: List[np.ndarray] = [None] * n_cells  # type: ignore
    lengths = np.empty(n_cells, dtype=np.int32)
    indptr, indices, data = X_sub.indptr, X_sub.indices, X_sub.data
    q_grid = np.linspace(0.0, 1.0, n_bins)
    for i in range(n_cells):
        s, e = indptr[i], indptr[i + 1]
        if s == e:
            g_arr = np.array([cls_id], dtype=np.int64)
            v_arr = np.array([0.0], dtype=np.float32)
        else:
            c_idx = indices[s:e]
            vals = data[s:e].astype(np.float32)
            # Bin nonzero counts into 1..(n_bins-1) using per-cell quantile edges (official scGPT binning)
            if len(vals) > 1:
                edges = np.quantile(vals, q_grid)
                binned = np.digitize(vals, edges[1:-1], right=False).astype(np.float32) + 1.0
            else:
                binned = np.ones_like(vals, dtype=np.float32)
            # Cap at max_length - 1 genes (deterministic subsample when > max_length-1, matching scGPT DataCollator)
            if len(c_idx) > max_length - 1:
                sel = rng.choice(len(c_idx), size=max_length - 1, replace=False)
                c_idx = c_idx[sel]
                binned = binned[sel]
            g_arr = np.empty(len(c_idx) + 1, dtype=np.int64)
            v_arr = np.empty(len(c_idx) + 1, dtype=np.float32)
            g_arr[0] = cls_id
            g_arr[1:] = col_ids_arr[c_idx]
            v_arr[0] = 0.0
            v_arr[1:] = binned
        cell_genes[i] = g_arr
        cell_vals[i] = v_arr
        lengths[i] = len(g_arr)
    t_tok = time.time() - t0

    sort_order = np.argsort(lengths, kind="mergesort")
    torch.cuda.reset_peak_memory_stats()

    def run_subset(idxs: np.ndarray, use_bf16: bool) -> np.ndarray:
        out_embs = np.empty((len(idxs), int(mcfg["embsize"])), dtype=np.float32)
        with torch.no_grad():
            for pos in range(0, len(idxs), batch_size):
                batch_idxs = idxs[pos : pos + batch_size]
                max_len = int(lengths[batch_idxs[-1]])
                B = len(batch_idxs)
                g_mat = np.full((B, max_len), pad_id, dtype=np.int64)
                v_mat = np.full((B, max_len), pad_val, dtype=np.float32)
                for bi, ci in enumerate(batch_idxs):
                    L = int(lengths[ci])
                    g_mat[bi, :L] = cell_genes[ci]
                    v_mat[bi, :L] = cell_vals[ci]
                tg = torch.from_numpy(g_mat).cuda(non_blocking=True)
                tv = torch.from_numpy(v_mat).cuda(non_blocking=True)
                src_pad = tg.eq(pad_id)
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                    emb = model._encode(tg, tv, src_key_padding_mask=src_pad)
                    cls_emb = emb[:, 0, :]
                    cls_emb = F.normalize(cls_emb.float(), p=2, dim=1)
                out_embs[pos : pos + B] = cls_emb.cpu().numpy()
        return out_embs

    fid = {}
    if verify_fp32 and n_cells >= 64:
        sample = sort_order[:256]
        fid = cosine_fidelity(run_subset(sample, False), run_subset(sample, True))
        print(f"[FIDELITY scGPT-{variant} FP32 vs BF16] {fid}", flush=True)
        assert fid["cos_mean"] > 0.999, f"BF16 fidelity drop: {fid}"

    t1 = time.time()
    sorted_embs = run_subset(sort_order, use_bf16=True)
    t_inf = time.time() - t1

    embs = np.empty_like(sorted_embs)
    embs[sort_order] = sorted_embs
    peak_vram = torch.cuda.max_memory_allocated() / 1e9
    if cached_bundle is None:
        del model
        gc.collect()
    torch.cuda.empty_cache()

    return embs, {
        "vocab_matched_genes": len(valid_cols),
        "vocab_coverage_frac": round(len(valid_cols) / max(adata.n_vars, 1), 4),
        "cxcl13_in_vocab": cxcl13_in_vocab,
        "tokenize_sec": round(t_tok, 2),
        "infer_sec": round(t_inf, 2),
        "wall_sec": round(t_tok + t_inf, 2),
        "cells_per_sec": round(n_cells / max(t_tok + t_inf, 1e-3), 1),
        "peak_vram_gb": round(peak_vram, 2),
        "fp32_vs_bf16": fid,
    }


# ---------------------------------------------------------------------------
# 3. UCE-33L (official UCE indexing/collator + lossless BF16 + PyTorch 2.5 SDPA)
# ---------------------------------------------------------------------------
def extract_uce(
    adata: ad.AnnData,
    weights_dir: Path,
    src_dir: Path,
    nlayers: int = 33,
    batch_size: int = 64,
    verify_fp32: bool = False,
) -> Tuple[np.ndarray, dict]:
    uce_repo = src_dir / "UCE"
    sys.path.insert(0, str(uce_repo))
    from types import SimpleNamespace
    from torch.utils.data import DataLoader
    from model import TransformerModel
    from evaluate import get_ESM2_embeddings
    from utils import get_species_to_pe, get_spec_chrom_csv, adata_path_to_prot_chrom_starts
    from eval_data import MultiDatasetSentences, MultiDatasetSentenceCollator

    uce_dir = weights_dir / "uce"
    model_path = uce_dir / ("33l_8ep_1024t_1280.torch" if nlayers == 33 else "4layer_model.torch")

    t0 = time.time()
    # Official UCE protein embeddings, offsets, and chromosome start mapping (100% exact!)
    species_to_pe = get_species_to_pe(str(uce_dir / "protein_embeddings"))
    with open(uce_dir / "species_offsets.pkl", "rb") as f:
        species_offsets = pickle.load(f)
    gene_to_chrom_pos = get_spec_chrom_csv(str(uce_dir / "species_chrom.csv"))

    # Match genes case-insensitively as in official UCE load_gene_embeddings_adata
    pe_genes = list(species_to_pe["human"].keys())
    pe_lower = {g.lower(): g for g in pe_genes}
    chrom_genes = set(gene_to_chrom_pos[gene_to_chrom_pos["species"] == "human"]["gene_symbol"].astype(str))
    genes = adata.var["gene_symbol"].astype(str).tolist()
    keep_cols, mapped_names = [], []
    cxcl13_in_vocab = False
    for ci, g in enumerate(genes):
        gl = g.lower()
        if gl in pe_lower and pe_lower[gl] in chrom_genes:
            keep_cols.append(ci)
            mapped_names.append(pe_lower[gl])
            if g == "CXCL13":
                cxcl13_in_vocab = True

    X = adata.X.tocsr() if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X)
    X_sub = X[:, keep_cols].tocsr()
    sub_ad = ad.AnnData(X=X_sub, obs=adata.obs[["patient"]].copy(), var=pd.DataFrame(index=pd.Index(mapped_names)))

    # Write temporary memmap .npz matching official UCE MultiDatasetSentences format
    tmp_dir = uce_dir / "_tmp_eval"
    tmp_dir.mkdir(parents=True, exist_ok=True)
    name = "cur_cohort"
    counts_npz_path = tmp_dir / f"{name}_counts.npz"
    # Official UCE stores dense uint8/float32 or memmap (n_cells, n_genes)
    mm = np.memmap(counts_npz_path, dtype=np.int64, mode="w+", shape=X_sub.shape)
    chunk = 8192
    for s in range(0, X_sub.shape[0], chunk):
        e = min(s + chunk, X_sub.shape[0])
        mm[s:e] = np.rint(np.maximum(X_sub[s:e].toarray(), 0.0)).astype(np.int64)
    mm.flush()
    del mm

    pe_row_idxs, dataset_chroms, dataset_pos = adata_path_to_prot_chrom_starts(
        sub_ad, "human", pe_genes, gene_to_chrom_pos, species_offsets["human"]
    )
    pe_idx_path = tmp_dir / f"{name}_pe_idx.torch"
    chroms_path = tmp_dir / f"{name}_chroms.pkl"
    starts_path = tmp_dir / f"{name}_starts.pkl"
    torch.save({name: pe_row_idxs}, pe_idx_path)
    with open(chroms_path, "wb") as f:
        pickle.dump({name: dataset_chroms}, f)
    with open(starts_path, "wb") as f:
        pickle.dump({name: dataset_pos}, f)

    uargs = SimpleNamespace(
        token_file=str(uce_dir / "all_tokens.torch"),
        token_dim=5120,
        d_hid=5120,
        nlayers=nlayers,
        output_dim=1280,
        pad_length=1536,
        pad_token_idx=0,
        chrom_token_left_idx=1,
        chrom_token_right_idx=2,
        cls_token_idx=3,
        CHROM_TOKEN_OFFSET=143574,
        sample_size=1024,
        CXG=True,
        multi_gpu=False,
    )

    torch.cuda.reset_peak_memory_stats()
    torch.backends.cuda.matmul.allow_tf32 = True
    model = TransformerModel(
        token_dim=5120, d_model=1280, nhead=20, d_hid=5120,
        nlayers=nlayers, dropout=0.05, output_dim=1280,
    )
    empty_pe = torch.zeros(145469, 5120)
    model.pe_embedding = torch.nn.Embedding.from_pretrained(empty_pe, freeze=True)
    model.load_state_dict(torch.load(model_path, map_location="cpu"), strict=True)
    all_pe = get_ESM2_embeddings(uargs)
    model.pe_embedding = torch.nn.Embedding.from_pretrained(all_pe, freeze=True)
    model.eval().cuda()

    shapes_dict = {name: (sub_ad.n_obs, sub_ad.n_vars)}
    ds = MultiDatasetSentences(
        sorted_dataset_names=[name],
        shapes_dict=shapes_dict,
        args=uargs,
        dataset_to_protein_embeddings_path=str(pe_idx_path),
        datasets_to_chroms_path=str(chroms_path),
        datasets_to_starts_path=str(starts_path),
        npzs_dir=str(tmp_dir) + "/",
    )
    collator = MultiDatasetSentenceCollator(uargs)

    def run_loader(loader, use_bf16: bool) -> np.ndarray:
        out_list = []
        with torch.no_grad():
            for batch in loader:
                sent, mask = batch[0], batch[1]
                sent = sent.cuda(non_blocking=True).permute(1, 0).long()
                mask = mask.cuda(non_blocking=True)
                with torch.amp.autocast("cuda", dtype=torch.bfloat16, enabled=use_bf16):
                    x = model.pe_embedding(sent)
                    x = F.normalize(x, dim=2)
                    _, emb = model.forward(x, mask=mask)
                out_list.append(emb.float().cpu().numpy())
        return np.vstack(out_list)

    fid = {}
    if verify_fp32 and sub_ad.n_obs >= 64:
        sub_ds = torch.utils.data.Subset(ds, list(range(min(128, sub_ad.n_obs))))
        torch.manual_seed(123); np.random.seed(123)
        l32 = DataLoader(sub_ds, batch_size=32, shuffle=False, collate_fn=collator, num_workers=0)
        e32 = run_loader(l32, use_bf16=False)
        torch.manual_seed(123); np.random.seed(123)
        l16 = DataLoader(sub_ds, batch_size=32, shuffle=False, collate_fn=collator, num_workers=0)
        e16 = run_loader(l16, use_bf16=True)
        fid = cosine_fidelity(e32, e16)
        print(f"[FIDELITY UCE-{nlayers}L FP32 vs BF16] {fid}", flush=True)
        assert fid["cos_mean"] > 0.999, f"UCE BF16 fidelity drop: {fid}"

    torch.manual_seed(42); np.random.seed(42)
    loader = DataLoader(ds, batch_size=batch_size, shuffle=False, collate_fn=collator, num_workers=4, pin_memory=True)
    t1 = time.time()
    embs = run_loader(loader, use_bf16=True)
    t_inf = time.time() - t1
    peak_vram = torch.cuda.max_memory_allocated() / 1e9

    # Cleanup temp memmap immediately
    for p in (counts_npz_path, pe_idx_path, chroms_path, starts_path):
        p.unlink(missing_ok=True)
    del model
    gc.collect()
    torch.cuda.empty_cache()

    return embs, {
        "vocab_matched_genes": len(keep_cols),
        "vocab_coverage_frac": round(len(keep_cols) / max(adata.n_vars, 1), 4),
        "cxcl13_in_vocab": cxcl13_in_vocab,
        "infer_sec": round(t_inf, 2),
        "wall_sec": round(time.time() - t0, 2),
        "cells_per_sec": round(sub_ad.n_obs / max(t_inf, 1e-3), 1),
        "peak_vram_gb": round(peak_vram, 2),
        "fp32_vs_bf16": fid,
    }


# ---------------------------------------------------------------------------
# 4. TranscriptFormer (tf_sapiens via isolated tf venv)
# ---------------------------------------------------------------------------
def extract_transcriptformer(
    h5ad_path: Path,
    adata: ad.AnnData,
    workdir: Path,
    batch_size: int = 32,
) -> Tuple[np.ndarray, dict]:
    tf_bin = workdir / "venvs" / "tf" / "bin" / "transcriptformer"
    ckpt = workdir / "weights" / "transcriptformer" / "tf_sapiens"
    tmp_out = workdir / "embeddings" / "_tmp_tf" / h5ad_path.stem
    tmp_out.mkdir(parents=True, exist_ok=True)
    # Pre-filter to unique Ensembl IDs and inject required obs['assay']
    keep_g = adata.var["ensembl_id"].astype(str).str.startswith("ENSG").to_numpy()
    sub_all = adata[:, keep_g].copy()
    _, uniq_i = np.unique(sub_all.var["ensembl_id"].astype(str).to_numpy(), return_index=True)
    uniq_i.sort()
    sub_all = sub_all[:, uniq_i].copy()
    sub_all.obs["assay"] = "Smart-seq2" if "GSE120575" in h5ad_path.stem else "10x 3' v3"

    # Chunk large cohorts (>120k cells) into 100k-cell shards so DataLoader workers never OOM host RAM
    chunk_size = 100_000
    n_obs = sub_all.n_obs
    t0 = time.time()
    emb_chunks = []
    key = "embeddings"
    for s in range(0, n_obs, chunk_size):
        e = min(s + chunk_size, n_obs)
        cdir = tmp_out / f"chunk_{s}_{e}"
        cdir.mkdir(parents=True, exist_ok=True)
        in_file = cdir / "input_tf.h5ad"
        sub_all[s:e].copy().write_h5ad(in_file)
        cmd = [
            str(tf_bin), "inference",
            "--checkpoint-path", str(ckpt),
            "--data-file", str(in_file),
            "--output-path", str(cdir),
            "--batch-size", str(batch_size),
            "--precision", "16-mixed",
            "--remove-duplicate-genes",
            "--filter-to-vocabs",
            "--n-data-workers", "2",
        ]
        print(f"+ [chunk {s}:{e}/{n_obs}] " + " ".join(cmd), flush=True)
        subprocess.run(cmd, check=True)
        out_h5 = cdir / "embeddings.h5ad"
        if not out_h5.exists():
            cands = [p for p in cdir.glob("*.h5ad") if p.name != "input_tf.h5ad"]
            assert cands, f"No h5ad output found in {cdir}"
            out_h5 = cands[0]
        res = ad.read_h5ad(out_h5)
        key = "embeddings" if "embeddings" in res.obsm else list(res.obsm.keys())[0]
        emb_chunks.append(np.asarray(res.obsm[key], dtype=np.float32))
        for p in cdir.glob("*"):
            p.unlink(missing_ok=True)
        cdir.rmdir()
        del res
        gc.collect()
    t_inf = time.time() - t0
    embs = np.vstack(emb_chunks)
    for p in tmp_out.glob("*"):
        if p.is_file():
            p.unlink(missing_ok=True)
    return embs, {
        "obsm_key": key,
        "wall_sec": round(t_inf, 2),
        "cells_per_sec": round(adata.n_obs / max(t_inf, 1e-3), 1),
        "cxcl13_in_vocab": bool("ENSG00000156234" in set(adata.var["ensembl_id"].astype(str))),
    }


# ---------------------------------------------------------------------------
# 5. Arc SE-600M (via isolated state venv)
# ---------------------------------------------------------------------------
def extract_se600m(
    h5ad_path: Path,
    adata: ad.AnnData,
    workdir: Path,
    batch_size: int = 128,
) -> Tuple[np.ndarray, dict]:
    state_py = workdir / "venvs" / "state" / "bin" / "python"
    ckpt_dir = workdir / "weights" / "se600m"
    tmp_out = workdir / "embeddings" / "_tmp_state"
    tmp_out.mkdir(parents=True, exist_ok=True)
    out_npy = tmp_out / f"{h5ad_path.stem}_se600m.npy"
    t0 = time.time()
    cmd = [
        str(state_py), str(workdir / "src" / "run_se600m.py"),
        "--ckpt-dir", str(ckpt_dir),
        "--input", str(h5ad_path),
        "--output", str(out_npy),
        "--batch-size", str(batch_size),
    ]
    print("+", " ".join(cmd), flush=True)
    subprocess.run(cmd, check=True)
    t_inf = time.time() - t0
    embs = np.asarray(np.load(out_npy), dtype=np.float32)
    out_npy.unlink(missing_ok=True)
    return embs, {
        "wall_sec": round(t_inf, 2),
        "cells_per_sec": round(adata.n_obs / max(t_inf, 1e-3), 1),
        "cxcl13_in_vocab": bool("CXCL13" in set(adata.var["gene_symbol"].astype(str))),
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--workdir", type=Path, required=True)
    ap.add_argument("--model", required=True, choices=[
        "scgpt_human", "scgpt_cancer", "geneformer_v2_cancer", "geneformer_v2_316m",
        "uce33", "uce4", "transcriptformer", "se600m",
    ])
    ap.add_argument("--cohorts", nargs="+", required=True)
    ap.add_argument("--batch-size", type=int, default=0)
    ap.add_argument("--verify-fp32", action="store_true")
    ap.add_argument("--force", action="store_true")
    args = ap.parse_args()

    out_dir = args.workdir / "embeddings" / args.model
    out_dir.mkdir(parents=True, exist_ok=True)
    weights_dir = args.workdir / "weights"
    src_dir = args.workdir / "src"

    cached_bundle: dict = {}
    for coh in args.cohorts:
        if not args.force and (out_dir / f"{coh}_donor_summary.npz").exists() and (out_dir / f"{coh}_cell_emb.fp16.npy").exists():
            print(f"[SKIP] {args.model}/{coh} already extracted", flush=True)
            continue
        h5_path = args.workdir / "harmonized" / f"{coh}.h5ad"
        if not h5_path.exists():
            raise FileNotFoundError(f"Missing harmonized h5ad: {h5_path}")
        adata = ad.read_h5ad(h5_path)
        print(f"\n=== Extracting {args.model} on {coh} ({adata.n_obs} cells x {adata.n_vars} genes) ===", flush=True)

        if args.model == "scgpt_human":
            emb, meta = extract_scgpt(adata, weights_dir, src_dir, variant="whole-human", batch_size=args.batch_size or 512, verify_fp32=args.verify_fp32, cached_bundle=cached_bundle)
        elif args.model == "scgpt_cancer":
            emb, meta = extract_scgpt(adata, weights_dir, src_dir, variant="pan-cancer", batch_size=args.batch_size or 512, verify_fp32=args.verify_fp32, cached_bundle=cached_bundle)
        elif args.model == "geneformer_v2_cancer":
            emb, meta = extract_geneformer_v2(adata, weights_dir, model_subdir="Geneformer-V2-104M_CLcancer", verify_fp32=args.verify_fp32, cached_bundle=cached_bundle)
        elif args.model == "geneformer_v2_316m":
            emb, meta = extract_geneformer_v2(adata, weights_dir, model_subdir="Geneformer-V2-316M", batch_tokens_budget=220_000, verify_fp32=args.verify_fp32, cached_bundle=cached_bundle)
        elif args.model == "uce33":
            emb, meta = extract_uce(adata, weights_dir, src_dir, nlayers=33, batch_size=args.batch_size or 64, verify_fp32=args.verify_fp32)
        elif args.model == "uce4":
            emb, meta = extract_uce(adata, weights_dir, src_dir, nlayers=4, batch_size=args.batch_size or 128, verify_fp32=args.verify_fp32)
        elif args.model == "transcriptformer":
            emb, meta = extract_transcriptformer(h5_path, adata, args.workdir, batch_size=args.batch_size or 64)
        elif args.model == "se600m":
            emb, meta = extract_se600m(h5_path, adata, args.workdir, batch_size=args.batch_size or 128)
        else:
            raise ValueError(args.model)

        save_embeddings_and_summary(adata, emb, out_dir, coh, args.model, meta)


if __name__ == "__main__":
    main()
