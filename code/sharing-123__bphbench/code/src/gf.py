"""Geneformer V1-10M helpers: rank-value tokenisation, CPU embedding extraction, in-silico deletion.

Tokenisation follows the official Geneformer tokenizer for the V1 series: counts are normalised by
total counts (x1e4) and by the per-gene median of the 30M corpus, ranked descending, mapped to token
ids, no special tokens. Inputs are truncated to `max_len` (<=2048). Truncation keeps the highest-ranked
genes, which is what the model sees first, but it deviates from the pre-training length distribution.
"""
import pickle
from pathlib import Path

import numpy as np
import scipy.sparse as sp
import torch
from transformers import BertModel

from .common import MODELS

DICT = MODELS / "geneformer" / "gene_dictionaries_30m"
MODEL_DIR = MODELS / "Geneformer-V1-10M"
PAD = 0


def _load(name):
    with open(DICT / name, "rb") as f:
        return pickle.load(f)


class GF:
    def __init__(self, max_len: int = 1024, threads: int | None = None):
        self.max_len = max_len
        if threads:
            torch.set_num_threads(threads)
        self.tok = _load("token_dictionary_gc30M.pkl")
        self.med = _load("gene_median_dictionary_gc30M.pkl")
        self.name2ens = _load("gene_name_id_dict_gc30M.pkl")
        self.model = BertModel.from_pretrained(MODEL_DIR, add_pooling_layer=False).eval()

    # ---- tokenisation -------------------------------------------------
    def gene_maps(self, var_names):
        """Per-gene token id and median (0 where the symbol is not in the Geneformer vocabulary)."""
        tok = np.zeros(len(var_names), dtype=np.int64)
        med = np.ones(len(var_names), dtype=np.float32)
        for i, g in enumerate(var_names):
            e = self.name2ens.get(g)
            if e is not None and e in self.tok and e in self.med:
                tok[i], med[i] = self.tok[e], self.med[e]
        return tok, med

    def tokenize(self, counts: sp.csr_matrix, var_names, total_counts=None):
        """Return list of int64 arrays (rank-ordered tokens) and the gene index (column) of each token."""
        tok, med = self.gene_maps(var_names)
        counts = sp.csr_matrix(counts)
        tot = np.asarray(counts.sum(1)).ravel() if total_counts is None else np.asarray(total_counts)
        seqs, cols = [], []
        for i in range(counts.shape[0]):
            s, e = counts.indptr[i], counts.indptr[i + 1]
            idx, val = counts.indices[s:e], counts.data[s:e]
            m = tok[idx] > 0
            idx, val = idx[m], val[m]
            norm = val / tot[i] * 1e4 / med[idx]
            order = np.argsort(-norm, kind="stable")[: self.max_len]
            seqs.append(tok[idx[order]])
            cols.append(idx[order])
        return seqs, cols

    # ---- embedding ----------------------------------------------------
    @torch.inference_mode()
    def embed(self, seqs, batch_size: int = 32, layer: int = -2, log=None):
        """Mean-pooled hidden state of `layer` (-2 = second-to-last, Geneformer's default) per cell."""
        n = len(seqs)
        out = np.zeros((n, self.model.config.hidden_size), dtype=np.float32)
        order = np.argsort([len(s) for s in seqs])
        for b in range(0, n, batch_size):
            ids = order[b : b + batch_size]
            L = max(1, max(len(seqs[i]) for i in ids))
            x = torch.zeros((len(ids), L), dtype=torch.long)
            for r, i in enumerate(ids):
                x[r, : len(seqs[i])] = torch.from_numpy(seqs[i])
            mask = (x != PAD).long()
            h = self.model(input_ids=x, attention_mask=mask, output_hidden_states=True).hidden_states[layer]
            m = mask.unsqueeze(-1).float()
            out[ids] = ((h * m).sum(1) / m.sum(1).clamp(min=1)).numpy()
            if log and (b // batch_size) % 50 == 0:
                log(f"embedded {min(b + batch_size, n)}/{n}")
        return out

    # ---- in-silico deletion ------------------------------------------
    def delete_shift(self, seqs, orig_emb, drop_pos, batch_size: int = 32):
        """Cosine distance between original and perturbed embeddings after deleting token at drop_pos[i]."""
        pert = [np.delete(s, p) for s, p in zip(seqs, drop_pos)]
        new = self.embed(pert, batch_size=batch_size)
        a = orig_emb / np.linalg.norm(orig_emb, axis=1, keepdims=True)
        b = new / np.linalg.norm(new, axis=1, keepdims=True)
        return 1.0 - (a * b).sum(1)
