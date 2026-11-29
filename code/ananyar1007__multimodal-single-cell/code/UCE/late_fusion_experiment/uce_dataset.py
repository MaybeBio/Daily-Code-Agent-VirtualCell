#!/usr/bin/env python3
"""Human UCE ESM-2 baseline reconstruction (NOT the unpublished authors' trainer).

Use raw counts, official UCE model.py and token table. A single-GPU implementation
for smoke testing; use distributed training for the full-scale experiment.
Original full-model optimizer/peak LR/decay are not published: CLI choices.
"""
import argparse
import math
import pickle
import random
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader

HERE = Path(__file__).resolve().parent
UCE = HERE.parent if (HERE.parent / 'model.py').exists() else HERE
sys.path.insert(0, str(UCE))
from model import TransformerModel

PAD, RIGHT, CLS, CHROM_OFFSET = 0, 2, 3, 143574


def get_gene_map():
    path = UCE / 'model_files/protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt'
    d = torch.load(path, map_location='cpu', weights_only=True)
    with open(UCE / 'model_files/species_offsets.pkl', 'rb') as f:
        offsets = pickle.load(f)
    return {str(g).upper(): int(offsets['human']) + i for i, g in enumerate(d)}


class HumanCells(Dataset):
    def __init__(self, path, layer, metadata, gene_map, max_cells=None, matched_token_indices=None, expression_source='X'):
        a = ad.read_h5ad(path, backed='r')
        self.path = str(path); self.layer = layer
        self.expression_source = expression_source
        if expression_source == "raw":
            if a.raw is None:
                raise ValueError("Requested raw.X, but this dataset has no .raw")
            gene_metadata = a.raw.var
        elif expression_source == "X":
            gene_metadata = a.var
        elif expression_source == "layer":
            if layer is None or layer not in a.layers:
                raise ValueError("Requested expression layer is unavailable")
            gene_metadata = a.var
        else:
            raise ValueError("expression_source must be X, raw, or layer")
        self.n = min(a.n_obs, max_cells) if max_cells is not None else a.n_obs
        symbols = (
            gene_metadata["gene_symbol"].astype(str).to_numpy()
            if "gene_symbol" in gene_metadata
            else gene_metadata["feature_name"].astype(str).to_numpy()
            if "feature_name" in gene_metadata
            else gene_metadata.index.astype(str).to_numpy()
        )
        md = pd.read_csv(metadata, sep=None, engine='python')
        md["spec_chrom"] = pd.Categorical(
            md["species"].astype(str) + "_" + md["chromosome"].astype(str)
        )
        md["chrom_code"] = md["spec_chrom"].cat.codes
        if 'species' in md.columns: md = md[md['species'] == 'human']
        md['gene_symbol'] = md['gene_symbol'].astype(str).str.upper()
        md = md.drop_duplicates('gene_symbol').set_index('gene_symbol')
        cols, toks, chrom, starts = [], [], [], []
        for j, s in enumerate(symbols):
            s = s.upper()
            if s not in gene_map or s not in md.index: continue
            st = pd.to_numeric(md.at[s, 'start'], errors='coerce')
            if pd.isna(st): continue
            ci = int(md.at[s, "chrom_code"])
            if ci < 0:
                continue
            if matched_token_indices is not None and gene_map[s] not in matched_token_indices:
                continue
            cols.append(j); toks.append(gene_map[s]); chrom.append(ci); starts.append(int(st))
        a.file.close()
        self.cols = np.asarray(cols, dtype=np.int64)
        self.tokens = np.asarray(toks, dtype=np.int64)
        self.chrom = np.asarray(chrom, dtype=np.int64)
        self.starts = np.asarray(starts, dtype=np.int64)
        self._a = None
        print(f'Genes mapped: {len(cols):,}/{len(symbols):,}; cells: {self.n:,}', flush=True)
        if not cols: raise ValueError('No genes matched')

    def __len__(self): return self.n

    def __getitem__(self, i):
        # Open per-worker backed file lazily (no 36M-cell RAM load).
        if self._a is None: self._a = ad.read_h5ad(self.path, backed='r')
        if self.expression_source == "raw":
            x = self._a.raw.X[i, :]
        elif self.expression_source == "layer":
            x = self._a.layers[self.layer][i, :]
        else:
            x = self._a.X[i, :]
        x = x.toarray().ravel() if sp.issparse(x) else np.asarray(x).ravel()
        x = x[self.cols].astype(np.float64)
        if not np.isfinite(x).all() or (x < 0).any():
            raise ValueError('Expected nonnegative finite raw counts')
        expressed = np.flatnonzero(x > 0)
        absent = np.flatnonzero(x == 0)
        if len(expressed) < 2 or not len(absent):
            raise ValueError(f'Cell {i}: insufficient expressed or absent genes')
        nmask = min(len(expressed)-1, max(1, round(.2 * len(expressed))))
        masked = np.random.choice(expressed, nmask, replace=False)
        remaining = np.setdiff1d(expressed, masked, assume_unique=True)
        weights = np.log1p(x[remaining]); weights /= weights.sum()
        sampled = np.random.choice(remaining, 1024, replace=True, p=weights)
        # Official inference convention: CLS, chromosome-ID, ordered genes, RIGHT.
        # Human chromosome integer coding is a reconstruction choice; verify
        # against the original get_spec_chrom_csv() before full training.
        order = np.unique(self.chrom[sampled]); np.random.shuffle(order)
        seq = [CLS]
        for c in order:
            genes = sampled[self.chrom[sampled] == c]
            genes = genes[np.argsort(self.starts[genes], kind='stable')]
            seq.append(CHROM_OFFSET + int(c))
            seq.extend(self.tokens[genes].tolist())
            seq.append(RIGHT)
        # All positive targets must be masked out of the input sequence.
        # Sample with replacement when fewer than 512 masked genes exist.
        pos = np.random.choice(
            masked, size=512, replace=len(masked) < 512
        )
        neg = np.random.choice(absent, 512, replace=len(absent) < 512)
        candidates = np.concatenate([self.tokens[pos], self.tokens[neg]])
        labels = np.concatenate([np.ones(512), np.zeros(512)]).astype(np.float32)
        perm = np.random.permutation(1024)
        return (torch.tensor(seq, dtype=torch.long),
                torch.tensor(candidates[perm], dtype=torch.long),
                torch.tensor(labels[perm]))


def collate(items):
    lengths = [len(x[0]) for x in items]
    width = max(lengths)
    seq = torch.full((len(items), width), PAD, dtype=torch.long)
    mask = torch.zeros((len(items), width), dtype=torch.float32)
    for i, (s, _, _) in enumerate(items):
        seq[i, :len(s)] = s
        mask[i, :len(s)] = 1
    return seq, mask, torch.stack([x[1] for x in items]), torch.stack([x[2] for x in items])


