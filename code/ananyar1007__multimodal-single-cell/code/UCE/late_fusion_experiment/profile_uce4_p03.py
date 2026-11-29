#!/usr/bin/env python3
"""UCE-4L reconstruction smoke test on a multi-H5AD human corpus.

Uses the released UCE TransformerModel and prediction head, but is NOT the
unreleased original UCE pretraining program. Does not modify original files.

From ~/projects/UCE:
  python late_fusion_experiment/train_uce4_fixed.py \
    --manifest training/uce_training_files.txt --dry-run

Run training on an allocated GPU compute node; see accompanying instructions.
"""
import argparse
import time
from torch.profiler import profile, ProfilerActivity, record_function
import math
import pickle
import random
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
from torch import nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader

HERE = Path(__file__).resolve().parent
UCE = HERE.parent if (HERE.parent / 'model.py').exists() else HERE
sys.path.insert(0, str(UCE))
from model import TransformerModel

PAD, RIGHT, CLS, CHROM_OFFSET = 0, 2, 3, 143574
HUMAN = 'NCBITaxon:9606'


def decode(x):
    return x.decode('utf-8', 'replace') if isinstance(x, bytes) else str(x)


def gene_map_and_metadata():
    protein_path = UCE / 'model_files/protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt'
    protein = torch.load(protein_path, map_location='cpu', weights_only=True)
    with open(UCE / 'model_files/species_offsets.pkl', 'rb') as f:
        offsets = pickle.load(f)
    gene_map = {str(g).upper(): int(offsets['human']) + i for i, g in enumerate(protein)}
    md = pd.read_csv(UCE / 'model_files/species_chrom.csv')
    needed = {'species', 'chromosome', 'start', 'gene_symbol'}
    if not needed.issubset(md.columns):
        raise ValueError(f'species_chrom.csv missing columns: {needed-set(md.columns)}')
    # Match our earlier reconstruction: categorical codes across all species.
    md['spec_chrom'] = pd.Categorical(md['species'].astype(str) + '_' + md['chromosome'].astype(str))
    md['chrom_code'] = md['spec_chrom'].cat.codes
    md = md.loc[md['species'].astype(str).str.lower() == 'human'].copy()
    md['gene_symbol'] = md['gene_symbol'].astype(str).str.upper()
    md = md.drop_duplicates('gene_symbol').set_index('gene_symbol')
    return gene_map, md


def human_row_indices(path):
    """Read only organism metadata. Does NOT load the expression matrix."""
    with h5py.File(path, 'r') as f:
        if 'obs' not in f or 'organism_ontology_term_id' not in f['obs']:
            raise ValueError('Missing obs/organism_ontology_term_id')
        col = f['obs']['organism_ontology_term_id']
        if isinstance(col, h5py.Group) and 'codes' in col and 'categories' in col:
            cats = [decode(x) for x in col['categories'][:]]
            if HUMAN not in cats:
                return np.empty(0, dtype=np.int64)
            codes = col['codes'][:]
            return np.flatnonzero(codes == cats.index(HUMAN)).astype(np.int64)
        if isinstance(col, h5py.Dataset):
            arr = col[:]
            return np.flatnonzero(np.asarray([decode(x) == HUMAN for x in arr])).astype(np.int64)
        raise ValueError('Unsupported organism ontology encoding')


class OneH5AD(Dataset):
    def __init__(self, path, rows, gene_map, md, matched_tokens, expression_source):
        self.path = str(path)
        self.rows = np.asarray(rows, dtype=np.int64)
        self.expression_source = expression_source
        a = ad.read_h5ad(path, backed='r')
        try:
            source = ('raw' if expression_source == 'auto' and a.raw is not None
                      else 'X' if expression_source == 'auto' else expression_source)
            if source == 'raw':
                if a.raw is None:
                    raise ValueError('raw.X not present')
                var = a.raw.var
            elif source == 'X':
                var = a.var
            else:
                raise ValueError('expression-source must be auto, X, or raw')
            self.source = source
            if 'gene_symbol' in var:
                symbols = var['gene_symbol'].astype(str).to_numpy()
            elif 'feature_name' in var:
                symbols = var['feature_name'].astype(str).to_numpy()
            else:
                symbols = var.index.astype(str).to_numpy()
            cols, toks, chrom, starts = [], [], [], []
            seen = set()
            for j, sym in enumerate(symbols):
                sym = sym.upper()
                if sym not in gene_map or sym not in md.index:
                    continue
                tok = gene_map[sym]
                if tok in seen or (matched_tokens is not None and tok not in matched_tokens):
                    continue
                start = pd.to_numeric(md.at[sym, 'start'], errors='coerce')
                if pd.isna(start):
                    continue
                ci = int(md.at[sym, 'chrom_code'])
                if ci < 0:
                    continue
                cols.append(j); toks.append(tok); chrom.append(ci); starts.append(int(start))
                seen.add(tok)
            self.cols = np.asarray(cols, dtype=np.int64)
            self.tokens = np.asarray(toks, dtype=np.int64)
            self.chrom = np.asarray(chrom, dtype=np.int64)
            self.starts = np.asarray(starts, dtype=np.int64)
        finally:
            if a.file is not None:
                a.file.close()
        if len(self.cols) < 1000:
            raise ValueError(f'Only {len(self.cols)} mapped genes')
        self._a = None
        print(f'{Path(path).name[:8]}: {len(self.rows)} selected cells, {len(self.cols)} mapped genes, source={self.source}', flush=True)

    def __len__(self):
        return len(self.rows)

    def __getitem__(self, i):
        if self._a is None:
            self._a = ad.read_h5ad(self.path, backed='r')
        row = int(self.rows[i])

        # P03: cache mapped expression rows in CPU RAM.
        block_start = (i // 1000) * 1000

        if getattr(self, '_cache_start', None) != block_start:
            block_rows = self.rows[block_start:block_start + 1000]

            matrix = self._a.raw.X if self.source == 'raw' else self._a.X

            block = matrix[block_rows, :]
            block = block[:, self.cols]

            if sp.issparse(block):
                block = block.toarray()

            self._expr_cache = np.asarray(block, dtype=np.float32)
            self._cache_start = block_start

        x = self._expr_cache[i - block_start]
        if not np.isfinite(x).all() or (x < 0).any():
            raise ValueError(f'{self.path} row {row}: invalid count values')
        # Refuse normalized/log values rather than silently train on them.
        positive_values = x[x > 0]
        if positive_values.size and not np.allclose(positive_values, np.rint(positive_values), atol=1e-5):
            raise ValueError(f'{self.path} row {row}: count matrix appears non-integer')
        expressed = np.flatnonzero(x > 0)
        absent = np.flatnonzero(x == 0)
        if len(expressed) < 2 or len(absent) == 0:
            raise ValueError(f'{self.path} row {row}: insufficient expressed/absent genes')
        # Preserve the already-implemented pre-sampling masking reconstruction.
        nmask = min(len(expressed) - 1, max(1, round(0.2 * len(expressed))))
        masked = np.random.choice(expressed, nmask, replace=False)
        remaining = np.setdiff1d(expressed, masked, assume_unique=True)
        weights = np.log1p(x[remaining]).astype(np.float64)
        weights /= weights.sum()
        sampled = np.random.choice(remaining, size=1024, replace=True, p=weights)
        chromosome_order = np.unique(self.chrom[sampled])
        np.random.shuffle(chromosome_order)
        seq = [CLS]
        for c in chromosome_order:
            genes = sampled[self.chrom[sampled] == c]
            genes = genes[np.argsort(self.starts[genes], kind='stable')]
            seq.append(CHROM_OFFSET + int(c))
            seq.extend(self.tokens[genes].tolist())
            seq.append(RIGHT)
        pos = np.random.choice(masked, size=512, replace=len(masked) < 512)
        neg = np.random.choice(absent, size=512, replace=len(absent) < 512)
        candidates = np.concatenate((self.tokens[pos], self.tokens[neg]))
        labels = np.concatenate((np.ones(512), np.zeros(512))).astype(np.float32)
        perm = np.random.permutation(1024)
        return (torch.tensor(seq, dtype=torch.long),
                torch.tensor(candidates[perm], dtype=torch.long),
                torch.tensor(labels[perm], dtype=torch.float32))


class MultiH5AD(Dataset):
    def __init__(self, parts):
        self.parts = parts
        self.offsets = np.cumsum([0] + [len(d) for d in parts])
        self._active_part = None

    def __len__(self):
        return int(self.offsets[-1])

    def __getitem__(self, index):
        p = int(np.searchsorted(self.offsets, index, side='right') - 1)

        if self._active_part is not None and p != self._active_part:
            previous = self.parts[self._active_part]
            if previous._a is not None:
                if previous._a.file is not None:
                    previous._a.file.close()
                previous._a = None
                previous._expr_cache = None
                previous._cache_start = None

        self._active_part = p
        return self.parts[p][index - int(self.offsets[p])]



class ChunkBatchSampler:
    """Visit each selected cell once, grouping reads by dataset/chunk."""

    def __init__(self, dataset, batch_size, chunk_size=1000, seed=42):
        self.dataset = dataset
        self.batch_size = batch_size
        self.chunk_size = chunk_size
        self.seed = seed
        self.epoch = 0

    def __iter__(self):
        rng = np.random.default_rng(self.seed + self.epoch)
        self.epoch += 1
        chunks = []

        for p, part in enumerate(self.dataset.parts):
            local = rng.permutation(len(part))
            for start in range(0, len(local), self.chunk_size):
                chunks.append((p, local[start:start+self.chunk_size]))

        rng.shuffle(chunks)

        for p, local in chunks:
            offset = int(self.dataset.offsets[p])
            for start in range(0, len(local), self.batch_size):
                yield (local[start:start+self.batch_size] + offset).tolist()

    def __len__(self):
        return sum(
            sum(math.ceil(min(self.chunk_size, len(part)-start)
                          / self.batch_size)
                for start in range(0, len(part), self.chunk_size))
            for part in self.dataset.parts
        )


def collate(items):
    width = max(len(item[0]) for item in items)
    seq = torch.full((len(items), width), PAD, dtype=torch.long)
    # True = real token; False = padding.
    valid = torch.zeros((len(items), width), dtype=torch.bool)
    for i, (s, _, _) in enumerate(items):
        seq[i, :len(s)] = s
        valid[i, :len(s)] = True
    return seq, valid, torch.stack([x[1] for x in items]), torch.stack([x[2] for x in items])


class FixedMaskUCE(TransformerModel):
    """Official module layers, corrected boolean padding mask behavior."""
    def forward(self, src, valid):
        src = self.encoder(src) * math.sqrt(self.d_model)
        src = self.pos_encoder(src)
        output = self.transformer_encoder(src, src_key_padding_mask=~valid.bool())
        gene_output = self.decoder(output)
        cell = F.normalize(gene_output[0, :, :], dim=1)
        return gene_output, cell


class LateFusionEmbedding(nn.Module):
    """Use frozen LF vectors for matched genes, frozen original tokens otherwise."""
    def __init__(self, original_tokens, lf_embeddings, token_indices):
        super().__init__()
        lf_embeddings = torch.as_tensor(lf_embeddings, dtype=torch.float32)
        token_indices = torch.as_tensor(token_indices, dtype=torch.long)
        if lf_embeddings.ndim != 2 or lf_embeddings.shape[1] != 256:
            raise ValueError(f'Expected LF [N, 256], got {tuple(lf_embeddings.shape)}')
        if len(token_indices) != len(lf_embeddings) or len(torch.unique(token_indices)) != len(token_indices):
            raise ValueError('LF token indices must match LF rows uniquely')
        if token_indices.min() < 0 or token_indices.max() >= len(original_tokens):
            raise ValueError('LF token indices out of bounds')
        self.register_buffer('original_tokens', original_tokens, persistent=False)
        self.register_buffer('lf_embeddings', lf_embeddings, persistent=False)
        lookup = torch.full((len(original_tokens),), -1, dtype=torch.long)
        lookup[token_indices] = torch.arange(len(token_indices))
        self.register_buffer('lookup', lookup, persistent=False)
        self.projection = nn.Linear(256, original_tokens.shape[1])

    def forward(self, ids):
        # Keep large token table and LF arrays on CPU; only move batch to GPU.
        cpu_ids = ids.detach().cpu()
        output = self.original_tokens[cpu_ids].to(self.projection.weight.device)
        rows = self.lookup[cpu_ids]
        matched = rows >= 0
        if matched.any():
            output[matched.to(output.device)] = self.projection(self.lf_embeddings[rows[matched]].to(output.device))
        return output


def build_dataset(args, gene_map, md, matched):
    paths = [Path(p.strip()).expanduser() for p in Path(args.manifest).read_text().splitlines() if p.strip() and not p.lstrip().startswith('#')]
    if not paths:
        raise ValueError('Empty manifest')
    missing = [str(p) for p in paths if not p.is_file()]
    if missing:
        raise FileNotFoundError(f'Missing manifest files: {missing[:3]}')
    rng = np.random.default_rng(args.seed)
    paths = list(rng.permutation(paths))
    selected = []
    remaining = args.max_cells
    # Distribute approximately equally across datasets, without always selecting first rows.
    quota = max(1, math.ceil(args.max_cells / args.num_datasets))
    for path in paths:
        if len(selected) >= args.num_datasets or remaining <= 0:
            break
        try:
            eligible = human_row_indices(path)
            if len(eligible) == 0:
                continue
            choose = min(quota, remaining, len(eligible))
            rows = np.sort(rng.choice(eligible, size=choose, replace=False))
            part = OneH5AD(path, rows, gene_map, md, matched, args.expression_source)
            selected.append(part)
            remaining -= choose
        except (ValueError, KeyError) as e:
            print(f'SKIPPING {path.name}: {e}', flush=True)
    # Redistribute any shortfall among datasets with unused human cells.
    if remaining:
        print(f'Redistributing {remaining} missing cells...', flush=True)

        for part in selected:
            if remaining == 0:
                break

            eligible = human_row_indices(Path(part.path))
            unused = np.setdiff1d(eligible, part.rows, assume_unique=False)

            take = min(remaining, len(unused))
            if take:
                extra = rng.choice(unused, size=take, replace=False)
                part.rows = np.sort(np.concatenate([part.rows, extra]))
                remaining -= take

        print(f'Remaining shortfall: {remaining}', flush=True)

    if remaining:
        raise RuntimeError(f'Only selected {args.max_cells - remaining}/{args.max_cells} cells; not enough eligible cells')
    print(f'Selected {sum(map(len,selected))} human cells across {len(selected)} datasets', flush=True)
    return MultiH5AD(selected)


def parse_args():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--manifest', required=True)
    p.add_argument('--embedding-source', choices=('esm2', 'late_fusion'), default='esm2')
    p.add_argument('--expression-source', choices=('auto', 'X', 'raw'), default='auto')
    p.add_argument('--lf-embeddings', default=str(HERE / 'matched_lf_embeddings.npy'))
    p.add_argument('--lf-token-indices', default=str(HERE / 'matched_token_indices.npy'))
    p.add_argument('--token-file', default=str(UCE / 'model_files/all_tokens.torch'))
    p.add_argument('--max-cells', type=int, default=1000)
    p.add_argument('--num-datasets', type=int, default=10)
    p.add_argument('--layers', type=int, default=4)
    p.add_argument('--model-dim', type=int, default=1280)
    p.add_argument('--heads', type=int, default=20)
    p.add_argument('--epochs', type=int, default=1)
    p.add_argument('--batch-size', type=int, default=2)
    p.add_argument('--grad-accum', type=int, default=1)
    p.add_argument('--save-every', type=int, default=1000)
    p.add_argument('--resume-from', type=str, default=None)
    p.add_argument('--init-from', type=str, default=None)
    p.add_argument('--max-steps', type=int, default=2, help='Optimizer steps per epoch; 0 for all')
    p.add_argument('--lr', type=float, default=1e-4)
    p.add_argument('--dropout', type=float, default=0.05)
    p.add_argument('--num-workers', type=int, default=0)
    p.add_argument('--chunk-size', type=int, default=1000)
    p.add_argument('--seed', type=int, default=42)
    p.add_argument('--output-dir', default=str(UCE / 'training/uce4_smoke'))
    p.add_argument('--dry-run', action='store_true')
    return p.parse_args()


def main():
    args = parse_args()
    random.seed(args.seed); np.random.seed(args.seed); torch.manual_seed(args.seed)
    gene_map, md = gene_map_and_metadata()
    # Restrict BOTH experiments to identical LF-matched gene vocabulary.
    # These index files must have been built with correct alignment to LF rows.
    lf_idx = np.load(args.lf_token_indices)
    matched = set(map(int, lf_idx))
    dataset = build_dataset(args, gene_map, md, matched)
    if args.num_workers != 0:
        raise ValueError('Chunked loader requires --num-workers 0')

    sampler = ChunkBatchSampler(
        dataset, batch_size=args.batch_size,
        chunk_size=args.chunk_size, seed=args.seed
    )

    loader = DataLoader(
        dataset, batch_sampler=sampler,
        num_workers=0, collate_fn=collate,
        pin_memory=False
    )
    seq, valid, candidates, labels = next(iter(loader))
    print(f'First batch: seq={tuple(seq.shape)}, valid={tuple(valid.shape)}, candidates={tuple(candidates.shape)}, positives={labels.sum(dim=1).tolist()}', flush=True)
    if args.dry_run:
        print('Dry run successful (no GPU training).', flush=True)
        return
    if not torch.cuda.is_available():
        raise RuntimeError('GPU not available: run this on an allocated Slurm GPU compute node')
    device = torch.device('cuda')
    tokens = torch.load(args.token_file, map_location='cpu', weights_only=True).float()
    if tokens.ndim != 2 or tokens.shape[1] != 5120:
        raise ValueError(f'Unexpected UCE token shape: {tuple(tokens.shape)}')
    if tokens.shape[0] <= CHROM_OFFSET + 25:
        raise ValueError('UCE token table appears to lack chromosome tokens')
    if args.embedding_source == 'late_fusion':
        lf = np.load(args.lf_embeddings)
        embed = LateFusionEmbedding(tokens, lf, lf_idx)
        embed.projection.to(device)
    else:
        embed = None
        tokens = tokens.to(device)
        print("ESM-2 token table moved to GPU", flush=True)
        print(f"Token table shape: {tuple(tokens.shape)}", flush=True)
        print(f"Token table GB: {tokens.numel() * tokens.element_size() / 1e9:.3f}", flush=True)
    model = FixedMaskUCE(token_dim=5120, d_model=args.model_dim, nhead=args.heads,
                         d_hid=args.model_dim * 4, nlayers=args.layers,
                         output_dim=1280, dropout=args.dropout).to(device)
    params = list(model.parameters()) + (list(embed.projection.parameters()) if embed is not None else [])
    optimizer = torch.optim.AdamW(params, lr=args.lr)
    out = Path(args.output_dir); out.mkdir(parents=True, exist_ok=True)
    model.train()
    if embed is not None:
        embed.train()
    optimizer.zero_grad(set_to_none=True)
    micro_steps = 0
    optim_steps = 0
    import itertools
    resume_batch = 0
    resume_rng = None

    def save_progress():
        target = out / f'{args.embedding_source}_latest.pt'
        temporary = out / f'{args.embedding_source}_latest.tmp'

        torch.save({
            'model': model.state_dict(),
            'projection': (
                embed.projection.state_dict()
                if embed is not None else None
            ),
            'optimizer': optimizer.state_dict(),
            'args': vars(args),
            'optimizer_steps': optim_steps,
            'micro_steps': micro_steps,
            'epoch': epoch,
            'next_batch_index': batch_idx + 1,
            'python_rng': random.getstate(),
            'numpy_rng': np.random.get_state(),
            'torch_rng': torch.get_rng_state(),
            'cuda_rng': torch.cuda.get_rng_state_all(),
        }, temporary)

        temporary.replace(target)
        print(f'Saved progress checkpoint at step {optim_steps}', flush=True)

    if args.resume_from:
        if args.epochs != 1 or args.num_workers != 0:
            raise ValueError('Resume currently supports one epoch and zero workers')

        checkpoint = torch.load(
            args.resume_from, map_location='cpu', weights_only=False
        )

        previous = checkpoint['args']
        for key in (
            'embedding_source', 'seed', 'max_cells', 'num_datasets',
            'batch_size', 'grad_accum', 'chunk_size',
            'model_dim', 'heads', 'layers'
        ):
            if previous.get(key) != getattr(args, key):
                raise ValueError(f'Resume configuration mismatch: {key}')

        if checkpoint['epoch'] != 0:
            raise ValueError('Only first-epoch checkpoints are supported')

        model.load_state_dict(checkpoint['model'])

        if embed is not None:
            embed.projection.load_state_dict(checkpoint['projection'])

        optimizer.load_state_dict(checkpoint['optimizer'])

        optim_steps = checkpoint['optimizer_steps']
        micro_steps = checkpoint['micro_steps']
        resume_batch = checkpoint['next_batch_index']
        resume_rng = checkpoint

        if micro_steps % args.grad_accum != 0:
            raise ValueError('Checkpoint was not saved at an optimizer boundary')

        print(
            f'Resuming from optimizer step {optim_steps}, '
            f'batch {resume_batch}', flush=True
        )


    if args.init_from:
        if args.resume_from:
            raise ValueError('Use either --init-from or --resume-from')

        checkpoint = torch.load(
            args.init_from, map_location='cpu', weights_only=False
        )

        previous = checkpoint['args']
        for key in (
            'embedding_source', 'seed', 'max_cells', 'num_datasets',
            'batch_size', 'grad_accum', 'model_dim', 'heads', 'layers'
        ):
            if previous.get(key) != getattr(args, key):
                raise ValueError(f'Checkpoint mismatch: {key}')

        model.load_state_dict(checkpoint['model'])

        if embed is not None:
            embed.projection.load_state_dict(checkpoint['projection'])

        optimizer.load_state_dict(checkpoint['optimizer'])

        optim_steps = checkpoint['optimizer_steps']

        print(
            f'Continuing from completed checkpoint at '
            f'optimizer step {optim_steps}',
            flush=True
        )

    prof = profile(
        activities=[ProfilerActivity.CPU, ProfilerActivity.CUDA],
        record_shapes=True,
        profile_memory=True
    )

    def timed_batches(iterator):
        while True:
            with record_function("DATA_LOADING"):
                try:
                    batch = next(iterator)
                except StopIteration:
                    return
            yield batch

    for i, layer in enumerate(model.transformer_encoder.layers):
        for name in ("_sa_block", "_ff_block"):
            original = getattr(layer, name)
            label = f"LAYER_{i}_{name}"

            def wrapped(*a, _fn=original, _label=label, **kw):
                with record_function(_label):
                    return _fn(*a, **kw)

            setattr(layer, name, wrapped)

    for epoch in range(args.epochs):
        if args.resume_from:
            class RemainingBatches:
                def __iter__(self):
                    return itertools.islice(iter(sampler), resume_batch, None)

            active_loader = DataLoader(
                dataset,
                batch_sampler=RemainingBatches(),
                num_workers=0,
                collate_fn=collate,
                pin_memory=False
            )
        else:
            active_loader = loader

        batch_iterator = iter(active_loader)

        # Restore RNG after DataLoader iterator initialization.
        if resume_rng is not None:
            random.setstate(resume_rng['python_rng'])
            np.random.set_state(resume_rng['numpy_rng'])
            torch.set_rng_state(resume_rng['torch_rng'])
            torch.cuda.set_rng_state_all(resume_rng['cuda_rng'])
            resume_rng = None

        for batch_idx, (seq, valid, candidates, labels) in enumerate(
            timed_batches(batch_iterator), start=resume_batch
        ):
            with record_function("EMBEDDING_LOOKUP_AND_TRANSFER"):
                if embed is None:
                    inp = tokens[seq.to(device).reshape(-1)].reshape(*seq.shape, 5120)
                    cand = tokens[candidates.to(device).reshape(-1)].reshape(*candidates.shape, 5120)
                else:
                    inp = embed(seq)
                    cand = embed(candidates)
                inp = F.normalize(inp, dim=-1).transpose(0, 1)
                cand = F.normalize(cand, dim=-1)
                valid = valid.to(device)
                labels = labels.to(device)
            with torch.autocast('cuda', dtype=torch.bfloat16):
                with record_function("MODEL_FORWARD"):
                    _, cell = model(inp, valid)
                with record_function("PREDICTION_HEAD_AND_LOSS"):
                    b, n, dim = cand.shape
                    repeated = cell[:, None, :].expand(-1, n, -1)
                    logits = model.predict(repeated.reshape(-1, cell.shape[-1]),
                                           cand.reshape(-1, dim)).reshape(b, n)
                    loss = F.binary_cross_entropy_with_logits(logits.float(), labels)
            if not torch.isfinite(loss):
                raise RuntimeError('Non-finite loss')
            with record_function("BACKWARD"):
                (loss / args.grad_accum).backward()
            micro_steps += 1
            if micro_steps % args.grad_accum == 0:
                with record_function("OPTIMIZER"):
                    optimizer.step()
                    optimizer.zero_grad(set_to_none=True)
                optim_steps += 1
                if args.save_every > 0 and optim_steps % args.save_every == 0:
                    save_progress()
                print(f'epoch={epoch+1} optimizer_step={optim_steps} BCE={loss.item():.6f}', flush=True)
                if optim_steps == 5:
                    torch.cuda.synchronize()
                    torch.cuda.reset_peak_memory_stats()
                    print("WARMUP COMPLETE", flush=True)
                    profile_start = time.perf_counter()
                    prof.start()

                if optim_steps == 8:
                    torch.cuda.synchronize()
                    elapsed = time.perf_counter() - profile_start
                    prof.stop()

                    print(f"PROFILE WALL TIME: {elapsed:.3f}s")
                    print(f"PROFILE CELLS/SEC: {72 / elapsed:.3f}")
                    print(f"PEAK GPU MEMORY GB: {torch.cuda.max_memory_allocated()/1e9:.3f}")
                    print(f"INPUT SHAPE: {tuple(inp.shape)}")

                    print(prof.key_averages().table(
                        sort_by="self_cuda_time_total",
                        row_limit=40
                    ))
                    print(prof.key_averages().table(
                        sort_by="self_cpu_time_total",
                        row_limit=40
                    ))

                    prof.export_chrome_trace(str(out / "trace.json"))
                    print("PROFILING COMPLETE — NO CHECKPOINT SAVED")
                    return

                if args.max_steps and optim_steps >= args.max_steps:
                    break
        if args.max_steps and optim_steps >= args.max_steps:
            break
    if not optim_steps:
        raise RuntimeError('No optimizer steps completed')
    ckpt = out / f'{args.embedding_source}_uce4_smoke.pt'
    torch.save({'model': model.state_dict(),
                'projection': embed.projection.state_dict() if embed is not None else None,
                'optimizer': optimizer.state_dict(), 'args': vars(args),
                'optimizer_steps': optim_steps}, ckpt)
    print(f'Saved checkpoint: {ckpt}', flush=True)


if __name__ == '__main__':
    main()

