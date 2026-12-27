"""Small local scGPT inference check using the official model implementation."""

import argparse
import importlib
import json
import logging
import os
from pathlib import Path
import sys
import time
import types

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work" / "pilot_deps"))
sys.path.insert(0, str(ROOT / "work" / "gpu_deps"))
print("Loading local scientific packages...", flush=True)

import anndata as ad
import numpy as np
import torch


def _unused_scanpy_function(*_args, **_kwargs):
    raise RuntimeError("This scanpy preprocessing function is not used in this pilot")


# The official embedding path only needs scanpy for an optional file reader;
# the AnnData object is supplied directly. Keep its other imports isolated.
scanpy = types.ModuleType("scanpy")
scanpy.__path__ = []
scanpy.read_h5ad = ad.read_h5ad


def compatible_anndata(*args, **kwargs):
    # The upstream helper passes a legacy dtype argument; embeddings are
    # already float32 before this constructor is called.
    kwargs.pop("dtype", None)
    return ad.AnnData(*args, **kwargs)


scanpy.AnnData = compatible_anndata
scanpy_get = types.ModuleType("scanpy.get")
scanpy_get._get_obs_rep = _unused_scanpy_function
scanpy_get._set_obs_rep = _unused_scanpy_function
scanpy.get = scanpy_get
sys.modules["scanpy"] = scanpy
sys.modules["scanpy.get"] = scanpy_get

scgpt_path = ROOT / "work" / "scGPT_source" / "scgpt"
scgpt = types.ModuleType("scgpt")
scgpt.__path__ = [str(scgpt_path)]
scgpt.logger = logging.getLogger("scGPT")
sys.modules["scgpt"] = scgpt
tasks = types.ModuleType("scgpt.tasks")
tasks.__path__ = [str(scgpt_path / "tasks")]
sys.modules["scgpt.tasks"] = tasks

# On Windows, use the DataLoader in the current process. The upstream helper
# otherwise queries a Linux-only CPU affinity API.
if not hasattr(os, "sched_getaffinity"):
    os.sched_getaffinity = lambda _pid: set()

cell_emb = importlib.import_module("scgpt.tasks.cell_emb")
embed_data = cell_emb.embed_data
print("Official scGPT embedding code loaded.", flush=True)


@classmethod
def fast_vocab_from_dict(cls, token2idx, default_token="<pad>"):
    ordered = [token for token, _ in sorted(token2idx.items(), key=lambda item: item[1])]
    if sorted(token2idx.values()) != list(range(len(ordered))):
        raise ValueError("Checkpoint vocabulary indices are not consecutive")
    vocab = cls([], default_token=None)
    vocab._init_from_tokens(ordered)
    if default_token is not None and default_token in vocab:
        vocab.set_default_token(default_token)
    if vocab.get_stoi() != token2idx:
        raise ValueError("Fast vocabulary loading changed token IDs")
    return vocab


cell_emb.GeneVocab.from_dict = fast_vocab_from_dict

torch.set_num_threads(4)
_model_class = cell_emb.TransformerModel
_torch_load = torch.load
_load_pretrained = cell_emb.load_pretrained
_get_embeddings = cell_emb.get_batch_cell_embeddings


def traced_model(*args, **kwargs):
    print("Constructing model...", flush=True)
    value = _model_class(*args, **kwargs)
    print("Model constructed.", flush=True)
    return value


def traced_torch_load(*args, **kwargs):
    print("Loading checkpoint...", flush=True)
    value = _torch_load(*args, **kwargs)
    print("Checkpoint loaded.", flush=True)
    return value


def traced_pretrained(*args, **kwargs):
    print("Applying pretrained weights...", flush=True)
    value = _load_pretrained(*args, **kwargs)
    print("Pretrained weights applied.", flush=True)
    return value


def traced_embeddings(*args, **kwargs):
    print("Starting cell inference...", flush=True)
    value = _get_embeddings(*args, **kwargs)
    print("Cell inference complete.", flush=True)
    return value


cell_emb.TransformerModel = traced_model
torch.load = traced_torch_load
cell_emb.load_pretrained = traced_pretrained
cell_emb.get_batch_cell_embeddings = traced_embeddings

parser = argparse.ArgumentParser()
parser.add_argument("--cells", type=int, default=20)
parser.add_argument("--batch-size", type=int, default=8)
parser.add_argument("--input", default=str(ROOT / "data" / "kang_pilot_500.h5ad"))
parser.add_argument("--batch-key", default="replicate")
parser.add_argument("--tag", default=None)
args = parser.parse_args()
np.random.seed(42)
torch.manual_seed(42)

source = ad.read_h5ad(args.input)
print(f"Input opened: {args.input}", flush=True)
if args.cells > source.n_obs:
    raise ValueError(f"Requested {args.cells} cells, input only has {source.n_obs}")
pilot = source[: args.cells, :].copy()
model_dir = ROOT / "work" / "scGPT_human"
assert all((model_dir / x).exists() for x in ("args.json", "vocab.json", "best_model.pt"))

started = time.perf_counter()
print(f"Extracting {args.cells} embeddings on {'GPU' if torch.cuda.is_available() else 'CPU'}...", flush=True)
result = embed_data(
    pilot,
    model_dir,
    gene_col="index",
    obs_to_save=["cell_type", args.batch_key],
    batch_size=args.batch_size,
    max_length=1200,
    device="cuda" if torch.cuda.is_available() else "cpu",
    use_fast_transformer=False,
    return_new_adata=True,
)
elapsed = time.perf_counter() - started
assert result.n_obs == args.cells and result.obs_names.equals(pilot.obs_names)
assert np.isfinite(result.X).all()
tag = args.tag or str(args.cells)
output = ROOT / "work" / f"scgpt_local_{tag}_embeddings.h5ad"
result.write_h5ad(output)
summary = {
    "cells": args.cells,
    "embedding_dimension": result.n_vars,
    "seconds": round(elapsed, 2),
    "device": "cuda" if torch.cuda.is_available() else "cpu",
    "torch_version": torch.__version__,
    "random_seed": 42,
    "input": args.input,
    "output": str(output),
}
print(json.dumps(summary, indent=2))
