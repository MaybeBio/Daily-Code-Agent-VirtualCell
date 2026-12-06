#!/usr/bin/env python
"""Run scGPT over each dataset's 1000-cell subsample and save what it attends to."""

import argparse
import json
import os
import sys
import warnings
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F
from einops import rearrange
from scipy.sparse import issparse
from tqdm import tqdm

SCGPT_DIR = Path(__file__).resolve().parent
ROOT = SCGPT_DIR.parent.parent
sys.path.insert(0, str(SCGPT_DIR / "scGPT"))

import anndata as ad  # noqa: E402
from scgpt.model import TransformerModel  # noqa: E402
from scgpt.preprocess import Preprocessor  # noqa: E402
from scgpt.tokenizer import tokenize_and_pad_batch  # noqa: E402
from scgpt.tokenizer.gene_tokenizer import GeneVocab  # noqa: E402
from scgpt.utils import set_seed  # noqa: E402
from scgpt.utils.util import load_pretrained  # noqa: E402

os.environ["KMP_WARNINGS"] = "off"
warnings.filterwarnings("ignore")

MODEL_DIR = SCGPT_DIR / "models" / "scGPT_human"
SUBSAMPLE = "subsample_1000"

PAD_TOKEN = "<pad>"
SPECIAL_TOKENS = [PAD_TOKEN, "<cls>", "<eoc>"]
N_BINS = 51
PAD_VALUE = -2
ATTN_LAYER = 11

DATASETS = [
    "Schmidt2022_CRISPRa_Perturbseq", "norman", "adamson",
    "replogle_k562_essential", "SARS-CoV-2", "MOLM-13",
    "replogle_rpe1_essential", "endothelial", "TianKampmann2019_iPSC",
    "TianKampmann2019_day7neuron", "Li2025_neuron_iAssembloid", "GWCD4i",
    "Drager2021_neuron", "Leng2021_neuron", "Tian2020", "Tian2020_CRISPRa",
    "WholeBrain_ExcitatoryNeuron",
]


def as_str_array(values):
    """Fixed-width unicode, so np.load needs no allow_pickle."""
    return np.asarray(list(values), dtype=np.str_)


def load_model(device):
    vocab = GeneVocab.from_file(MODEL_DIR / "vocab.json")
    for token in SPECIAL_TOKENS:
        if token not in vocab:
            vocab.append_token(token)
    vocab.set_default_index(vocab[PAD_TOKEN])

    with open(MODEL_DIR / "args.json") as fh:
        cfg = json.load(fh)

    model = TransformerModel(
        len(vocab), cfg["embsize"], cfg["nheads"], cfg["d_hid"], cfg["nlayers"],
        vocab=vocab, pad_value=PAD_VALUE, n_input_bins=N_BINS,
        use_fast_transformer=False,
    )

    checkpoint = torch.load(MODEL_DIR / "best_model.pt", map_location="cpu",
                            weights_only=True)
    for key in ("model_state_dict", "state_dict"):
        if key in checkpoint:
            checkpoint = checkpoint[key]
            break
    model = load_pretrained(model, checkpoint, strict=False, verbose=False)
    return model.to(device).eval(), vocab, cfg


def prepare_inputs(dataset, vocab, min_gene_counts):
    """Bin the subsample and tokenize it the way the pretrained model expects."""
    adata = ad.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    n_genes_in = adata.n_vars

    in_vocab = np.array([g in vocab for g in adata.var_names])
    adata = adata[:, in_vocab].copy()
    n_genes_vocab = adata.n_vars

    adata.obs["str_batch"] = adata.obs["batch"].astype(str)
    Preprocessor(
        use_key="X",
        filter_gene_by_counts=min_gene_counts,
        filter_cell_by_counts=False,
        normalize_total=1e4,
        result_normed_key="X_normed",
        log1p=True,               # the subsample is raw counts
        result_log1p_key="X_log1p",
        subset_hvg=False,         # the universe is already fixed upstream
        hvg_flavor="seurat_v3",
        binning=N_BINS,
        result_binned_key="X_binned",
    )(adata, batch_key="str_batch")

    genes = adata.var_names.tolist()
    binned = adata.layers["X_binned"]
    counts = binned.toarray() if issparse(binned) else binned
    gene_ids = np.array(vocab(genes), dtype=int)

    tokenized = tokenize_and_pad_batch(
        counts, gene_ids,
        max_len=len(genes) + 1,
        vocab=vocab, pad_token=PAD_TOKEN, pad_value=PAD_VALUE,
        append_cls=True,          # <cls> occupies position 0 throughout
        include_zero_gene=True,   # keep the gene axis identical across cells
    )
    stages = dict(genes_in=n_genes_in, in_vocab=n_genes_vocab, final=len(genes))
    return adata, tokenized, genes, stages


def cell_averaged_attention(model, tokenized, vocab, n_heads, batch_size, device):
    """Mean over cells of the last layer's rank-normalized attention."""
    all_gene_ids, all_values = tokenized["genes"], tokenized["values"]
    padding_mask = all_gene_ids.eq(vocab[PAD_TOKEN])
    n_cells = all_gene_ids.size(0)
    n_genes = all_gene_ids.size(1) - 1          # drop <cls>

    total = torch.zeros((n_genes, n_genes), dtype=torch.float64, device="cpu")
    seen = 0

    with torch.no_grad(), torch.cuda.amp.autocast(enabled=True):
        for start in tqdm(range(0, n_cells, batch_size), desc="attention", leave=False):
            stop = min(start + batch_size, n_cells)
            ids = all_gene_ids[start:stop].to(device)
            vals = all_values[start:stop].to(device)
            mask = padding_mask[start:stop].to(device)

            embs = model.encoder(ids.long()) + model.value_encoder(vals.float())
            for layer in model.transformer_encoder.layers[:ATTN_LAYER]:
                embs = layer(embs, src_key_padding_mask=mask)

            attn = model.transformer_encoder.layers[ATTN_LAYER].self_attn
            qkv = F.linear(embs, attn.in_proj_weight, attn.in_proj_bias)
            qkv = rearrange(qkv, "b s (three h d) -> b s three h d",
                            three=3, h=attn.num_heads, d=attn.head_dim)
            q = qkv[:, 1:, 0, :, :]             # [b, gene, head, dim]
            k = qkv[:, 1:, 1, :, :]
            scores = q.permute(0, 2, 1, 3) @ k.permute(0, 2, 3, 1)

            b = stop - start
            for transpose in (False, True):     # rank by row, then by column
                if transpose:
                    scores = scores.permute(0, 1, 3, 2)
                flat = scores.reshape(-1, n_genes)
                rank = torch.argsort(torch.argsort(flat, dim=1), dim=1)
                scores = rank.reshape(b, n_heads, n_genes, n_genes) / n_genes
                if transpose:
                    scores = scores.permute(0, 1, 3, 2)

            total += scores.mean(1).sum(0).float().cpu().to(torch.float64)
            seen += b

    return (total / seen).to(torch.float32).numpy(), seen


def cell_averaged_hidden(model, tokenized, vocab, batch_size, device):
    """Mean gene hidden state over cells, plus each cell's <cls> embedding."""
    all_gene_ids, all_values = tokenized["genes"], tokenized["values"]
    padding_mask = all_gene_ids.eq(vocab[PAD_TOKEN])
    n_cells = all_gene_ids.size(0)

    gene_total, cls_rows = None, []
    with torch.no_grad():
        for start in tqdm(range(0, n_cells, batch_size), desc="hidden", leave=False):
            stop = min(start + batch_size, n_cells)
            out = model.encode_batch(
                src=all_gene_ids[start:stop].to(device),
                values=all_values[start:stop].to(device),
                src_key_padding_mask=padding_mask[start:stop].to(device),
                batch_size=stop - start,
                batch_labels=None, output_to_cpu=True, time_step=None,
                return_np=False,
            ).to(torch.float64)
            cls_rows.append(out[:, 0, :].to(torch.float32).numpy())
            chunk = out[:, 1:, :].sum(0)
            gene_total = chunk if gene_total is None else gene_total + chunk

    gene_hidden = (gene_total / n_cells).to(torch.float32).numpy()
    return gene_hidden, np.concatenate(cls_rows, axis=0)


def run(dataset, model, vocab, cfg, args, device):
    adata, tokenized, genes, stages = prepare_inputs(dataset, vocab,
                                                     args.min_gene_counts)
    print(f"  genes {stages['genes_in']} -> {stages['in_vocab']} in vocab "
          f"-> {stages['final']} after count filter; {adata.n_obs} cells",
          flush=True)

    attention, seen = cell_averaged_attention(
        model, tokenized, vocab, cfg["nheads"], args.batch_size, device)
    gene_hidden, cell_emb = cell_averaged_hidden(
        model, tokenized, vocab, args.batch_size, device)

    odir = ROOT / "data" / dataset / SUBSAMPLE
    gene_arr = as_str_array(genes)
    np.savez_compressed(
        odir / "scgpt_attention.npz",
        attention=attention, genes=gene_arr,
        n_cells=seen, layer=ATTN_LAYER, n_heads=cfg["nheads"],
    )
    np.savez_compressed(
        odir / "scgpt_hidden_states.npz",
        gene_hidden_states=gene_hidden, genes=gene_arr,
        cell_embedding=cell_emb, cell_ids=as_str_array(adata.obs_names),
    )
    print(f"  attention {attention.shape}, hidden {gene_hidden.shape}, "
          f"cell emb {cell_emb.shape} -> {odir}", flush=True)


def resolve_subsample(value):
    """`--subsample 4000` and `--subsample subsample_4000` mean the same thing."""
    value = str(value).strip()
    return f"subsample_{value}" if value.isdigit() else value


def main():
    global SUBSAMPLE
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default="", help="comma-separated subset")
    ap.add_argument("--subsample", default=SUBSAMPLE, metavar="DIR_OR_N",
                    help="which cell subsample to run over: a bare cell count "
                         "(250, 4000, ...) or a directory name under "
                         f"data/<dataset>/ (default {SUBSAMPLE!r}). Outputs are "
                         "written back into the same directory, so each size "
                         "keeps its own artifacts")
    ap.add_argument("--batch-size", type=int, default=16)
    ap.add_argument("--min-gene-counts", type=int, default=0,
                    help="drop genes with fewer total counts in the subsample; "
                         "0 (the default) keeps every gene the vocabulary covers")
    args = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    set_seed(42)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device: {device}", flush=True)
    model, vocab, cfg = load_model(device)

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        run(ds, model, vocab, cfg, args, device)
        torch.cuda.empty_cache()


if __name__ == "__main__":
    sys.exit(main())
