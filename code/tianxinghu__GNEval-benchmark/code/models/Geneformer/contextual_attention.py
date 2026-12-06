#!/usr/bin/env python
"""Run Geneformer over each dataset's 1000-cell subsample and save what it attends to."""

import argparse
import math
import pickle
import shutil
import sys
import tempfile
import warnings
from pathlib import Path

import numpy as np
import torch

GENEFORMER_DIR = Path(__file__).resolve().parent
ROOT = GENEFORMER_DIR.parent.parent
sys.path.insert(0, str(GENEFORMER_DIR / "Geneformer"))

import anndata as ad  # noqa: E402
from datasets import load_from_disk  # noqa: E402
from scipy.sparse import issparse  # noqa: E402
from tqdm import tqdm  # noqa: E402
from transformers import BertForMaskedLM  # noqa: E402

from geneformer import (  # noqa: E402
    ENSEMBL_DICTIONARY_FILE,
    TOKEN_DICTIONARY_FILE,
    TranscriptomeTokenizer,
)

warnings.filterwarnings("ignore")

MODEL_DIR = GENEFORMER_DIR / "Geneformer" / "Geneformer-V2-104M"
SUBSAMPLE = "subsample_1000"
SPECIAL_TOKEN_NAMES = ("<pad>", "<cls>", "<eos>", "<mask>")
NEG_INF = torch.finfo(torch.float32).min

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


def load_dictionaries():
    with open(TOKEN_DICTIONARY_FILE, "rb") as fh:
        token_dict = pickle.load(fh)
    with open(ENSEMBL_DICTIONARY_FILE, "rb") as fh:
        ensembl_dict = pickle.load(fh)
    specials = {int(token_dict[t]) for t in SPECIAL_TOKEN_NAMES if t in token_dict}
    token_to_ensembl = {int(v): k for k, v in token_dict.items()}
    return token_dict, ensembl_dict, specials, token_to_ensembl


def tokenize(dataset, ensembl_dict, work_dir, nproc):
    """Write the subsample in the shape the tokenizer wants, then tokenize it."""
    adata = ad.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    n_panel = adata.n_vars

    adata.var["ensembl_id"] = adata.var_names.astype(str).map(ensembl_dict)
    n_mapped = int(adata.var["ensembl_id"].notna().sum())

    if "response_depth_user" in adata.obs:
        adata.obs["n_counts"] = adata.obs["response_depth_user"].to_numpy()
    else:
        counts = adata.X
        adata.obs["n_counts"] = np.asarray(
            counts.sum(axis=1)).ravel() if issparse(counts) else counts.sum(axis=1)

    h5ad_dir = work_dir / "h5ad"
    h5ad_dir.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(h5ad_dir / f"{dataset}.h5ad")

    TranscriptomeTokenizer(custom_attr_name_dict=None, nproc=nproc,
                           model_version="V2").tokenize_data(
        data_directory=h5ad_dir,
        output_directory=work_dir,
        output_prefix=dataset,
        file_format="h5ad",
    )
    tokenized = load_from_disk(str(work_dir / f"{dataset}.dataset"))
    return adata, tokenized, dict(panel=n_panel, mapped=n_mapped)


def gene_axis(tokenized, specials, token_dict, adata):
    """The dataset's full gene panel, in panel order."""
    symbols = adata.var_names.astype(str).tolist()
    ensembl = [e if isinstance(e, str) else "" for e in adata.var["ensembl_id"]]

    index = {}                        # token id -> row on the panel axis
    for i, eid in enumerate(ensembl):
        token = token_dict.get(eid)
        if token is not None:
            index.setdefault(int(token), i)

    seen = set()
    for row in tokenized["input_ids"]:
        seen.update(row)
    seen -= specials
    stray = seen - set(index)
    if stray:
        raise SystemExit(f"{len(stray)} gene tokens map to no panel gene, so the "
                         f"panel axis would silently drop them")

    observed = np.zeros(len(symbols), dtype=bool)
    for token in seen:
        observed[index[token]] = True
    return ensembl, symbols, index, observed


def rank_normalize(scores, n_genes, both_axes):
    """Rank-normalize along rows, and optionally along columns afterwards."""
    axes = (False, True) if both_axes else (False,)
    for transpose in axes:
        if transpose:
            scores = scores.transpose(-1, -2)
        rank = torch.argsort(torch.argsort(scores, dim=-1), dim=-1)
        scores = rank.to(torch.float32) / n_genes
        if transpose:
            scores = scores.transpose(-1, -2)
    return scores


@torch.no_grad()
def run_model(bert, tokenized, index, n_genes_total, specials, pad_id, mode,
              batch_size, device):
    """One forward pass per batch; hidden states and attention come out together."""
    self_attn = bert.encoder.layer[-1].attention.self
    n_heads, head_size = self_attn.num_attention_heads, self_attn.attention_head_size
    hidden_size = bert.config.hidden_size
    rows = tokenized["input_ids"]
    n_cells = len(rows)

    attn_sum = torch.zeros((n_genes_total, n_genes_total), dtype=torch.float32, device=device)
    attn_cnt = torch.zeros((n_genes_total, n_genes_total), dtype=torch.float32, device=device)
    hid_sum = torch.zeros((n_genes_total, hidden_size), dtype=torch.float32, device=device)
    hid_cnt = torch.zeros(n_genes_total, dtype=torch.float32, device=device)
    cls_rows = []
    offaxis_mass, offaxis_n = 0.0, 0

    def split_heads(x):
        b, s, _ = x.shape
        return x.view(b, s, n_heads, head_size).permute(0, 2, 1, 3)

    for start in tqdm(range(0, n_cells, batch_size), desc="cells", leave=False):
        batch = rows[start:start + batch_size]
        width = max(len(r) for r in batch)
        input_ids = torch.full((len(batch), width), pad_id, dtype=torch.long)
        for i, row in enumerate(batch):
            input_ids[i, :len(row)] = torch.tensor(row, dtype=torch.long)
        attention_mask = (input_ids != pad_id).long()
        input_ids, attention_mask = input_ids.to(device), attention_mask.to(device)

        out = bert(input_ids=input_ids, attention_mask=attention_mask,
                   output_hidden_states=True)

        final = out.hidden_states[-1]
        cls_rows.append(final[:, 0, :].float().cpu().numpy())

        penult = out.hidden_states[-2]
        q = split_heads(self_attn.query(penult))
        k = split_heads(self_attn.key(penult))
        batch_scores = ((q @ k.transpose(-1, -2)) / math.sqrt(head_size)).float()
        if mode == "softmax":
            off = (1.0 - attention_mask[:, None, None, :].float()) * NEG_INF
            batch_scores = torch.softmax(batch_scores + off, dim=-1)

        for i, row in enumerate(batch):
            positions = [p for p, t in enumerate(row) if t not in specials]
            gene_idx = torch.tensor([index[row[p]] for p in positions],
                                    dtype=torch.long, device=device)
            pos = torch.tensor(positions, dtype=torch.long, device=device)
            n_genes = len(positions)

            cell = batch_scores[i][:, pos][:, :, pos]        # [head, gene, gene]
            if mode == "softmax":
                offaxis_mass += float((1.0 - cell.sum(-1)).mean())
                offaxis_n += 1
            if mode in ("rank", "rowrank"):
                cell = rank_normalize(cell, n_genes, both_axes=(mode == "rank"))
            cell = cell.mean(0)

            attn_sum.index_put_((gene_idx.view(-1, 1).expand(n_genes, n_genes),
                                 gene_idx.view(1, -1).expand(n_genes, n_genes)),
                                cell, accumulate=True)
            attn_cnt.index_put_((gene_idx.view(-1, 1).expand(n_genes, n_genes),
                                 gene_idx.view(1, -1).expand(n_genes, n_genes)),
                                torch.ones_like(cell), accumulate=True)
            hid_sum.index_add_(0, gene_idx, final[i][pos].float())
            hid_cnt.index_add_(0, gene_idx, torch.ones(n_genes, device=device))

    attention = (attn_sum / attn_cnt.clamp(min=1)).cpu().numpy()
    gene_hidden = (hid_sum / hid_cnt.clamp(min=1).unsqueeze(1)).cpu().numpy()
    offaxis = offaxis_mass / offaxis_n if offaxis_n else float("nan")
    return (attention, attn_cnt.cpu().numpy().astype(np.int32),
            gene_hidden, hid_cnt.cpu().numpy().astype(np.int32),
            np.concatenate(cls_rows, axis=0), n_cells, offaxis)


@torch.no_grad()
def self_check(bert, device):
    """Prove the manual q/k path equals what the model itself reports."""
    self_attn = bert.encoder.layer[-1].attention.self
    n_heads, head_size = self_attn.num_attention_heads, self_attn.attention_head_size
    ids = torch.randint(4, 20000, (2, 64), device=device)
    mask = torch.ones_like(ids)
    mask[1, 40:] = 0                       # one padded row, so the mask matters
    out = bert(input_ids=ids, attention_mask=mask,
               output_hidden_states=True, output_attentions=True)

    def split(x):
        return x.view(x.size(0), x.size(1), n_heads, head_size).permute(0, 2, 1, 3)

    penult = out.hidden_states[-2]
    scores = (split(self_attn.query(penult)) @
              split(self_attn.key(penult)).transpose(-1, -2)) / math.sqrt(head_size)
    off = (1.0 - mask[:, None, None, :].float()) * NEG_INF
    diff = (torch.softmax(scores.float() + off, dim=-1) - out.attentions[-1].float())
    return float(diff.abs().max())


def run(dataset, bert, dicts, args, device):
    token_dict, ensembl_dict, specials, _ = dicts
    work_dir = Path(tempfile.mkdtemp(prefix=f"gf_{dataset}_", dir=args.work_root))
    try:
        adata, tokenized, stages = tokenize(dataset, ensembl_dict, work_dir, args.nproc)
        ensembl, symbols, index, observed = gene_axis(
            tokenized, specials, token_dict, adata)
        lengths = np.array([len(r) for r in tokenized["input_ids"]])
        print(f"  genes {stages['panel']} panel -> {stages['mapped']} with Ensembl id "
              f"-> {int(observed.sum())} observed in tokens (axis stays the full "
              f"{len(symbols)}); {adata.n_obs} cells, token length "
              f"{lengths.min()}-{lengths.max()} (mean {lengths.mean():.1f})", flush=True)

        (attention, pair_cells, gene_hidden, gene_cells, cell_emb, seen,
         offaxis) = run_model(bert, tokenized, index, len(symbols), specials,
                              args.pad_id, args.attention, args.batch_size, device)
    finally:
        shutil.rmtree(work_dir, ignore_errors=True)

    odir = ROOT / "data" / dataset / SUBSAMPLE
    gene_arr, symbol_arr = as_str_array(ensembl), as_str_array(symbols)
    np.savez_compressed(
        odir / "geneformer_attention.npz",
        attention=attention, pair_cells=pair_cells,
        genes=gene_arr, gene_symbols=symbol_arr, observed=observed,
        n_cells=seen, layer=bert.config.num_hidden_layers - 1,
        n_heads=bert.config.num_attention_heads,
        normalization=args.attention, panel_genes=stages["panel"],
        offaxis_mass=offaxis,
    )
    np.savez_compressed(
        odir / "geneformer_hidden_states.npz",
        gene_hidden_states=gene_hidden, gene_cells=gene_cells,
        genes=gene_arr, gene_symbols=symbol_arr, observed=observed,
        cell_embedding=cell_emb, cell_ids=as_str_array(adata.obs_names),
    )
    sub = pair_cells[np.ix_(observed, observed)]
    covered = float((sub > 0).mean())
    leak = "" if np.isnan(offaxis) else f", {offaxis:.1%} of row mass on <cls>/<eos>"
    print(f"  attention {attention.shape} ({covered:.1%} of pairs among the "
          f"{int(observed.sum())} observed genes co-detected, median "
          f"{int(np.median(sub[sub > 0]))} cells/pair{leak}), "
          f"hidden {gene_hidden.shape}, cell emb {cell_emb.shape} -> {odir}",
          flush=True)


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
    ap.add_argument("--nproc", type=int, default=8, help="tokenizer workers")
    ap.add_argument("--attention", choices=("softmax", "rank", "rowrank", "raw"),
                    default="softmax",
                    help="cross-cell normalization of the last layer's scores; "
                         "see the module docstring")
    ap.add_argument("--work-root", default=None,
                    help="where the temporary tokenized datasets go (default: $TMPDIR)")
    args = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device: {device}, attention: {args.attention}", flush=True)

    model = BertForMaskedLM.from_pretrained(str(MODEL_DIR), attn_implementation="eager")
    bert = model.bert.eval().to(device)
    args.pad_id = model.config.pad_token_id
    dicts = load_dictionaries()

    diff = self_check(bert, device)
    print(f"self-check: manual softmax(QK^T/sqrt(d)+mask) vs model attentions[-1], "
          f"max abs diff {diff:.2e}", flush=True)
    if diff > 1e-5:
        raise SystemExit(f"self-check failed: {diff:.2e} -- the manual attention path "
                         f"no longer matches the model")

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        run(ds, bert, dicts, args, device)
        torch.cuda.empty_cache()


if __name__ == "__main__":
    sys.exit(main())
