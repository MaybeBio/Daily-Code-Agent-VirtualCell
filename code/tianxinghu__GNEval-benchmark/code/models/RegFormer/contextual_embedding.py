#!/usr/bin/env python
"""Run RegFormer over each dataset's 1000-cell subsample and save what it encodes."""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import torch

RF_DIR = Path(__file__).resolve().parent
ROOT = RF_DIR.parent.parent
sys.path.insert(0, str(RF_DIR))

import anndata as ad  # noqa: E402
from torch.utils.data import DataLoader  # noqa: E402
from tqdm import tqdm  # noqa: E402

import regformer as scmb  # noqa: E402
from regformer.data.dataset import SeqDataset, infer_dataset  # noqa: E402
from regformer.data.gene_tokenizer import GeneVocab  # noqa: E402
from regformer.model.mambaLM import MambaModel  # noqa: E402
from regformer.utils.utils import (  # noqa: E402
    load_config, load_ckpt, model_config, seed_all,
)

warnings.filterwarnings("ignore")

CONFIG = RF_DIR / "extract_gene_embedding.toml"
SUBSAMPLE = "subsample_1000"
PAD_TOKEN, MASK_TOKEN, UNK_TOKEN = "<pad>", "<mask>", "<unk>"
CT_COLUMN = "regformer_celltype"     # infer_dataset insists on a categorical obs
                                     # column; the label is only ever bincounted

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


def absolutize(args):
    """Resolve the toml's paths relative to the RegFormer checkout."""
    for key in ("load_model", "vocab_file", "graph_path"):
        value = getattr(args, key, None)
        if value and not Path(value).is_absolute():
            args[key] = str((RF_DIR / value).resolve())
    return args


def token_values(args):
    """The mask/pad values and bin count for the configured embedding style."""
    if args.input_emb_style == "category":
        return args.n_bins + 1, args.n_bins, args.n_bins + 2
    return -1, -2, args.n_bins


def load_model(args, device):
    """Vocabulary + checkpoint, exactly as GrnTaskMamba.load_data_and_model does."""
    model_configs, vocab_file, model_file = model_config(args)
    vocab = GeneVocab.from_file(vocab_file)
    unk_token = UNK_TOKEN if args.append_cls else "<cls>"
    for token in (PAD_TOKEN, MASK_TOKEN, unk_token):
        if token not in vocab:
            vocab.append_token(token)
    vocab.set_default_index(vocab[PAD_TOKEN])

    _, _, n_input_bins = token_values(args)
    model = MambaModel(
        ntoken=len(vocab),
        d_model=model_configs["embsize"],
        nlayers=model_configs["nlayers"],
        device=device,
        vocab=vocab,
        dropout=args.dropout,
        pad_token=PAD_TOKEN,
        pad_value=token_values(args)[1],
        do_mvc=args.MVC,
        do_dab=False,
        domain_spec_batchnorm=False,
        n_input_bins=n_input_bins,
        input_emb_style=args.input_emb_style,
        cell_emb_style=args.cell_emb_style,
        pre_norm=args.pre_norm,
        do_pretrain=True,
        topo_graph=args.graph_sort,
        if_bimamba=args.bimamba_type != "none",
        bimamba_type=args.bimamba_type,
        token_emb_freeze=getattr(args, "token_emb_freeze", False),
        only_value_emb=getattr(args, "only_value_emb", False),
        bin_cls=getattr(args, "bin_cls", False),
        bin_nums=args.n_bins,
        use_transformer=getattr(args, "use_transformer", False),
    )
    if args.load_model is not None:
        model = load_ckpt(model, model_file, args, scmb.logger)
    return model.eval().to(device), vocab


@torch.no_grad()
def encode(model, loader, vocab, dim, device):
    """Per-gene sum/count of encoder outputs, plus one embedding per cell."""
    gene_sum = torch.zeros(len(vocab), dim, dtype=torch.float32, device=device)
    gene_cells = torch.zeros(len(vocab), dtype=torch.float32, device=device)
    cell_rows, lengths = [], []
    pad_id = vocab[PAD_TOKEN]

    with torch.cuda.amp.autocast(enabled=(device.type == "cuda")):
        for batch in tqdm(loader, desc="cells", leave=False):
            input_ids = batch["gene_ids"].to(device)
            values = batch["values"].to(device)
            pad_mask = input_ids.eq(pad_id)
            sorted_layer_idx = batch.get("sorted_layer_idx")
            if sorted_layer_idx is not None:
                sorted_layer_idx = sorted_layer_idx.to(device)

            out = model._encode(
                src=input_ids, values=values, batch_labels=None,
                src_key_padding_mask=pad_mask, sorted_layer_idx=sorted_layer_idx,
            )                                            # [B, L, Z]
            cell = model._get_cell_emb_from_layer(
                out, values, src_key_padding_mask=pad_mask)
            cell_rows.append(cell.float().cpu().numpy())

            keep = ~pad_mask
            ids = input_ids[keep]
            gene_sum.index_add_(0, ids, out.float()[keep])
            gene_cells.index_add_(0, ids, torch.ones(len(ids), device=device))
            lengths.append(keep.sum(1).cpu().numpy())

    return (gene_sum.cpu().numpy(), gene_cells.cpu().numpy(),
            np.concatenate(cell_rows), np.concatenate(lengths))


def run(dataset, model, vocab, args, device):
    adata = ad.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    panel = adata.var_names.astype(str).tolist()
    n_panel, n_cells = len(panel), adata.n_obs

    work = adata.copy()                  # infer_dataset filters genes in place
    work.obs[CT_COLUMN] = 0
    seed_all(args.seed)
    mask_value, pad_value, _ = token_values(args)
    data_pt = infer_dataset(
        adata=work, args=args, logger=scmb.logger, vocab=vocab, is_master=True,
        mask_value=mask_value, pad_value=pad_value, pad_token=PAD_TOKEN,
    )
    assert data_pt["gene_ids"].shape[0] == n_cells, "cells were dropped upstream"
    loader = DataLoader(SeqDataset(data_pt), batch_size=args.batch_size,
                        shuffle=False)

    dim = args.layer_size
    gene_sum, gene_count, cell_emb, lengths = encode(
        model, loader, vocab, dim, device)

    in_vocab = np.array([g in vocab for g in panel])
    token_ids = np.array([vocab[g] if g in vocab else -1 for g in panel])
    hidden = np.zeros((n_panel, dim), dtype=np.float32)
    cells_per_gene = np.zeros(n_panel, dtype=np.int32)
    rows = token_ids[in_vocab]
    counts = gene_count[rows]
    hidden[in_vocab] = gene_sum[rows] / np.maximum(counts, 1.0)[:, None]
    cells_per_gene[in_vocab] = counts.astype(np.int32)
    observed = cells_per_gene > 0

    odir = ROOT / "data" / dataset / SUBSAMPLE
    panel_arr = as_str_array(panel)
    np.savez_compressed(
        odir / "regformer_hidden_states.npz",
        gene_hidden_states=hidden, gene_cells=cells_per_gene,
        genes=panel_arr, gene_symbols=panel_arr, observed=observed,
        in_vocab=in_vocab, n_cells=n_cells,
        cell_embedding=cell_emb, cell_ids=as_str_array(adata.obs_names),
    )

    print(f"  genes {n_panel} panel -> {int(in_vocab.sum())} in the vocabulary "
          f"-> {int(observed.sum())} observed; {n_cells} cells, sequence length "
          f"{lengths.min()}-{lengths.max()} (mean {lengths.mean():.1f}), median "
          f"{int(np.median(cells_per_gene[observed]))} cells/gene", flush=True)
    print(f"  hidden {hidden.shape}, cell emb {cell_emb.shape} -> {odir}",
          flush=True)


def resolve_subsample(value):
    """`--subsample 4000` and `--subsample subsample_4000` mean the same thing."""
    value = str(value).strip()
    return f"subsample_{value}" if value.isdigit() else value


def main():
    global SUBSAMPLE
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--datasets", default="", help="comma-separated subset")
    ap.add_argument("--subsample", default=SUBSAMPLE, metavar="DIR_OR_N",
                    help="which cell subsample to run over: a bare cell count "
                         "(250, 4000, ...) or a directory name under "
                         f"data/<dataset>/ (default {SUBSAMPLE!r}). Outputs are "
                         "written back into the same directory, so each size "
                         "keeps its own artifacts")
    ap.add_argument("--config", default=str(CONFIG),
                    help="toml supplying the model + preprocessing settings")
    ap.add_argument("--batch-size", type=int, default=0,
                    help="override the config's batch_size")
    ap.add_argument("--include-zero-gene", action="store_true",
                    help="tokenize the whole filtered panel in every cell "
                         "instead of only the genes that cell expresses")
    args_cli = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args_cli.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    if device.type != "cuda":
        sys.exit("RegFormer needs a GPU: mamba_ssm's selective scan is CUDA-only.")
    print(f"device: {device}", flush=True)

    args = absolutize(load_config(args_cli.config))
    args.device = str(device)
    args.cell_type_column = CT_COLUMN
    args.batch_column = ""
    if args_cli.batch_size:
        args.batch_size = args_cli.batch_size
    if args_cli.include_zero_gene:
        args.include_zero_gene = True

    model, vocab = load_model(args, device)

    datasets = [d.strip() for d in args_cli.datasets.split(",") if d.strip()] \
        or DATASETS
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        run(ds, model, vocab, args, device)
        torch.cuda.empty_cache()


if __name__ == "__main__":
    sys.exit(main())
