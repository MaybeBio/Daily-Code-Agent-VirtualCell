#!/usr/bin/env python
"""Run scFoundation over each dataset's 1000-cell subsample and save what it attends to."""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import torch

SCF_DIR = Path(__file__).resolve().parent
ROOT = SCF_DIR.parent.parent
sys.path.insert(0, str(SCF_DIR / "scFoundation" / "model"))

import anndata as ad  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.sparse import issparse  # noqa: E402
from tqdm import tqdm  # noqa: E402

from load import getEncoerDecoderData, load_model_frommmf  # noqa: E402

warnings.filterwarnings("ignore")

CKPT_PATH = SCF_DIR / "scFoundation" / "model" / "models" / "models.ckpt"
GENE_LIST_TSV = SCF_DIR / "scFoundation" / "OS_scRNA_gene_index.19264.tsv"
SUBSAMPLE = "subsample_1000"
N_LIST = 19264                       # scFoundation's fixed gene axis
TGTHIGHRES = 4.0                     # the notebooks' tgthighres="t4"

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


def load_inputs(dataset, list_pos):
    """The subsample laid out on scFoundation's 19,266-token axis."""
    adata = ad.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    counts = adata.X.toarray() if issparse(adata.X) else np.asarray(adata.X)
    counts = counts.astype(np.float64)

    if "response_depth_user" in adata.obs:
        total = adata.obs["response_depth_user"].to_numpy(dtype=np.float64)
    else:
        total = counts.sum(axis=1)

    symbols = adata.var_names.astype(str).tolist()
    panel_to_list = np.array([list_pos.get(g, -1) for g in symbols], dtype=np.int64)
    in_vocab = panel_to_list >= 0

    normed = np.log1p(counts / total[:, None] * 1e4).astype(np.float32)

    full = np.zeros((adata.n_obs, N_LIST + 2), dtype=np.float32)
    full[:, panel_to_list[in_vocab]] = normed[:, in_vocab]
    full[:, N_LIST] = TGTHIGHRES
    full[:, N_LIST + 1] = np.log10(total).astype(np.float32)

    # gene id on the 19,264 axis -> row on the panel axis
    list_to_panel = {int(p): i for i, p in enumerate(panel_to_list) if p >= 0}
    return adata, torch.from_numpy(full), list_to_panel, in_vocab


@torch.no_grad()
def run_attention(model, full, list_to_panel, n_panel, config, batch_size, device):
    """Per-pair mean of the last encoder layer's attention over co-expressing cells."""
    n_cells = full.shape[0]
    attn_sum = torch.zeros((n_panel, n_panel), dtype=torch.float32, device=device)
    attn_cnt = torch.zeros((n_panel, n_panel), dtype=torch.float32, device=device)
    offaxis_mass, offaxis_n = 0.0, 0

    for start in tqdm(range(0, n_cells, batch_size), desc="attention", leave=False):
        batch = full[start:start + batch_size].to(device)
        (encoder_data, encoder_position_gene_ids, encoder_data_padding,
         *_rest) = getEncoerDecoderData(batch, batch, config)

        x = model.token_emb(encoder_data.unsqueeze(2), output_weight=0)
        x = x + model.pos_emb(encoder_position_gene_ids)
        layers = model.encoder.transformer_encoder
        for layer in layers[:-1]:
            x = layer(x, src_key_padding_mask=encoder_data_padding)
        _, weights = layers[-1].self_attn(
            x, x, x, key_padding_mask=encoder_data_padding,
            need_weights=True, average_attn_weights=False)
        weights = weights.float()                # [batch, head, seq, seq]

        for i in range(batch.shape[0]):
            ids = encoder_position_gene_ids[i]
            keep = (~encoder_data_padding[i]) & (ids < N_LIST)  # drop pad and T/S
            positions = torch.nonzero(keep, as_tuple=True)[0]
            gene_idx = torch.tensor(
                [list_to_panel[int(g)] for g in ids[positions].tolist()],
                dtype=torch.long, device=device)
            n_genes = len(positions)

            cell = weights[i][:, positions][:, :, positions]  # [head, gene, gene]
            offaxis_mass += float((1.0 - cell.sum(-1)).mean())
            offaxis_n += 1
            cell = cell.mean(0)

            attn_sum.index_put_((gene_idx.view(-1, 1).expand(n_genes, n_genes),
                                 gene_idx.view(1, -1).expand(n_genes, n_genes)),
                                cell, accumulate=True)
            attn_cnt.index_put_((gene_idx.view(-1, 1).expand(n_genes, n_genes),
                                 gene_idx.view(1, -1).expand(n_genes, n_genes)),
                                torch.ones_like(cell), accumulate=True)

    attention = (attn_sum / attn_cnt.clamp(min=1)).cpu().numpy()
    offaxis = offaxis_mass / offaxis_n if offaxis_n else float("nan")
    return attention, attn_cnt.cpu().numpy().astype(np.int32), offaxis


@torch.no_grad()
def run_hidden(model, full, list_to_panel, n_panel, config, batch_size, device):
    """Mean decoder output per panel gene -- contextual_emb.ipynb's quantity."""
    n_cells = full.shape[0]
    pairs = sorted(list_to_panel.items(), key=lambda kv: kv[1])
    list_cols = torch.tensor([k for k, _ in pairs], dtype=torch.long, device=device)
    panel_rows = torch.tensor([v for _, v in pairs], dtype=torch.long, device=device)

    hid_sum = torch.zeros((n_panel, 512), dtype=torch.float32, device=device)
    for start in tqdm(range(0, n_cells, batch_size), desc="hidden", leave=False):
        batch = full[start:start + batch_size].to(device)
        (encoder_data, encoder_position_gene_ids, encoder_data_padding,
         encoder_labels, decoder_data, decoder_data_padding, _new_raw,
         _mask_labels, decoder_position_gene_ids) = getEncoerDecoderData(
            batch, batch, config)
        out = model.forward(
            x=encoder_data, padding_label=encoder_data_padding,
            encoder_position_gene_ids=encoder_position_gene_ids,
            encoder_labels=encoder_labels,
            decoder_data=decoder_data,
            mask_gene_name=False, mask_labels=None,
            decoder_position_gene_ids=decoder_position_gene_ids,
            decoder_data_padding_labels=decoder_data_padding,
        )
        hid_sum.index_add_(0, panel_rows, out[:, list_cols, :].sum(0).float())

    return (hid_sum / n_cells).cpu().numpy()


def run(dataset, model, list_pos, config, args, device):
    adata, full, list_to_panel, in_vocab = load_inputs(dataset, list_pos)
    symbols = adata.var_names.astype(str).tolist()
    n_panel = len(symbols)
    expressed = full[:, :N_LIST].numpy() > 0

    seq_lens = expressed.sum(axis=1) + 2
    print(f"  genes {n_panel} panel -> {int(in_vocab.sum())} in the 19,264-symbol "
          f"table (axis stays the full {n_panel}); {adata.n_obs} cells, encoder "
          f"length {seq_lens.min()}-{seq_lens.max()} (mean {seq_lens.mean():.1f})",
          flush=True)

    attention, pair_cells, offaxis = run_attention(
        model, full, list_to_panel, n_panel, config, args.batch_size, device)
    gene_hidden = run_hidden(model, full, list_to_panel, n_panel, config,
                             args.emb_batch_size, device)

    # detection on the panel axis: cells where the gene entered the encoder
    gene_cells = np.zeros(n_panel, dtype=np.int32)
    for list_id, panel_i in list_to_panel.items():
        gene_cells[panel_i] = int(expressed[:, list_id].sum())
    observed_attn = gene_cells > 0

    odir = ROOT / "data" / dataset / SUBSAMPLE
    symbol_arr = as_str_array(symbols)
    np.savez_compressed(
        odir / "scfoundation_attention.npz",
        attention=attention, pair_cells=pair_cells,
        genes=symbol_arr, gene_symbols=symbol_arr, observed=observed_attn,
        in_vocab=in_vocab, n_cells=adata.n_obs,
        layer=len(model.encoder.transformer_encoder) - 1,
        n_heads=model.encoder.transformer_encoder[-1].self_attn.num_heads,
        normalization="softmax", panel_genes=n_panel,
        offaxis_mass=offaxis,
    )
    np.savez_compressed(
        odir / "scfoundation_hidden_states.npz",
        gene_hidden_states=gene_hidden, gene_cells=gene_cells,
        genes=symbol_arr, gene_symbols=symbol_arr, observed=in_vocab,
        cell_ids=as_str_array(adata.obs_names),
    )

    sub = pair_cells[np.ix_(observed_attn, observed_attn)]
    covered = float((sub > 0).mean())
    leak = "" if np.isnan(offaxis) else f", {offaxis:.1%} of row mass on T/S tokens"
    print(f"  attention {attention.shape} ({covered:.1%} of pairs among the "
          f"{int(observed_attn.sum())} observed genes co-expressed, median "
          f"{int(np.median(sub[sub > 0]))} cells/pair{leak}), "
          f"hidden {gene_hidden.shape} -> {odir}", flush=True)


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
    ap.add_argument("--batch-size", type=int, default=16,
                    help="cells per encoder forward (attention pass)")
    ap.add_argument("--emb-batch-size", type=int, default=4,
                    help="cells per full encoder+decoder forward (hidden pass); "
                         "the decoder runs the full 19,266-token sequence, so "
                         "this is the memory-heavy one")
    args = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device: {device}", flush=True)

    model, config = load_model_frommmf(str(CKPT_PATH), "gene")
    model = model.eval().to(device)
    model.to_final = None            # decoder returns 512-d states, not scalars

    gene_list_df = pd.read_csv(GENE_LIST_TSV, sep="\t")
    names = gene_list_df["gene_name"].astype(str).tolist()
    assert len(names) == N_LIST
    list_pos = {g: i for i, g in enumerate(names)}

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        run(ds, model, list_pos, config, args, device)
        torch.cuda.empty_cache()


if __name__ == "__main__":
    sys.exit(main())
