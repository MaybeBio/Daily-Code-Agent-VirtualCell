#!/usr/bin/env python
"""Run GeneCompass over each dataset's 1000-cell subsample and save what it attends to."""

import argparse
import pickle
import sys
import warnings
from pathlib import Path

import numpy as np
import torch

GC_DIR = Path(__file__).resolve().parent
ROOT = GC_DIR.parent.parent
sys.path.insert(0, str(GC_DIR / "GeneCompass"))

import anndata as ad  # noqa: E402
from scipy import sparse  # noqa: E402
from tqdm import tqdm  # noqa: E402

from genecompass import BertForMaskedLM  # noqa: E402
from genecompass.utils import load_prior_embedding  # noqa: E402

warnings.filterwarnings("ignore")

CHECKPOINT = GC_DIR / "GeneCompass" / "pretrained_models" / "GeneCompass_Base"
TOKEN_PATH = GC_DIR / "GeneCompass" / "scdata" / "dict" / "human_mouse_tokens.pickle"
MEDIAN_PATH = (GC_DIR / "GeneCompass" / "scdata" / "dict"
               / "human_gene_median_after_filter.pickle")
ID2NAME_PATH = (GC_DIR / "GeneCompass" / "downstream_tasks" / "grn_inference"
                / "GRN_INFERENCE" / "Gene_id_name_dict.pickle")
SUBSAMPLE = "subsample_1000"
MAX_LEN = 2048                       # position-embedding budget; never binds
HUMAN = 0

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
    with open(TOKEN_PATH, "rb") as fh:
        token_dict = pickle.load(fh)
    with open(MEDIAN_PATH, "rb") as fh:
        gene_median = pickle.load(fh)
    with open(ID2NAME_PATH, "rb") as fh:
        id2name = pickle.load(fh)
    symbol_token = {id2name[g]: t for g, t in token_dict.items() if g in id2name}
    symbol_median = {id2name[g]: m for g, m in gene_median.items() if g in id2name}
    return symbol_token, symbol_median


def load_model(device):
    out = load_prior_embedding()
    knowledges = {
        "promoter": out[0], "co_exp": out[1], "gene_family": out[2],
        "peca_grn": out[3], "homologous_gene_human2mouse": out[4],
    }
    model = BertForMaskedLM.from_pretrained(
        str(CHECKPOINT), knowledges=knowledges, ignore_mismatched_sizes=True)
    return model.eval().to(device)


def tokenize(dataset, symbol_token, symbol_median):
    """Per-cell token/value sequences: nonzero genes by descending expression."""
    adata = ad.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    symbols = adata.var_names.astype(str).tolist()
    in_vocab = np.array([g in symbol_token for g in symbols])

    X = adata.X.toarray() if sparse.issparse(adata.X) else np.asarray(adata.X)
    X = X.astype(np.float32)
    medians = np.array([symbol_median.get(g, 1.0) for g in symbols],
                       dtype=np.float32)
    X = np.log2(1.0 + X / medians[None, :])
    X[:, ~in_vocab] = 0.0            # out-of-dictionary genes never tokenize

    tokens = np.full(len(symbols), -1, dtype=np.int64)
    tokens[in_vocab] = [symbol_token[g] for g, v in zip(symbols, in_vocab) if v]

    cells = []
    for i in range(adata.n_obs):
        gene_idx = np.flatnonzero(X[i])
        expr = X[i, gene_idx]
        order = np.argsort(-expr)
        gene_idx, expr = gene_idx[order][:MAX_LEN], expr[order][:MAX_LEN]
        cells.append((gene_idx, tokens[gene_idx], expr))
    return adata, cells, in_vocab


@torch.no_grad()
def run_model(model, cells, n_panel, device):
    """One forward pass per cell, accumulating pair-aggregated attention and hidden-state sums."""
    use_cls = model.bert.use_cls_token
    attn_sum = torch.zeros((n_panel, n_panel), dtype=torch.float32, device=device)
    attn_cnt = torch.zeros((n_panel, n_panel), dtype=torch.float32, device=device)
    hid_sum = torch.zeros((n_panel, model.config.hidden_size),
                          dtype=torch.float32, device=device)
    hid_cnt = torch.zeros(n_panel, dtype=torch.float32, device=device)
    cls_rows = []
    offaxis_mass, offaxis_n = 0.0, 0

    for gene_idx, token_ids, expr in tqdm(cells, desc="cells", leave=False):
        input_ids = torch.tensor(token_ids, device=device).unsqueeze(0)
        values = torch.tensor(expr, device=device).unsqueeze(0)
        species = torch.tensor([[HUMAN]], device=device)

        out = model.bert(input_ids=input_ids, values=values, species=species,
                         output_attentions=True, return_dict=True)

        emb = out.last_hidden_state[0].float()          # [seq(+cls), 768]
        attn = out.attentions[-1][0].float()            # [head, seq, seq]
        if use_cls:
            cls_rows.append(emb[0].cpu().numpy())
            emb = emb[1:]
            attn = attn[:, 1:, 1:]

        offaxis_mass += float((1.0 - attn.sum(-1)).mean())
        offaxis_n += 1
        cell = attn.mean(0)                             # [gene, gene]

        idx = torch.tensor(gene_idx, dtype=torch.long, device=device)
        n_genes = len(gene_idx)
        attn_sum.index_put_((idx.view(-1, 1).expand(n_genes, n_genes),
                             idx.view(1, -1).expand(n_genes, n_genes)),
                            cell, accumulate=True)
        attn_cnt.index_put_((idx.view(-1, 1).expand(n_genes, n_genes),
                             idx.view(1, -1).expand(n_genes, n_genes)),
                            torch.ones_like(cell), accumulate=True)
        hid_sum.index_add_(0, idx, emb.to(device))
        hid_cnt.index_add_(0, idx, torch.ones(n_genes, device=device))

    attention = (attn_sum / attn_cnt.clamp(min=1)).cpu().numpy()
    gene_hidden = (hid_sum / hid_cnt.clamp(min=1).unsqueeze(1)).cpu().numpy()
    cell_emb = (np.stack(cls_rows) if cls_rows
                else np.zeros((0, model.config.hidden_size), dtype=np.float32))
    offaxis = offaxis_mass / offaxis_n if offaxis_n else float("nan")
    return (attention, attn_cnt.cpu().numpy().astype(np.int32),
            gene_hidden, hid_cnt.cpu().numpy().astype(np.int32),
            cell_emb, offaxis)


def run(dataset, model, symbol_token, symbol_median, device):
    adata, cells, in_vocab = tokenize(dataset, symbol_token, symbol_median)
    symbols = adata.var_names.astype(str).tolist()
    n_panel = len(symbols)
    lengths = np.array([len(c[0]) for c in cells])
    print(f"  genes {n_panel} panel -> {int(in_vocab.sum())} in the token "
          f"dictionary (axis stays the full {n_panel}); {adata.n_obs} cells, "
          f"sequence length {lengths.min()}-{lengths.max()} "
          f"(mean {lengths.mean():.1f})", flush=True)

    (attention, pair_cells, gene_hidden, gene_cells, cell_emb,
     offaxis) = run_model(model, cells, n_panel, device)
    observed = gene_cells > 0

    odir = ROOT / "data" / dataset / SUBSAMPLE
    symbol_arr = as_str_array(symbols)
    np.savez_compressed(
        odir / "genecompass_attention.npz",
        attention=attention, pair_cells=pair_cells,
        genes=symbol_arr, gene_symbols=symbol_arr, observed=observed,
        in_vocab=in_vocab, n_cells=adata.n_obs,
        layer=model.config.num_hidden_layers - 1,
        n_heads=model.config.num_attention_heads,
        normalization="softmax", panel_genes=n_panel,
        offaxis_mass=offaxis,
    )
    np.savez_compressed(
        odir / "genecompass_hidden_states.npz",
        gene_hidden_states=gene_hidden, gene_cells=gene_cells,
        genes=symbol_arr, gene_symbols=symbol_arr, observed=observed,
        cell_embedding=cell_emb, cell_ids=as_str_array(adata.obs_names),
    )

    sub = pair_cells[np.ix_(observed, observed)]
    covered = float((sub > 0).mean())
    leak = "" if np.isnan(offaxis) else f", {offaxis:.1%} of row mass on CLS"
    print(f"  attention {attention.shape} ({covered:.1%} of pairs among the "
          f"{int(observed.sum())} observed genes co-expressed, median "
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
    args = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")
    print(f"device: {device}", flush=True)

    symbol_token, symbol_median = load_dictionaries()
    model = load_model(device)

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        run(ds, model, symbol_token, symbol_median, device)
        torch.cuda.empty_cache()


if __name__ == "__main__":
    sys.exit(main())
