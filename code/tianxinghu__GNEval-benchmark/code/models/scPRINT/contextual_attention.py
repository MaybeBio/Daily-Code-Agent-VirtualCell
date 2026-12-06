#!/usr/bin/env python
"""Run scPRINT over each dataset's subsample and save contextual embeddings and attention."""

import argparse
import os
import pickle
import sys

os.environ.setdefault("LAMIN_SETTINGS_DIR", "/panfs/compbio/users/thu66/lamin")

from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scanpy as sc
import torch
from torch.utils.data import DataLoader

ROOT = Path(__file__).resolve().parent.parent.parent
CKPT = Path(__file__).resolve().parent / "medium-v1.5.ckpt"
SUBSAMPLE = "subsample_1000"
MAPPING = ROOT / "models/Geneformer/Geneformer/geneformer/ensembl_mapping_dict_gc104M.pkl"
HUMAN, MOUSE = "NCBITaxon:9606", "NCBITaxon:10090"

DATASETS = [
    "Schmidt2022_CRISPRa_Perturbseq", "norman", "adamson",
    "replogle_k562_essential", "SARS-CoV-2", "MOLM-13",
    "replogle_rpe1_essential", "endothelial", "TianKampmann2019_iPSC",
    "TianKampmann2019_day7neuron", "Li2025_neuron_iAssembloid", "GWCD4i",
    "Drager2021_neuron", "Leng2021_neuron", "Tian2020", "Tian2020_CRISPRa",
    "WholeBrain_ExcitatoryNeuron",
]


def patch_scdataloader(genedf):
    """Point GNInfer's internally built dataset and collator at our gene axis and depth."""
    import scdataloader.collator as _collator
    import scprint.tasks.grn as _grn
    from scdataloader import Collator as _Collator
    from scdataloader.data import SimpleAnnDataset as _SimpleAnnDataset

    _collator.load_genes = lambda organisms: genedf

    class DepthDataset(_SimpleAnnDataset):
        def __init__(self, adata, obs_to_output=[], **kw):
            super().__init__(adata, obs_to_output=list(obs_to_output) + ["depth"], **kw)

    class DepthCollator(_Collator):
        def __call__(self, batch):
            out = super().__call__(batch)
            assert len(out["x"]) == len(batch), "the collator dropped cells"
            out["depth"] = torch.tensor(
                [b["depth"] for b in batch], dtype=out["depth"].dtype
            )
            return out

    _grn.SimpleAnnDataset = DepthDataset
    _grn.Collator = DepthCollator
    return DepthDataset, DepthCollator


def prepare(dataset, model, sym2ens):
    """Panel -> ENSG selection, and the adata expanded onto the model's human axis."""
    adata = sc.read_h5ad(ROOT / "data" / dataset / SUBSAMPLE / "expression.h5ad")
    panel = adata.var_names.astype(str).tolist()

    vocab = set(model.genes)
    ens2sym = {}
    for symbol in panel:
        ens = sym2ens.get(symbol)
        if ens in vocab and ens not in ens2sym:   # the dict is many-to-one in places
            ens2sym[ens] = symbol
    sel_ens = sorted(ens2sym)                     # ascending ENSG == collator order
    sel_sym = [ens2sym[e] for e in sel_ens]
    if not sel_ens:
        raise ValueError(f"{dataset}: no panel gene maps into the vocabulary")

    is_human = np.array([g.startswith("ENSG") for g in model.genes])
    assert is_human[: is_human.sum()].all(), "human genes are not a leading block"
    genedf = pd.DataFrame(
        {"organism": np.where(is_human, HUMAN, MOUSE)}, index=list(model.genes)
    )
    human = genedf.index[genedf.organism == HUMAN]

    col_of = pd.Index(human).get_indexer(sel_ens)
    assert (col_of >= 0).all(), "some selected ENSG missing from the human vocabulary"
    src = pd.Index(panel).get_indexer(sel_sym)
    X = adata.X.toarray() if hasattr(adata.X, "toarray") else np.asarray(adata.X)
    full = np.zeros((adata.n_obs, len(human)), dtype=np.float32)
    full[:, col_of] = X[:, src]

    work = ad.AnnData(full, var=pd.DataFrame(index=human))
    work.obs_names = adata.obs_names
    work.obs["organism_ontology_term_id"] = HUMAN
    work.obs["depth"] = adata.obs["response_depth_user"].to_numpy(dtype=np.float32)
    return adata, panel, sel_ens, sel_sym, src, X, work, genedf


def embeddings(model, work, sel_ens, collator_cls, genedf, device, batch_size):
    """Contextual gene embeddings, summed over the cells that express each gene."""
    from scdataloader.data import SimpleAnnDataset

    dataset = SimpleAnnDataset(
        work, obs_to_output=["organism_ontology_term_id", "depth"]
    )
    collator = collator_cls(
        organisms=model.organisms, valid_genes=model.genes,
        max_len=0, how="some", genelist=sel_ens, genedf=genedf,
    )
    # _setup only sets organism_ids on the load_genes() path
    collator.organism_ids = set(model.organisms)
    loader = DataLoader(dataset, collate_fn=collator, batch_size=batch_size,
                        num_workers=0, shuffle=False)

    model.eval()
    model.to(device)
    model.pred_log_adata = False

    n_genes, dim = len(sel_ens), model.d_model
    gene_sum = torch.zeros(n_genes, dim, dtype=torch.float32, device=device)
    gene_cells = torch.zeros(n_genes, dtype=torch.float32, device=device)
    cell_rows = []
    axis = None

    with torch.no_grad(), torch.autocast(
        device_type=device, dtype=torch.float16, enabled=device == "cuda"
    ):
        for batch in loader:
            gene_pos = batch["genes"].to(device)
            expression = batch["x"].to(device)
            depth = batch["depth"].to(device)

            got = [model.genes[i] for i in gene_pos[0].tolist()]
            if axis is None:
                axis = got
                assert axis == sel_ens, "collator order is not the sorted genelist"
            assert got == axis, "the gene axis moved between batches"

            out = model(gene_pos=gene_pos, expression=expression,
                        req_depth=depth, get_gene_emb=True)
            emb = out["gene_embedding"].float()
            expressed = (expression > 0).float()
            gene_sum += (emb * expressed.unsqueeze(-1)).sum(0)
            gene_cells += expressed.sum(0)
            cell_rows.append(out["cell_emb"].float().cpu().numpy())
            del out, emb
            if device == "cuda":
                torch.cuda.empty_cache()

    hidden = (gene_sum / gene_cells.clamp(min=1).unsqueeze(-1)).cpu().numpy()
    return (hidden, gene_cells.cpu().numpy().astype(np.int32),
            np.concatenate(cell_rows))


def attention(model, work, sel_ens, device, batch_size):
    """Official GNInfer shared-QK attention over the same gene selection."""
    from scprint.tasks.grn import GNInfer

    inferer = GNInfer(
        layer=[model.nlayers - 1], batch_size=batch_size, num_workers=0,
        how="given", genes=sel_ens, num_genes=len(sel_ens),
        preprocess="softmax", head_agg="none", filtration="none",
        comp_attn=True, forward_mode="none", max_cells=0,
        # GNInfer autocasts to float16 and CPU layer_norm has no half kernel
        dtype=torch.float16 if device == "cuda" else torch.float32,
    )
    inferer.n_cell_embs = model.attn.additional_tokens

    with torch.no_grad():
        inferer.predict(model=model, adata=work,
                        layer=[model.nlayers - 1], cell_type=None)
    scores_all = inferer.aggregate(model.attn.get(), model.genes)
    genes = list(inferer.curr_genes)
    assert genes == sel_ens, "the attention axis is not the selection we asked for"

    n_special = inferer.n_cell_embs
    scores_mean = scores_all.mean(axis=-1)[n_special:, n_special:]
    offaxis = float((1.0 - scores_mean.sum(-1)).mean())
    return scores_mean, scores_all.shape[-1], offaxis


def run(dataset, model, sym2ens, collator_cls, device, batch_size):
    adata, panel, sel_ens, sel_sym, src, X, work, genedf = prepare(
        dataset, model, sym2ens)
    n_panel, n_cells = len(panel), adata.n_obs
    panel_pos = pd.Index(panel).get_indexer(sel_sym)
    odir = ROOT / "data" / dataset / SUBSAMPLE
    panel_arr = np.array(panel, dtype=object).astype(str)

    expressed = X > 0
    in_vocab = np.zeros(n_panel, dtype=bool)
    in_vocab[panel_pos] = True

    hidden_sel, cells_sel, cell_emb = embeddings(
        model, work, sel_ens, collator_cls, genedf, device, batch_size)
    dim = hidden_sel.shape[1]
    gene_hidden_states = np.zeros((n_panel, dim), dtype=np.float32)
    gene_cells = np.zeros(n_panel, dtype=np.int32)
    ensembl = np.array([""] * n_panel, dtype=object)
    gene_hidden_states[panel_pos] = hidden_sel
    gene_cells[panel_pos] = cells_sel
    ensembl[panel_pos] = sel_ens
    observed = gene_cells > 0

    np.savez_compressed(
        odir / "scprint_hidden_states.npz",
        gene_hidden_states=gene_hidden_states, gene_cells=gene_cells,
        genes=panel_arr, gene_symbols=panel_arr,
        ensembl_gene_id=ensembl.astype(str),
        observed=observed, in_vocab=in_vocab, n_cells=n_cells,
        cell_embedding=cell_emb, cell_ids=adata.obs_names.to_numpy().astype(str),
    )

    scores_mean, n_heads, offaxis = attention(
        model, work, sel_ens, device, batch_size)
    attn = np.zeros((n_panel, n_panel), dtype=np.float32)
    attn[np.ix_(panel_pos, panel_pos)] = scores_mean
    pair_cells = np.zeros((n_panel, n_panel), dtype=np.int32)
    pair_cells[np.ix_(panel_pos, panel_pos)] = (
        expressed[:, src].T.astype(np.int32) @ expressed[:, src].astype(np.int32)
    )

    np.savez_compressed(
        odir / "scprint_attention.npz",
        attention=attn, pair_cells=pair_cells,
        genes=panel_arr, gene_symbols=panel_arr,
        observed=observed, in_vocab=in_vocab, n_cells=n_cells,
        layer=model.nlayers - 1, n_heads=n_heads, normalization="softmax",
        panel_genes=n_panel, offaxis_mass=offaxis,
    )

    sub = pair_cells[np.ix_(observed, observed)]
    covered = float((sub > 0).mean())
    print(f"  {n_panel} panel -> {int(in_vocab.sum())} in vocabulary -> "
          f"{int(observed.sum())} observed; {n_cells} cells, median "
          f"{int(np.median(gene_cells[observed]))} cells/gene", flush=True)
    print(f"  attention {attn.shape} ({covered:.1%} of pairs among the observed "
          f"genes co-expressed, median {int(np.median(sub[sub > 0]))} cells/pair, "
          f"{offaxis:.1%} of row mass on the cell/class tokens), hidden "
          f"{gene_hidden_states.shape}, cell emb {cell_emb.shape} -> {odir}",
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
    ap.add_argument("--batch-size", type=int, default=16)
    args = ap.parse_args()
    SUBSAMPLE = resolve_subsample(args.subsample)
    print(f"subsample: {SUBSAMPLE}", flush=True)

    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"device: {device}", flush=True)

    from scprint import scPrint

    model = scPrint.load_from_checkpoint(
        str(CKPT), precpt_gene_emb=None,
        transformer="normal" if device == "cpu" else "flash",
    )
    print(f"{len(model.genes)} genes, {model.d_model} dims, {model.nlayers} layers, "
          f"{model.attn.additional_tokens} special tokens", flush=True)

    sym2ens = pickle.load(open(MAPPING, "rb"))
    is_human = np.array([g.startswith("ENSG") for g in model.genes])
    genedf = pd.DataFrame(
        {"organism": np.where(is_human, HUMAN, MOUSE)}, index=list(model.genes)
    )
    _, collator_cls = patch_scdataloader(genedf)

    datasets = [d.strip() for d in args.datasets.split(",") if d.strip()] or DATASETS
    failed = []
    for ds in datasets:
        print(f"[{ds}]", flush=True)
        try:
            run(ds, model, sym2ens, collator_cls, device, args.batch_size)
        except Exception as exc:                       # keep the sweep going
            failed.append((ds, repr(exc)))
            print(f"  FAILED: {exc!r}", flush=True)
        if device == "cuda":
            torch.cuda.empty_cache()

    if failed:
        print("\nfailed:", flush=True)
        for ds, exc in failed:
            print(f"  {ds}: {exc}", flush=True)
        sys.exit(1)


if __name__ == "__main__":
    main()
