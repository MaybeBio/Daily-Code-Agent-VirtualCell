"""scGPT loader + tokenizer for Route A bilinearization (self-contained).

Builds the whole-human scGPT `TransformerModel` (12L x 8H x 512D) via the pinned `external/scGPT`
package, loads `best_model.pt` (with the FlashMHA `Wqkv.` -> `in_proj_` key rename), and reproduces
the *exact* tokenization bio-sae used to cache the L11 activation atlas.

Tokenizer + forward path mirror:
  repos/bio-sae/scgpt_src/01_extract_activations.py  (tokenize_cell_scgpt, model._encode)

IMPORTANT reproducibility notes (verified this session):
- The constructed model uses the standard torch `nn.TransformerEncoderLayer` (use_fast_transformer=False,
  because flash-attn is absent on Apple Silicon). Its FFN activation is **ReLU** (torch default), NOT GELU
  as the Route A plan/`scgpt_bilinear.py` docstring state. The bilinear surgery replaces the whole FFN so
  this does not affect the graft, but it is the correct description of the original.
- bio-sae fed **raw (log-normalized) expression values** into `value_encoder` (it did NOT 51-bin them,
  despite args.json input_style=binned). We replicate that exactly so the loader can be checked against the
  cached atlas, and so bilinear-vs-original finetuning/fidelity is apples-to-apples on the same inputs.
"""
import os, sys, json
import numpy as np
import torch

# ---- fixed paths (data/weights live OUTSIDE the repo) ----
# root folder holding external/scGPT, the scGPT whole-human checkpoint and the Tabula Sapiens
# h5ad files used for the 71k-cell corpus (set SCGPT_DATA_ROOT)
MECH = os.environ.get("SCGPT_DATA_ROOT", "single_cell_mechinterp")
SCGPT_REPO = os.path.join(MECH, "external/scGPT")
CKPT_DIR = os.path.join(MECH, "external/scGPT_checkpoints/whole-human")
SCGPT_CHECKPOINT = os.path.join(CKPT_DIR, "best_model.pt")
SCGPT_VOCAB = os.path.join(CKPT_DIR, "vocab.json")

PROJ42 = os.path.join(MECH, "..", "subproject_42_sparse_autoencoder_biological_map")
ATLAS_ACT = os.path.join(PROJ42, "experiments/scgpt_atlas/activations")
GF_METADATA = os.path.join(PROJ42, "experiments/phase3_multitissue/ts_activations/extraction_metadata.json")
TISSUES = {
    'immune': os.path.join(MECH, "data/raw/tabula_sapiens_immune_subset_20000.h5ad"),
    'kidney': os.path.join(MECH, "data/raw/tabula_sapiens_kidney.h5ad"),
    'lung':   os.path.join(MECH, "data/raw/tabula_sapiens_lung.h5ad"),
}

N_LAYERS, N_HEADS, D_MODEL, D_HID, DROPOUT = 12, 8, 512, 512, 0.2
MAX_SEQ_LEN, PAD_VALUE = 1200, -2


def get_device():
    if torch.backends.mps.is_available():
        return torch.device("mps")
    if torch.cuda.is_available():
        return torch.device("cuda")
    return torch.device("cpu")


def load_vocab():
    with open(SCGPT_VOCAB) as f:
        return json.load(f)


def build_model(vocab):
    """Construct the whole-human scGPT and load best_model.pt (standard-transformer path)."""
    sys.path.insert(0, SCGPT_REPO)
    import scgpt  # noqa
    from scgpt.model.model import TransformerModel
    model = TransformerModel(
        ntoken=len(vocab), d_model=D_MODEL, nhead=N_HEADS, d_hid=D_HID, nlayers=N_LAYERS,
        vocab=vocab, dropout=DROPOUT, pad_token="<pad>", pad_value=PAD_VALUE,
        input_emb_style="continuous", use_fast_transformer=False, do_mvc=False, do_dab=False,
        use_batch_labels=False, cell_emb_style="avg-pool", n_cls=1,
    )
    ckpt = torch.load(SCGPT_CHECKPOINT, map_location='cpu')
    if isinstance(ckpt, dict):
        for k in ('model_state_dict', 'state_dict', 'model'):
            if k in ckpt:
                ckpt = ckpt[k]; break
    # FlashMHA "Wqkv." -> nn.MultiheadAttention "in_proj_"
    sd = {k.replace("Wqkv.", "in_proj_"): v for k, v in ckpt.items()}
    missing, unexpected = model.load_state_dict(sd, strict=False)
    return model, missing, unexpected


# ---------------- scGPT per-cell quantile binning (verbatim logic from external/scGPT preprocess.py) ----
def _digitize(x, bins, rng):
    left = np.digitize(x, bins)
    right = np.digitize(x, bins, right=True)
    rands = rng.random(len(x))
    return np.ceil(rands * (right - left) + left).astype(np.int64)


def bin_row(expr_nonzero, n_bins, rng):
    """Quantile-bin a cell's nonzero expression values into 1..n_bins-1 (scGPT binning; 0 reserved zeros)."""
    bins = np.quantile(expr_nonzero, np.linspace(0, 1, n_bins - 1))
    return _digitize(expr_nonzero, bins, rng)


# ---------------- tokenizer (logic from bio-sae 01_extract_activations.py; +optional scGPT binning) ----
def tokenize_cell_scgpt(expression_vector, gene_names, vocab, pad_token_id,
                        max_seq_len=MAX_SEQ_LEN, pad_value=PAD_VALUE, n_bins=None, rng=None):
    """Tokenize one cell. If n_bins is given, gene_values are scGPT quantile-BINNED (1..n_bins-1) — the
    regime scGPT was trained on; else raw (log-normalized) values as bio-sae used for the L11 atlas.
    Genes are sorted by raw expression desc (only affects >max_seq_len truncation; scGPT has no positional
    encoding, so per-position activations are order-invariant)."""
    nonzero_indices = np.where(expression_vector > 0)[0]
    if len(nonzero_indices) == 0:
        return None
    tok, expr, names = [], [], []
    for idx in nonzero_indices:
        g = gene_names[idx]
        if g in vocab:
            tok.append(vocab[g]); expr.append(expression_vector[idx]); names.append(g)
    if not tok:
        return None
    tok = np.array(tok, dtype=np.int64); expr = np.array(expr, dtype=np.float32)
    order = np.argsort(-expr)                       # scGPT: sort by expression desc
    tok, expr = tok[order], expr[order]
    names = [names[i] for i in order]
    if len(tok) > max_seq_len:
        tok, expr, names = tok[:max_seq_len], expr[:max_seq_len], names[:max_seq_len]
    vals = expr
    if n_bins is not None:
        if rng is None:
            rng = np.random.default_rng(0)
        vals = bin_row(expr, n_bins, rng).astype(np.float32)
    n = len(tok)
    pad = max_seq_len - n
    return {
        'gene_ids': np.pad(tok, (0, pad), constant_values=pad_token_id),
        'gene_values': np.pad(vals, (0, pad), constant_values=pad_value),
        'src_key_padding_mask': np.concatenate([np.zeros(n, bool), np.ones(pad, bool)]),
        'n_genes': n, 'gene_names': names,
    }


# ---------------- h5ad readers (verbatim logic from bio-sae) ----------------
def _build_gene_name_map(h5_path):
    import h5py
    with h5py.File(h5_path, 'r') as f:
        if 'feature_name' in f['var']:
            fn = f['var']['feature_name']
            if isinstance(fn, h5py.Group):
                cats = fn['categories'][:]; codes = fn['codes'][:]
                if cats.dtype.kind in ('O', 'S'):
                    cats = np.array([x.decode() if isinstance(x, bytes) else x for x in cats])
                names = cats[codes]
            else:
                names = fn[:]
                if names.dtype.kind in ('O', 'S'):
                    names = np.array([x.decode() if isinstance(x, bytes) else x for x in names])
        else:
            vi = f['var']['_index'][:]
            names = np.array([x.decode() if isinstance(x, bytes) else x for x in vi])
        return names, len(names)


def _load_sparse_row(f_group, row_idx, n_cols):
    indptr = f_group['indptr']
    s, e = int(indptr[row_idx]), int(indptr[row_idx + 1])
    idx = f_group['indices'][s:e]; data = f_group['data'][s:e]
    row = np.zeros(n_cols, dtype=np.float32); row[idx] = data
    return row


def load_atlas_cells(vocab, n_cells=None, cell_slice=None, n_bins=None, seed=0):
    """Tokenize the exact 3000-cell atlas selection (bio-sae Geneformer Phase-3 metadata order).

    Returns (tokenized_list, cell_data) where cell_data[i] has tissue/cell_type/cell_idx.
    `n_cells` truncates; `cell_slice`=(start,stop) selects a range (by atlas index order).
    `n_bins` (e.g. 51) enables scGPT quantile binning; None = raw values (atlas regime).
    NOTE: tokenized_list index == atlas cell_id used in the cached activation memmaps.
    """
    import h5py
    rng = np.random.default_rng(seed)
    pad_token_id = vocab['<pad>']
    with open(GF_METADATA) as f:
        cell_data = json.load(f)['cell_data']
    gene_maps = {t: _build_gene_name_map(p)[0] for t, p in TISSUES.items()}
    n_genes_by_tissue = {t: len(g) for t, g in gene_maps.items()}
    idxs = range(len(cell_data))
    if cell_slice is not None:
        idxs = range(cell_slice[0], cell_slice[1])
    elif n_cells is not None:
        idxs = range(min(n_cells, len(cell_data)))
    open_files = {t: h5py.File(p, 'r') for t, p in TISSUES.items()}
    try:
        toks = []
        for ci in idxs:
            info = cell_data[ci]; t = info['tissue']
            expr = _load_sparse_row(open_files[t]['X'], info['cell_idx'], n_genes_by_tissue[t])
            r = tokenize_cell_scgpt(expr, gene_maps[t], vocab, pad_token_id, n_bins=n_bins, rng=rng)
            r = r or {'gene_ids': None, 'n_genes': 0}
            r['atlas_id'] = ci
            toks.append(r)
        return toks, [cell_data[ci] for ci in idxs]
    finally:
        for fh in open_files.values():
            fh.close()


@torch.no_grad()
def encode_cell(model, tok, device, capture_layers=None):
    """Run model._encode on one tokenized cell; optionally capture per-layer encoder outputs via hooks.

    Returns dict: {'output': (n_genes, d_model) final encoder output for non-pad positions,
                   'layers': {L: (n_genes, d_model)} if capture_layers given}.
    """
    n = tok['n_genes']
    gid = torch.as_tensor(tok['gene_ids'], dtype=torch.long, device=device).unsqueeze(0)
    gval = torch.as_tensor(tok['gene_values'], dtype=torch.float32, device=device).unsqueeze(0)
    pmask = torch.as_tensor(tok['src_key_padding_mask'], dtype=torch.bool, device=device).unsqueeze(0)
    captured = {}
    handles = []
    if capture_layers:
        def mk(li):
            def hook(m, i, o):
                captured[li] = o.detach()[0, :n].float().cpu().numpy()
            return hook
        for li in capture_layers:
            handles.append(model.transformer_encoder.layers[li].register_forward_hook(mk(li)))
    try:
        out = model._encode(src=gid, values=gval, src_key_padding_mask=pmask)
    finally:
        for h in handles:
            h.remove()
    return {'output': out.detach()[0, :n].float().cpu().numpy(), 'layers': captured}
