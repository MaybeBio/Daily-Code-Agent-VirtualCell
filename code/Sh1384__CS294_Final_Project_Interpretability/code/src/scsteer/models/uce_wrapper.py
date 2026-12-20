"""Frozen UCE (Universal Cell Embeddings; Rosen et al.; github.com/snap-stanford/UCE) behind the scsteer
wrapper interface. Tokenisation follows upstream ``eval_data.sample_cell_sentences`` / ``evaluate.py``;
the network is the vendored ``uce_arch.TransformerModel`` (published checkpoint, strict load).

Model facts that shape the wrapper:

  * Input is a "cell sentence" of ``sample_size`` = 1024 gene tokens drawn WITH REPLACEMENT with probability
    proportional to log1p(raw count) (no library-size normalisation upstream), so a gene occurs once per
    draw: highly expressed genes repeat, and the number of DISTINCT genes varies between cells although the
    number of gene tokens does not. Counts enter the model only through this sampling.
  * Sampled genes are grouped by chromosome (chromosome blocks in a random order per cell), sorted by genomic
    start inside a block, and every block is bracketed by a chromosome-specific opening token and a shared
    closing token. Layout exposed by this wrapper:

        position 0   CLS (token 3)
        then, per chromosome present:  [chrom token 143574 + code] gene ... gene [token 2]
        then PAD (token 0) up to the longest sentence of the batch

    so the length is 1 + 1024 + 2 * (number of chromosomes sampled), about 1070, nearly constant.
    ``batch["special_mask"]`` marks CLS and the chromosome markers; gene tokens are ``~padding_mask &
    ~special_mask`` (stage 1 pools / samples only those).
  * A gene token is the frozen ESM-2 protein embedding of the gene (5120-d row of the checkpoint's
    ``pe_embedding`` table), L2-normalised, passed through a learned Linear-GELU-LayerNorm, times
    sqrt(d_model), plus a sinusoidal position code. 33 (or 4) post-norm transformer blocks, d_model 1280.
  * Cell embedding = L2-normalised output of a 4-layer decoder MLP applied to the final CLS state. It is the
    only readout: ``cell_emb`` is exactly upstream's ``X_uce`` (unit norm), so steering can only rotate it.
    Upstream also trained a binary "is gene g expressed" head on (cell_emb, gene protein embedding)
    (``binary_decoder`` / ``gene_embedding_layer``; in both checkpoints). ``predict_from_cell_emb`` exposes its
    LOGIT as the model-native expression readout (``has_cell_decoder = True``); it predicts detection, not
    expression level. See that method for the input layout, which had to be established empirically.

Deviations from upstream (all verified / quantified in scripts/slurm/uce_verify_extra.py):
  * ``pad_mode="masked"`` (default): padded positions are excluded from attention. Upstream passes the float
    tensor ``1 - mask`` as ``src_key_padding_mask``, which PyTorch ADDS to the attention logits, i.e. padded
    keys (PAD-token embeddings) are attended with a +1 bias instead of being masked. The two agree exactly
    for the longest sentence of a batch (no padding) and differ slightly otherwise, which makes upstream's
    embedding of a cell depend on its batch. ``pad_mode="upstream"`` reproduces upstream.
  * Sampling uses a per-cell ``numpy.random.Generator`` seeded by (seed, cell_offset + row) instead of the
    global NumPy state, so a cell's sentence does not depend on batching. Same distribution.
  * Upstream first drops genes detected in < 10 cells and cells with < 25 genes of the dataset being embedded;
    the wrapper is stateless and keeps every gene that has a protein embedding and a chromosome position.
"""
from __future__ import annotations

import pickle
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import scipy.sparse as sp
import torch
from torch import Tensor

from . import uce_arch as A
from .base import FoundationModelWrapper, SteerFn, call_steer

WEIGHTS = {"33l": ("33l_8ep_1024t_1280.torch", 33), "4l": ("4layer_model.torch", 4)}
HUMAN_PE = "protein_embeddings/Homo_sapiens.GRCh38.gene_symbol_to_embedding_ESM2.pt"


class _NoGlobalsUnpickler(pickle.Unpickler):
    """species_offsets.pkl is a plain {str: int} dict: refuse anything that needs a global."""

    def find_class(self, module, name):
        raise pickle.UnpicklingError(f"blocked global {module}.{name}")


def build_vocab(assets: Path, out: Path, species: str = "human") -> None:
    """Write the gene vocabulary table used by the wrapper (symbol, token id, chromosome code, start), exactly as
    upstream ``AnndataProcessor.generate_idxs`` / ``data_utils.adata_path_to_prot_chrom_starts`` derive them:
    token = position of the upper-cased symbol among the keys of the species' protein-embedding dict + the
    species offset; chromosome code = category code of "<species>_<chromosome>" over the whole table."""
    import pandas as pd

    with open(assets / "species_offsets.pkl", "rb") as f:
        offset = int(_NoGlobalsUnpickler(f).load()[species])
    pe = torch.load(assets / HUMAN_PE, weights_only=True, map_location="cpu")
    keys = [k.upper() for k in pe]
    first: Dict[str, int] = {}
    for i, k in enumerate(keys):  # list.index semantics: first occurrence
        first.setdefault(k, i)
    pos = pd.read_csv(assets / "species_chrom.csv")
    pos["spec_chrom"] = pd.Categorical(pos["species"] + "_" + pos["chromosome"])
    pos["code"] = pos["spec_chrom"].cat.codes
    assert len(pos["spec_chrom"].cat.categories) == A.N_CHROM_TOKENS
    sp_ = pos[pos["species"] == species].drop_duplicates("gene_symbol").set_index("gene_symbol")
    rows = [(k, first[k] + offset, int(sp_.at[k, "code"]), int(sp_.at[k, "start"]), str(sp_.at[k, "chromosome"]))
            for k in first if k in sp_.index]
    pd.DataFrame(rows, columns=["symbol", "token", "chrom_code", "start", "chromosome"]).to_csv(out, sep="\t", index=False)


class UCEWrapper(FoundationModelWrapper):
    name = "uce"
    has_cell_decoder = True  # binary expression decoder, see predict_from_cell_emb
    eos_id = None

    def __init__(self, model_dir: str | Path, device: str | torch.device = "cuda", variant: str = "33l",
                 pad_mode: str = "masked", sample_size: int = A.SAMPLE_SIZE):
        import pandas as pd

        assert pad_mode in ("masked", "upstream")
        model_dir = Path(model_dir)
        self.model_dir, self.variant, self.pad_mode = model_dir, variant, pad_mode
        self.sample_size = int(sample_size)
        assets = model_dir / "assets"
        vocab = model_dir / "human_vocab.tsv"
        if not vocab.exists():
            build_vocab(assets, vocab)
        v = pd.read_csv(vocab, sep="\t", keep_default_na=False)
        self.gene_names: List[str] = list(v["symbol"])
        self.symbol_to_token: Dict[str, int] = dict(zip(v["symbol"], v["token"].astype(int)))
        self.pad_id, self.cls_id, self.chrom_close_id = A.PAD_TOKEN_IDX, A.CLS_TOKEN_IDX, A.CHROM_TOKEN_RIGHT_IDX
        self._tok_chrom = np.full(A.N_PROTEIN_TOKENS, -1, np.int64)
        self._tok_start = np.zeros(A.N_PROTEIN_TOKENS, np.int64)
        self._tok_chrom[v["token"].values] = v["chrom_code"].values
        self._tok_start[v["token"].values] = v["start"].values
        # ---- weights
        fname, nlayers = WEIGHTS[variant]
        self.device = torch.device(device)
        sd = torch.load(assets / fname, weights_only=True, map_location="cpu", mmap=True)
        n_tok, token_dim = sd["pe_embedding.weight"].shape
        d_model = sd["encoder.0.weight"].shape[0]
        net = A.TransformerModel(token_dim=token_dim, d_model=d_model, nhead=A.N_HEAD,
                                 d_hid=sd["transformer_encoder.layers.0.linear1.weight"].shape[0], nlayers=nlayers,
                                 output_dim=sd["decoder.3.weight"].shape[0], dropout=0.05, n_tokens=n_tok)
        info = net.load_state_dict(sd, strict=False)
        self.load_report = {"missing_keys": list(info.missing_keys), "unexpected_keys": list(info.unexpected_keys),
                            "n_tensors": len(sd), "weights": str(assets / fname)}
        del sd
        net.eval().requires_grad_(False).to(self.device)
        self.model = net
        lyr = net.transformer_encoder.layers[0]
        assert not lyr.norm_first and lyr.activation is torch.nn.functional.relu and net.transformer_encoder.norm is None
        self.n_layers, self.d_model = nlayers, d_model
        self.max_positions = A.PAD_LENGTH
        self.cache_prefix = True  # see forward()
        self._prefix_cache: Optional[tuple] = None
        self._gene_map_cache: Dict[int, tuple] = {}
        # binary expression decoder (predict_from_cell_emb): raw ESM-2 token embedding, [gene ; cell] input
        # layout (evidence: scripts/uce_decoder_diag.py / uce_decoder_validate.py; see the method's docstring)
        self.decoder_gene_norm = False
        self.decoder_gene_first = True

    # ------------------------------------------------------------------ vocabulary
    def gene_ids(self, genes: Sequence[str]) -> np.ndarray:
        """Token id (row of the checkpoint's protein-embedding table) per gene symbol, -1 if absent.
        Symbols are matched upper-cased, as upstream."""
        s2t = self.symbol_to_token
        return np.array([s2t.get(str(g).upper(), -1) for g in genes], dtype=np.int64)

    def _gene_map(self, gene_names):
        key = id(gene_names)
        hit = self._gene_map_cache.get(key)
        if hit is not None and hit[0] is gene_names:
            return hit[1]
        ids = self.gene_ids(gene_names)
        seen = set()
        for j in range(len(ids)):  # duplicated symbols: keep the first column
            if ids[j] >= 0:
                if ids[j] in seen:
                    ids[j] = -1
                else:
                    seen.add(ids[j])
        self._gene_map_cache = {key: (gene_names, ids)}
        return ids

    # ------------------------------------------------------------------ tokenise
    def tokenize(self, X, gene_names, max_len: int = A.PAD_LENGTH, seed: int = 0, query_genes=None,
                 query_mode: str = "zero", cell_offset: int = 0) -> Dict[str, Tensor]:
        """RAW COUNTS ``X`` [cells x genes] (gene symbols) -> batch dict of UCE cell sentences.

        Per cell (rng seeded by (seed, cell_offset + row)): draw ``self.sample_size`` genes with replacement,
        p proportional to log1p(count) over the genes that have a UCE token; shuffle the chromosomes present;
        emit CLS, then per chromosome [chromosome token, its sampled genes sorted by genomic start, closing
        token]; pad to the longest sentence of the batch. ``values`` = log1p(count) of the gene at gene
        tokens (0 at CLS / chromosome markers / pad), for reference only (the model sees just the tokens).
        ``max_len`` is accepted for interface compatibility; the length is fixed by ``sample_size``
        (1 + sample_size + 2 * n_chromosomes <= 1536), so it only raises if it is too small to hold a sentence.
        """
        if query_genes is not None and len(query_genes) > 0:
            raise NotImplementedError("query_genes is not supported for UCE (sampled cell sentences)")
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
        B, G = X.shape
        if G != len(gene_names):
            raise ValueError(f"X has {G} columns but {len(gene_names)} gene names were given")
        gmap = self._gene_map(gene_names)
        S = self.sample_size
        cells = []
        for i in range(B):
            lo, hi = X.indptr[i], X.indptr[i + 1]
            idx, dat = X.indices[lo:hi], X.data[lo:hi]
            keep = (dat > 0) & (gmap[idx] >= 0)
            idx, dat = idx[keep], dat[keep].astype(np.float64)
            order = np.argsort(idx, kind="stable")
            idx, dat = idx[order], dat[order]
            toks, cols, vals = [self.cls_id], [-1], [0.0]
            if len(idx):
                w = np.log1p(dat)
                rng = np.random.default_rng([int(seed), int(cell_offset) + i])
                ch = rng.choice(len(idx), size=S, replace=True, p=w / w.sum())
                tok = gmap[idx[ch]]
                chrom, start = self._tok_chrom[tok], self._tok_start[tok]
                uq = np.unique(chrom)
                rng.shuffle(uq)
                for c in uq:
                    loc = np.nonzero(chrom == c)[0]
                    loc = loc[np.argsort(start[loc], kind="stable")]
                    toks.append(A.CHROM_TOKEN_OFFSET + int(c)); cols.append(-1); vals.append(0.0)
                    toks.extend(tok[loc].tolist()); cols.extend(idx[ch[loc]].tolist()); vals.extend(w[ch[loc]].tolist())
                    toks.append(self.chrom_close_id); cols.append(-1); vals.append(0.0)
            cells.append((toks, cols, vals))
        L = max(len(c[0]) for c in cells) if cells else 1
        if L > min(int(max_len), A.PAD_LENGTH):
            raise ValueError(f"UCE sentence of length {L} exceeds max_len={max_len} (cap {A.PAD_LENGTH})")
        gene_ids = np.full((B, L), self.pad_id, np.int64)
        values = np.zeros((B, L), np.float32)
        gene_cols = np.full((B, L), -1, np.int64)
        lengths = np.zeros(B, np.int64)
        for i, (toks, cols, vals) in enumerate(cells):
            n = len(toks)
            gene_ids[i, :n], gene_cols[i, :n], values[i, :n], lengths[i] = toks, cols, vals, n
        pad = np.arange(L)[None, :] >= lengths[:, None]
        dev = self.device
        z = torch.zeros((B, L), dtype=torch.bool, device=dev)
        vt = torch.from_numpy(values).to(dev)
        return {
            "gene_ids": torch.from_numpy(gene_ids).to(dev),
            "values": vt,
            "target_values": vt,
            "padding_mask": torch.from_numpy(pad).to(dev),
            "special_mask": torch.from_numpy(~pad & (gene_cols < 0)).to(dev),
            "is_query": z,
            "flag_mask": z,
            "gene_cols": torch.from_numpy(gene_cols).to(dev),
            "query_valid": torch.zeros(0, dtype=torch.bool, device=dev),
        }

    # ------------------------------------------------------------------ forward
    @staticmethod
    def _block(layer, x: Tensor, kpm: Tensor) -> Tensor:
        """One post-norm nn.TransformerEncoderLayer in eval mode (dropout = identity), written out so that no
        fast path can skip it: x = norm1(x + attn(x)); x = norm2(x + ff(x))."""
        a = layer.self_attn(x, x, x, attn_mask=None, key_padding_mask=kpm, need_weights=False)[0]
        x = layer.norm1(x + a)
        return layer.norm2(x + layer.linear2(layer.activation(layer.linear1(x))))

    def forward(self, batch, capture_layers: Sequence[int] = (), steer: Optional[Dict[int, SteerFn]] = None,
                return_expr: bool = True, amp: bool = False, grad: bool = False) -> Dict[str, object]:
        """Same contract as ``ScGPTWrapper.forward``.

        acts[i] [B, L, D] = residual stream after transformer block i. Blocks are iterated here; ``steer[i]``
        is applied to the output of block i before it is captured / passed on. ``cell_emb`` [B, D] =
        L2-normalised decoder-MLP output at CLS of the final block (upstream ``X_uce``). No ``expr``.

        Prefix cache (``self.cache_prefix``, no-grad only): when the same ``batch`` object is passed again with
        a single steered layer k and no captured layers, the (unsteered) output of block k is reused instead of
        recomputing blocks 0..k -- the steering function itself is always applied afresh.
        """
        capture = set(self._check_layers(capture_layers))
        steer = dict(steer) if steer else {}
        self._check_layers(steer.keys())
        net = self.model
        layers = net.transformer_encoder.layers
        ids, pad = batch["gene_ids"], batch["padding_mask"]
        acts: Dict[int, Tensor] = {}
        use_cache = self.cache_prefix and not grad and len(steer) == 1 and not capture
        k = next(iter(steer)) if use_cache else None
        with torch.set_grad_enabled(grad), torch.autocast(
            device_type=self.device.type, dtype=torch.float16 if self.device.type == "cuda" else torch.bfloat16,
            enabled=amp,
        ):
            resume = None
            if use_cache:
                c = self._prefix_cache
                if c is not None and c[0] is batch and c[1] == (k, bool(amp), self.pad_mode):
                    resume = c[2]  # output of block k, before steering
                else:
                    self._prefix_cache = None
            h = net.embed_tokens(ids) if resume is None else None
            for i in range(self.n_layers):
                if resume is not None and i < k:
                    continue
                if resume is not None and i == k:
                    h = resume
                else:
                    # upstream: float (1 - mask) is ADDED to the attention logits (+1 at padded keys)
                    kpm = pad if self.pad_mode == "masked" else pad.to(h.dtype)
                    h = self._block(layers[i], h, kpm)
                    if use_cache and i == k:
                        self._prefix_cache = (batch, (k, bool(amp), self.pad_mode), h)
                if i in steer:
                    h = call_steer(steer[i], h, batch)
                if i in capture:
                    acts[i] = h if grad else h.detach()
            emb = torch.nn.functional.normalize(net.decoder(h[:, 0]).float(), dim=1)
        return {"cell_emb": emb, "acts": acts}

    # ------------------------------------------------------------------ native expression readout
    def predict_from_cell_emb(self, cell_emb, gene_ids, gene_norm: Optional[bool] = None,
                              gene_first: Optional[bool] = None, chunk: int = 1024) -> Tensor:
        """UCE's own binary expression decoder: LOGIT [B, n_genes] that each gene (token ids = rows of the
        checkpoint's protein-embedding table, as returned by ``gene_ids``; 1-D, shared across cells) is
        expressed in a cell with embedding ``cell_emb`` [B, 1280] (the unit-norm ``cell_emb`` of ``forward``).

            logit = binary_decoder( [ gene_embedding_layer(pe_embedding[gene]) ; cell_emb ] )

        with the RAW (not L2-normalised) ESM-2 token embedding and the GENE half FIRST. This is NOT the literal
        order of upstream ``TransformerModel.predict`` (hstack((cell_embedding, gene_embeddings))): upstream's
        training code is not public, and with the literal order the trained head is at chance on real cells,
        whereas [gene ; cell] with raw token embeddings is strongly informative on BOTH published checkpoints
        (pbmc3k marker-gene AUROC 0.98 vs 0.48; scripts/uce_decoder_diag.py, scripts/uce_decoder_validate.py),
        so that is the layout the weights were trained with. ``gene_first=False, gene_norm=...`` gives the
        literal upstream call. The first Linear of the decoder is split into its two halves
        (W [g ; c] + b = W_g g + W_c c + b) so the [B, G, 2560] concatenation is never materialised."""
        net = self.model
        gene_norm = self.decoder_gene_norm if gene_norm is None else gene_norm
        gene_first = self.decoder_gene_first if gene_first is None else gene_first
        gene_ids = torch.as_tensor(gene_ids, dtype=torch.long, device=self.device)
        cell_emb = torch.as_tensor(cell_emb, dtype=torch.float32, device=self.device)
        blk0, rest = net.binary_decoder[0], net.binary_decoder[1:]
        lin, dc = blk0[0], cell_emb.shape[1]
        dg = lin.weight.shape[1] - dc
        Wg, Wc = (lin.weight[:, :dg], lin.weight[:, dg:]) if gene_first else (lin.weight[:, dc:], lin.weight[:, :dc])
        out = []
        with torch.no_grad(), torch.autocast(device_type=self.device.type, enabled=False):
            hc = cell_emb @ Wc.t() + lin.bias  # [B, 2048]
            for s in range(0, len(gene_ids), chunk):
                ge = net.pe_embedding(gene_ids[s:s + chunk]).float()
                if gene_norm:
                    ge = torch.nn.functional.normalize(ge, dim=1)
                hg = net.gene_embedding_layer(ge) @ Wg.t()  # [g, 2048]
                x = blk0[1:](hc[:, None, :] + hg[None, :, :])  # LayerNorm, GELU, Dropout (eval: identity)
                out.append(rest(x).squeeze(-1))
        return torch.cat(out, 1)
