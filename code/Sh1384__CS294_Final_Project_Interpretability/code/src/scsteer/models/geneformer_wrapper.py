"""Frozen Geneformer (HF BertForMaskedLM) with the same interface as the scGPT wrapper.

Differences forced by the model (see ``forward`` / ``tokenize`` docstrings):
  * the input is a rank-value encoding (gene tokens ordered by median-normalised
    expression); there are no expression values and no expression decoder.
    ``expr`` is therefore the MLM log-probability of the input gene at its own
    position, NOT a predicted expression level;
  * no expression-VALUE decoder. The native cell-level readout (``has_cell_decoder = True``,
    ``predict_from_cell_emb``) is the pretrained MLM head applied to the final-layer ``<cls>`` state: gene
    LOGITS (rank-encoding propensity), not expression levels. Validated on unsteered cells by
    scripts/gf_readout_validate.py (results/report/tcell_geneformer_native_readout_validation.json): informative
    for between-cell / between-state differences, NOT a within-cell expression predictor;
  * ``query_genes`` is not supported (an unexpressed gene cannot be placed in a
    rank encoding).
"""
from __future__ import annotations

import pickle
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import scipy.sparse as sp
import torch
from torch import Tensor

from .base import FoundationModelWrapper, SteerFn, call_steer

_ALLOWED = {("numpy.core.multiarray", "scalar"), ("numpy._core.multiarray", "scalar"), ("numpy", "dtype")}


class _SafeUnpickler(pickle.Unpickler):
    """The Geneformer dictionaries are plain dicts of str / int / numpy scalars."""

    def find_class(self, module, name):
        if (module, name) in _ALLOWED:
            return super().find_class(module, name)
        raise pickle.UnpicklingError(f"blocked global {module}.{name}")


def _load_pkl(path: Path) -> dict:
    with open(path, "rb") as f:
        return _SafeUnpickler(f).load()


def _find_weights(model_dir: Path) -> Path:
    if (model_dir / "model.safetensors").exists():
        return model_dir
    snaps = Path.home() / ".cache/huggingface/hub/models--ctheodoris--Geneformer/snapshots"
    cands = sorted((p for p in snaps.glob("*") if (p / "model.safetensors").exists()),
                   key=lambda p: p.stat().st_mtime)
    if not cands:
        raise FileNotFoundError(f"no Geneformer weights in {model_dir} or {snaps}")
    return cands[-1]


class GeneformerWrapper(FoundationModelWrapper):
    name = "geneformer"
    has_cell_decoder = True  # MLM head on the final <cls> state, see predict_from_cell_emb

    def __init__(self, model_dir: str | Path, device: str | torch.device = "cuda"):
        from transformers import BertForMaskedLM

        model_dir = Path(model_dir)
        self.model_dir = model_dir
        self.weights_dir = _find_weights(model_dir)
        self.token_dict: Dict[str, int] = _load_pkl(model_dir / "token_dictionary_gc104M.pkl")
        medians = _load_pkl(model_dir / "gene_median_dictionary_gc104M.pkl")
        name2ens: Dict[str, str] = _load_pkl(model_dir / "gene_name_id_dict_gc104M.pkl")
        self.pad_id = self.token_dict["<pad>"]
        self.cls_id = self.token_dict["<cls>"]
        self.eos_id = self.token_dict["<eos>"]
        self.mask_id = self.token_dict["<mask>"]
        # symbol -> (token id, median); only genes that have both a token and a median
        self.symbol_to_token: Dict[str, int] = {}
        self._token_median = np.full(len(self.token_dict), np.nan)
        for ens, tok in self.token_dict.items():
            if ens in medians:
                self._token_median[tok] = float(medians[ens])
        for sym, ens in name2ens.items():
            tok = self.token_dict.get(ens)
            if tok is not None and not np.isnan(self._token_median[tok]):
                self.symbol_to_token.setdefault(sym, tok)
        #: gene symbols usable as model input
        self.gene_names: List[str] = list(self.symbol_to_token)
        self.device = torch.device(device)
        model, info = BertForMaskedLM.from_pretrained(
            str(self.weights_dir), local_files_only=True, output_loading_info=True,
        )
        self.load_report = {"missing_keys": list(info["missing_keys"]),
                            "unexpected_keys": list(info["unexpected_keys"]),
                            "weights_dir": str(self.weights_dir)}
        model.eval().requires_grad_(False).to(self.device)
        self.model = model
        self.n_layers = model.config.num_hidden_layers
        self.d_model = model.config.hidden_size
        self.max_positions = model.config.max_position_embeddings
        self._gene_map_cache: Dict[int, tuple] = {}

    def gene_ids(self, genes: Sequence[str]) -> np.ndarray:
        s2t = self.symbol_to_token
        return np.array([s2t.get(g, -1) for g in genes], dtype=np.int64)

    # ---- native readout: the pretrained MLM head (cls.predictions = dense + ReLU + LayerNorm, decoder tied to
    # the token embeddings + bias), used exactly as pretrained
    def mlm_transform(self, h: Tensor) -> Tensor:
        """MLM-head transform of final-layer hidden states [..., D] -> [..., D]."""
        return self.model.cls.predictions.transform(h)

    def mlm_decode(self, t: Tensor, gene_ids) -> Tensor:
        """MLM-head decoder restricted to token ids ``gene_ids`` (1-D): transformed states [..., D] -> logits
        [..., n_genes]. Linear, so decode(mean of transformed states) == mean of the logits."""
        gene_ids = torch.as_tensor(gene_ids, dtype=torch.long, device=self.device)
        dec = self.model.cls.predictions.decoder
        return t @ dec.weight[gene_ids].t().to(t.dtype) + dec.bias[gene_ids].to(t.dtype)

    def predict_from_cell_emb(self, cell_emb, gene_ids) -> Tensor:
        """Native readout: pretrained MLM-head logits [B, n_genes] of token ids ``gene_ids`` (1-D, as returned by
        ``gene_ids()``; shared across cells) from final-layer ``<cls>`` states ``cell_emb`` [B, D]."""
        cell_emb = torch.as_tensor(cell_emb, dtype=torch.float32, device=self.device)
        with torch.no_grad():
            return self.mlm_decode(self.mlm_transform(cell_emb), gene_ids)

    def gene_token_mask(self, batch) -> Tensor:
        """[B, L] bool: gene tokens (not <cls> / <eos> / <pad>)."""
        ids = batch["gene_ids"]
        return (ids != self.pad_id) & (ids != self.cls_id) & (ids != self.eos_id)

    def _gene_map(self, gene_names):
        key = id(gene_names)
        hit = self._gene_map_cache.get(key)
        if hit is not None and hit[0] is gene_names:
            return hit[1]
        ids = self.gene_ids(gene_names)
        seen = set()
        for j in range(len(ids)):  # several symbols may map to one token: keep the first column
            if ids[j] >= 0:
                if ids[j] in seen:
                    ids[j] = -1
                else:
                    seen.add(ids[j])
        self._gene_map_cache = {key: (gene_names, ids)}
        return ids

    def tokenize(self, X, gene_names, max_len: int = 1200, seed: int = 0, query_genes=None,
                 query_mode: str = "zero", cell_offset: int = 0) -> Dict[str, Tensor]:
        """Geneformer rank-value encoding of RAW COUNTS ``X`` [cells x genes]
        (``gene_names`` are gene symbols, mapped to Ensembl ids with Geneformer's
        gene_name_id dictionary): counts / total * 1e4 / gene median, genes sorted by
        decreasing value, ``<cls>`` + top ``max_len - 2`` genes + ``<eos>``, padded.
        Deterministic (``seed`` is unused). ``values`` / ``target_values`` hold the
        median-normalised expression (0 at special tokens), for reference only: the
        model sees just the token order.
        """
        if query_genes is not None and len(query_genes) > 0:
            raise NotImplementedError("query_genes is not supported for Geneformer (rank encoding)")
        max_len = min(max_len, self.max_positions)
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
        B, G = X.shape
        if G != len(gene_names):
            raise ValueError(f"X has {G} columns but {len(gene_names)} gene names were given")
        gmap = self._gene_map(gene_names)
        totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)
        cells = []
        for i in range(B):
            lo, hi = X.indptr[i], X.indptr[i + 1]
            idx, dat = X.indices[lo:hi], X.data[lo:hi]
            keep = (dat > 0) & (gmap[idx] >= 0)
            idx, dat = idx[keep], dat[keep].astype(np.float64)
            order = np.argsort(idx, kind="stable")
            idx, dat = idx[order], dat[order]
            val = dat / max(totals[i], 1e-12) * 1e4 / self._token_median[gmap[idx]]
            rank = np.argsort(-val, kind="stable")[: max_len - 2]
            cells.append((idx[rank], val[rank]))
        L = 2 + max((len(c[0]) for c in cells), default=0)
        gene_ids = np.full((B, L), self.pad_id, np.int64)
        values = np.zeros((B, L), np.float32)
        gene_cols = np.full((B, L), -1, np.int64)
        gene_ids[:, 0] = self.cls_id
        for i, (idx, val) in enumerate(cells):
            n = len(idx)
            gene_ids[i, 1:1 + n] = gmap[idx]
            gene_ids[i, 1 + n] = self.eos_id
            values[i, 1:1 + n] = val
            gene_cols[i, 1:1 + n] = idx
        dev = self.device
        z = torch.zeros((B, L), dtype=torch.bool, device=dev)
        vt = torch.from_numpy(values).to(dev)
        return {
            "gene_ids": torch.from_numpy(gene_ids).to(dev),
            "values": vt,
            "target_values": vt,
            "padding_mask": torch.from_numpy(gene_ids == self.pad_id).to(dev),
            "is_query": z,
            "flag_mask": z,
            "gene_cols": torch.from_numpy(gene_cols).to(dev),
            "query_valid": torch.zeros(0, dtype=torch.bool, device=dev),
        }

    def forward(self, batch, capture_layers: Sequence[int] = (), steer: Optional[Dict[int, SteerFn]] = None,
                return_expr: bool = True, amp: bool = False, grad: bool = False) -> Dict[str, object]:
        """Same contract as ``ScGPTWrapper.forward``; layer i = output of BertLayer i
        (hidden_states[i + 1] in HF terms). ``cell_emb`` is the final-layer ``<cls>``
        state. ``expr`` [B, L] is the MLM log-probability of the input token at its
        own position (Geneformer has no expression-value decoder). No ``cell_expr``.
        """
        capture = set(self._check_layers(capture_layers))
        steer = dict(steer) if steer else {}
        self._check_layers(steer.keys())
        bert = self.model.bert
        ids, pad = batch["gene_ids"], batch["padding_mask"]
        acts: Dict[int, Tensor] = {}
        with torch.set_grad_enabled(grad), torch.autocast(
            device_type=self.device.type, dtype=torch.float16 if self.device.type == "cuda" else torch.bfloat16,
            enabled=amp,
        ):
            h = bert.embeddings(input_ids=ids)
            ext = torch.zeros(pad.shape, dtype=h.dtype, device=h.device)
            ext = ext.masked_fill(pad, torch.finfo(h.dtype).min)[:, None, None, :]
            for i, layer in enumerate(bert.encoder.layer):
                h = layer(h, attention_mask=ext)[0]
                if i in steer:
                    h = call_steer(steer[i], h, batch)
                if i in capture:
                    acts[i] = h if grad else h.detach()
            out: Dict[str, object] = {"cell_emb": h[:, 0, :], "acts": acts}
            if return_expr:
                lp = []
                for s in range(0, h.shape[0], 8):  # chunked: logits are [b, L, vocab]
                    logits = self.model.cls(h[s:s + 8]).float()
                    lp.append(torch.log_softmax(logits, -1).gather(-1, ids[s:s + 8, :, None]).squeeze(-1))
                out["expr"] = torch.cat(lp, 0)
        return out
