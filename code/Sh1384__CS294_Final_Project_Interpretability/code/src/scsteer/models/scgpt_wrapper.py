"""Frozen scGPT ("whole-human" checkpoint) with activation capture and steering."""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import scipy.sparse as sp
import torch
from torch import Tensor

from .base import FoundationModelWrapper, SteerFn, call_steer
from .scgpt_arch import ScGPTModel, binning

QUERY_MODES = ("zero", "masked", "flag")


class ScGPTWrapper(FoundationModelWrapper):
    name = "scgpt"
    has_cell_decoder = True

    def __init__(self, model_dir: str | Path, device: str | torch.device = "cuda"):
        model_dir = Path(model_dir)
        self.model_dir = model_dir
        self.args = json.loads((model_dir / "args.json").read_text())
        vocab: Dict[str, int] = json.loads((model_dir / "vocab.json").read_text())
        self.vocab = vocab
        self.pad_token = self.args.get("pad_token", "<pad>")
        self.pad_id = vocab[self.pad_token]
        self.cls_id = vocab["<cls>"]
        self.pad_value = float(self.args.get("pad_value", -2))
        self.mask_value = float(self.args.get("mask_value", -1))
        self.n_bins = int(self.args.get("n_bins", 51))
        self.special_tokens = [t for t in vocab if t.startswith("<") and t.endswith(">")]
        id2tok = [""] * len(vocab)
        for t, i in vocab.items():
            id2tok[i] = t
        self.id2token: List[str] = id2tok
        #: vocabulary gene symbols (special tokens excluded), ordered by token id
        self.gene_names: List[str] = [t for t in id2tok if t not in self.special_tokens]

        self.n_layers = int(self.args["nlayers"])
        self.d_model = int(self.args["embsize"])
        self.device = torch.device(device)
        model = ScGPTModel(
            ntoken=len(vocab),
            d_model=self.d_model,
            nhead=int(self.args["nheads"]),
            d_hid=int(self.args["d_hid"]),
            nlayers=self.n_layers,
            pad_id=self.pad_id,
            dropout=0.0,  # inference only
        )
        sd = torch.load(model_dir / "best_model.pt", map_location="cpu", weights_only=True)
        res = model.load_state_dict(sd, strict=False)
        #: checkpoint loading report
        self.load_report = {
            "missing_keys": list(res.missing_keys),
            "unexpected_keys": list(res.unexpected_keys),
            "n_checkpoint_tensors": len(sd),
            "n_model_tensors": len(model.state_dict()),
        }
        if res.missing_keys or res.unexpected_keys:
            raise RuntimeError(f"scGPT checkpoint mismatch: {self.load_report}")
        model.eval().requires_grad_(False).to(self.device)
        self.model = model
        self._gene_map_cache: Dict[int, tuple] = {}

    # ------------------------------------------------------------------
    def gene_ids(self, genes: Sequence[str]) -> np.ndarray:
        """Vocab ids for gene symbols (-1 if not in the vocab; special tokens excluded)."""
        v = self.vocab
        return np.array(
            [v[g] if (g in v and g not in self.special_tokens) else -1 for g in genes], dtype=np.int64
        )

    def _gene_map(self, gene_names: Sequence[str]) -> np.ndarray:
        key = id(gene_names)
        hit = self._gene_map_cache.get(key)
        if hit is not None and hit[0] is gene_names and len(hit[1]) == len(gene_names):
            return hit[1]
        ids = self.gene_ids(gene_names)
        # duplicated symbols: keep the first column only
        seen = set()
        for j, g in enumerate(gene_names):
            if ids[j] >= 0:
                if g in seen:
                    ids[j] = -1
                seen.add(g)
        self._gene_map_cache = {key: (gene_names, ids)}
        return ids

    # ------------------------------------------------------------------
    def tokenize(
        self,
        X,
        gene_names: Sequence[str],
        max_len: int = 1200,
        seed: int = 0,
        query_genes: Optional[Sequence[str]] = None,
        query_mode: str = "zero",
        cell_offset: int = 0,
    ) -> Dict[str, Tensor]:
        """scGPT preprocessing of RAW COUNTS ``X`` [cells x genes].

        normalize_total(1e4) -> log1p -> per-cell 51-bin quantile binning over the
        cell's non-zero in-vocab genes (bins 1..50) -> ``<cls>`` first (input value
        ``pad_value``, as upstream) -> if the cell has more than ``max_len - 1``
        expressed genes, sample ``max_len - 1`` of them without replacement -> pad.
        Deterministic given ``seed`` and the cell's absolute index
        (``cell_offset`` + row), i.e. independent of batch composition.

        query_genes: optional fixed panel appended as the LAST ``len(query_genes)``
        positions of every cell (same order as given). Panel genes are removed from
        the cell's ordinary ("expressed") block, so no gene appears twice, and
        ``max_len`` applies to the ordinary block only (L = 1 + n_expr + n_query).
        Input value at query positions:
          "zero"   : the true binned value (0 if the gene is not expressed in the cell)
          "masked" : scGPT's mask value (-1) for ALL panel genes, expressed or not
          "flag"   : scGPT generative-pretraining style: gene_emb + flag embedding
                     (no value) and attention isolation (no other token attends to a
                     query token, a query token attends to the ordinary tokens and
                     itself). Cell embedding / activations of ordinary tokens are
                     then identical to a run without the panel.
        Panel genes missing from the model vocab become padding (``query_valid``
        False); panel genes missing from ``gene_names`` count as not expressed.

        Returns dict of tensors on the model device:
          gene_ids [B, L] long, values [B, L] float (model input), target_values
          [B, L] float (true bin; pad_value at <cls>/pad), padding_mask [B, L] bool
          (True = pad), is_query [B, L] bool, flag_mask [B, L] bool, gene_cols
          [B, L] long (column of the token in ``gene_names``, -1 for <cls>/pad/absent),
          query_valid [n_query] bool.
        """
        if query_mode not in QUERY_MODES:
            raise ValueError(f"query_mode must be one of {QUERY_MODES}")
        if query_genes is not None and len(query_genes) == 0:
            query_genes = None
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
        B, G = X.shape
        if G != len(gene_names):
            raise ValueError(f"X has {G} columns but {len(gene_names)} gene names were given")
        gmap = self._gene_map(gene_names)
        totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float64)

        nq = 0
        if query_genes is not None:
            query_genes = list(query_genes)
            if len(set(query_genes)) != len(query_genes):
                raise ValueError("query_genes contains duplicates")
            nq = len(query_genes)
            q_ids = self.gene_ids(query_genes)
            q_valid = q_ids >= 0
            first_col = {}
            for j, g in enumerate(gene_names):
                if gmap[j] >= 0:
                    first_col.setdefault(g, j)
            q_cols = np.array([first_col.get(g, -1) if ok else -1
                               for g, ok in zip(query_genes, q_valid)], dtype=np.int64)
            col2q = np.full(G, -1, np.int64)
            col2q[q_cols[q_cols >= 0]] = np.nonzero(q_cols >= 0)[0]

        cells = []
        for i in range(B):
            lo, hi = X.indptr[i], X.indptr[i + 1]
            idx, dat = X.indices[lo:hi], X.data[lo:hi]
            keep = (dat > 0) & (gmap[idx] >= 0)
            idx, dat = idx[keep], dat[keep].astype(np.float64)
            order = np.argsort(idx, kind="stable")
            idx, dat = idx[order], dat[order]
            rng = np.random.default_rng([int(seed), int(cell_offset) + i])
            vals = np.log1p(dat / max(totals[i], 1e-12) * 1e4)
            bins = binning(vals, self.n_bins, rng)
            q_true = None
            if nq:
                q_true = np.zeros(nq, np.int64)
                qpos = col2q[idx]
                isq = qpos >= 0
                q_true[qpos[isq]] = bins[isq]
                idx, bins = idx[~isq], bins[~isq]
            if len(idx) > max_len - 1:
                sel = np.sort(rng.choice(len(idx), max_len - 1, replace=False))
                idx, bins = idx[sel], bins[sel]
            cells.append((idx, bins, q_true))

        n_expr = max(len(c[0]) for c in cells) if cells else 0
        L = 1 + n_expr + nq
        gene_ids = np.full((B, L), self.pad_id, np.int64)
        values = np.full((B, L), self.pad_value, np.float32)
        target = np.full((B, L), self.pad_value, np.float32)
        gene_cols = np.full((B, L), -1, np.int64)
        is_query = np.zeros((B, L), bool)
        gene_ids[:, 0] = self.cls_id
        for i, (idx, bins, q_true) in enumerate(cells):
            n = len(idx)
            gene_ids[i, 1:1 + n] = gmap[idx]
            values[i, 1:1 + n] = bins
            target[i, 1:1 + n] = bins
            gene_cols[i, 1:1 + n] = idx
            if nq:
                gene_ids[i, L - nq:] = np.where(q_valid, q_ids, self.pad_id)
                gene_cols[i, L - nq:] = q_cols
                target[i, L - nq:] = np.where(q_valid, q_true, self.pad_value)
                values[i, L - nq:] = target[i, L - nq:]
                is_query[i, L - nq:] = q_valid
        if nq and query_mode in ("masked", "flag"):
            values[is_query] = self.mask_value
        padding_mask = gene_ids == self.pad_id
        flag_mask = is_query if query_mode == "flag" else np.zeros_like(is_query)
        dev = self.device
        batch = {
            "gene_ids": torch.from_numpy(gene_ids).to(dev),
            "values": torch.from_numpy(values).to(dev),
            "target_values": torch.from_numpy(target).to(dev),
            "padding_mask": torch.from_numpy(padding_mask).to(dev),
            "is_query": torch.from_numpy(is_query).to(dev),
            "flag_mask": torch.from_numpy(flag_mask).to(dev),
            "gene_cols": torch.from_numpy(gene_cols).to(dev),
            "query_valid": torch.from_numpy(q_valid if nq else np.zeros(0, bool)).to(dev),
        }
        return batch

    # ------------------------------------------------------------------
    def forward(
        self,
        batch: Dict[str, Tensor],
        capture_layers: Sequence[int] = (),
        steer: Optional[Dict[int, SteerFn]] = None,
        return_expr: bool = True,
        amp: bool = False,
        grad: bool = False,
    ) -> Dict[str, object]:
        """Run the frozen model.

        capture_layers: block indices (0..n_layers-1) whose OUTPUT residual stream
          [B, L, D] is returned in ``acts`` (captured AFTER steering at that layer).
        steer: {layer_idx: fn}; fn(h), fn(h, padding_mask) or fn(h, padding_mask, batch)
          -> new h, applied to the output of block ``layer_idx`` before the next block
          (for the last layer: before the cell embedding / decoders).
        Returns: cell_emb [B, D]; acts {layer: [B, L, D]}; and if return_expr:
          expr [B, L] token (GEP/MLM ExprDecoder) prediction of the binned value at
          every position; cell_expr [B, L] MVC (cell-embedding-conditioned) prediction
          for the same genes.
        """
        capture = set(self._check_layers(capture_layers))
        steer = dict(steer) if steer else {}
        self._check_layers(steer.keys())
        m = self.model
        acts: Dict[int, Tensor] = {}

        def cb(i: int, h: Tensor) -> Tensor:
            if i in steer:
                h = call_steer(steer[i], h, batch)
            if i in capture:
                acts[i] = h if grad else h.detach()
            return h

        pad = batch["padding_mask"]
        flag = batch.get("flag_mask")
        with torch.set_grad_enabled(grad), torch.autocast(
            device_type=self.device.type, dtype=torch.float16 if self.device.type == "cuda" else torch.bfloat16,
            enabled=amp,
        ):
            h = m.embed(batch["gene_ids"], batch["values"], flag)
            attn_mask = m.build_attn_mask(pad, flag)
            h = m.run_blocks(h, attn_mask, cb)
            out: Dict[str, object] = {"cell_emb": h[:, 0, :], "acts": acts}
            if return_expr:
                out["expr"] = m.decoder(h)
                out["cell_expr"] = m.mvc_decoder(h[:, 0, :], m.encoder(batch["gene_ids"]))
        return out

    def predict_from_cell_emb(self, cell_emb: Tensor, gene_ids) -> Tensor:
        """MVC decoder: predicted binned expression [B, n_genes] of arbitrary vocab
        gene ids (1-D, shared across cells) from cell embeddings [B, D]."""
        gene_ids = torch.as_tensor(gene_ids, dtype=torch.long, device=self.device)
        cell_emb = torch.as_tensor(cell_emb, dtype=torch.float32, device=self.device)
        with torch.no_grad():
            return self.model.mvc_decoder(cell_emb, self.model.encoder(gene_ids))
