"""Shared interface for frozen single-cell foundation model wrappers.

Subclasses implement ``tokenize`` and ``forward``; ``extract`` (the convenience
loop used downstream) lives here.
"""
from __future__ import annotations

import inspect
from typing import Callable, Dict, Iterable, List, Optional, Sequence

import numpy as np
import scipy.sparse as sp
import torch
from torch import Tensor

SteerFn = Callable[..., Tensor]


def call_steer(fn: SteerFn, h: Tensor, batch: Dict[str, Tensor]) -> Tensor:
    """Call a steering function with 1, 2 or 3 positional args:
    ``fn(h)``, ``fn(h, padding_mask)`` or ``fn(h, padding_mask, batch)``.
    Must return a tensor of the same shape as ``h`` ([B, L, D])."""
    n = getattr(fn, "_scsteer_nargs", None)
    if n is None:
        try:
            params = [
                p
                for p in inspect.signature(fn).parameters.values()
                if p.kind in (p.POSITIONAL_ONLY, p.POSITIONAL_OR_KEYWORD) and p.default is p.empty
            ]
            has_var = any(
                p.kind is p.VAR_POSITIONAL for p in inspect.signature(fn).parameters.values()
            )
            n = 3 if has_var else max(1, min(3, len(params)))
        except (TypeError, ValueError):
            n = 1
        try:
            fn._scsteer_nargs = n
        except AttributeError:
            pass
    if n == 1:
        out = fn(h)
    elif n == 2:
        out = fn(h, batch["padding_mask"])
    else:
        out = fn(h, batch["padding_mask"], batch)
    if out.shape != h.shape:
        raise ValueError(f"steering fn returned shape {tuple(out.shape)}, expected {tuple(h.shape)}")
    return out.to(h.dtype)


def add_vector(vec, alpha: float = 1.0, positions: str = "all") -> SteerFn:
    """Steering fn that adds ``alpha * vec`` ([D] or [B, D]) to the residual stream.

    positions: "all" (every non-pad token), "cls" (position 0 only),
    "genes" (non-pad, non-cls tokens).
    """
    assert positions in ("all", "cls", "genes")

    def fn(h: Tensor, padding_mask: Tensor) -> Tensor:
        v = torch.as_tensor(vec, dtype=h.dtype, device=h.device) * alpha
        v = v[:, None, :] if v.dim() == 2 else v[None, None, :]
        where = ~padding_mask
        if positions == "cls":
            where = torch.zeros_like(padding_mask)
            where[:, 0] = True
        elif positions == "genes":
            where = where.clone()
            where[:, 0] = False
        return h + v * where.unsqueeze(-1).to(h.dtype)

    return fn


class FoundationModelWrapper:
    name: str
    n_layers: int
    d_model: int
    gene_names: List[str]
    device: torch.device
    has_cell_decoder: bool = False

    # ---- to implement -------------------------------------------------
    def tokenize(self, X, gene_names, max_len=1200, seed=0, query_genes=None,
                 query_mode="zero", cell_offset=0) -> Dict[str, Tensor]:
        raise NotImplementedError

    def forward(self, batch, capture_layers=(), steer=None, return_expr=True, amp=False,
                grad=False) -> Dict[str, object]:
        raise NotImplementedError

    def predict_from_cell_emb(self, cell_emb, gene_ids) -> Tensor:
        raise NotImplementedError(f"{self.name} has no cell-embedding-conditioned decoder")

    def gene_ids(self, genes: Sequence[str]) -> np.ndarray:
        raise NotImplementedError

    # ---- shared -------------------------------------------------------
    def _check_layers(self, layers: Iterable[int]) -> List[int]:
        layers = [int(l) for l in layers]
        for l in layers:
            if not 0 <= l < self.n_layers:
                raise ValueError(f"layer {l} out of range 0..{self.n_layers - 1}")
        return layers

    @torch.no_grad()
    def extract(
        self,
        X,
        gene_names: Sequence[str],
        layers: Sequence[int] = (),
        batch_size: int = 64,
        pool: str = "cls",
        steer: Optional[Dict[int, SteerFn]] = None,
        max_len: int = 1200,
        seed: int = 0,
        expr_genes: Optional[Sequence[str]] = None,
        query_genes: Optional[Sequence[str]] = None,
        query_mode: str = "zero",
        amp: bool = False,
        progress: bool = False,
    ) -> Dict[str, object]:
        """Run the model over all cells of ``X`` (raw counts [cells x genes]).

        Returns a dict of numpy arrays:
          cell_emb                [N, D]  final-layer <cls> embedding (unnormalised)
          acts                    {layer: [N, D]} pooled residual stream after block ``layer``
                                  (pool="cls" or "mean"; for pool="both" this is the cls pooling)
          acts_cls / acts_mean    {layer: [N, D]} (whichever of the two were requested)
          n_tokens                [N] number of non-pad, non-query input tokens (incl. <cls>)
        if expr_genes is given (decoder outputs aligned to that gene list,
        NaN where the gene is not among the cell's input tokens):
          expr                    [N, len(expr_genes)] token-decoder prediction
          expr_input              [N, len(expr_genes)] input value the model saw (binned / rank)
          expr_target             [N, len(expr_genes)] true binned value of the token
          expr_cell               [N, len(expr_genes)] cell-emb decoder prediction (dense, no NaN
                                  except genes missing from the vocab); only if has_cell_decoder
        if query_genes is given (dense, NaN only for genes missing from the model vocab):
          pred_query              [N, n_query] token-decoder prediction at the query positions
          pred_query_cell         [N, n_query] cell-emb decoder prediction; only if has_cell_decoder
          query_target            [N, n_query] true binned value (0 = not expressed)
        Steering functions see one batch at a time (h is [B, L, D]).
        """
        assert pool in ("cls", "mean", "both")
        layers = self._check_layers(layers)
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
        N = X.shape[0]
        gene_names = list(gene_names)
        want_cls, want_mean = pool in ("cls", "both"), pool in ("mean", "both")
        D = self.d_model
        res: Dict[str, object] = {"cell_emb": np.zeros((N, D), np.float32),
                                  "n_tokens": np.zeros(N, np.int64)}
        if want_cls:
            res["acts_cls"] = {l: np.zeros((N, D), np.float32) for l in layers}
        if want_mean:
            res["acts_mean"] = {l: np.zeros((N, D), np.float32) for l in layers}
        res["acts"] = res["acts_cls"] if want_cls else res["acts_mean"]

        if expr_genes is not None:
            expr_genes = list(expr_genes)
            first_col = {}
            for j, g in enumerate(gene_names):
                first_col.setdefault(g, j)
            col2e = np.full(len(gene_names) + 1, -1, np.int64)  # last slot: col == -1
            for j, g in enumerate(expr_genes):
                if g in first_col:
                    col2e[first_col[g]] = j
            for k in ("expr", "expr_input", "expr_target"):
                res[k] = np.full((N, len(expr_genes)), np.nan, np.float32)
            if self.has_cell_decoder:
                e_ids = self.gene_ids(expr_genes)
                e_ok = e_ids >= 0
                e_ids_t = torch.as_tensor(e_ids[e_ok], device=self.device)
                res["expr_cell"] = np.full((N, len(expr_genes)), np.nan, np.float32)
        if query_genes is not None:
            nq = len(query_genes)
            res["pred_query"] = np.full((N, nq), np.nan, np.float32)
            res["query_target"] = np.full((N, nq), np.nan, np.float32)
            if self.has_cell_decoder:
                res["pred_query_cell"] = np.full((N, nq), np.nan, np.float32)

        starts = range(0, N, batch_size)
        if progress:
            from tqdm import tqdm

            starts = tqdm(starts, desc=f"{self.name} extract")
        for s in starts:
            e = min(N, s + batch_size)
            batch = self.tokenize(X[s:e], gene_names, max_len=max_len, seed=seed,
                                  query_genes=query_genes, query_mode=query_mode, cell_offset=s)
            need_expr = expr_genes is not None or query_genes is not None
            out = self.forward(batch, capture_layers=layers, steer=steer,
                               return_expr=need_expr, amp=amp)
            res["cell_emb"][s:e] = out["cell_emb"].float().cpu().numpy()
            pad, isq = batch["padding_mask"], batch["is_query"]
            res["n_tokens"][s:e] = (~pad & ~isq).sum(1).cpu().numpy()
            if want_mean:
                w = (~pad & ~isq)
                w[:, 0] = False  # exclude <cls>
                if "special_mask" in batch:  # UCE: also exclude chromosome marker tokens
                    w = w & ~batch["special_mask"]
                w = w.unsqueeze(-1).float()
                denom = w.sum(1).clamp(min=1.0)
            for l in layers:
                h = out["acts"][l].float()
                if want_cls:
                    res["acts_cls"][l][s:e] = h[:, 0].cpu().numpy()
                if want_mean:
                    res["acts_mean"][l][s:e] = ((h * w).sum(1) / denom).cpu().numpy()
            if expr_genes is not None:
                cols = batch["gene_cols"].cpu().numpy()
                ecol = col2e[cols]  # -1 -> last slot -> -1
                rr, pp = np.nonzero(ecol >= 0)
                for key, src in (("expr", out["expr"]), ("expr_input", batch["values"]),
                                 ("expr_target", batch["target_values"])):
                    res[key][s:e][rr, ecol[rr, pp]] = src.float().cpu().numpy()[rr, pp]
                if self.has_cell_decoder:
                    pc = self.predict_from_cell_emb(out["cell_emb"], e_ids_t)
                    res["expr_cell"][s:e][:, e_ok] = pc.float().cpu().numpy()
            if query_genes is not None:
                nq = len(query_genes)
                qvalid = batch["query_valid"].cpu().numpy()
                res["pred_query"][s:e][:, qvalid] = out["expr"][:, -nq:].float().cpu().numpy()[:, qvalid]
                res["query_target"][s:e][:, qvalid] = batch["target_values"][:, -nq:].cpu().numpy()[:, qvalid]
                if self.has_cell_decoder:
                    qids = batch["gene_ids"][0, -nq:][batch["query_valid"]]
                    pc = self.predict_from_cell_emb(out["cell_emb"], qids)
                    res["pred_query_cell"][s:e][:, qvalid] = pc.float().cpu().numpy()
        return res
