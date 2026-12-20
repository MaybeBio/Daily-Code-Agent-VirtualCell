"""Frozen TranscriptFormer (Pearce et al., CZI; tf-sapiens checkpoint) behind the scsteer wrapper interface.

Model facts that shape the wrapper (all taken from upstream ``transcriptformer`` 0.6.1, see
``transcriptformer_arch.py``):

  * Input is a "cell sentence" of the EXPRESSED genes only (Ensembl-id vocabulary, frozen ESM-2
    protein embedding per gene -> MLP), in the column order of the data matrix (upstream inference
    config: ``sort_genes: false``, ``randomize_genes: false``), raw counts clipped at 30.
    Counts do not enter the token embedding: they enter every attention layer as an additive
    bias ``log1p(count_kv)`` on the key ("count-aware attention"), followed by a tanh soft-cap.
  * The model is autoregressive: the transformer input is the right-shifted sentence
    ``[START, g_0, ..., g_{n-1}]`` under a CAUSAL mask, preceded by one auxiliary assay token.
    Position layout exposed by this wrapper (assay token handled internally, never exposed):

        position 0      [START]   (count 1)  -- plays the role of the <cls> slot in the pipeline
        position j>=1   gene g_{j-1} with its count; its residual has seen genes g_0..g_{j-1}
        then [PAD]

    Upstream keeps 2047 gene tokens and feeds START + the first 2046, so at most 2046 genes are
    inputs; ``max_len`` here counts positions incl. START and is capped at 2047.
  * Standard cell embedding (upstream ``mean_embeddings(..., include_masked=True)``): the SUM of
    the final-layer states over non-pad positions (START included, assay token excluded) divided
    by the fixed sequence length 2047 -- i.e. (n_valid / 2047) x the mean over valid tokens, so its
    norm grows with the number of expressed genes (T-cell data: norm 9.8 for resting vs 19.8 for
    activated cells, r = 0.997 with the token count). ``pool="upstream"`` reproduces this exactly
    (verified against upstream's reference embeddings, scripts/slurm/tf_verify_extra.py);
    the DEFAULT here is ``pool="mean"``, the mean over valid positions: the same vector up to the
    per-cell scalar 2047 / n_valid (so identical under cosine similarity), without the
    sequence-length factor that an additive steering vector could trivially imitate.
  * Expression readout (``has_cell_decoder = True``, ``predict_from_cell_emb``): the checkpoint has no decoder
    TRAINED on a pooled cell embedding. Its count head predicts the count of the NEXT gene from
    [h_{j-1} ; gene embedding] (softmax over the sentence x total count; exposed per position as ``expr`` by
    ``forward(return_expr=True)``). Because that head takes the gene embedding as a query, it can be evaluated
    for ANY gene from the mean-pooled final state: ``predict_from_cell_emb`` = log-softmax over the queried
    genes of mu([cell_emb ; gene_emb(g)]). This is an off-distribution use of the pretrained head (pooled
    instead of per-position state), validated on unsteered cells in scripts/tf_readout_validate.py
    (pbmc3k marker AUROC 0.98, 15/15 markers; T-cell activated-vs-resting Spearman with measured logFC
    0.59-0.61, 0.63-0.65 length-capped). The gene-identity head on the pooled state failed the same
    validation (Spearman 0.06) and is kept only as ``cell_readout="gene_head"``.

Deviations from upstream preprocessing (both configurable):
  * ``truncate="random"`` (default): a cell with more than ``max_len - 1`` expressed in-vocab genes
    gets a seeded uniformly random subset (kept in column order) instead of upstream's first-N in
    column order, which for a chromosome-ordered matrix would always drop the same genes. Cells
    below the cap are tokenised exactly as upstream. ``truncate="head"`` is upstream-exact.
  * ``assay="unknown"`` (default): the auxiliary assay token is the masked "unknown" token, which
    is what upstream produces for an assay label outside its vocabulary. Pass e.g.
    ``assay="10x 3' v2"`` (or set ``m.assay``) to condition on a known assay.
"""
from __future__ import annotations

import json
from pathlib import Path
from typing import Dict, List, Optional, Sequence

import numpy as np
import scipy.sparse as sp
import torch
from torch import Tensor

from .base import FoundationModelWrapper, SteerFn, call_steer
from .transcriptformer_arch import TranscriptformerNet


class TranscriptFormerWrapper(FoundationModelWrapper):
    name = "transcriptformer"
    has_cell_decoder = True  # count head queried from the pooled state; see module docstring
    eos_id = None  # no <eos>; position 0 is [START]
    clip_counts = 30.0  # upstream inference default (data_config.clip_counts)

    def __init__(self, model_dir: str | Path, device: str | torch.device = "cuda", variant: str = "tf_sapiens",
                 pool: str = "mean", truncate: str = "random", assay: str = "unknown"):
        import h5py

        assert pool in ("upstream", "mean") and truncate in ("random", "head")
        model_dir = Path(model_dir)
        self.model_dir, self.variant = model_dir, variant
        ckpt = model_dir / variant
        cfg = json.loads((ckpt / "config.json").read_text())["model"]
        mc, dc = cfg["model_config"], cfg["data_config"]
        self.config = cfg
        self.pool, self.truncate, self.assay = pool, truncate, assay
        # ---- vocabulary: special tokens, then the keys of the ESM-2 embedding file, in file order
        special = list(dc["special_tokens"])
        with h5py.File(ckpt / "vocabs" / dc["esm2_mappings"][0], "r") as f:
            ens_ids = [k.decode("utf-8") for k in f["keys"][:]]
        self.vocab: Dict[str, int] = {t: i for i, t in enumerate(special)}
        for g in ens_ids:
            self.vocab.setdefault(g, len(self.vocab))
        self.pad_id, self.start_id = self.vocab["[PAD]"], self.vocab["[START]"]
        self.n_special = len(special)
        self.aux_vocab: Dict[str, int] = json.loads((ckpt / "vocabs" / "assay_vocab.json").read_text())
        self.aux_unknown = self.aux_vocab["unknown"]
        # ---- gene symbol -> Ensembl id (built by scripts/setup_transcriptformer.py)
        self.symbol_to_ensembl: Dict[str, str] = {}
        self.symbol_to_token: Dict[str, int] = {}
        with open(model_dir / "symbol2ensembl.tsv") as f:
            next(f)
            for line in f:
                sym, ens = line.rstrip("\n").split("\t")[:2]
                tok = self.vocab.get(ens)
                if tok is not None:
                    self.symbol_to_ensembl[sym] = ens
                    self.symbol_to_token[sym] = tok
        for ens in ens_ids:  # Ensembl ids are accepted directly as gene names too
            self.symbol_to_token.setdefault(ens, self.vocab[ens])
        self.gene_names: List[str] = list(self.symbol_to_ensembl)
        # ---- weights
        self.device = torch.device(device)
        sd = torch.load(ckpt / "model_weights.pt", weights_only=True, map_location="cpu")
        n_tok, esm_dim = sd["gene_embeddings.embedding.weight"].shape
        if n_tok != len(self.vocab):
            raise ValueError(f"vocabulary size {len(self.vocab)} != embedding rows {n_tok}")
        net = TranscriptformerNet(n_tok, esm_dim, mc, aux_sizes={"assay": len(self.aux_vocab)},
                                  gene_id_head=cfg["loss_config"]["gene_id_loss_weight"] > 0)
        info = net.load_state_dict(sd, strict=False)
        self.load_report = {"missing_keys": list(info.missing_keys), "unexpected_keys": list(info.unexpected_keys),
                            "n_tensors": len(sd), "weights": str(ckpt / "model_weights.pt")}
        del sd
        net.eval().requires_grad_(False).to(self.device)
        self.model = net
        self.n_layers, self.d_model = mc["num_layers"], mc["embed_dim"]
        self.seq_len = int(mc["seq_len"])  # 2047 positions: START + 2046 genes
        self.max_positions = self.seq_len
        self.cache_prefix = True  # see forward()
        self._prefix_cache: Optional[tuple] = None
        self._gene_map_cache: Dict[int, tuple] = {}

    # ------------------------------------------------------------------ vocabulary
    def gene_ids(self, genes: Sequence[str]) -> np.ndarray:
        s2t = self.symbol_to_token
        return np.array([s2t.get(g, -1) for g in genes], dtype=np.int64)

    def _gene_map(self, gene_names):
        key = id(gene_names)
        hit = self._gene_map_cache.get(key)
        if hit is not None and hit[0] is gene_names:
            return hit[1]
        ids = self.gene_ids(gene_names)
        seen = set()
        for j in range(len(ids)):  # several symbols may map to one Ensembl id: keep the first column
            if ids[j] >= 0:
                if ids[j] in seen:
                    ids[j] = -1
                else:
                    seen.add(ids[j])
        self._gene_map_cache = {key: (gene_names, ids)}
        return ids

    def mapping_report(self, gene_names: Sequence[str], X=None) -> Dict[str, float]:
        """Fraction of ``gene_names`` (and, if ``X`` is given, of counts / detections) that reach the model."""
        ok = self._gene_map(list(gene_names)) >= 0
        rep = {"n_genes": int(len(ok)), "n_mapped": int(ok.sum()), "frac_genes": float(ok.mean())}
        if X is not None:
            X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
            tot = np.asarray(X.sum(0)).ravel()
            det = np.asarray((X > 0).sum(0)).ravel()
            rep["frac_counts"] = float(tot[ok].sum() / max(tot.sum(), 1))
            rep["frac_detections"] = float(det[ok].sum() / max(det.sum(), 1))
        return rep

    # ------------------------------------------------------------------ native expression readouts
    # The checkpoint has exactly two output heads (see transcriptformer_arch.py):
    #   gene_id_head  MLP(h_j) -> logits over the 23,830-token vocabulary: identity of the NEXT gene (softmax / CE);
    #   mu            gene bias + MLP([h_j ; gene_emb(g)]) -> one logit for gene g; upstream turns the logits of a
    #                 cell's sentence into mean counts by softmax over the sentence x the cell's total count.
    # Both are trained on per-position states h_j. Applying them to the mean-pooled final state (= ``cell_emb``
    # under pool="mean") is an off-distribution use of the pretrained heads, validated empirically in
    # scripts/tf_readout_validate.py. ``cell_readout`` selects which one ``predict_from_cell_emb`` uses.
    cell_readout = "count_head"

    def gene_head_logprobs(self, h: Tensor, gene_ids) -> Tensor:
        """gene_id_head on states ``h`` [..., D]: log-softmax over the full vocabulary, returned for ``gene_ids``."""
        gene_ids = torch.as_tensor(gene_ids, dtype=torch.long, device=self.device)
        with torch.no_grad():
            lp = torch.log_softmax(self.model.gene_id_head(h.float()), dim=-1)
        return lp[..., gene_ids]

    def count_head_logits(self, h: Tensor, gene_ids) -> Tensor:
        """Count head ``mu`` for states ``h`` [B, D] and query genes ``gene_ids`` [P] -> logits [B, P]
        (= mu.logits(cat([h, gene_emb(g)]), g) for every (cell, gene) pair; the first Linear is evaluated as
        W[:, :D] h + W[:, D:] e + b, which is the same arithmetic without materialising [B, P, 2D])."""
        net = self.model
        gene_ids = torch.as_tensor(gene_ids, dtype=torch.long, device=self.device)
        with torch.no_grad():
            h = h.float()
            lin0, rest = net.mu.mlp.layers[0], net.mu.mlp.layers[1:]
            D = h.shape[-1]
            a = h @ lin0.weight[:, :D].t()  # [B, H]
            e = net.gene_embeddings(gene_ids).float() @ lin0.weight[:, D:].t() + lin0.bias  # [P, H]
            gb = net.mu.gene_embedding(gene_ids).squeeze(-1)  # [P]
            out = torch.empty((h.shape[0], len(gene_ids)), dtype=torch.float32, device=h.device)
            for s in range(0, len(gene_ids), 2048):
                out[:, s:s + 2048] = rest(a[:, None, :] + e[None, s:s + 2048]).squeeze(-1) + gb[s:s + 2048]
        return out

    def predict_from_cell_emb(self, cell_emb, gene_ids) -> Tensor:
        """Native expression readout [B, n_genes] for vocabulary ids ``gene_ids`` (1-D, shared across cells) from
        the mean-pooled final state. ``cell_readout``: "count_head" = count-head logits with each gene's
        embedding as query, log-softmax over the queried genes (log expression share within the panel; the
        pretrained link is a softmax over the genes of a sentence); "gene_head" = gene-identity log-probability."""
        cell_emb = torch.as_tensor(cell_emb, dtype=torch.float32, device=self.device)
        if self.cell_readout == "gene_head":
            return self.gene_head_logprobs(cell_emb, gene_ids)
        return torch.log_softmax(self.count_head_logits(cell_emb, gene_ids), dim=-1)

    # ------------------------------------------------------------------ tokenise
    def tokenize(self, X, gene_names, max_len: int = 2047, seed: int = 0, query_genes=None,
                 query_mode: str = "zero", cell_offset: int = 0, assay=None) -> Dict[str, Tensor]:
        """RAW COUNTS ``X`` [cells x genes] (``gene_names``: symbols or Ensembl ids) -> batch dict.

        Per cell: expressed in-vocabulary genes in column order; if there are more than
        ``min(max_len, 2047) - 1`` of them, a subset is kept (``self.truncate``: "random" = seeded by
        (seed, cell_offset + row), "head" = first N as upstream). ``values`` are the counts clipped at 30
        (1 at [START], 0 at pad) -- the model sees them only through the attention bias.
        ``assay``: None (use ``self.assay``), one label, or one label per cell.
        """
        if query_genes is not None and len(query_genes) > 0:
            raise NotImplementedError("query_genes is not supported for TranscriptFormer (expressed genes only)")
        cap = min(int(max_len), self.seq_len) - 1
        X = X.tocsr() if sp.issparse(X) else sp.csr_matrix(np.asarray(X))
        B, G = X.shape
        if G != len(gene_names):
            raise ValueError(f"X has {G} columns but {len(gene_names)} gene names were given")
        gmap = self._gene_map(gene_names)
        cells = []
        for i in range(B):
            lo, hi = X.indptr[i], X.indptr[i + 1]
            idx, dat = X.indices[lo:hi], X.data[lo:hi]
            keep = (dat > 0) & (gmap[idx] >= 0)
            idx, dat = idx[keep], dat[keep]
            order = np.argsort(idx, kind="stable")
            idx, dat = idx[order], dat[order]
            if len(idx) > cap:
                if self.truncate == "head":
                    sel = np.arange(cap)
                else:
                    rng = np.random.default_rng([int(seed), int(cell_offset) + i])
                    sel = np.sort(rng.choice(len(idx), cap, replace=False))
                idx, dat = idx[sel], dat[sel]
            cells.append((idx, dat))
        L = 1 + max((len(c[0]) for c in cells), default=0)
        gene_ids = np.full((B, L), self.pad_id, np.int64)
        values = np.zeros((B, L), np.float32)
        gene_cols = np.full((B, L), -1, np.int64)
        gene_ids[:, 0] = self.start_id
        values[:, 0] = 1.0
        for i, (idx, dat) in enumerate(cells):
            n = len(idx)
            gene_ids[i, 1:1 + n] = gmap[idx]
            values[i, 1:1 + n] = np.minimum(dat, self.clip_counts)
            gene_cols[i, 1:1 + n] = idx
        assay = self.assay if assay is None else assay
        labels = [assay] * B if isinstance(assay, str) else list(assay)
        aux = np.array([self.aux_vocab.get(str(a), self.aux_unknown) for a in labels], np.int64)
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
            "aux_ids": torch.from_numpy(aux).to(dev),
        }

    # ------------------------------------------------------------------ forward
    def _inputs(self, batch):
        net = self.model
        ids, pad = batch["gene_ids"], batch["padding_mask"]
        B, L = ids.shape
        aux = batch.get("aux_ids")
        if aux is None:
            aux = torch.full((B,), self.aux_unknown, dtype=torch.long, device=ids.device)
        x = torch.cat([net.aux_embeddings["assay"](aux)[:, None, :], net.gene_embeddings(ids)], dim=1)
        counts = torch.cat([torch.ones((B, 1), dtype=batch["values"].dtype, device=ids.device), batch["values"]], 1)
        bias = torch.log1p(counts.float() + net.log_counts_eps)  # per KEY position
        valid = torch.cat([(aux != self.aux_unknown)[:, None], ~pad], dim=1)  # [B, 1 + L]
        causal = torch.ones((L + 1, L + 1), dtype=torch.bool, device=ids.device).tril_()
        allowed = (valid[:, None, :] & causal[None]).unsqueeze(1)  # [B, 1, Q, K]
        # a masked ("unknown") assay token can attend to nothing; let it attend to itself so the row is
        # finite. Nothing ever reads that position (it is masked as a key and stripped from the outputs).
        allowed[:, :, 0, 0] = True
        return x, bias, allowed

    def forward(self, batch, capture_layers: Sequence[int] = (), steer: Optional[Dict[int, SteerFn]] = None,
                return_expr: bool = True, amp: bool = False, grad: bool = False) -> Dict[str, object]:
        """Same contract as ``ScGPTWrapper.forward``.

        acts[i] [B, L, D] = residual stream after transformer block i at the positions of ``gene_ids``
        (the internal assay token is stripped). Blocks are iterated here; ``steer[i]`` is applied to the
        output of block i (same view: the assay token is never steered) before it is captured / passed on.
        ``cell_emb`` = pooled final-layer states, see module docstring (``self.pool``).
        ``expr`` [B, L] (if return_expr): the model's count head, i.e. the predicted count of the gene at
        position j given the genes before it (0 at [START] / pad).

        Prefix cache (``self.cache_prefix``, no-grad only): when the same ``batch`` object is passed again
        with a single steered layer k and no captured layers, the (unsteered) output of block k is reused
        instead of recomputing blocks 0..k -- the steering function itself is always applied afresh.
        """
        capture = set(self._check_layers(capture_layers))
        steer = dict(steer) if steer else {}
        self._check_layers(steer.keys())
        net = self.model
        layers = net.transformer_encoder.encoder_layers
        ids, pad = batch["gene_ids"], batch["padding_mask"]
        acts: Dict[int, Tensor] = {}
        use_cache = self.cache_prefix and not grad and len(steer) == 1 and not capture
        k = next(iter(steer)) if use_cache else None
        with torch.set_grad_enabled(grad), torch.autocast(
            device_type=self.device.type, dtype=torch.float16 if self.device.type == "cuda" else torch.bfloat16,
            enabled=amp,
        ):
            x, bias, allowed = self._inputs(batch)
            h, resume = x, None
            if use_cache:
                c = self._prefix_cache
                if c is not None and c[0] is batch and c[1] == (k, bool(amp)):
                    resume = c[2]  # output of block k, before steering
                else:
                    self._prefix_cache = None
            for i in range(self.n_layers):
                if resume is not None and i < k:
                    continue
                if resume is not None and i == k:
                    h = resume
                else:
                    h = layers[i](h, bias, allowed, net.softcap)
                    if use_cache and i == k:
                        self._prefix_cache = (batch, (k, bool(amp)), h)
                if i in steer:
                    h = torch.cat([h[:, :1], call_steer(steer[i], h[:, 1:], batch)], dim=1)
                if i in capture:
                    acts[i] = h[:, 1:] if grad else h[:, 1:].detach()
            g = h[:, 1:]
            w = (~pad).unsqueeze(-1).to(g.dtype)
            denom = float(self.seq_len) if self.pool == "upstream" else w.sum(1).clamp(min=1.0)
            out: Dict[str, object] = {"cell_emb": (g.float() * w.float()).sum(1) / denom, "acts": acts}
            if return_expr:
                B, L = ids.shape
                expr = torch.zeros((B, L), dtype=torch.float32, device=ids.device)
                if L > 1:
                    cond = torch.cat([g[:, :-1], net.gene_embeddings(ids[:, 1:])], dim=-1)
                    logit = net.mu.logits(cond, ids[:, 1:]).float()
                    logit = logit.masked_fill(pad[:, 1:], float("-inf"))
                    if net.mu_link_fn == "softmax":
                        mu = torch.softmax(logit, dim=1) * batch["values"][:, 1:].sum(1, keepdim=True)
                    else:
                        raise NotImplementedError(f"mu_link_fn {net.mu_link_fn}")
                    expr[:, 1:] = torch.nan_to_num(mu)
                out["expr"] = expr
        return out
