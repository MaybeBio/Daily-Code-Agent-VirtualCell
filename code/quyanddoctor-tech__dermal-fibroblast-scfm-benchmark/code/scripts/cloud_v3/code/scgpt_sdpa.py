"""Pure PyTorch 2.x SDPA scGPT backbone + sequence preparation.
Extracted from the validated v1 loader (153/153 backbone tensors, no scgpt/torchtext/flash-attn).
"""
from __future__ import annotations
import json, os
from typing import Dict, List, Optional, Tuple
import numpy as np, pandas as pd, scipy.sparse as sp, torch, torch.nn as nn, torch.nn.functional as F
from torch.utils.data import Dataset
class ScGPTGeneEncoder(nn.Module):
    def __init__(self, num_embeddings: int, embedding_dim: int, padding_idx: int):
        super().__init__()
        self.embedding = nn.Embedding(num_embeddings, embedding_dim, padding_idx=padding_idx)
        self.enc_norm = nn.LayerNorm(embedding_dim)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        return self.enc_norm(self.embedding(x))


class ScGPTContinuousValueEncoder(nn.Module):
    def __init__(self, d_model: int, dropout: float = 0.2, max_value: float = 512.0):
        super().__init__()
        self.dropout = nn.Dropout(dropout)
        self.linear1 = nn.Linear(1, d_model)
        self.activation = nn.ReLU()
        self.linear2 = nn.Linear(d_model, d_model)
        self.norm = nn.LayerNorm(d_model)
        self.max_value = max_value

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        x = x.unsqueeze(-1)
        x = torch.clamp(x, max=self.max_value)
        x = self.activation(self.linear1(x))
        x = self.linear2(x)
        x = self.norm(x)
        return self.dropout(x)


class ScGPTSDPAAttention(nn.Module):
    """Parameter names (`Wqkv`, `out_proj`) match scGPT FlashMHA 1:1."""

    def __init__(self, d_model: int, nhead: int, dropout: float = 0.2):
        super().__init__()
        assert d_model % nhead == 0
        self.d_model = d_model
        self.nhead = nhead
        self.head_dim = d_model // nhead
        self.dropout = dropout
        self.Wqkv = nn.Linear(d_model, 3 * d_model)
        self.out_proj = nn.Linear(d_model, d_model)

    def forward(
        self,
        x: torch.Tensor,
        src_key_padding_mask: Optional[torch.Tensor] = None,
    ) -> torch.Tensor:
        B, S, D = x.shape
        qkv = self.Wqkv(x).view(B, S, 3, self.nhead, self.head_dim)
        q = qkv[:, :, 0].transpose(1, 2)  # (B, H, S, head_dim)
        k = qkv[:, :, 1].transpose(1, 2)
        v = qkv[:, :, 2].transpose(1, 2)

        attn_mask = None
        if src_key_padding_mask is not None and src_key_padding_mask.any():
            # SDPA boolean mask: True means ATTEND, False means MASK OUT
            keep = ~src_key_padding_mask.bool()  # (B, S)
            attn_mask = keep[:, None, None, :]  # (B, 1, 1, S) broadcasts to (B, H, S, S)

        drop_p = self.dropout if self.training else 0.0
        out = F.scaled_dot_product_attention(q, k, v, attn_mask=attn_mask, dropout_p=drop_p)
        out = out.transpose(1, 2).contiguous().view(B, S, D)
        return self.out_proj(out)


class ScGPTBlock(nn.Module):
    """Exact Post-LN ReLU FlashTransformerEncoderLayer matching scGPT_human weights."""

    def __init__(self, d_model: int, nhead: int, d_hid: int, dropout: float = 0.2, norm_scheme: str = "post"):
        super().__init__()
        self.self_attn = ScGPTSDPAAttention(d_model, nhead, dropout=dropout)
        self.linear1 = nn.Linear(d_model, d_hid)
        self.dropout = nn.Dropout(dropout)
        self.linear2 = nn.Linear(d_hid, d_model)
        self.norm1 = nn.LayerNorm(d_model, eps=1e-5)
        self.norm2 = nn.LayerNorm(d_model, eps=1e-5)
        self.dropout1 = nn.Dropout(dropout)
        self.dropout2 = nn.Dropout(dropout)
        self.norm_scheme = norm_scheme

    def forward(self, src: torch.Tensor, src_key_padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        if self.norm_scheme == "pre":
            x = self.norm1(src)
            src = src + self.dropout1(self.self_attn(x, src_key_padding_mask))
            x = self.norm2(src)
            src = src + self.dropout2(self.linear2(self.dropout(F.relu(self.linear1(x)))))
            return src
        else:
            src = self.norm1(src + self.dropout1(self.self_attn(src, src_key_padding_mask)))
            src = self.norm2(src + self.dropout2(self.linear2(self.dropout(F.relu(self.linear1(src))))))
            return src


class ScGPTTransformerEncoder(nn.Module):
    def __init__(self, nlayers: int, d_model: int, nhead: int, d_hid: int, dropout: float, norm_scheme: str = "post"):
        super().__init__()
        self.layers = nn.ModuleList(
            [ScGPTBlock(d_model, nhead, d_hid, dropout=dropout, norm_scheme=norm_scheme) for _ in range(nlayers)]
        )

    def forward(self, x: torch.Tensor, src_key_padding_mask: Optional[torch.Tensor] = None) -> torch.Tensor:
        for layer in self.layers:
            x = layer(x, src_key_padding_mask=src_key_padding_mask)
        return x


class ScGPTClassifier(nn.Module):
    def __init__(
        self,
        ntokens: int,
        d_model: int,
        nhead: int,
        d_hid: int,
        nlayers: int,
        num_classes: int,
        pad_id: int,
        dropout: float = 0.2,
        n_layers_cls: int = 3,
        pool: str = "cls",
        norm_scheme: str = "post",
    ):
        super().__init__()
        self.d_model = d_model
        self.nlayers = nlayers
        self.pool = pool
        self.encoder = ScGPTGeneEncoder(ntokens, d_model, padding_idx=pad_id)
        self.value_encoder = ScGPTContinuousValueEncoder(d_model, dropout=dropout)
        self.transformer_encoder = ScGPTTransformerEncoder(
            nlayers=nlayers,
            d_model=d_model,
            nhead=nhead,
            d_hid=d_hid,
            dropout=dropout,
            norm_scheme=norm_scheme,
        )

        # Official scGPT ClsDecoder structure (3-layer MLP with ReLU + LayerNorm)
        cls_layers: List[nn.Module] = []
        for _ in range(max(1, n_layers_cls - 1)):
            cls_layers.extend([nn.Linear(d_model, d_model), nn.ReLU(), nn.LayerNorm(d_model), nn.Dropout(dropout)])
        cls_layers.append(nn.Linear(d_model, num_classes))
        self.cls_decoder = nn.Sequential(*cls_layers)

    def load_pretrained_backbone(self, ckpt_path: str) -> Dict:
        ckpt = torch.load(ckpt_path, map_location="cpu", weights_only=True)
        backbone_prefixes = ("encoder.", "value_encoder.", "transformer_encoder.")
        backbone_sd = {k: v for k, v in ckpt.items() if k.startswith(backbone_prefixes)}

        own_sd = self.state_dict()
        own_backbone_keys = {k for k in own_sd if k.startswith(backbone_prefixes)}
        missing_in_ckpt = sorted(own_backbone_keys - set(backbone_sd.keys()))
        unexpected_in_ckpt = sorted(set(backbone_sd.keys()) - own_backbone_keys)
        assert len(missing_in_ckpt) == 0, f"Missing backbone weights in scGPT ckpt: {missing_in_ckpt[:10]}"
        assert len(unexpected_in_ckpt) == 0, f"Unexpected backbone weights in scGPT ckpt: {unexpected_in_ckpt[:10]}"

        for k, v in backbone_sd.items():
            assert own_sd[k].shape == v.shape, f"Shape mismatch for {k}: {own_sd[k].shape} vs {v.shape}"

        self.load_state_dict(backbone_sd, strict=False)
        return {
            "loaded_backbone_tensors": len(backbone_sd),
            "total_ckpt_tensors": len(ckpt),
            "skipped_pretrain_head_tensors": len(ckpt) - len(backbone_sd),
        }

    def forward(
        self,
        gene_ids: torch.Tensor,
        values: torch.Tensor,
        src_key_padding_mask: torch.Tensor,
    ) -> torch.Tensor:
        h = self.encoder(gene_ids) + self.value_encoder(values)
        h = self.transformer_encoder(h, src_key_padding_mask=src_key_padding_mask)
        if self.pool == "cls":
            cell_emb = h[:, 0, :]
        else:
            keep = (~src_key_padding_mask).unsqueeze(-1).to(h.dtype)
            # exclude <cls> at pos 0 if mean pooling non-zero genes
            keep[:, 0, :] = 0.0
            cell_emb = (h * keep).sum(dim=1) / keep.sum(dim=1).clamp(min=1.0)
        return self.cls_decoder(cell_emb)


# ---------------------------------------------------------------------------
# Preprocessing: Ensembl -> Symbol + Per-cell 51-bin Quantile Binning
# ---------------------------------------------------------------------------

def prepare_scgpt_sequences(
    adata,
    vocab_path: str,
    gene_info_path: str,
    n_bins: int = 51,
    max_seq_len: int = 1200,
) -> Tuple[List[Tuple[np.ndarray, np.ndarray]], Dict]:
    """
    Map genes to scGPT vocab, apply per-cell normalize_total(1e4) + log1p +
    per-cell quantile binning into [1..n_bins], and store per-cell non-zero
    (gene_ids, binned_values) sorted descending by expression, capped at max_seq_len-1
    (reserving slot 0 for `<cls>`).
    """
    with open(vocab_path, "r", encoding="utf-8") as f:
        vocab: Dict[str, int] = json.load(f)

    pad_id = int(vocab["<pad>"])
    cls_id = int(vocab["<cls>"])

    X = adata.X
    if not sp.issparse(X):
        X = sp.csr_matrix(X)
    else:
        X = X.tocsr()

    gene_totals = np.asarray(X.sum(axis=0)).ravel().astype(np.float64)

    # Translate var_names (ENSG in fib.h5ad) -> Symbol via gene_info.csv
    gi = pd.read_csv(gene_info_path)
    ens_to_sym = dict(zip(gi["feature_id"].astype(str), gi["feature_name"].astype(str)))

    # Map each column to vocab_id; deduplicate duplicate vocab_ids by highest total expression
    best_for_tok: Dict[int, Tuple[float, int]] = {}
    n_direct_sym = 0
    n_via_ens = 0
    for j, g in enumerate(adata.var_names.astype(str)):
        sym = None
        if g in vocab:
            sym = g
            n_direct_sym += 1
        elif g in ens_to_sym and ens_to_sym[g] in vocab:
            sym = ens_to_sym[g]
            n_via_ens += 1
        if sym is not None:
            tid = int(vocab[sym])
            tot = float(gene_totals[j])
            if tid not in best_for_tok or tot > best_for_tok[tid][0]:
                best_for_tok[tid] = (tot, j)

    mapped_cols = np.array([v[1] for v in best_for_tok.values()], dtype=np.int64)
    mapped_tids = np.array(list(best_for_tok.keys()), dtype=np.int32)

    # Normalize total to 1e4 (over ALL genes) + log1p on mapped subset
    cell_totals = np.asarray(X.sum(axis=1)).ravel().astype(np.float32)
    cell_totals = np.maximum(cell_totals, 1.0)

    X_sub = X[:, mapped_cols].tocsr()
    indptr = X_sub.indptr
    indices = X_sub.indices
    data = X_sub.data.astype(np.float32, copy=False)

    max_genes = max_seq_len - 1  # slot 0 is <cls>
    cell_seqs: List[Tuple[np.ndarray, np.ndarray]] = []
    lengths = np.empty(X_sub.shape[0], dtype=np.int32)

    # Official scGPT quantile binning (per-cell non-zero values -> bins 1..n_bins-1)
    q_grid = np.linspace(0.0, 1.0, n_bins)

    for i in range(X_sub.shape[0]):
        s, e = indptr[i], indptr[i + 1]
        if s == e:
            gids = np.array([cls_id], dtype=np.int32)
            vals = np.array([0.0], dtype=np.float32)
        else:
            cols = indices[s:e]
            raw_v = data[s:e]
            nz = raw_v > 0
            cols = cols[nz]
            raw_v = raw_v[nz]
            if len(cols) == 0:
                gids = np.array([cls_id], dtype=np.int32)
                vals = np.array([0.0], dtype=np.float32)
            else:
                log_v = np.log1p(raw_v * (10000.0 / cell_totals[i]))
                # Quantile bin all non-zero expressed genes in this cell
                if len(log_v) > 1 and float(log_v.max()) > float(log_v.min()):
                    edges = np.quantile(log_v, q_grid)
                    # Digitize into 1 .. n_bins-1 (same convention as scGPT Preprocessor.binning)
                    binned = np.digitize(log_v, edges[1:-1], right=False).astype(np.float32) + 1.0
                else:
                    binned = np.full(len(log_v), float(n_bins // 2), dtype=np.float32)

                # Rank descending by expression and keep top max_genes
                order = np.argsort(-log_v, kind="mergesort")
                if len(order) > max_genes:
                    order = order[:max_genes]
                sel_tids = mapped_tids[cols[order]]
                sel_bins = binned[order]

                gids = np.empty(len(sel_tids) + 1, dtype=np.int32)
                vals = np.empty(len(sel_bins) + 1, dtype=np.float32)
                gids[0] = cls_id
                vals[0] = 0.0
                gids[1:] = sel_tids
                vals[1:] = sel_bins

        cell_seqs.append((gids, vals))
        lengths[i] = len(gids)

    stats = {
        "vocab_size": len(vocab),
        "pad_id": pad_id,
        "cls_id": cls_id,
        "n_genes_direct_symbol": n_direct_sym,
        "n_genes_via_ensembl": n_via_ens,
        "n_unique_mapped_vocab_genes": len(mapped_cols),
        "n_bins": n_bins,
        "max_seq_len": max_seq_len,
        "seq_len_median": int(np.median(lengths)),
        "seq_len_p95": int(np.percentile(lengths, 95)),
        "seq_len_max": int(lengths.max()),
    }
    return cell_seqs, stats


class ScGPTDataset(Dataset):
    def __init__(self, cell_seqs: List[Tuple[np.ndarray, np.ndarray]], indices: np.ndarray, labels: np.ndarray):
        self.cell_seqs = cell_seqs
        self.indices = indices
        self.labels = labels

    def __len__(self) -> int:
        return len(self.indices)

    def __getitem__(self, i: int):
        idx = int(self.indices[i])
        gids, vals = self.cell_seqs[idx]
        return gids, vals, int(self.labels[idx])


def make_collate_fn(pad_id: int, pad_value: float = -2.0):
    def collate(batch):
        gids_list, vals_list, labels = zip(*batch)
        max_l = max(len(g) for g in gids_list)
        bs = len(gids_list)
        gene_ids = torch.full((bs, max_l), pad_id, dtype=torch.long)
        values = torch.full((bs, max_l), pad_value, dtype=torch.float32)
        pad_mask = torch.ones((bs, max_l), dtype=torch.bool)  # True = padding
        for i, (g, v) in enumerate(zip(gids_list, vals_list)):
            l = len(g)
            gene_ids[i, :l] = torch.from_numpy(g)
            values[i, :l] = torch.from_numpy(v)
            pad_mask[i, :l] = False
        return gene_ids, values, pad_mask, torch.tensor(labels, dtype=torch.long)

    return collate


class LoRALinear(nn.Module):
    """Self-contained zero-dependency LoRA adapter wrapping an nn.Linear layer."""

    def __init__(self, base_linear: nn.Linear, r: int = 16, alpha: int = 32, dropout: float = 0.1):
        super().__init__()
        self.base = base_linear
        for p in self.base.parameters():
            p.requires_grad = False
        self.r = r
        self.scaling = float(alpha) / float(r)
        self.lora_drop = nn.Dropout(dropout)
        self.lora_A = nn.Parameter(torch.empty(r, base_linear.in_features))
        self.lora_B = nn.Parameter(torch.zeros(base_linear.out_features, r))
        nn.init.kaiming_uniform_(self.lora_A, a=np.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        out = self.base(x)
        delta = F.linear(F.linear(self.lora_drop(x), self.lora_A), self.lora_B)
        return out + delta * self.scaling


def configure_trainable_params(
    model: ScGPTClassifier,
    ft_mode: str,
    unfreeze_layers: int,
    lora_r: int,
    lora_alpha: int,
    lora_dropout: float,
) -> Tuple[nn.Module, int, int]:
    if ft_mode == "full":
        for p in model.parameters():
            p.requires_grad = True
    elif ft_mode == "top_layers":
        for p in model.parameters():
            p.requires_grad = False
        start_layer = max(0, model.nlayers - unfreeze_layers)
        for idx in range(start_layer, model.nlayers):
            for p in model.transformer_encoder.layers[idx].parameters():
                p.requires_grad = True
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    elif ft_mode == "head_only":
        for p in model.parameters():
            p.requires_grad = False
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    elif ft_mode == "lora":
        for p in model.parameters():
            p.requires_grad = False
        for block in model.transformer_encoder.layers:
            block.self_attn.Wqkv = LoRALinear(block.self_attn.Wqkv, r=lora_r, alpha=lora_alpha, dropout=lora_dropout)
            block.self_attn.out_proj = LoRALinear(block.self_attn.out_proj, r=lora_r, alpha=lora_alpha, dropout=lora_dropout)
        for p in model.cls_decoder.parameters():
            p.requires_grad = True
    else:
        raise ValueError(f"Unknown ft_mode: {ft_mode}")

    n_total = sum(p.numel() for p in model.parameters())
    n_train = sum(p.numel() for p in model.parameters() if p.requires_grad)
    return model, n_train, n_total


@torch.no_grad()
def evaluate_model(
    model: nn.Module,
    loader: DataLoader,
    device: torch.device,
    use_bf16: bool,
) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    model.eval()
    ys, preds, probs_list = [], [], []
    amp_dtype = torch.bfloat16 if use_bf16 else torch.float32
    for gene_ids, values, pad_mask, labels in loader:
        gene_ids = gene_ids.to(device, non_blocking=True)
        values = values.to(device, non_blocking=True)
        pad_mask = pad_mask.to(device, non_blocking=True)
        with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=amp_dtype):
            logits = model(gene_ids, values, pad_mask)
        probs = torch.softmax(logits.float(), dim=-1).cpu().numpy()
        preds.append(probs.argmax(axis=1))
        probs_list.append(probs)
        ys.append(labels.numpy())
    return np.concatenate(ys), np.concatenate(preds), np.concatenate(probs_list, axis=0)


