"""Gated Attention-MIL model and training utilities (PyTorch).

Parameter names follow the exported NumPy bundle layout used by
``src/inference.py``: ``enc_fc``, ``enc_ln``, ``attn_V``, ``attn_U``, ``attn_w``
and ``cls``; the state dict of seed ``i`` is flattened to ``mil_{i}_{key}``
when exported to ``model_bundle.npz``.
"""

from __future__ import annotations

from typing import Dict, List, Sequence, Tuple

import numpy as np
import torch
import torch.nn as nn


class GatedAttentionMIL(nn.Module):
    """Multiple-instance learning head with gated attention pooling."""

    def __init__(self, in_dim: int = 384, hidden_dim: int = 64, attn_dim: int = 32, dropout: float = 0.3):
        super().__init__()
        self.enc_fc = nn.Linear(in_dim, hidden_dim)
        self.enc_ln = nn.LayerNorm(hidden_dim)
        self.act = nn.GELU()
        self.drop = nn.Dropout(dropout)
        self.attn_V = nn.Linear(hidden_dim, attn_dim)
        self.attn_U = nn.Linear(hidden_dim, attn_dim)
        self.attn_w = nn.Linear(attn_dim, 1)
        self.cls = nn.Linear(hidden_dim, 1)

    def forward(self, x: torch.Tensor) -> Tuple[torch.Tensor, torch.Tensor]:
        """``x`` has shape ``(B, K, D)``; returns ``(logits, attention_weights)``."""
        h = self.drop(self.act(self.enc_ln(self.enc_fc(x))))
        a = torch.softmax(
            self.attn_w(torch.tanh(self.attn_V(h)) * torch.sigmoid(self.attn_U(h))).squeeze(-1), dim=-1
        )
        bag = torch.sum(a.unsqueeze(-1) * h, dim=1)
        return self.cls(bag).squeeze(-1), a


def build_bags(Z: np.ndarray, groups: Sequence[str], image_ids: Sequence[str]) -> List[Tuple[np.ndarray, float]]:
    """Group single-cell embeddings into field-level bags (label: 1 for M2, 0 for M1)."""
    groups_arr = np.asarray(groups)
    ids_arr = np.asarray(image_ids)
    bags: List[Tuple[np.ndarray, float]] = []
    for fid in np.unique(ids_arr):
        idx = np.where(ids_arr == fid)[0]
        label = float((groups_arr[idx[0]] == "M2").astype(int))
        bags.append((Z[idx], label))
    return bags


def train_mil_model(
    Z: np.ndarray,
    groups: Sequence[str],
    image_ids: Sequence[str],
    seed: int = 42,
    epochs: int = 70,
    subbags_per_fov: int = 6,
    bag_size: int = 64,
    lr: float = 1.5e-3,
    weight_decay: float = 2e-2,
    device: str = "cpu",
) -> GatedAttentionMIL:
    """Train one Gated Attention-MIL model on M1 vs M2 field bags."""
    torch.manual_seed(seed)
    rng = np.random.default_rng(seed)
    dev = torch.device(device)

    bags = build_bags(Z, groups, image_ids)
    n_pos = sum(1 for _, yb in bags if yb == 1.0)
    n_neg = max(1, len(bags) - n_pos)
    pos_w = torch.tensor([n_neg / max(1, n_pos)], dtype=torch.float32, device=dev)

    model = GatedAttentionMIL(in_dim=Z.shape[1]).to(dev)
    opt = torch.optim.AdamW(model.parameters(), lr=lr, weight_decay=weight_decay)
    loss_fn = nn.BCEWithLogitsLoss(pos_weight=pos_w)

    model.train()
    for _ in range(epochs):
        sub_x, sub_y = [], []
        for xb, yb in bags:
            n_c = xb.shape[0]
            rep = n_c < bag_size
            for _ in range(subbags_per_fov):
                sel = rng.choice(n_c, size=bag_size, replace=rep)
                sub_x.append(xb[sel])
                sub_y.append(yb)
        xt = torch.from_numpy(np.stack(sub_x, axis=0)).to(dev)
        yt = torch.tensor(sub_y, dtype=torch.float32, device=dev)
        opt.zero_grad()
        logits, _ = model(xt)
        loss = loss_fn(logits, yt)
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 2.0)
        opt.step()
    return model


@torch.no_grad()
def predict_mil_by_fov(model: GatedAttentionMIL, Z: np.ndarray, image_ids: Sequence[str], device: str = "cpu"):
    """Return ``({image_id: prob_m2}, rel_attn)`` where ``rel_attn = attn * n_cells``."""
    dev = torch.device(device)
    model.eval()
    ids_arr = np.asarray(image_ids)
    fov_probs: Dict[str, float] = {}
    rel_attn = np.zeros(len(Z), dtype=np.float32)
    for fid in np.unique(ids_arr):
        idx = np.where(ids_arr == fid)[0]
        xt = torch.from_numpy(Z[idx]).unsqueeze(0).to(dev)
        logit, w = model(xt)
        fov_probs[str(fid)] = float(torch.sigmoid(logit).item())
        rel_attn[idx] = w.squeeze(0).cpu().numpy() * len(idx)
    return fov_probs, rel_attn


def state_dict_to_numpy(model: GatedAttentionMIL) -> Dict[str, np.ndarray]:
    """Flatten a trained model into float32 NumPy arrays for ``.npz`` export."""
    return {k: v.detach().cpu().numpy().astype(np.float32) for k, v in model.state_dict().items()}
