"""Experiments 6 and 14. RoPE multi-head protein Transformer, zero-shot VEP, and LoRA adaptation."""
import copy
import math
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import batches, fit_binary, logits, sigmoid, tensor
from .data import load_proteins

VOCAB_AA = 20
MASK_TOKEN = 20
# Radical vs conservative substitution pairs (biophysical polarity/size groups) for zero-shot VEP audit.
HYDROPHOBIC = {0, 5, 7, 9, 10, 17, 18}  # A, F, I, L, M, V, W
CHARGED = {2, 3, 8, 14}                # D, E, K, R


def apply_rope(x):
    """Apply 1D Rotary Positional Embeddings along sequence axis of [B, H, L, D]."""
    _, _, seq_len, dim = x.shape
    half = dim // 2
    pos = torch.arange(seq_len, device=x.device, dtype=x.dtype)
    freqs = torch.exp(-math.log(10000.0) * torch.arange(half, device=x.device, dtype=x.dtype) / half)
    angles = pos[:, None] * freqs[None, :]
    cos, sin = angles.cos()[None, None], angles.sin()[None, None]
    x1, x2 = x[..., :half], x[..., half:]
    return torch.cat([x1 * cos - x2 * sin, x1 * sin + x2 * cos], dim=-1)


class SequenceTransformer(nn.Module):
    """Compact multi-head RoPE encoder for biological sequence masked language modeling."""

    def __init__(self, vocab=VOCAB_AA + 1, width=32, heads=4, mixing="attention", combine=None):
        super().__init__()
        assert width % heads == 0, "width must be divisible by heads"
        self.width = width
        self.heads = heads
        self.head_dim = width // heads
        self.mixing = mixing
        self.combine = combine
        self.embed = nn.Embedding(vocab, width)
        self.norm1 = nn.LayerNorm(width)
        self.qkv = nn.Linear(width, 3 * width)
        self.proj = nn.Linear(width, width)
        self.ff = nn.Sequential(
            nn.LayerNorm(width),
            nn.Linear(width, width * 2),
            nn.GELU(),
            nn.Linear(width * 2, width),
        )
        self.decode = nn.Linear(width, VOCAB_AA)

    def forward(self, ids):
        bsz, seq_len = ids.shape
        h = self.embed(ids)
        q, k, v = self.qkv(self.norm1(h)).chunk(3, dim=-1)
        if self.mixing == "attention":
            if self.combine is not None:
                # Single-head view for custom editable workshop expression
                scores = q @ k.transpose(-1, -2)
                context = self.combine(scores, v, self.width)
            else:
                q = apply_rope(q.view(bsz, seq_len, self.heads, self.head_dim).transpose(1, 2))
                k = apply_rope(k.view(bsz, seq_len, self.heads, self.head_dim).transpose(1, 2))
                v = v.view(bsz, seq_len, self.heads, self.head_dim).transpose(1, 2)
                context = F.scaled_dot_product_attention(q, k, v)
                context = context.transpose(1, 2).contiguous().view(bsz, seq_len, self.width)
        else:
            context = v
        h = h + self.proj(context)
        return h + self.ff(h)


def mask_sequences(ids, rng, device, rate=0.18):
    chosen = rng.random(tuple(ids.shape)) < rate
    chosen = tensor(chosen, device)
    return ids.masked_fill(chosen, MASK_TOKEN), chosen


def pretrain_lm(train_tok, dev_tok, c, factory=SequenceTransformer):
    model = factory().to(c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=0.004)
    x = tensor(train_tok, c.device)
    for _ in range(c.steps(14)):
        for idx in batches(len(train_tok), 48, c.rng):
            target = x[tensor(idx, c.device)]
            given, chosen = mask_sequences(target, c.rng, c.device)
            if not chosen.any():
                continue
            scores = model.decode(model(given))
            loss = F.cross_entropy(scores[chosen], target[chosen])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()

    # Fixed validation mask so architecture variants and budgets stay strictly comparable.
    target = tensor(dev_tok, c.device)
    given, chosen = mask_sequences(target, np.random.default_rng(909), c.device)
    model.eval()
    with torch.no_grad():
        scores = model.decode(model(given))
        dev_loss = float(F.cross_entropy(scores[chosen], target[chosen]))

    # Position-aware marginal prior (per position across training sequences)
    prior = np.stack([np.bincount(col, minlength=VOCAB_AA) + 1 for col in train_tok.T])
    prior = prior / prior.sum(1, keepdims=True)
    row, col = np.where(chosen.cpu().numpy())
    prior_loss = float(-np.log(prior[col, dev_tok[row, col]]).mean())

    # Zero-shot Variant Effect Prediction (masked marginal Δ-LLR = log P(alt|ctx) - log P(ref|ctx))
    # Evaluate on held-out proteins at position 0 (start Met) & conserved internal sites.
    with torch.no_grad():
        sample_dev = target[:64]
        # Score start codon (pos 0, Methionine=10) vs non-Met substitutions, and internal
        # hydrophobic-to-charged (radical) vs hydrophobic-to-hydrophobic (conservative) shifts.
        masked0 = sample_dev.clone()
        masked0[:, 0] = MASK_TOKEN
        logp0 = F.log_softmax(model.decode(model(masked0))[:, 0, :], dim=-1)
        ref0 = sample_dev[:, 0]
        ref_lp = logp0[torch.arange(len(sample_dev), device=c.device), ref0]
        alt_lp = (logp0.sum(dim=-1) - ref_lp) / (VOCAB_AA - 1)
        start_llr = float((alt_lp - ref_lp).mean())

        # Internal sites (positions 8..56): mask 1 site per sequence, compare radical vs conservative Δ-LLR.
        rad_llrs, cons_llrs = [], []
        for pos in (10, 20, 30, 40):
            m = sample_dev.clone()
            m[:, pos] = MASK_TOKEN
            lp = F.log_softmax(model.decode(model(m))[:, pos, :], dim=-1).cpu().numpy()
            refs = sample_dev[:, pos].cpu().numpy()
            for i, r in enumerate(refs):
                if r in HYDROPHOBIC:
                    cons = [a for a in HYDROPHOBIC if a != r]
                    rad = list(CHARGED)
                    cons_llrs.append(float(np.mean(lp[i, cons] - lp[i, r])))
                    rad_llrs.append(float(np.mean(lp[i, rad] - lp[i, r])))
        mean_cons = float(np.mean(cons_llrs)) if cons_llrs else 0.0
        mean_rad = float(np.mean(rad_llrs)) if rad_llrs else 0.0

    return model, {
        "masked_dev_nats": dev_loss,
        "per_position_prior_nats": prior_loss,
        "held_out_values": int(len(row)),
        "dev_proteins": int(len(dev_tok)),
        "vep_start_codon_delta_llr": start_llr,
        "vep_conservative_delta_llr": mean_cons,
        "vep_radical_delta_llr": mean_rad,
        "parameters": int(sum(p.numel() for p in model.parameters())),
    }


def sequence_mlm(c, width=32, mixing="attention", combine=None):
    """Experiment 6. Real E. coli protein sequence RoPE Transformer MLM and zero-shot VEP."""
    tokens, _, _, is_dev, _ = load_proteins()
    tr, dv = tokens[~is_dev], tokens[is_dev]
    _, report = pretrain_lm(
        tr, dv, c,
        factory=lambda: SequenceTransformer(VOCAB_AA + 1, width=width, heads=4, mixing=mixing, combine=combine),
    )
    return report


class LoRALinear(nn.Module):
    """Low-rank residual adapter for a frozen linear projection. B starts at zero."""

    def __init__(self, base: nn.Linear, rank: int = 4):
        super().__init__()
        self.base = base
        self.base.requires_grad_(False)
        self.a = nn.Linear(base.in_features, rank, bias=False)
        self.b = nn.Linear(rank, base.out_features, bias=False)
        nn.init.zeros_(self.b.weight)

    def forward(self, h):
        return self.base(h) + self.b(self.a(h))


class SequenceProbe(nn.Module):
    def __init__(self, encoder: SequenceTransformer):
        super().__init__()
        self.encoder = encoder
        self.head = nn.Linear(encoder.width, 1)

    def forward(self, ids):
        h = self.encoder(ids)
        return self.head(h.mean(dim=1))


def auroc(scores, labels):
    order = np.argsort(scores)
    ranks = np.empty_like(order, dtype=np.float64)
    ranks[order] = np.arange(1, len(scores) + 1)
    pos = labels == 1
    n_pos, n_neg = int(pos.sum()), int((~pos).sum())
    if n_pos == 0 or n_neg == 0:
        return 0.5
    return float((ranks[pos].sum() - n_pos * (n_pos + 1) / 2.0) / (n_pos * n_neg))


def transfer(c, rank=4):
    """Experiment 14. Pretrained protein sequence Transformer adapted with LoRA under homology split."""
    tokens, labels, clusters, is_dev, _ = load_proteins()
    tr_tok, tr_y = tokens[~is_dev], labels[~is_dev]
    dv_tok, dv_y = tokens[is_dev], labels[is_dev]

    enc, report = pretrain_lm(tr_tok, dv_tok, c)

    # Small downstream label budget: 48 positive + 48 negative proteins from training clusters only.
    pos_idx = c.rng.choice(np.flatnonzero(tr_y == 1), 48, replace=False)
    neg_idx = c.rng.choice(np.flatnonzero(tr_y == 0), 48, replace=False)
    keep = np.r_[pos_idx, neg_idx]

    prototype = SequenceProbe(enc)
    report["labelled_train_proteins"] = int(len(keep))
    report["homology_held_out_proteins"] = int(len(dv_tok))
    report["homology_held_out_clusters"] = int(len(set(clusters[is_dev].tolist())))

    for mode in ["random_frozen", "frozen", "adapter", "full"]:
        model = copy.deepcopy(prototype)
        if mode == "random_frozen":
            model.encoder = SequenceTransformer()
        model.encoder.requires_grad_(mode == "full")
        model.encoder.decode.requires_grad_(False)
        if mode == "adapter":
            model.encoder.qkv = LoRALinear(model.encoder.qkv, rank)
            model.encoder.proj = LoRALinear(model.encoder.proj, rank)
        fit_binary(model, tr_tok[keep], tr_y[keep], c.device, c.steps(20), c.seed, lr=0.004)
        pred = sigmoid(logits(model, dv_tok, c.device))
        report[mode] = {
            "trainable": int(sum(p.numel() for p in model.parameters() if p.requires_grad)),
            "dev_brier": float(np.mean((pred - dv_y) ** 2)),
            "dev_auroc": auroc(pred, dv_y),
        }
    return report
