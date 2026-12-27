"""scBridge-FM Gene-Token Foundation Model with Co-Expression Graph-Biased SDPA and LoRA."""

from __future__ import annotations

import math
from dataclasses import asdict, dataclass
from typing import Any

import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.checkpoint import checkpoint


@dataclass
class ScBridgeConfig:
    n_genes: int = 1024
    d_model: int = 256
    n_layers: int = 6
    n_heads: int = 8
    n_programs: int = 64  # Learnable biological gene-program bottleneck tokens for O(G*M) ISAB attention
    ffn_mult: float = 2.5
    dropout: float = 0.1
    use_rank_encoding: bool = True
    use_graph_bias: bool = True
    use_grad_checkpoint: bool = False
    n_classes: int = 0
    n_batches: int = 0
    cosine_scale_init: float = 16.0

    def to_dict(self) -> dict[str, Any]:
        return asdict(self)


class RMSNorm(nn.Module):
    def __init__(self, dim: int, eps: float = 1e-6) -> None:
        super().__init__()
        self.eps = eps
        self.weight = nn.Parameter(torch.ones(dim))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        norm = x.float().pow(2).mean(dim=-1, keepdim=True).add(self.eps).rsqrt()
        return (x.float() * norm).type_as(x) * self.weight


class LoRALinear(nn.Module):
    """Lightweight LoRA adapter wrapping an existing nn.Linear layer."""

    def __init__(self, base: nn.Linear, rank: int = 8, alpha: float = 16.0, dropout: float = 0.05) -> None:
        super().__init__()
        self.base = base
        for p in self.base.parameters():
            p.requires_grad = False
        self.rank = rank
        self.scaling = alpha / max(rank, 1)
        self.lora_drop = nn.Dropout(dropout)
        dev = base.weight.device
        dt = base.weight.dtype
        self.lora_a = nn.Parameter(torch.empty(rank, base.in_features, device=dev, dtype=dt))
        self.lora_b = nn.Parameter(torch.zeros(base.out_features, rank, device=dev, dtype=dt))
        nn.init.kaiming_uniform_(self.lora_a, a=math.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        out = self.base(x)
        delta = F.linear(F.linear(self.lora_drop(x), self.lora_a), self.lora_b) * self.scaling
        return out + delta.type_as(out)


class SwiGLU(nn.Module):
    def __init__(self, d_model: int, hidden_dim: int, dropout: float = 0.1) -> None:
        super().__init__()
        self.w_gate_up = nn.Linear(d_model, hidden_dim * 2, bias=False)
        self.w_down = nn.Linear(hidden_dim, d_model, bias=False)
        self.drop = nn.Dropout(dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        gate, up = self.w_gate_up(x).chunk(2, dim=-1)
        return self.w_down(self.drop(F.silu(gate) * up))


class GraphBiasedSelfAttention(nn.Module):
    """Gene-Program Bottleneck Attention (O(G*M) ISAB via SDPA) + Biological Co-Expression Graph Message Passing."""

    def __init__(
        self,
        d_model: int,
        n_heads: int,
        n_programs: int = 64,
        dropout: float = 0.1,
        use_graph_bias: bool = True,
    ) -> None:
        super().__init__()
        assert d_model % n_heads == 0, "d_model must be divisible by n_heads"
        self.d_model = d_model
        self.n_heads = n_heads
        self.n_programs = n_programs
        self.head_dim = d_model // n_heads
        self.dropout = dropout
        self.use_graph_bias = use_graph_bias

        # Learnable biological regulatory program tokens M << G
        self.program_tokens = nn.Parameter(torch.randn(1, n_programs, d_model) * 0.02)

        # Stage A: Programs attend to all (CLS + G) gene tokens
        self.q_prog = nn.Linear(d_model, d_model, bias=False)
        self.kv_gene = nn.Linear(d_model, d_model * 2, bias=False)

        # Stage B: All (CLS + G) tokens attend back to updated regulatory programs
        self.q_gene = nn.Linear(d_model, d_model, bias=False)
        self.kv_prog = nn.Linear(d_model, d_model * 2, bias=False)

        self.proj = nn.Linear(d_model, d_model, bias=False)
        self.proj_drop = nn.Dropout(dropout)

        if use_graph_bias:
            # Biological Co-Expression Graph Message Passing branch over gene tokens
            self.graph_proj = nn.Linear(d_model, d_model, bias=False)
            self.graph_gate = nn.Parameter(torch.tensor(0.2, dtype=torch.float32))
        else:
            self.graph_proj = None
            self.register_parameter("graph_gate", None)

    def _split_heads(self, t: torch.Tensor) -> torch.Tensor:
        b, l, _ = t.shape
        return t.view(b, l, self.n_heads, self.head_dim).transpose(1, 2)

    def _attend(
        self,
        q: torch.Tensor,
        k: torch.Tensor,
        v: torch.Tensor,
        dropout_p: float,
        force_matmul: bool = False,
    ) -> torch.Tensor:
        if force_matmul or q.device.type == "mps":
            scale = 1.0 / math.sqrt(self.head_dim)
            scores = torch.matmul(q.float(), k.float().transpose(-2, -1)) * scale
            attn = F.softmax(scores, dim=-1)
            if dropout_p > 0.0:
                attn = F.dropout(attn, p=dropout_p, training=self.training)
            return torch.matmul(attn.to(v.dtype), v)
        return F.scaled_dot_product_attention(q, k, v, dropout_p=dropout_p, is_causal=False)

    def forward(
        self,
        x: torch.Tensor,
        coexpr_bias_padded: torch.Tensor | None = None,
        return_cls_attn: bool = False,
    ) -> tuple[torch.Tensor, torch.Tensor | None]:
        bsz, seq_len, dim = x.shape
        p_drop = self.dropout if self.training else 0.0

        # Stage A: M regulatory programs aggregate gene tokens -> (B, M, D)
        prog = self.program_tokens.expand(bsz, -1, -1).to(x.dtype)
        qp = self._split_heads(self.q_prog(prog))
        kg, vg = self.kv_gene(x).chunk(2, dim=-1)
        kg, vg = self._split_heads(kg), self._split_heads(vg)

        prog_ctx = self._attend(qp, kg, vg, dropout_p=p_drop)
        prog_ctx = prog_ctx.transpose(1, 2).reshape(bsz, self.n_programs, dim)
        prog = prog + prog_ctx

        # Stage B: (CLS + G) tokens query updated regulatory programs -> (B, L, D)
        qg = self._split_heads(self.q_gene(x))
        kp, vp = self.kv_prog(prog).chunk(2, dim=-1)
        kp, vp = self._split_heads(kp), self._split_heads(vp)

        out = self._attend(qg, kp, vp, dropout_p=p_drop)
        out = out.transpose(1, 2).reshape(bsz, seq_len, dim)
        out = self.proj_drop(self.proj(out))

        # Exact gene-level CLS attention rollout via program bottleneck: (B, 1, M) @ (B, M, G) -> (B, G)
        cls_attn: torch.Tensor | None = None
        if return_cls_attn:
            scale = 1.0 / math.sqrt(self.head_dim)
            w_cls_prog = F.softmax(torch.matmul(qg[:, :, :1, :], kp.transpose(-2, -1)).float() * scale, dim=-1)
            w_prog_gene = F.softmax(torch.matmul(qp, kg[:, :, 1:, :].transpose(-2, -1)).float() * scale, dim=-1)
            cls_attn = torch.matmul(w_cls_prog, w_prog_gene).mean(dim=1).squeeze(1)  # (B, G)

        # Inject biological co-expression graph message passing over gene tokens: (G, G) @ (B, G, D)
        if self.use_graph_bias and coexpr_bias_padded is not None and self.graph_proj is not None and self.graph_gate is not None:
            adj = coexpr_bias_padded[1:, 1:].to(x.dtype)
            gene_x = x[:, 1:, :]
            g_msg = torch.matmul(adj, gene_x)
            g_out = self.graph_proj(g_msg) * self.graph_gate.to(x.dtype)
            out = torch.cat([out[:, :1, :], out[:, 1:, :] + g_out], dim=1)

        return out, cls_attn


class TransformerBlock(nn.Module):
    def __init__(self, cfg: ScBridgeConfig) -> None:
        super().__init__()
        self.norm1 = RMSNorm(cfg.d_model)
        self.attn = GraphBiasedSelfAttention(
            d_model=cfg.d_model,
            n_heads=cfg.n_heads,
            n_programs=cfg.n_programs,
            dropout=cfg.dropout,
            use_graph_bias=cfg.use_graph_bias,
        )
        self.norm2 = RMSNorm(cfg.d_model)
        hidden = int(cfg.d_model * cfg.ffn_mult)
        hidden = ((hidden + 63) // 64) * 64
        self.ffn = SwiGLU(cfg.d_model, hidden, dropout=cfg.dropout)

    def forward(
        self,
        x: torch.Tensor,
        coexpr_bias_padded: torch.Tensor | None = None,
        return_cls_attn: bool = False,
    ) -> tuple[torch.Tensor, torch.Tensor | None]:
        h, cls_attn = self.attn(self.norm1(x), coexpr_bias_padded=coexpr_bias_padded, return_cls_attn=return_cls_attn)
        x = x + h
        x = x + self.ffn(self.norm2(x))
        return x, cls_attn


class DualChannelGeneEncoder(nn.Module):
    """Encodes per-cell gene tokens via learnable gene identity + continuous expression + optional rank channel."""

    def __init__(self, n_genes: int, d_model: int, use_rank_encoding: bool = True, dropout: float = 0.1) -> None:
        super().__init__()
        self.n_genes = n_genes
        self.d_model = d_model
        self.use_rank_encoding = use_rank_encoding

        self.gene_id_emb = nn.Parameter(torch.randn(1, n_genes, d_model) * 0.02)
        self.mask_val_emb = nn.Parameter(torch.randn(1, 1, d_model) * 0.02)

        # Sinusoidal frequency basis + MLP for continuous log1p expression
        self.register_buffer("freqs", torch.linspace(0.5, 8.0, 8), persistent=True)
        cont_in = 1 + 2 * 8
        self.cont_mlp = nn.Sequential(
            nn.Linear(cont_in, d_model),
            nn.GELU(),
            nn.Linear(d_model, d_model),
        )

        if use_rank_encoding:
            self.rank_mlp = nn.Sequential(
                nn.Linear(2, d_model // 2),
                nn.GELU(),
                nn.Linear(d_model // 2, d_model),
            )
            self.channel_gate = nn.Sequential(
                nn.Linear(d_model * 2, d_model),
                nn.Sigmoid(),
            )
        else:
            self.rank_mlp = None
            self.channel_gate = None

        self.norm = RMSNorm(d_model)
        self.drop = nn.Dropout(dropout)

    @staticmethod
    def compute_rank_features(expr: torch.Tensor) -> torch.Tensor:
        """Fast on-GPU per-cell normalized expression rank + nonzero indicator: returns (B, G, 2)."""
        nonzero = (expr > 1e-6).to(expr.dtype)
        # Approximate smooth rank via sorting indices on GPU
        order = torch.argsort(expr, dim=-1)
        ranks = torch.empty_like(expr)
        grid = torch.linspace(0.0, 1.0, expr.shape[-1], device=expr.device, dtype=expr.dtype)
        ranks.scatter_(-1, order, grid.unsqueeze(0).expand_as(expr).contiguous())
        ranks = ranks * nonzero
        return torch.stack([ranks, nonzero], dim=-1)

    def forward(
        self,
        expr: torch.Tensor,
        mask: torch.Tensor | None = None,
    ) -> torch.Tensor:
        # expr: (B, G)
        x_in = expr
        if mask is not None:
            x_in = expr.masked_fill(mask, 0.0)

        x_exp = x_in.unsqueeze(-1)  # (B, G, 1)
        angles = x_exp * self.freqs.view(1, 1, -1)
        cont_feat = torch.cat([x_exp, torch.sin(angles), torch.cos(angles)], dim=-1)
        val_emb = self.cont_mlp(cont_feat)

        if self.use_rank_encoding and self.rank_mlp is not None and self.channel_gate is not None:
            rank_feat = self.compute_rank_features(x_in)
            rank_emb = self.rank_mlp(rank_feat)
            gate = self.channel_gate(torch.cat([val_emb, rank_emb], dim=-1))
            val_emb = val_emb + gate * rank_emb

        if mask is not None:
            m = mask.unsqueeze(-1)
            val_emb = torch.where(m, self.mask_val_emb.expand_as(val_emb).to(val_emb.dtype), val_emb)

        tokens = self.norm(val_emb + self.gene_id_emb.to(val_emb.dtype))
        return self.drop(tokens)


class _GradReverseFn(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, x: torch.Tensor, lambd: float) -> torch.Tensor:
        ctx.lambd = lambd
        return x.view_as(x)

    @staticmethod
    def backward(ctx: Any, grad_output: torch.Tensor) -> tuple[torch.Tensor, None]:
        return -ctx.lambd * grad_output, None


def grad_reverse(x: torch.Tensor, lambd: float = 1.0) -> torch.Tensor:
    return _GradReverseFn.apply(x, lambd)


class CosinePrototypicalHead(nn.Module):
    """Normalized cosine prototypical classifier supporting open-set novelty scoring."""

    def __init__(self, d_model: int, n_classes: int, scale_init: float = 16.0) -> None:
        super().__init__()
        self.prototypes = nn.Parameter(torch.randn(n_classes, d_model))
        nn.init.xavier_uniform_(self.prototypes)
        self.log_scale = nn.Parameter(torch.tensor(math.log(scale_init), dtype=torch.float32))

    def forward(self, z: torch.Tensor) -> tuple[torch.Tensor, torch.Tensor]:
        z_norm = F.normalize(z, dim=-1)
        p_norm = F.normalize(self.prototypes, dim=-1)
        cos_sim = torch.matmul(z_norm, p_norm.t())
        scale = self.log_scale.exp().clamp(min=2.0, max=64.0)
        return cos_sim * scale, cos_sim


class ScBridgeFM(nn.Module):
    """scBridge-FM: Self-Supervised Gene-Token Foundation Model."""

    def __init__(
        self,
        cfg: ScBridgeConfig,
        coexpr_bias: torch.Tensor | None = None,
    ) -> None:
        super().__init__()
        self.cfg = cfg
        self.encoder = DualChannelGeneEncoder(
            n_genes=cfg.n_genes,
            d_model=cfg.d_model,
            use_rank_encoding=cfg.use_rank_encoding,
            dropout=cfg.dropout,
        )
        self.cls_token = nn.Parameter(torch.randn(1, 1, cfg.d_model) * 0.02)
        self.blocks = nn.ModuleList([TransformerBlock(cfg) for _ in range(cfg.n_layers)])
        self.final_norm = RMSNorm(cfg.d_model)

        # Stage-1 Self-Supervised Heads
        self.mlm_head = nn.Sequential(
            nn.Linear(cfg.d_model, cfg.d_model // 2),
            nn.GELU(),
            nn.Linear(cfg.d_model // 2, 1),
        )
        self.contrastive_proj = nn.Sequential(
            nn.Linear(cfg.d_model, cfg.d_model),
            nn.GELU(),
            nn.Linear(cfg.d_model, 128),
        )

        # Stage-2 Supervised Classification & Domain Alignment Heads
        self.classifier: nn.Module | None = None
        if cfg.n_classes > 0:
            self.set_classifier(cfg.n_classes, prototypical=True)

        self.domain_disc: nn.Module | None = None
        if cfg.n_batches > 1:
            self.set_domain_discriminator(cfg.n_batches)

        # Register biological co-expression prior padded with 0 for [CELL] CLS token
        if coexpr_bias is not None:
            padded = torch.zeros(cfg.n_genes + 1, cfg.n_genes + 1, dtype=torch.float32)
            padded[1:, 1:] = coexpr_bias.float()
            self.register_buffer("coexpr_bias_padded", padded, persistent=True)
        else:
            self.register_buffer("coexpr_bias_padded", None, persistent=True)

    def set_coexpr_bias(self, coexpr_bias: torch.Tensor | None) -> None:
        if coexpr_bias is None:
            self.coexpr_bias_padded = None
            return
        padded = torch.zeros(self.cfg.n_genes + 1, self.cfg.n_genes + 1, dtype=torch.float32)
        padded[1:, 1:] = coexpr_bias.float()
        self.coexpr_bias_padded = padded.to(self.cls_token.device)

    def set_classifier(self, n_classes: int, prototypical: bool = True) -> None:
        self.cfg.n_classes = n_classes
        if prototypical:
            self.classifier = CosinePrototypicalHead(
                self.cfg.d_model, n_classes, scale_init=self.cfg.cosine_scale_init
            ).to(self.cls_token.device)
        else:
            self.classifier = nn.Linear(self.cfg.d_model, n_classes).to(self.cls_token.device)

    def set_domain_discriminator(self, n_batches: int) -> None:
        self.cfg.n_batches = n_batches
        self.domain_disc = nn.Sequential(
            nn.Linear(self.cfg.d_model, self.cfg.d_model // 2),
            nn.GELU(),
            nn.Dropout(0.1),
            nn.Linear(self.cfg.d_model // 2, n_batches),
        ).to(self.cls_token.device)

    def encode_tokens(
        self,
        expr: torch.Tensor,
        mask: torch.Tensor | None = None,
        return_cls_attn: bool = False,
    ) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor | None]:
        bsz = expr.shape[0]
        gene_tokens = self.encoder(expr, mask=mask)  # (B, G, D)
        cls = self.cls_token.expand(bsz, -1, -1).to(gene_tokens.dtype)
        x = torch.cat([cls, gene_tokens], dim=1)  # (B, G+1, D)

        bias = self.coexpr_bias_padded if self.cfg.use_graph_bias else None
        last_attn: torch.Tensor | None = None
        n_layers = len(self.blocks)

        for idx, blk in enumerate(self.blocks):
            want_attn = return_cls_attn and (idx == n_layers - 1)
            if self.cfg.use_grad_checkpoint and self.training and not want_attn:
                def _blk_fn(inp: torch.Tensor, _blk: TransformerBlock = blk) -> torch.Tensor:
                    out, _ = _blk(inp, coexpr_bias_padded=bias, return_cls_attn=False)
                    return out

                x = checkpoint(_blk_fn, x, use_reentrant=False)
            else:
                x, attn = blk(x, coexpr_bias_padded=bias, return_cls_attn=want_attn)
                if want_attn:
                    last_attn = attn

        x = self.final_norm(x)
        cell_emb = x[:, 0, :]  # (B, D)
        gene_out = x[:, 1:, :]  # (B, G, D)
        return cell_emb, gene_out, last_attn

    def forward_pretrain(
        self,
        expr: torch.Tensor,
        mask: torch.Tensor,
    ) -> dict[str, torch.Tensor]:
        cell_emb, gene_out, _ = self.encode_tokens(expr, mask=mask, return_cls_attn=False)
        pred_expr = F.softplus(self.mlm_head(gene_out).squeeze(-1))
        proj = F.normalize(self.contrastive_proj(cell_emb), dim=-1)
        return {
            "cell_emb": cell_emb,
            "pred_expr": pred_expr,
            "proj": proj,
        }

    def forward_classify(
        self,
        expr: torch.Tensor,
        grl_lambda: float = 0.0,
        return_cls_attn: bool = False,
        return_recon: bool = False,
    ) -> dict[str, torch.Tensor | None]:
        cell_emb, gene_out, cls_attn = self.encode_tokens(expr, mask=None, return_cls_attn=return_cls_attn)
        if self.classifier is None:
            raise RuntimeError("Classifier head is not initialized. Call set_classifier() first.")

        if isinstance(self.classifier, CosinePrototypicalHead):
            logits, cos_sim = self.classifier(cell_emb)
        else:
            logits = self.classifier(cell_emb)
            cos_sim = None

        domain_logits = None
        if self.domain_disc is not None and grl_lambda > 0.0:
            domain_logits = self.domain_disc(grad_reverse(cell_emb, grl_lambda))

        recon_expr = F.softplus(self.mlm_head(gene_out).squeeze(-1)) if return_recon else None
        return {
            "logits": logits,
            "cos_sim": cos_sim,
            "cell_emb": cell_emb,
            "domain_logits": domain_logits,
            "cls_attn": cls_attn,
            "recon_expr": recon_expr,
        }


def apply_lora_to_backbone(model: ScBridgeFM, rank: int = 8, alpha: float = 16.0) -> int:
    """Freeze backbone weights and inject LoRA adapters into all attention QKV & output projections."""
    for p in model.parameters():
        p.requires_grad = False

    for blk in model.blocks:
        blk.attn.q_gene = LoRALinear(blk.attn.q_gene, rank=rank, alpha=alpha)
        blk.attn.kv_gene = LoRALinear(blk.attn.kv_gene, rank=rank, alpha=alpha)
        blk.attn.proj = LoRALinear(blk.attn.proj, rank=rank, alpha=alpha)
        if blk.attn.graph_gate is not None:
            blk.attn.graph_gate.requires_grad = True

    if model.classifier is not None:
        for p in model.classifier.parameters():
            p.requires_grad = True
    if model.domain_disc is not None:
        for p in model.domain_disc.parameters():
            p.requires_grad = True
    for p in model.final_norm.parameters():
        p.requires_grad = True

    return sum(p.numel() for p in model.parameters() if p.requires_grad)


def count_parameters(model: nn.Module) -> dict[str, int]:
    total = sum(p.numel() for p in model.parameters())
    trainable = sum(p.numel() for p in model.parameters() if p.requires_grad)
    return {"total": total, "trainable": trainable}
