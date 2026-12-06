import copy
import math
import torch
import torch.nn as nn
import torch.nn.functional as F
import torch.distributed as dist
import numpy as np
import json

from mamba_ssm import Mamba, Mamba2


class RelativePositionEmbedding(nn.Module):
    def __init__(self, d_model: int = 512):
        super().__init__()
        self.mlp = nn.Sequential(
            nn.Linear(2, d_model),
            nn.GELU(),
            nn.Linear(d_model, d_model),
        )
        self.out_norm = nn.LayerNorm(d_model)

    def forward(self, rel_coords: torch.Tensor) -> torch.Tensor:
        return self.out_norm(self.mlp(rel_coords))


class CellEmbedding(nn.Module):
    def __init__(self, gene_emb_path: str, vocab_path: str, emb_dim: int = 512):
        super().__init__()
        with open(vocab_path, "r") as f:
            self.vocab = json.load(f)

        if gene_emb_path is None:
            vocab_size = len(self.vocab)
            raw_emb = torch.randn(vocab_size, emb_dim) * (1.0 / (emb_dim ** 0.5))
        else:
            raw_emb = np.load(gene_emb_path)
            raw_emb = torch.from_numpy(raw_emb).float()

        normed_emb = F.normalize(raw_emb, p=2, dim=1)
        self.gene_embeddings = nn.Parameter(normed_emb)
        self.emb_dim = normed_emb.shape[1]
        self.out_norm = nn.LayerNorm(emb_dim)

    def forward(self, expression: torch.Tensor, gene_indices: torch.Tensor) -> torch.Tensor:
        emb = self.gene_embeddings[gene_indices]
        cell_emb = expression @ emb
        return self.out_norm(cell_emb)


class SwiGLU(nn.Module):
    def __init__(self, d_model: int, d_inner: int):
        super().__init__()
        self.w_gate = nn.Linear(d_model, d_inner, bias=False)
        self.w_up = nn.Linear(d_model, d_inner, bias=False)
        self.w_down = nn.Linear(d_inner, d_model, bias=False)

    def forward(self, x):
        return self.w_down(F.silu(self.w_gate(x)) * self.w_up(x))


class RMSNorm(nn.Module):
    def __init__(self, d: int, eps: float = 1e-5):
        super().__init__()
        self.eps = eps
        self.weight = nn.Parameter(torch.ones(d))

    def forward(self, x):
        return x * torch.rsqrt(x.pow(2).mean(-1, keepdim=True) + self.eps) * self.weight


class ContextEmbedding(nn.Module):
    def __init__(
        self,
        d_model: int = 512,
        n_layer: int = 24,
        d_state: int = 64,
        d_conv: int = 4,
        expand: int = 2,
        headdim: int = 64,
        mamba_version: str = "mamba1",
    ):
        super().__init__()
        self.d_model = d_model
        self.mamba_version = mamba_version

        d_mlp_inner = 256 * ((int(2 * (4 * d_model) / 3) + 255) // 256)

        self.input_norm = RMSNorm(d_model)

        self.layers = nn.ModuleList()
        for _ in range(n_layer):
            if mamba_version == "mamba1":
                mixer = Mamba(
                    d_model=d_model, d_state=d_state, d_conv=d_conv, expand=expand,
                )
            elif mamba_version == "mamba2":
                mixer = Mamba2(
                    d_model=d_model, d_state=d_state, d_conv=d_conv,
                    expand=expand, headdim=headdim,
                )
            else:
                raise ValueError(f"Unknown mamba_version: {mamba_version}")

            self.layers.append(nn.ModuleDict(dict(
                mixer_norm=RMSNorm(d_model),
                mixer=mixer,
                mlp_norm=RMSNorm(d_model),
                mlp=SwiGLU(d_model, d_mlp_inner),
            )))

        self.norm_f = RMSNorm(d_model)

    def forward(self, cell_embs: torch.Tensor) -> torch.Tensor:
        batch, seq_len, _ = cell_embs.shape

        x = self.input_norm(cell_embs)
        for layer in self.layers:
            y = layer["mixer"](layer["mixer_norm"](x))
            x = y + x
            x = x + layer["mlp"](layer["mlp_norm"](x))

        x = self.norm_f(x)
        return x[:, seq_len - 1, :]


class ContexSTEncoder(nn.Module):
    def __init__(
        self,
        gene_emb_path: str,
        vocab_path: str,
        n_layer: int = 24,
        d_state: int = 64,
        d_conv: int = 4,
        expand: int = 2,
        headdim: int = 64,
        mamba_version: str = "mamba1",
        gene_emb_dim: int = 512,
        use_rel_pos: bool = True,
        neighbor_order: str = "default",
    ):
        super().__init__()
        self.cell_emb = CellEmbedding(gene_emb_path, vocab_path, emb_dim=gene_emb_dim)
        d_model = self.cell_emb.emb_dim

        assert neighbor_order in ("default", "reverse", "random"), neighbor_order
        self.neighbor_order = neighbor_order

        self.use_rel_pos = use_rel_pos
        self.rel_pos_emb = RelativePositionEmbedding(d_model) if use_rel_pos else None
        self.context_emb = ContextEmbedding(
            d_model=d_model, n_layer=n_layer, d_state=d_state,
            d_conv=d_conv, expand=expand, headdim=headdim,
            mamba_version=mamba_version,
        )

    def forward(
        self,
        expression, gene_indices, rel_coords,
        seq_len=None, gene_mask=None,
        neighbor_gene_drop_rate=0.0, keep_mask=None,
    ):
        batch = rel_coords.shape[0]  
        if seq_len is None:
            seq_len = rel_coords.shape[1]

        expression = expression.float()
        rel_coords = rel_coords.float()

        expr = expression.view(batch, seq_len, -1)

        if gene_mask is not None or neighbor_gene_drop_rate > 0:
            expr = expr.clone()
            if gene_mask is not None:
                expr[:, -1, :] = expr[:, -1, :] * gene_mask.to(expr.dtype) # masked position -> 0
            if neighbor_gene_drop_rate > 0:
                neigh = expr[:, :-1, :] # [B, seq_len-1, n_genes]
                drop_keep = (torch.rand_like(neigh) >= neighbor_gene_drop_rate).to(neigh.dtype)
                expr[:, :-1, :] = neigh * drop_keep # negibhor gene_mask 

        cell_embs = self.cell_emb(expr.view(batch * seq_len, -1), gene_indices)
        cell_embs = cell_embs.view(batch, seq_len, -1)

        if self.neighbor_order != "default" and seq_len > 1:
            n_nb = seq_len - 1
            if self.neighbor_order == "reverse":
                perm = torch.arange(n_nb - 1, -1, -1, device=cell_embs.device) # reverse
                perm = perm.unsqueeze(0).expand(batch, n_nb) # reversing neighbor cell order
            else: 
                perm = torch.argsort(
                    torch.rand(batch, n_nb, device=cell_embs.device), dim=1
                ) # 
            center_idx = torch.full(
                (batch, 1), n_nb, device=cell_embs.device, dtype=perm.dtype
            ) 
            full_perm = torch.cat([perm, center_idx], dim=1)  

            cell_embs = torch.gather(
                cell_embs, 1, full_perm.unsqueeze(-1).expand_as(cell_embs)
            ) 
            rel_coords = torch.gather(
                rel_coords, 1, full_perm.unsqueeze(-1).expand_as(rel_coords)
            )
            if keep_mask is not None:
                keep_mask = torch.gather(keep_mask, 1, full_perm)

        if keep_mask is not None:
            # if keep_mask is True -> keeping / False -> drop (This is for the neighbor dropout.)
            sorted_mask, sort_idx = torch.sort(keep_mask.long(), dim=1, stable=True)
            mask_3d = sorted_mask.to(cell_embs.dtype).unsqueeze(-1)

            cell_embs = torch.gather(cell_embs, 1, sort_idx.unsqueeze(-1).expand_as(cell_embs))
            cell_embs = cell_embs * mask_3d # dropped out neighbors are zero-embeddings

            rel_coords = torch.gather(rel_coords, 1, sort_idx.unsqueeze(-1).expand_as(rel_coords))
            rel_coords = rel_coords * mask_3d.to(rel_coords.dtype)

        if self.use_rel_pos:
            cell_embs = cell_embs + self.rel_pos_emb(rel_coords)
            if keep_mask is not None:
                cell_embs = cell_embs * mask_3d

        return self.context_emb(cell_embs)


class ContexST(nn.Module):
    def __init__(
        self,
        gene_emb_path: str,
        vocab_path: str,
        n_layer: int = 24,
        d_state: int = 64,
        d_conv: int = 4,
        expand: int = 2,
        headdim: int = 64,
        mamba_version: str = "mamba1",
        proj_hidden: int = 2048,
        temperature: float = 0.07,
        learnable_temperature: bool = False,
        neighbor_drop_rate_1: float = 0.3,
        neighbor_drop_rate_2: float = 0.2,
        gene_drop_rate_1: float = 0.3,
        gene_drop_rate_2: float = 0.2,
        neighbor_gene_drop_rate: float = 0.2,
        gene_emb_dim: int = 512,
        use_rel_pos: bool = True,
        neighbor_order: str = "default",
        use_rotation: bool = True,
        use_contrastive_loss: bool = True,
        use_gene_pred_loss: bool = True,
        gene_pred_loss_weight: float = 1.0,
    ):
        super().__init__()
        assert use_contrastive_loss or use_gene_pred_loss
        self.use_contrastive_loss = use_contrastive_loss
        self.use_gene_pred_loss = use_gene_pred_loss
        self.use_rotation = use_rotation
        self.gene_pred_loss_weight = gene_pred_loss_weight
        self.neighbor_drop_rate_1 = neighbor_drop_rate_1
        self.neighbor_drop_rate_2 = neighbor_drop_rate_2
        self.gene_drop_rate_1 = gene_drop_rate_1 # View 1 target gene dropout rate
        self.gene_drop_rate_2 = gene_drop_rate_2 # View 2 target gene dropout rate
        self.neighbor_gene_drop_rate = neighbor_gene_drop_rate # Neighbor gene dropout rate

        self.encoder = ContexSTEncoder(
            gene_emb_path=gene_emb_path, vocab_path=vocab_path,
            n_layer=n_layer, d_state=d_state, d_conv=d_conv,
            expand=expand, headdim=headdim, mamba_version=mamba_version,
            gene_emb_dim=gene_emb_dim, use_rel_pos=use_rel_pos,
            neighbor_order=neighbor_order,
        )
        d_model = self.encoder.cell_emb.emb_dim

        if use_contrastive_loss:
            self.projection_head = nn.Sequential(
                nn.Linear(d_model, proj_hidden),
                nn.LayerNorm(proj_hidden),
                nn.GELU(),
                nn.Linear(proj_hidden, d_model),
            )
            from utils.loss import CLIPLoss
            self.contrastive_loss = CLIPLoss(
                temperature=temperature,
                learnable_temperature=learnable_temperature,
            )
        else:
            self.projection_head = None
            self.contrastive_loss = None

        if use_gene_pred_loss:
            self.gene_pred_head = nn.Sequential(
                nn.Linear(d_model, proj_hidden),
                nn.LayerNorm(proj_hidden),
                nn.GELU(),
                nn.Linear(proj_hidden, d_model),
            )
        else:
            self.gene_pred_head = None

    # for rotation robustness
    def _rotate_coords(self, rel_coords):
        if not self.use_rotation:
            return rel_coords
        B = rel_coords.shape[0] 
        device = rel_coords.device
        theta = torch.rand(B, device=device) * (2 * torch.pi) # [0, 1) * 2pi -> [0, 2pi]
        cos = torch.cos(theta)
        sin = torch.sin(theta)
        rot = torch.stack([
            torch.stack([cos, -sin], dim=-1), # [B, 2]
            torch.stack([sin,  cos], dim=-1), # [B, 2]
        ], dim=-2) # [B, 2, 2]

        # rel_coords: [B, S, 2], rot: [B, 2, 2]
        return torch.einsum('bsi,bij->bsj', rel_coords, rot.to(rel_coords.dtype))

    # for neighbor dropout
    def _drop_neighbors(self, neighbor_mask, drop_rate):
        batch, seq_len = neighbor_mask.shape
        neighbor_len = seq_len - 1
        drop_mask = torch.rand(batch, neighbor_len, device=neighbor_mask.device) > drop_rate # keep -> True
        drop_mask = drop_mask & neighbor_mask[:, :neighbor_len].bool() 
        keep_mask = torch.cat([ 
            drop_mask.float(),  
            torch.ones(batch, 1, device=neighbor_mask.device),
        ], dim=1) 
        return keep_mask # 1.0 -> keep, 0.0 -> dropout / target cell is always 1

    # for target gene mask
    def _make_gene_mask(self, target_expr, drop_rate):
        B, n_genes = target_expr.shape
        device = target_expr.device

        expressed = target_expr.abs() > 0 # only expressing genes
        rand = torch.rand(B, n_genes, device=device)
        rand = torch.where(expressed, rand, torch.full_like(rand, float('inf'))) # expressed = False -> inf

        n_expressed = expressed.sum(dim=1)
        n_mask = torch.clamp((n_expressed.float() * drop_rate).long(), min=1) # [B], ensure minimum 1

        sorted_idx = rand.argsort(dim=1)
        ranks = torch.empty_like(sorted_idx) # [B, n_genes]
        arange = torch.arange(n_genes, device=device).expand(B, -1) # [B, num_genes]
        ranks.scatter_(1, sorted_idx, arange) 

        masked = ranks < n_mask.unsqueeze(1) # masking position -> True
        gene_mask = (~masked).to(target_expr.dtype) # masking position -> 0 

        max_n_mask = int(n_mask.max().item()) 
        sentinel = n_genes
        idx_or_sentinel = torch.where(masked, arange, torch.full_like(arange, sentinel)) 
        sorted_masked, _ = idx_or_sentinel.sort(dim=1)
        masked_idx_pad = sorted_masked[:, :max_n_mask] # padding for batch process / gene index on masked position
        masked_idx_valid = masked_idx_pad < sentinel # padding position -> False (True position will get loss gradient) 
        masked_idx_pad = masked_idx_pad.clamp(max=n_genes - 1) 

        return gene_mask, masked_idx_pad, masked_idx_valid 

    def _gene_expression_loss(self, final_emb, target_expr, gene_indices,
                              masked_idx_pad, masked_idx_valid):
        proj = self.gene_pred_head(final_emb)
        gene_embs = self.encoder.cell_emb.gene_embeddings[gene_indices[masked_idx_pad]] # [B, masked, dim]
        pred_expr = torch.einsum('bd,bmd->bm', proj, gene_embs) # context-aware cell embedding (dot) masked position gene embedding
        gt_expr = torch.gather(target_expr, 1, masked_idx_pad) # target_expr = [B, n_genes], masked_idx_pad = [B, max_n_mask] 
        valid = (gt_expr > 0) & masked_idx_valid 
        if valid.any():
            return F.mse_loss(pred_expr[valid], gt_expr[valid])
        return (pred_expr * 0.0).sum()

    def _safe_all_gather(self, t):
        if not (dist.is_available() and dist.is_initialized()):
            return t
        from utils.gather import all_gather_with_grad
        return all_gather_with_grad(t)

    def forward(self, expression, target_expr, gene_indices, rel_coords, neighbor_mask):
        seq_len = rel_coords.shape[1]

        target_expr = target_expr.float()

        gene_mask_1, masked_idx_pad_1, masked_idx_valid_1 = \
            self._make_gene_mask(target_expr, self.gene_drop_rate_1)
        keep_mask_1 = self._drop_neighbors(neighbor_mask, self.neighbor_drop_rate_1)
        rel_coords_1 = self._rotate_coords(rel_coords)
        emb_1 = self.encoder(
            expression, gene_indices, rel_coords_1, seq_len,
            gene_mask_1, self.neighbor_gene_drop_rate, keep_mask=keep_mask_1,
        )

        if self.use_contrastive_loss:
            gene_mask_2, _, _ = self._make_gene_mask(target_expr, self.gene_drop_rate_2)
            keep_mask_2 = self._drop_neighbors(neighbor_mask, self.neighbor_drop_rate_2)
            rel_coords_2 = self._rotate_coords(rel_coords)
            emb_2 = self.encoder(
                expression, gene_indices, rel_coords_2, seq_len,
                gene_mask_2, self.neighbor_gene_drop_rate, keep_mask=keep_mask_2,
            )

            z_1 = self.projection_head(emb_1) # z_1 : view 1 context-aware cell embed
            z_2 = self.projection_head(emb_2) # z_2 : view 2 context-aware cell embed

            z_1_gathered = self._safe_all_gather(z_1)
            z_2_gathered = self._safe_all_gather(z_2)

            contrastive_loss = self.contrastive_loss(z_1_gathered, z_2_gathered)
        else:
            contrastive_loss = torch.tensor(0.0, device=emb_1.device)

        if self.use_gene_pred_loss:
            gene_pred_loss = self._gene_expression_loss(
                emb_1, target_expr, gene_indices, masked_idx_pad_1, masked_idx_valid_1
            )
        else:
            gene_pred_loss = torch.tensor(0.0, device=emb_1.device)

        total_loss = contrastive_loss + self.gene_pred_loss_weight * gene_pred_loss

        return {
            "contrastive": contrastive_loss,
            "gene_pred": gene_pred_loss,
            "total": total_loss,
        }
        

_NO_DECAY_NAMES = {"A_log", "D", "dt_bias"}

def build_param_groups(model: nn.Module, weight_decay: float = 0.1):
    decay_params = []
    no_decay_params = []

    for name, p in model.named_parameters():
        if not p.requires_grad:
            continue

        last = name.rsplit(".", 1)[-1]

        if last in _NO_DECAY_NAMES:
            no_decay_params.append(p)
        elif last == "bias":
            no_decay_params.append(p)
        elif last == "logit_scale":
            no_decay_params.append(p)
        elif last == "gene_embeddings":
            no_decay_params.append(p)
        elif p.ndim <= 1:
            no_decay_params.append(p)
        else:
            decay_params.append(p)

    return [
        {"params": decay_params, "weight_decay": weight_decay},
        {"params": no_decay_params, "weight_decay": 0.0},
    ]
