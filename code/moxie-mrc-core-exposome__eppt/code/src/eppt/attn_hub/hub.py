from dataclasses import dataclass
import torch
import torch.nn as nn
from eppt.attn_hub.linear_layers.linear_projection import LNLPConfig, LNLP
from eppt.attn_hub.linear_layers.swiglu_projection import LNSwiGLUConfig, LNSwiGLU
# B = batch size (cells for cell_x or experiments for gnn_x)
# Lq = number of query tokens from the SC model - going to be 1 at cell embedding level
# Lk = number of exposure-filtered GNN nodes - dependent on node overlap between GNN and exposure
# D = shared embedding size, e.g. 512 - controlled by model_dim
# H = number of heads
# Dh = D // H


@dataclass
class AttnHubConfig:
    """Configuration"""

    compound_mask: torch.Tensor
    model_dim: int
    num_heads: int = 8
    dropout: float = 0.1
    temperature: float = 1.0

    def __post_init__(self):
        if self.model_dim % self.num_heads != 0:
            raise ValueError("output_shared_dim must be divisible by num_heads")
        if not (0.0 <= self.dropout < 1.0):
            raise ValueError("dropout must be in [0.0, 1.0)")

        self.linear_config = LNLPConfig(input_dim=self.model_dim)
        self.swish_config = LNSwiGLUConfig(input_dim=self.model_dim)


class MultiHeadCrossAttn(nn.Module):
    """
    Inputs
      cell_x: [B, 1, D]
      gnn_x: [B, Lk, D]
    """

    def __init__(self, config: AttnHubConfig, gnn_concat_dim: int):
        super().__init__()
        self.config = config
        self.num_heads = config.num_heads
        self.head_dim = self.config.model_dim // self.num_heads

        # Compound mask: static data, moved to device explicitly in Trainer
        self.compound_mask = config.compound_mask

        # Alpha initialisation for auto balancer
        self.alpha = nn.Parameter(torch.tensor(0.0))

        # Project concatenated GNN embeddings to model_dim
        self.gnn_proj = nn.Linear(gnn_concat_dim, self.config.model_dim)

        # Upstream encoder load-in
        self.q_encoder = LNLP(self.config.linear_config)
        self.k_encoder = LNLP(self.config.linear_config)
        self.v_encoder = LNSwiGLU(self.config.swish_config)

        # Attention mechanism
        self.attn = nn.MultiheadAttention(
            embed_dim=self.config.model_dim,
            num_heads=self.config.num_heads,
            dropout=self.config.dropout,
            batch_first=True,
        )

    def forward(
        self,
        cell_x: torch.Tensor,
        gnn_x: torch.Tensor,
        perturb_idx: torch.Tensor,
        compound_mask=None,
    ):
        active_mask = compound_mask if compound_mask is not None else self.compound_mask
        cell_x, gnn_x = _norm_tensor_shape(cell_x, gnn_x)

        # Project to model_dim
        gnn_x = self.gnn_proj(gnn_x)

        # Encode qkv
        q = self.q_encoder(cell_x)
        k = self.k_encoder(gnn_x)
        v = self.v_encoder(gnn_x)

        # Temperature
        q = q / self.config.temperature

        # Logit Bias Soft Masking
        logit_bias = self._auto_balancer(active_mask, perturb_idx)  # [B, Lk]
        logit_bias = logit_bias.unsqueeze(1)  # [B, 1, Lk]

        # Expand to [B*num_heads, 1, Lk] for nn.MultiheadAttention
        logit_bias = logit_bias.repeat(self.num_heads, 1, 1)

        # Attention with bias
        attn_out, attn_weights = self.attn(
            query=q,
            key=k,
            value=v,
            attn_mask=logit_bias,
            need_weights=True,
        )
        # Control index: last column of compound_mask is always the zero-padded
        # control column (appended by all callers).  Used to zero out the
        # attention residual for unperturbed cells so they don't receive
        # unfocused GNN signal.

        # Zero out attention for control (unperturbed) cells so they receive
        # only the cell embedding, not unfocused GNN signal.
        control_idx = active_mask.shape[1] - 1
        is_control = (perturb_idx == control_idx).unsqueeze(-1).unsqueeze(-1)
        attn_out = attn_out.masked_fill(is_control, 0.0)

        output = _squeeze_merge_heads(q, attn_out)  # [B, D]
        return output, attn_weights

    def _auto_balancer(self, active_mask, perturb_idx: torch.Tensor):
        """
        Returns logit bias: [B, Lk]
        - 0 for genes IN the drug's list (attend normally)
        - -beta for genes NOT in the drug's list (attend less)
        """
        foreground_mask = active_mask[:, perturb_idx]
        foreground_mask = foreground_mask.T  # [B, Lk]
        background_mask = (
            1 - foreground_mask
        )  # [B, Lk] - inverts the list so 1 means background gene - allows logit transformation

        N_list = foreground_mask.sum(dim=-1, keepdim=True)
        N_non_list = background_mask.sum(dim=-1, keepdim=True)
        size_correction = torch.log((N_list + 1e-6) / (N_non_list + 1e-6))

        beta = size_correction - self.alpha  # [B, 1]

        bias = background_mask * beta  # [B, Lk] — broadcasts [B,1] across Lk

        no_list = N_list.squeeze(-1) < 0.5
        bias[no_list] = 0.0

        return bias  # [B, Lk]


def _norm_tensor_shape(cell_x, gnn_x):
    if cell_x.ndim == 2:
        cell_x = cell_x.unsqueeze(1)  # [B, D] -> [B, 1, D]
    if gnn_x.ndim == 2:
        gnn_x = gnn_x.unsqueeze(0).expand(
            cell_x.size(0), -1, -1
        )  # [Lk, D] -> [B, Lk, D]

    return cell_x, gnn_x


def _squeeze_merge_heads(cell_x, attn_out):
    assert cell_x.shape[1] == 1 and attn_out.shape[1] == 1
    return attn_out.squeeze(1) + cell_x.squeeze(1)
