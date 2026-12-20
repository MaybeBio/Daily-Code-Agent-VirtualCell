import torch
import torch.nn as nn
from typing import Dict
from eppt.attn_hub.hub import AttnHubConfig, MultiHeadCrossAttn
from eppt.attn_hub.decoder import MLPConfig, MLPDecoder


class EPPTModel(nn.Module):
    def __init__(
        self,
        embedding_dim: int,
        gnn_concat_dim: int,
        n_genes: int | Dict[str, int],
        compound_mask: torch.Tensor,
    ):
        super().__init__()
        self.attn_config = AttnHubConfig(
            compound_mask=compound_mask, model_dim=embedding_dim
        )
        self.attn = MultiHeadCrossAttn(self.attn_config, gnn_concat_dim)

        mlp_config = MLPConfig(n_genes=n_genes, model_dim=embedding_dim)
        self.decoder = MLPDecoder(mlp_config)

    def forward(
        self,
        cell_x: torch.Tensor,
        gnn_x: torch.Tensor,
        perturb_idx: torch.Tensor,
        domain_name="default",
        compound_mask=None,
        ctrl=None,
    ):
        residual_embeddings, attn_weights = self.attn(
            cell_x=cell_x,
            gnn_x=gnn_x,
            perturb_idx=perturb_idx,
            compound_mask=compound_mask,
        )
        lfc_predictions = self.decoder(residual_embeddings, domain_name, ctrl)

        return lfc_predictions, attn_weights
