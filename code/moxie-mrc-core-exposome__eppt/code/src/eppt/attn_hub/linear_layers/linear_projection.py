from dataclasses import dataclass
import torch
import torch.nn as nn


@dataclass
class LNLPConfig:
    """Configuration"""

    input_dim: int
    output_shared_dim: int = 512
    dropout: float = 0.1


class LNLP(nn.Module):
    def __init__(self, config: LNLPConfig):
        """Initializes LNLP"""
        super().__init__()
        self.config = config

        self.norm = nn.LayerNorm(self.config.input_dim)
        self.lin_proj = nn.Linear(self.config.input_dim, self.config.output_shared_dim)
        self.dropout = nn.Dropout(self.config.dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """Performs forward pass"""
        x = self.norm(x)
        x = self.lin_proj(x)
        x = self.dropout(x)
        return x
