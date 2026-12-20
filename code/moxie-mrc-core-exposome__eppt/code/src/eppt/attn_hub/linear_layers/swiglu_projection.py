from dataclasses import dataclass
import torch
import torch.nn as nn


@dataclass
class LNSwiGLUConfig:
    """Configuration"""

    input_dim: int
    output_shared_dim: int = 512
    dropout: float = 0.1


class LNSwiGLU(nn.Module):
    def __init__(self, config: LNSwiGLUConfig):
        """Initializes LN SwiGLU"""
        super().__init__()
        self.config = config

        self.norm = nn.LayerNorm(self.config.input_dim)
        self.linear_1 = nn.Linear(self.config.input_dim, self.config.output_shared_dim)
        self.linear_2 = nn.Linear(self.config.input_dim, self.config.output_shared_dim)
        self.dropout = nn.Dropout(self.config.dropout)

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        """Performs forward pass"""
        x = self.norm(x)
        output = self.linear_1(x)
        swish = output * torch.sigmoid(output)
        swiglu_out = swish * self.linear_2(x)
        swiglu_out = self.dropout(swiglu_out)

        return swiglu_out
