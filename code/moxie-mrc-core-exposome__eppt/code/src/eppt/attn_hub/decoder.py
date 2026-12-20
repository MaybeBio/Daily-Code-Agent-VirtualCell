import torch.nn as nn
import torch
from dataclasses import dataclass


@dataclass
class MLPConfig:
    n_genes: (
        int | dict[str, int]
    )  # length of adata.n_vars of original sc dataset - either individual or a dictionary of these.
    model_dim: int
    mlp_dim: int = 512
    dropout: float = 0.1
    initial_gate_bias: float = -2.0


class MLPDecoder(nn.Module):
    """Decodes fused attention and cell embeddings into log fold change predictions per batch"""

    def __init__(self, config: MLPConfig):
        super().__init__()
        self.config = config

        def _ctrl_out_inert_start():
            """
            Conditioning starts inert (c == 0): ctrl_mlp zeroed, gate biased
            shut, so untrained heads do not perturb the base predictions."""
            ctrl_out = self.ctrl_mlp[-1]
            if isinstance(ctrl_out, nn.Linear):
                nn.init.zeros_(ctrl_out.weight)
                nn.init.zeros_(ctrl_out.bias)
            for gate_head in self.gate_heads.values():
                if isinstance(gate_head, nn.Linear):
                    nn.init.constant_(gate_head.bias, self.config.initial_gate_bias)

        # MLP
        self.fusion_mlp = nn.Sequential(
            nn.Linear(self.config.model_dim, self.config.mlp_dim),
            nn.GELU(),
            nn.Dropout(self.config.dropout),
            nn.Linear(self.config.mlp_dim, self.config.model_dim),
            nn.Dropout(self.config.dropout),
        )
        self.ctrl_mlp = nn.Sequential(
            nn.Linear(1, config.mlp_dim), nn.GELU(), nn.Linear(config.mlp_dim, 1)
        )

        self.post_norm = nn.LayerNorm(self.config.model_dim)

        # ModuleDict check and switch
        if isinstance(config.n_genes, int):
            self.output_heads: nn.ModuleDict = nn.ModuleDict(
                {"default": nn.Linear(config.model_dim, config.n_genes)}
            )
            self.gate_heads: nn.ModuleDict = nn.ModuleDict(
                {"default": nn.Linear(config.model_dim, config.n_genes)}
            )
        else:
            self.output_heads = nn.ModuleDict(
                {
                    name: nn.Linear(config.model_dim, n)
                    for name, n in config.n_genes.items()
                }
            )
            self.gate_heads = nn.ModuleDict(
                {
                    name: nn.Linear(config.model_dim, n)
                    for name, n in config.n_genes.items()
                }
            )
        _ctrl_out_inert_start()

    def forward(self, x, domain_name="default", ctrl=None):
        head = self.post_norm(self.fusion_mlp(x))
        base = self.output_heads[domain_name](head)
        if ctrl is None:
            return base
        else:
            # Add ctrl prior gate - punishes positive LFC collapse
            c = self.ctrl_mlp(torch.log1p(ctrl).unsqueeze(-1)).squeeze(-1)
            gate = torch.sigmoid(self.gate_heads[domain_name](head))
            return base + gate * c

    def _load_from_state_dict(
        self,
        state_dict,
        prefix,
        local_metadata,
        strict,
        missing_keys,
        unexpected_keys,
        error_msgs,
    ):
        """Load decoder weights, translating keys from legacy checkpoints.

        PyTorch calls this hook automatically while recursively processing
        ``nn.Module.load_state_dict()``. Older single-head checkpoints store
        the output layer as ``output_head``; current decoders store it as the
        ``default`` entry in ``output_heads``.
        """
        if "default" in self.output_heads:
            for parameter_name in ("weight", "bias"):
                legacy_key = f"{prefix}output_head.{parameter_name}"
                current_key = f"{prefix}output_heads.default.{parameter_name}"
                if legacy_key in state_dict:
                    if current_key not in state_dict:
                        state_dict[current_key] = state_dict[legacy_key]
                    del state_dict[legacy_key]

        super()._load_from_state_dict(
            state_dict,
            prefix,
            local_metadata,
            strict,
            missing_keys,
            unexpected_keys,
            error_msgs,
        )

        _ctrl_mlp_head_checker(missing_keys, prefix)


def _ctrl_mlp_head_checker(missing_keys, prefix):
    """The conditioning heads are optional: legacy checkpoints keep their
    __init__ defaults (ctrl_mlp zero-init => c == 0 => legacy behaviour)."""
    for key in list(missing_keys):
        if key.startswith(f"{prefix}ctrl_mlp.") or key.startswith(
            f"{prefix}gate_heads."
        ):
            missing_keys.remove(key)
