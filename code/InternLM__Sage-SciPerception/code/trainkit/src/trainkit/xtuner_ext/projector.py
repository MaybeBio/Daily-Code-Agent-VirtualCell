"""The trainable scientific atom projector in the released `sage-projector-v1` state layout.

Supports all released `atom` specs (`discrete_sizes`/`discrete_dim`, `side_dim`/`side_hidden_dim`,
`readout_classes`/`readout_uses_side`, `task_head_outputs`, `output_scale`,
`depth`/`block_mult`/`block_exit_norm`). Parameter and buffer names match `modeling_projector.build`
strictly; unsupported specs (`kind != "atom"`, `graph_layers`, `context_layers`, `stem_dims`,
non-null `tokens`) fail explicitly.
"""

from collections.abc import Sequence
import json
from pathlib import Path
from typing import Any

import torch
from torch import nn
from torch.nn import functional as F

from trainkit.xtuner_ext.projector_blocks import ClassificationReadout, OutputNorm, ResidualBlock, whole

EXPORT_FORMAT = "sage-projector-v1"
UNSUPPORTED = ("graph_layers", "context_layers", "stem_dims", "tokens")


class SciAtomProjector(nn.Module):
    def __init__(
        self,
        feature_dim: int,
        index_dim: int,
        max_atoms: int,
        hidden_dim: int,
        output_dim: int,
        output_scale: float | None = None,
        discrete_sizes: Sequence[int] = (),
        discrete_dim: int = 0,
        depth: int = 0,
        block_mult: int = 2,
        block_exit_norm: bool = False,
        side_dim: int = 0,
        side_hidden_dim: int = 128,
        readout_classes: int = 0,
        readout_uses_side: bool = True,
    ) -> None:
        super().__init__()
        self.feature_dim = feature_dim
        self.output_dim = output_dim
        self.max_atoms = max_atoms
        self.side_dim = side_dim
        self.needs_side = bool(side_dim)
        self.needs_counts = bool(readout_classes > 1)
        self.atom_index = nn.Embedding(max_atoms, index_dim)
        self.discrete = nn.ModuleList([nn.Embedding(size, discrete_dim) for size in discrete_sizes])
        width = feature_dim + index_dim + discrete_dim * len(self.discrete)
        blocks = [ResidualBlock(hidden_dim, block_mult) for _ in range(depth)]
        exit_norm = [nn.LayerNorm(hidden_dim)] if depth and block_exit_norm else []
        self.layers = nn.Sequential(
            nn.LayerNorm(width),
            nn.Linear(width, hidden_dim),
            nn.GELU(),
            *blocks,
            *exit_norm,
            nn.Linear(hidden_dim, output_dim),
        )
        for embedding in (self.atom_index, *self.discrete):
            nn.init.normal_(embedding.weight, std=0.02)
        nn.init.normal_(self.layers[-1].weight, std=0.001)
        nn.init.zeros_(self.layers[-1].bias)
        self.output_norm: nn.Module = OutputNorm(output_scale) if output_scale else nn.Identity()
        if side_dim:
            self.side = nn.Sequential(
                nn.Linear(side_dim, side_hidden_dim, bias=False),
                nn.GELU(),
                nn.Linear(side_hidden_dim, output_dim, bias=False),
            )
            nn.init.zeros_(self.side[-1].weight)
        if readout_classes:
            self.readout = ClassificationReadout(
                feature_dim, output_dim, readout_classes, side_dim if readout_uses_side else 0
            )

    def forward(
        self,
        values: torch.Tensor,
        atom_indices: torch.Tensor,
        discrete: torch.Tensor | None = None,
        *,
        side: torch.Tensor | None = None,
        counts: torch.Tensor | None = None,
    ) -> torch.Tensor:
        if values.shape[0] != atom_indices.shape[0]:
            raise ValueError(f"{values.shape[0]} payload rows but {atom_indices.shape[0]} position identities")
        if values.shape[-1] != self.feature_dim:
            raise ValueError(f"payload width {values.shape[-1]} differs from {self.feature_dim}")
        if len(self.discrete) != (0 if discrete is None else discrete.shape[-1]):
            raise ValueError("discrete atom feature columns and embeddings disagree")

        values_f = values.float()
        parts = [values_f, F.embedding(atom_indices, whole(self.atom_index.weight))]
        if discrete is not None:
            parts.extend(F.embedding(discrete[:, col], whole(emb.weight)) for col, emb in enumerate(self.discrete))
        norm, up, _ = self.layers[0], self.layers[1], self.layers[2]
        hidden = torch.cat(parts, dim=-1)
        hidden = F.layer_norm(hidden, norm.normalized_shape, whole(norm.weight), whole(norm.bias), norm.eps)
        hidden = F.gelu(F.linear(hidden, whole(up.weight), whole(up.bias)))
        for layer in list(self.layers)[3:-1]:
            if isinstance(layer, ResidualBlock):
                hidden = layer(hidden)
            else:
                hidden = F.layer_norm(
                    hidden, layer.normalized_shape, whole(layer.weight), whole(layer.bias), layer.eps
                )
        down = self.layers[-1]
        output = F.linear(hidden, whole(down.weight), whole(down.bias))
        if self.needs_side:
            if side is None:
                raise ValueError("side measurements required by projector")
            side_h = F.gelu(F.linear(side.float(), whole(self.side[0].weight)))
            output = output + F.linear(side_h, whole(self.side[2].weight))
        if hasattr(self, "readout"):
            output = output + self.readout(values_f, counts, side)
        return self.output_norm(output)


def apply_train_policy(
    model: SciAtomProjector,
    spec: dict[str, Any],
    *,
    train_core: bool = False,
    train_side_only: bool = False,
) -> None:
    """Apply released `requires_grad` policy (readout freezes classifier/core and trains `readout.bridge`)."""
    model.requires_grad_(True)
    if spec.get("readout_classes"):
        model.requires_grad_(train_core)
        model.readout.requires_grad_(False)
        model.readout.bridge.requires_grad_(True)
        if hasattr(model, "task_head"):
            model.task_head.requires_grad_(False)
    if train_side_only:
        if not spec.get("side_dim"):
            raise ValueError("side-only training requires a scientific readout side channel")
        model.requires_grad_(False)
        model.side.requires_grad_(True)


def build(
    spec: dict[str, Any],
    output_dim: int,
    *,
    train_core: bool = False,
    train_side_only: bool = False,
) -> SciAtomProjector:
    if spec.get("kind") != "atom":
        raise ValueError(f"only the atom projector is implemented, got {spec.get('kind')!r}")
    if extra := [name for name in UNSUPPORTED if spec.get(name)]:
        raise ValueError(f"unsupported projector fields: {extra}")
    discrete_sizes = tuple(int(size) for size in (spec.get("discrete_sizes") or ()))
    discrete_dim = int(spec.get("discrete_dim", 0))
    if bool(discrete_sizes) != bool(discrete_dim):
        raise ValueError("discrete_sizes and discrete_dim must be set together")
    model = SciAtomProjector(
        int(spec["feature_dim"]),
        int(spec["index_dim"]),
        int(spec["max_atoms"]),
        int(spec["hidden_dim"]),
        output_dim,
        spec.get("output_scale"),
        discrete_sizes,
        discrete_dim,
        int(spec.get("depth", 0)),
        int(spec.get("block_mult", 2)),
        bool(spec.get("block_exit_norm", False)),
        int(spec.get("side_dim", 0)),
        int(spec.get("side_hidden_dim", 128)),
        int(spec.get("readout_classes", 0)),
        bool(spec.get("readout_uses_side", True)),
    )
    if spec.get("task_head_outputs"):
        model.task_head = nn.Sequential(
            nn.LayerNorm(output_dim), nn.Linear(output_dim, int(spec["task_head_outputs"]))
        )
    apply_train_policy(model, spec, train_core=train_core, train_side_only=train_side_only)
    return model


def random_state(spec: dict[str, Any], output_dim: int, seed: int) -> dict[str, torch.Tensor]:
    """A fresh native initialization under a recorded seed, built on CPU."""
    saved = torch.random.get_rng_state()
    try:
        torch.manual_seed(seed)
        module = build(spec, output_dim)
    finally:
        torch.random.set_rng_state(saved)
    state = {name: tensor.detach().clone() for name, tensor in module.state_dict().items()}
    if any(not torch.isfinite(tensor).all() for tensor in state.values()):
        raise ValueError("the fresh projector initialization is not finite")
    return state


def share_state(state: dict[str, torch.Tensor], device: torch.device) -> dict[str, torch.Tensor]:
    """Make rank zero's values authoritative so every replica starts from one initialization."""
    import torch.distributed as dist

    shared = {name: state[name].to(device=device, dtype=torch.float32) for name in sorted(state)}
    if dist.is_initialized():
        for name in sorted(shared):
            dist.broadcast(shared[name], src=0)
    return shared


def state_fingerprint(state: dict[str, torch.Tensor]) -> dict[str, Any]:
    """Per-tensor summary used to show the replicas agree and the values are real."""
    return {
        name: {
            "shape": list(tensor.shape),
            "sum": float(tensor.double().sum()),
            "absmax": float(tensor.abs().max()),
            "finite": bool(torch.isfinite(tensor).all()),
        }
        for name, tensor in sorted(state.items())
    }


def read_state(weights: Path) -> dict[str, torch.Tensor]:
    from safetensors.torch import load_file

    state: dict[str, torch.Tensor] = load_file(str(weights))
    return state


def load_state(projector: SciAtomProjector, state: dict[str, torch.Tensor]) -> None:
    """Copy a released checkpoint (parameters and buffers) into the live module, FSDP replicas included."""
    expected = projector.state_dict(keep_vars=True)
    if set(state) != set(expected):
        raise ValueError(f"projector checkpoint does not match the runtime projector: {sorted(state)}")
    with torch.no_grad():
        for name, target in expected.items():
            value = state[name].to(dtype=target.dtype)
            local = whole(target)
            if tuple(local.shape) != tuple(value.shape):
                raise ValueError(f"{name}: checkpoint shape {tuple(value.shape)} != {tuple(local.shape)}")
            local.copy_(value.to(local.device))


def parameter_count(projector: SciAtomProjector, *, trainable_only: bool = False) -> int:
    return sum(p.numel() for p in projector.parameters() if not trainable_only or p.requires_grad)


def export(projector: SciAtomProjector, directory: Path, config: dict[str, Any], provenance: dict[str, Any]) -> Path:
    """Write `projector.safetensors` and the EvalKit-compatible `config.json`."""
    from safetensors.torch import save_file

    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    state = {
        name: whole(tensor).detach().to(device="cpu", dtype=torch.float32).contiguous()
        for name, tensor in projector.state_dict(keep_vars=True).items()
    }
    weights = directory / config["weights"]
    save_file(state, str(weights))
    spec = {**config, "format_version": EXPORT_FORMAT, "training": provenance}
    (directory / "config.json").write_text(json.dumps(spec, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")
    weights.chmod(0o644)
    (directory / "config.json").chmod(0o644)
    return directory
