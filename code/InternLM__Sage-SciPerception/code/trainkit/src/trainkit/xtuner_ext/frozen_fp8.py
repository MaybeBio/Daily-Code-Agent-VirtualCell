"""Use checkpoint FP8 blocks for frozen, rank-local GLM-5.3 routed experts."""

from collections.abc import Callable
from typing import Any

import torch
from torch import nn
from xtuner.v1.engine.train_engine import HFCheckpointLoader
from xtuner.v1.float8 import float8_gmm_tile_wise as grouped_fp8
from xtuner.v1.module.grouped_linear.moe_group_linear import GroupedLinear

BLOCK = 128


class FrozenGroupedGemm(torch.autograd.Function):
    @staticmethod
    def forward(ctx: Any, inputs: torch.Tensor, weights: torch.Tensor, scales: torch.Tensor,
                counts: torch.Tensor) -> Any:
        ctx.save_for_backward(weights, scales, counts)
        if inputs.shape[0] == 0:
            return inputs.new_empty((0, weights.shape[1]), dtype=torch.bfloat16)
        inputs_fp8, input_scales = grouped_fp8.per_tile_quant(inputs.contiguous())
        return grouped_fp8.m_grouped_varlen_gemm_fp8_fp8_bf16_nt_contiguous(
            (inputs_fp8, input_scales), (weights, scales), counts,
        )

    @staticmethod
    def backward(ctx: Any, grad_output: torch.Tensor) -> tuple[Any, None, None, None]:
        weights, scales, counts = ctx.saved_tensors
        if grad_output.shape[0] == 0:
            grad_input = grad_output.new_empty((0, weights.shape[2]), dtype=torch.bfloat16)
        else:
            grad_fp8, grad_scales = grouped_fp8.per_tile_quant(grad_output.contiguous())
            grad_input = grouped_fp8.m_grouped_varlen_gemm_fp8_fp8_bf16_nt_contiguous(
                (grad_fp8, grad_scales),
                (weights.transpose(1, 2).contiguous(), scales.transpose(1, 2).contiguous()),
                counts,
            )
        return grad_input, None, None, None


class FrozenExperts(nn.Module):
    def __init__(self, original: GroupedLinear, keys: list[str]) -> None:
        super().__init__()
        if original.tp_enabled or original.moe_bias:
            raise ValueError("frozen experts require EP without expert TP or bias")
        self.parts, remainder = divmod(len(keys), original.num_routed_experts)
        if remainder or self.parts not in (1, 2):
            raise ValueError(f"unexpected Hugging Face projection mapping of {len(keys)} keys")
        self.keys = keys[original.local_expert_start * self.parts : original.local_expert_end * self.parts]
        self.shape = (original.local_num_routed_experts, original.local_out_features, original.local_in_features)
        self.register_buffer("weight", None, persistent=False)
        self.register_buffer("scale", None, persistent=False)

    @torch.no_grad()
    def load(self, loader: HFCheckpointLoader, device: torch.device) -> None:
        experts, width, inputs = self.shape
        rows = width // self.parts
        if width % self.parts or rows % BLOCK or inputs % BLOCK:
            raise ValueError(f"expert projections do not align to {BLOCK}-element blocks: {self.shape}")
        weights = torch.empty((experts, self.parts, rows, inputs), device=device, dtype=torch.float8_e4m3fn)
        scales = torch.empty((experts, self.parts, rows // BLOCK, inputs // BLOCK), device=device, dtype=torch.float32)
        for index, key in enumerate(self.keys):
            expert, part = divmod(index, self.parts)
            weight = loader.load(key)
            scale = loader.load(key + "_scale_inv")
            if (weight is None or weight.dtype != weights.dtype or weight.shape != weights.shape[-2:]
                    or scale is None or scale.dtype != scales.dtype or scale.shape != scales.shape[-2:]):
                raise ValueError(f"checkpoint tensor or block scales do not match {key}")
            weights[expert, part].copy_(weight)
            scales[expert, part].copy_(scale)
        self.weight = weights.flatten(1, 2)
        self.scale = scales.flatten(1, 2)

    def forward(self, inputs: torch.Tensor, counts: torch.Tensor, decoding: bool = False) -> torch.Tensor:
        output = FrozenGroupedGemm.apply(inputs.reshape(-1, self.shape[-1]), self.weight, self.scale, counts)
        return output.reshape(*inputs.shape[:-1], self.shape[1])


def replace_experts(model: nn.Module, hf_keys: Callable[[str], list[str]]) -> list[FrozenExperts]:
    originals = [(name, module) for name, module in model.named_modules() if isinstance(module, GroupedLinear)]
    experts = []
    for name, original in originals:
        frozen = FrozenExperts(original, hf_keys(f"{name}.weight"))
        parent, _, child = name.rpartition(".")
        setattr(model.get_submodule(parent), child, frozen)
        experts.append(frozen)
    return experts


def bf16_frozen_weights(model: nn.Module) -> None:
    from xtuner.v1.model.base import BaseModel

    pinned = {
        f"{prefix}.{name}" if prefix else name
        for prefix, module in model.named_modules() if isinstance(module, BaseModel)
        for name in module.precision.param_names
    }
    for name, module in model.named_modules():
        weight = module._parameters.get("weight")
        weight_name = f"{name}.weight" if name else "weight"
        if (weight is not None and not weight.requires_grad and weight.dtype == torch.float32
                and weight_name not in pinned and "gate" not in name.split(".")):
            module.register_parameter("weight", nn.Parameter(weight.to(torch.bfloat16), requires_grad=False))
