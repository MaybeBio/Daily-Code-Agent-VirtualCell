"""Experiment 8. Microbatches, optimizer-state restarts, mixed precision, activation checkpointing, and SDPA scaling."""
import copy
from time import perf_counter

import torch
import torch.nn.functional as F
from torch.utils.checkpoint import checkpoint

from .common import classifier, tensor
from .data import development


def update(model, opt, x, y, micro, use_bf16=False):
    opt.zero_grad(set_to_none=True)
    dev_type = "mps" if x.device.type == "mps" else "cpu"
    for start in range(0, len(x), micro):
        with torch.autocast(device_type=dev_type, dtype=torch.bfloat16, enabled=use_bf16):
            z = model(x[start:start + micro]).flatten()
            loss = F.binary_cross_entropy_with_logits(z, y[start:start + micro], reduction="sum") / len(x)
        loss.backward()
    opt.step()


def distance(a, b):
    return max(float((p - q).detach().abs().max()) for p, q in zip(a.parameters(), b.parameters()))


class DeepBlock(torch.nn.Module):
    def __init__(self, d):
        super().__init__()
        self.layers = torch.nn.ModuleList([
            torch.nn.Sequential(torch.nn.Linear(d, d), torch.nn.GELU(), torch.nn.Linear(d, d))
            for _ in range(4)
        ])
        self.head = torch.nn.Linear(d, 1)

    def forward(self, x, use_ckpt=False):
        for block in self.layers:
            if use_ckpt:
                x = x + checkpoint(block, x, use_reentrant=False)
            else:
                x = x + block(x)
        return self.head(x).flatten()


def systems(c, micro=24, precision="fp32"):
    x, y, *_ = development()
    x, y = tensor(x[:101], c.device), tensor(y[:101].astype("float32"), c.device)
    model = classifier(x.shape[1]).to(c.device)
    full = copy.deepcopy(model)
    opt = torch.optim.AdamW(model.parameters(), lr=.002)
    reference = torch.optim.AdamW(full.parameters(), lr=.002)
    use_bf16 = (precision == "bf16")

    start = perf_counter()
    update(model, opt, x, y, micro, use_bf16=use_bf16)
    update(full, reference, x, y, 101, use_bf16=use_bf16)
    micro_error = distance(model, full)

    path = c.out / "restart.pt"
    torch.save({"weights": model.state_dict(), "optimizer": opt.state_dict(), "step": 1}, path)
    update(model, opt, x, y, micro, use_bf16=use_bf16)
    restored = classifier(x.shape[1]).to(c.device)
    state = torch.load(path, map_location=c.device, weights_only=True)
    restored.load_state_dict(state["weights"])
    resumed = torch.optim.AdamW(restored.parameters(), lr=.002)
    resumed.load_state_dict(state["optimizer"])
    update(restored, resumed, x, y, micro, use_bf16=use_bf16)
    restart_error = distance(restored, model)

    # Activation checkpointing gradient-equivalence check (same gradients, lower peak activation memory).
    deep_a = DeepBlock(x.shape[1]).to(c.device)
    deep_b = copy.deepcopy(deep_a)
    loss_a = F.binary_cross_entropy_with_logits(deep_a(x, use_ckpt=False), y)
    loss_a.backward()
    loss_b = F.binary_cross_entropy_with_logits(deep_b(x, use_ckpt=True), y)
    loss_b.backward()
    ckpt_grad_error = max(
        float((pa.grad - pb.grad).abs().max())
        for pa, pb in zip(deep_a.parameters(), deep_b.parameters())
    )

    # Dense attention score-matrix memory scaling (batch=8, heads=8, FP32 vs BF16) for long genomes.
    bytes_per_elem = 2 if use_bf16 else 4
    dense_attn_mib_4k = (8 * 8 * 4096 * 4096 * bytes_per_elem) / (1024 ** 2)
    dense_attn_mib_64k = (8 * 8 * 65536 * 65536 * bytes_per_elem) / (1024 ** 2)

    return {
        "microbatch_max_parameter_error": micro_error,
        "restart_max_parameter_error": restart_error,
        "activation_ckpt_max_grad_error": ckpt_grad_error,
        "checkpoint_bytes": int(path.stat().st_size),
        "precision": precision,
        "dense_attn_mib_len4096": float(dense_attn_mib_4k),
        "dense_attn_mib_len65536": float(dense_attn_mib_64k),
        "experiment_seconds": float(perf_counter() - start),
        "effective_batch": int(len(x)),
        "microbatch": int(micro),
    }
