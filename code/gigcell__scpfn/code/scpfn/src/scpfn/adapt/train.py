"""Continued training of TabICLv2 and Kumo-Tabular on the cellular prior (the paper's c2b40k, k2b_l40k and Kumo-S runs).

    import yaml
    from scpfn.adapt import train_tabular
    train_tabular(yaml.safe_load(open("configs/train/tabular/tabiclv2_c2b.yaml")))

Optimisation as in the paper: every update accumulates
the gradients of 16 stream tasks and then 4 replay tasks (each valid task's loss / the number of valid tasks), clips
the global norm to 1.0 and takes one AdamW step (weight decay 0, betas 0.9 / 0.999) at the peak learning rate times
a linear warm-up over the first 5% of updates and a cosine to 0. fp32 with TF32 matmuls; attention runs on the flash /
memory-efficient / math kernels in forward and backward.

TabICLv2: the released network with block recomputation; ``TabICL._train_forward`` on the task's ensemble tables and
the cross-entropy of the query logits of its K classes. Milestones: TabICL ``{config, state_dict}`` checkpoints
(``TabICLPredictor``). Kumo-Tabular: the inner classifier behind the library's class wrapper (eval mode, gradients
on); the library's default recipe fitted on the support with 4 members (CUDA generator seeded with the task's
ensemble seed), of which the task's 1 or 2 members, ranked by a hash of that seed, are back-propagated, each with its
cross-entropy x weight / members; replay and generic tables keep the query rows of the context's classes; block
gradient checkpointing. Milestones: the classifier's state dict (``KumoPredictor``).

``deterministic: true`` runs deterministic algorithms (``torch.use_deterministic_algorithms``, cuBLAS workspace
:4096:8): bitwise-repeatable runs on one machine; the paper's runs used the default, nondeterministic kernels.

Outputs in ``output``: ``training.jsonl`` (one row per update), ``checkpoints/`` (milestones) and ``recovery.pt``
(every ``recovery_every`` updates; ``resume`` continues from it). Relative paths in a config (``output``,
``stream.prior``, ``model.weights``) are relative to the config file (``config_path`` when it is passed as a dict).
"""
from __future__ import annotations

import contextlib
import hashlib
import io
import json
import math
import os
import random
import time
from pathlib import Path

import numpy as np
import torch
import torch.nn.functional as F

from .stream import REPLAY_PER_UPDATE, TASKS_PER_UPDATE, Producer, Table

INVALID_CAP = 40
RECIPE_MEMBERS = 4


def lr_multiplier(step: int, total: int, warmup: int, min_ratio: float = 0.0) -> float:
    """Linear warm-up to 1, then cosine to ``min_ratio`` (``step`` is 1-based)."""
    if step <= warmup:
        return float(step) / float(max(warmup, 1))
    progress = float(step - warmup) / float(max(total - warmup, 1))
    cosine = 0.5 * (1.0 + math.cos(math.pi * min(max(progress, 0.0), 1.0)))
    return float(min_ratio) + (1.0 - float(min_ratio)) * cosine


@contextlib.contextmanager
def _numerics(device: torch.device):
    """TF32 matmuls and one attention-kernel set (forward and backward must match under recomputation)."""
    if device.type != "cuda":
        yield
        return
    from torch.nn.attention import SDPBackend, sdpa_kernel

    saved = torch.backends.cuda.matmul.allow_tf32, torch.backends.cudnn.allow_tf32
    torch.backends.cuda.matmul.allow_tf32 = torch.backends.cudnn.allow_tf32 = True
    try:
        with sdpa_kernel([SDPBackend.FLASH_ATTENTION, SDPBackend.EFFICIENT_ATTENTION, SDPBackend.MATH]):
            yield
    finally:
        torch.backends.cuda.matmul.allow_tf32, torch.backends.cudnn.allow_tf32 = saved


def _save(path: Path, value) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    buffer = io.BytesIO()
    torch.save(value, buffer)
    temporary = path.with_name(f".{path.name}.tmp")
    temporary.write_bytes(buffer.getvalue())
    os.replace(temporary, path)


def _cpu_state(module: torch.nn.Module) -> dict:
    return {key: value.detach().to("cpu").clone() for key, value in module.state_dict().items()}  # layouts kept


class TabICLLearner:
    def __init__(self, config: dict, device: torch.device):
        from tabicl._model.tabicl import TabICL

        from .tabicl import RELEASED

        weights = config["model"].get("weights", "released")
        if weights == "released":
            from huggingface_hub import hf_hub_download

            weights = hf_hub_download(*RELEASED[:2], revision=RELEASED[2])
        payload = torch.load(weights, map_location="cpu", weights_only=True)
        self.config, self.device = dict(payload["config"]), device
        self.model = TabICL(**{**self.config, "recompute": bool(config["optimization"].get("recompute", True))})
        self.model.load_state_dict(payload["state_dict"], strict=True)
        self.model.to(device).train()
        self.parameters = list(self.model.parameters())

    def optimizer(self, lr: float, weight_decay: float, betas) -> torch.optim.Optimizer:
        return torch.optim.AdamW(self.parameters, lr=lr, weight_decay=weight_decay, betas=tuple(betas),
                                 fused=self.device.type == "cuda")

    def backward(self, table: Table, valid: int) -> float:
        if table.tabicl is not None:
            x, y_support, y_query = table.tabicl
        else:  # a TabICL-prior table: one member, its own rows and labels
            x, y_support, y_query = np.concatenate([table.xs, table.xq])[None], table.ys[None], table.yq[None]
        k = int(max(y_support.max(), y_query.max())) + 1
        with _numerics(self.device), torch.autocast(self.device.type, enabled=False):
            logits = self.model._train_forward(torch.from_numpy(x).to(self.device),
                                               torch.from_numpy(y_support).to(self.device, torch.float32),
                                               d=None, embed_with_test=False)
        loss = F.cross_entropy(logits[..., :k].float().reshape(-1, k),
                               torch.from_numpy(y_query).to(self.device).reshape(-1))
        with _numerics(self.device):
            (loss / valid).backward()
        return float(loss.detach())

    def state(self) -> dict:
        return self.model.state_dict()

    def load(self, state: dict) -> None:
        self.model.load_state_dict(state, strict=True)

    def milestone(self, path: Path) -> Path:
        path = path.with_suffix(".ckpt")
        _save(path, {"config": self.config, "state_dict": _cpu_state(self.model)})
        return path


class KumoLearner:
    def __init__(self, config: dict, device: torch.device):
        import sdm

        from .kumo import load_state

        state, size = load_state(config["model"].get("weights", "large"), device)
        self.model = sdm.models.KumoTabular(task="classification", size=size, pretrained=False, device="meta")
        self.inner = self.model.models["classification"]
        self.inner.load_state_dict(state, strict=True, assign=True)
        self.model.eval()  # the library's training flag stays off; gradients flow through the inner network
        self.device, self.replay_seed = device, int(config["replay"]["seed"])
        self.parameters = [p for p in self.inner.parameters() if p.requires_grad]
        for block in [*self.inner.row_embedding.col_blocks, *self.inner.row_embedding.row_blocks]:
            _checkpoint(block)

    def optimizer(self, lr: float, weight_decay: float, betas) -> torch.optim.Optimizer:
        return torch.optim.AdamW(self.parameters, lr=lr, weight_decay=weight_decay, betas=tuple(betas))

    def backward(self, table: Table, valid: int) -> float:
        with _numerics(self.device):
            return self._backward(table, 1.0 / valid)

    def _backward(self, table: Table, weight: float) -> float:
        from sdm.processing.execution import RecipeExecution

        def tensor(a, dtype):
            return torch.from_numpy(np.ascontiguousarray(a, dtype=dtype)).to(self.device)
        xs, ys, xq, yq = (tensor(table.xs, np.float32), tensor(table.ys, np.int64), tensor(table.xq, np.float32),
                          tensor(table.yq, np.int64))
        seed = table.seed if table.kind != "replay" else int.from_bytes(
            hashlib.sha256(f"k2b-replay:{self.replay_seed}:{table.index}".encode()).digest()[:4], "big")
        execution = RecipeExecution(self.model.default_recipe())
        generator = torch.Generator(xs.device).manual_seed(int(seed))
        with torch.amp.autocast(xs.device.type, enabled=False), torch.no_grad():
            contexts = execution.fit_transform(x=xs, y=ys.unsqueeze(-1), related_tables=None,
                                               num_members=RECIPE_MEMBERS, generator=generator)
            queries = execution.transform(x=xq, related_tables=None)
        members = [(torch.cat([c.x.numerical, q.x.numerical], dim=-2), c.y.categorical.code.squeeze(-1),
                    c.y.categorical.categories[0]) for c, q in zip(contexts, queries, strict=True)]
        def rank(member):  # the members back-propagated: ranked by a hash of the task's seed
            return hashlib.sha256(f"k2b-member:{int(seed)}:{member}".encode()).hexdigest()
        chosen = sorted(range(RECIPE_MEMBERS), key=rank)[:table.members]
        losses = []
        for position in chosen:
            x, y, classes = members[position]
            target = (classes.unsqueeze(0) == yq.unsqueeze(1)).long().argmax(dim=1)
            mask = torch.zeros(x.size(-1), dtype=torch.bool, device=x.device)
            with torch.amp.autocast(self.device.type, enabled=False):
                logits = self.model.ecoc(model=self.inner, x=x, y=y, num_classes=int(classes.numel()), num_members=1,
                                         cache=None, generator=None, categorical_mask=mask)
            loss = F.cross_entropy(logits.float(), target)
            (loss * (weight / len(chosen))).backward()
            losses.append(float(loss.detach()))
        return float(np.mean(losses))

    def state(self) -> dict:
        return self.inner.state_dict()

    def load(self, state: dict) -> None:
        self.inner.load_state_dict(state, strict=True)

    def milestone(self, path: Path) -> Path:
        path = path.with_suffix(".pt")
        _save(path, _cpu_state(self.inner))
        return path


def _checkpoint(block: torch.nn.Module) -> None:
    """Gradient checkpointing of one block from outside the library (a pass-through without gradients)."""
    import torch.utils.checkpoint as checkpoint

    original = type(block).forward.__get__(block)

    def forward(*args, **kwargs):
        if torch.is_grad_enabled():
            return checkpoint.checkpoint(original, *args, use_reentrant=False, **kwargs)
        return original(*args, **kwargs)
    block.forward = forward


def kumo_view(table: Table) -> Table:
    """Replay / generic tables for Kumo: query rows of classes absent from the context are dropped."""
    if not table.valid or table.kind == "cellular":
        return table
    present = np.unique(table.ys)
    keep = np.isin(table.yq, present)
    if present.size < 2 or not keep.any():
        return Table(table.kind, table.index, False, "no context class pair or query row", members=table.members,
                     seed=table.seed)
    return Table(table.kind, table.index, True, None, table.xs, table.ys, table.xq[keep], table.yq[keep],
                 members=table.members, seed=table.seed)


def _read_config(config) -> dict:
    """The config with its relative paths resolved against the config file (or the working directory)."""
    import yaml

    if isinstance(config, (str, Path)):
        config = {**yaml.safe_load(Path(config).read_text()), "config_path": str(config)}
    root = Path(config["config_path"]).parent if config.get("config_path") else Path.cwd()
    config = {**config, "output": str(root / config["output"]), "stream": dict(config["stream"]),
              "model": dict(config["model"])}
    if "prior" in config["stream"]:
        config["stream"]["prior"] = str(root / config["stream"]["prior"])
    if config["model"].get("weights") not in (None, "released", "small", "medium", "large"):
        config["model"]["weights"] = str(root / config["model"]["weights"])
    return config


def train_tabular(config, resume=None, max_updates: int | None = None) -> Path:
    """Continued training of a ``kind: tabicl`` or ``kind: kumo`` run config (dict or path); returns the output."""
    config = _read_config(config)
    kind, out = config["kind"], Path(config["output"])
    opt, stream, replay = config["optimization"], config["stream"], config["replay"]
    num_tasks = int(stream["num_tasks"])
    if num_tasks % TASKS_PER_UPDATE or int(opt.get("tasks_per_update", TASKS_PER_UPDATE)) != TASKS_PER_UPDATE \
            or int(replay.get("per_update", REPLAY_PER_UPDATE)) != REPLAY_PER_UPDATE:
        raise ValueError("the paper's runs take 16 stream and 4 replay tasks per update")
    deterministic = torch.are_deterministic_algorithms_enabled()
    if config.get("deterministic"):  # before the first cuBLAS call of the process
        os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
        torch.use_deterministic_algorithms(True)
    try:
        return _train(config, kind, out, opt, stream, replay, resume, max_updates)
    finally:
        torch.use_deterministic_algorithms(deterministic)


def _train(config, kind, out, opt, stream, replay, resume, max_updates) -> Path:
    num_tasks = int(stream["num_tasks"])
    total = num_tasks // TASKS_PER_UPDATE
    warmup = max(1, math.ceil(float(opt.get("warmup_fraction", 0.05)) * total))
    milestones = {math.ceil(int(m) / TASKS_PER_UPDATE): int(m) for m in config.get("milestones", [])}
    device = torch.device(config.get("device") or ("cuda" if torch.cuda.is_available() else "cpu"))
    seed = int(opt.get("seed", 42))
    torch.manual_seed(seed)
    np.random.seed(seed)
    random.seed(seed)
    learner = (TabICLLearner if kind == "tabicl" else KumoLearner)(config, device)
    optimizer = learner.optimizer(float(opt["lr"]), float(opt.get("weight_decay", 0.0)), opt.get("betas", (0.9, 0.999)))
    step, invalid_seen = 0, 0
    out.mkdir(parents=True, exist_ok=True)
    if resume:
        state = torch.load(resume, map_location="cpu", weights_only=False)
        learner.load(state["model"])
        optimizer.load_state_dict(state["optimizer"])
        step, invalid_seen = int(state["update"]), int(state["invalid_seen"])
    stop = total if max_updates is None else min(total, step + int(max_updates))
    log = out / "training.jsonl"
    if not resume and log.exists():
        raise FileExistsError(f"{out} already holds a run; resume it or choose another output")
    producers = config.get("producers", {})

    def save_recovery():
        _save(out / "recovery.pt", {"update": step, "invalid_seen": invalid_seen, "model": learner.state(),
                                    "optimizer": optimizer.state_dict()})

    with Producer(stream, replay["seed"], tabicl=kind == "tabicl", num_tasks=num_tasks, **producers) as producer:
        stream_tables = producer.stream(step * TASKS_PER_UPDATE)
        replay_tables = producer.replay(step * REPLAY_PER_UPDATE)
        while step < stop:
            started = time.perf_counter()
            tables = [next(stream_tables) for _ in range(TASKS_PER_UPDATE)] + \
                     [next(replay_tables) for _ in range(REPLAY_PER_UPDATE)]
            if kind == "kumo":
                tables = [kumo_view(table) for table in tables]
            valid = [table for table in tables if table.valid]
            invalid_seen += len(tables) - len(valid)
            if invalid_seen > INVALID_CAP:
                raise RuntimeError(f"more than {INVALID_CAP} invalid tasks by update {step + 1}")
            lr = float(opt["lr"]) * lr_multiplier(step + 1, total, warmup, float(opt.get("min_lr_ratio", 0.0)))
            optimizer.zero_grad(set_to_none=True)
            losses: dict = {"cellular": [], "generic": [], "replay": []}
            skipped = 0
            for table in valid:
                try:
                    losses[table.kind].append(learner.backward(table, len(valid)))
                except torch.OutOfMemoryError:  # TabICL: skip the micro-batch; Kumo stops
                    if kind != "tabicl":
                        raise
                    skipped += 1
                    torch.cuda.empty_cache()
            if skipped > max(1, len(valid) // 10):
                raise RuntimeError(f"{skipped} micro-batches out of memory at update {step + 1}")
            norm = float(torch.nn.utils.clip_grad_norm_(learner.parameters, float(opt.get("gradient_clip_norm", 1.0))))
            if not math.isfinite(norm):
                raise FloatingPointError(f"non-finite gradient norm at update {step + 1}")
            for group in optimizer.param_groups:
                group["lr"] = lr
            optimizer.step()
            optimizer.zero_grad(set_to_none=True)
            step += 1
            stream_losses = losses["cellular"] + losses["generic"]
            row = {"update": step, "lr": lr, "loss_cellular": float(np.mean(stream_losses)) if stream_losses else None,
                   "loss_replay": float(np.mean(losses["replay"])) if losses["replay"] else None,
                   "gradient_norm": norm, "invalid_tasks": len(tables) - len(valid),
                   "seconds": time.perf_counter() - started}
            with log.open("a") as handle:
                handle.write(json.dumps(row) + "\n")
            if step in milestones:
                learner.milestone(out / "checkpoints" / f"{kind}_cpt_ep{milestones[step]:06d}")
            if step in milestones or step % int(config.get("recovery_every", 50)) == 0 or step == stop:
                save_recovery()
    return out
