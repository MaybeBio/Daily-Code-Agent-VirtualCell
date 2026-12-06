"""Train CellPFN on the CellPrior task stream, update for update as in the paper.

    scpfn train --config configs/train/cellpfn/04_G1v2p.yaml [--resume <state>] [--max-updates N]

A run config has the task stream (``prior:``, ``tasks:``; read by ``pyscprior``) and four training sections:
``model:`` (CellPFN keyword arguments), ``optimizer:`` (AdamW, learning-rate schedule, clipping, the gene-gene
operator's parameter group), ``init:`` (from scratch with a seed, or from a training state; a model with the operator
started from an operator-free state is the zero-initialised operator fork) and ``output:`` (directory, checkpoint and
state steps). Relative paths are relative to the config file (``config_path`` when the config is passed as a dict).

One update consumes the next ``tasks_per_update`` (4) tasks of the stream. Each admitted task is a separate forward
(bf16 autocast on CUDA) and backward pass of its query cross-entropy, weighted by 1 / (admitted tasks of the update).
A task the prior rejected (``Task.admitted`` False) has weight 0 and is not shown to the model; an update without an
admitted task makes no optimizer step. The gradient is clipped to ``gradient_clip_norm`` (the operator's parameters
separately), and AdamW steps at lr x ``lr_multiplier(step)`` (the operator group also x its scale and linear ramp).

Outputs in ``output.dir``: ``train_log.jsonl`` (one record per update), ``checkpoints/checkpoint_<step>.pt``
(``model_kwargs`` and ``model_state_dict``, see ``scpfn.model.load_checkpoint``) at the checkpoint steps, and training
states (model, optimizer, RNG and stream cursor) to resume from: ``states/state_<step>.pt`` at the start, at the
checkpoint steps and at the end of every invocation, ``states/latest.pt`` every ``state_every`` updates.
"""
from __future__ import annotations

import copy
import json
import math
import os
import random
from collections.abc import Callable, Iterable, Mapping
from contextlib import closing
from pathlib import Path
from typing import Any

import numpy as np
import torch
import torch.nn.functional as F
import yaml

from scpfn.model import CellPFN, DenseEpisodeBatch

STATE_KIND = "scpfn-cellpfn-training-state"
FORK_CHECK_CASES = ((4, 1, 2048), (4, 10, 2048), (2, 100, 4096), (8, 4, 8192))  # (classes, support/class, genes)


# ------------------------------------------------------------------------------------------------ schedule


def lr_multiplier(step: int, horizon: int, warmup: int, min_ratio: float) -> float:
    """Learning-rate factor of update ``step`` (1-based): linear warm-up to 1 over ``warmup`` updates, then a cosine to
    ``min_ratio`` at ``horizon`` and constant after it (``closed_form_warmup_cosine_floor_v2`` of the original)."""
    if step <= int(warmup):
        return float(step / max(int(warmup), 1))
    progress = (step - int(warmup)) / max(int(horizon) - int(warmup), 1)
    cosine = 0.5 * (1.0 + math.cos(math.pi * min(max(progress, 0.0), 1.0)))
    return float(float(min_ratio) + (1.0 - float(min_ratio)) * cosine)


def operator_lr_factor(step: int, operator: Mapping[str, Any]) -> float:
    """Extra factor of the gene-gene operator's group: ``lr_scale`` x a linear ramp over ``warmup_updates`` updates
    from ``start_update`` (the update at which the operator was added)."""
    ramp = min(1.0, max(0, int(step) - int(operator["start_update"])) / max(int(operator["warmup_updates"]), 1))
    return float(operator["lr_scale"]) * ramp


# ------------------------------------------------------------------------------------------------ one update


def log1p_cp10k(values: torch.Tensor) -> torch.Tensor:
    """The processed view: log1p(10,000 x counts / cell total), row by row in float32 (cells without counts stay 0)."""
    with torch.autocast(device_type=values.device.type, enabled=False):
        expression = values.float()
        depths = expression.sum(dim=1, keepdim=True)
        scale = torch.where(depths > 0, expression.new_tensor(10_000.0) / depths.clamp_min(1.0),
                            torch.zeros_like(depths))
        return torch.log1p(expression * scale)


def task_episode(task: Any) -> DenseEpisodeBatch:
    """A pyscprior task as the model sees it (CPU tensors; processed tasks as log1p-CP10K)."""
    support_x, query_x = torch.from_numpy(task.support_x), torch.from_numpy(task.query_x)
    if task.observation_mode == "processed":
        support_x, query_x = log1p_cp10k(support_x), log1p_cp10k(query_x)
    return DenseEpisodeBatch(support_x=support_x, support_y=torch.from_numpy(task.support_y), query_x=query_x,
                             query_y=torch.from_numpy(task.query_y), class_ids=torch.arange(int(task.num_classes)))


def train_update(model: CellPFN, optimizer: torch.optim.Optimizer, tasks: list, step: int,
                 settings: Mapping[str, Any], device: torch.device) -> dict[str, Any]:
    """Update ``step`` (1-based) on its tasks; returns the log record. ``settings``: the ``optimizer:`` section."""
    model.train()
    optimizer.zero_grad(set_to_none=True)
    admitted = np.asarray([float(bool(task.admitted)) for task in tasks], dtype=np.float64)
    total = float(np.sum(admitted, dtype=np.float64))
    weights = [float(value / total) if total else 0.0 for value in admitted]
    loss = 0.0
    for task, weight in zip(tasks, weights, strict=True):
        if weight == 0.0:
            continue
        episode = task_episode(task).to(device)
        with torch.autocast(device_type=device.type, dtype=torch.bfloat16, enabled=device.type == "cuda"):
            output = model(episode, observation_mode=task.observation_mode)
        with torch.autocast(device_type=device.type, enabled=False):
            objective = F.cross_entropy(output.logits.float(), output.y_q)
            weighted = objective * float(weight)
        weighted.backward()
        loss += float(objective.detach().cpu()) * float(weight)
    groups, clip = optimizer.param_groups, float(settings["gradient_clip_norm"])
    norms = [torch.zeros((), device=device)] * len(groups)
    if total:
        # One global norm per parameter group: the operator's gradients never rescale the backbone's.
        norms = [torch.nn.utils.clip_grad_norm_(group["params"], clip) for group in groups]
        if not all(bool(torch.isfinite(norm)) for norm in norms):
            raise FloatingPointError(f"non-finite gradient norm at update {step}")
    multiplier = lr_multiplier(step, settings["horizon_updates"], settings["warmup_updates"], settings["min_lr_ratio"])
    for index, group in enumerate(groups):
        group["lr"] = float(settings["lr"]) * multiplier * (
            1.0 if index == 0 else operator_lr_factor(step, settings["operator"]))
    if total:
        optimizer.step()
    record = {"step": int(step), "loss": loss, "lr": float(groups[0]["lr"]), "gradient_norm": float(norms[0]),
              "admitted": int(total), "tasks": [int(task.spec.index) for task in tasks]}
    if len(groups) > 1:
        record.update(operator_lr=float(groups[1]["lr"]), operator_gradient_norm=float(norms[1]))
    return record


# ------------------------------------------------------------------------------------------------ model and state


def set_seeds(seed: int) -> None:
    random.seed(int(seed))
    np.random.seed(int(seed))
    torch.manual_seed(int(seed))
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(int(seed))


def build_optimizer(model: CellPFN, settings: Mapping[str, Any], device: torch.device) -> torch.optim.AdamW:
    """AdamW over the backbone, plus a second group for the gene-gene operator's parameters (if any)."""
    operator = set(model.gene_gene_parameter_names())
    if bool(operator) != bool(settings.get("operator")):
        raise ValueError("optimizer.operator must be set exactly when the model has a gene-gene operator")
    named = list(model.named_parameters())
    groups = [{"params": [p for n, p in named if n not in operator]}]
    if operator:
        groups.append({"params": [p for n, p in named if n in operator]})
    return torch.optim.AdamW(groups, lr=float(settings["lr"]), weight_decay=float(settings["weight_decay"]),
                             fused=device.type == "cuda")


def _rng_state(device: torch.device) -> dict[str, Any]:
    numpy_state = np.random.get_state()
    return {"python": random.getstate(),
            "numpy": {"bit_generator": str(numpy_state[0]), "keys": torch.from_numpy(numpy_state[1].astype(np.uint32)),
                      "position": int(numpy_state[2]), "has_gauss": int(numpy_state[3]),
                      "cached_gaussian": float(numpy_state[4])},
            "torch_cpu": torch.get_rng_state(),
            "torch_cuda": ({"device_index": torch.cuda.current_device(), "state": torch.cuda.get_rng_state()}
                           if device.type == "cuda" else None)}


def _restore_rng(state: Mapping[str, Any] | None, device: torch.device) -> None:
    if not state:
        return
    random.setstate(state["python"])
    numpy_state = state["numpy"]
    np.random.set_state((numpy_state["bit_generator"], numpy_state["keys"].numpy().astype(np.uint32),
                         int(numpy_state["position"]), int(numpy_state["has_gauss"]),
                         float(numpy_state["cached_gaussian"])))
    torch.set_rng_state(state["torch_cpu"])
    if state.get("torch_cuda") is not None and device.type == "cuda":
        torch.cuda.set_rng_state(state["torch_cuda"]["state"])


def _fork_optimizer_state(parent: Mapping[str, Any], operator_parameters: int) -> dict[str, Any]:
    """The parent's single AdamW group and moments; the operator's group starts fresh with the same settings."""
    if len(parent["param_groups"]) != 1:
        raise ValueError("an operator fork starts from a one-group (operator-free) optimizer state")
    base = copy.deepcopy(parent["param_groups"][0])
    fresh = copy.deepcopy(base)
    fresh["params"] = list(range(len(base["params"]), len(base["params"]) + operator_parameters))
    return {"state": dict(parent["state"]), "param_groups": [base, fresh]}


def check_operator_fork(model: CellPFN, parent_state: Mapping[str, torch.Tensor], device: torch.device) -> None:
    """Update-0 equality: the zero-initialised operator must leave the parent's logits bitwise unchanged
    (Poisson tasks of ``FORK_CHECK_CASES``, count and processed, with and without bf16 autocast on CUDA)."""
    reference = CellPFN(**{**model.model_kwargs, "gene_gene_operator": "none"})
    reference.load_state_dict(parent_state)
    reference = reference.to(device).eval()
    model.eval()
    generator = torch.Generator().manual_seed(4242)
    for classes, support, genes in FORK_CHECK_CASES:
        rate = torch.rand(classes, genes, generator=generator) * 4.0 + 0.2
        labels = torch.arange(classes).repeat_interleave(support)
        query_labels = torch.arange(classes).repeat_interleave(6)
        counts = tuple(torch.poisson(rate[rows], generator=generator) for rows in (labels, query_labels))
        for mode in ("count", "processed"):
            support_x, query_x = counts if mode == "count" else (log1p_cp10k(counts[0]), log1p_cp10k(counts[1]))
            for autocast in sorted({False, device.type == "cuda"}):
                logits = []
                for network in (reference, model):
                    with torch.no_grad(), torch.autocast(device_type=device.type, dtype=torch.bfloat16,
                                                         enabled=autocast):
                        state = network.fit_support(support_x.to(device), labels.to(device),
                                                    torch.arange(classes, device=device), observation_mode=mode)
                        logits.append(network.score_inductive(state, query_x.to(device), observation_mode=mode)[0])
                if not torch.equal(logits[0], logits[1]):
                    raise RuntimeError(f"operator fork changes the parent's logits ({classes} classes, {mode}, "
                                       f"autocast {autocast}): max |d| {float((logits[0] - logits[1]).abs().max())}")
    model.train()


def load_state(path: str | Path) -> dict[str, Any]:
    """A training state: this module's ``states/*.pt`` or a recovery state of the original trainer (same keys)."""
    state = torch.load(path, map_location="cpu", weights_only=True)
    if not {"completed_updates", "model_state_dict", "optimizer_state_dict"} <= set(state):
        raise ValueError(f"{path} is not a CellPFN training state")
    return state


def _save(path: Path, payload: Mapping[str, Any]) -> None:
    temporary = path.with_name(f".{path.name}.tmp")
    torch.save(dict(payload), temporary)
    os.replace(temporary, path)


# ------------------------------------------------------------------------------------------------ the run


def _read_config(config: Mapping[str, Any] | str | Path) -> tuple[dict[str, Any], Path, Path | None]:
    if isinstance(config, (str, Path)):
        path = Path(config)
        return yaml.safe_load(path.read_text()), path.parent, path
    path = config.get("config_path")
    return dict(config), (Path(path).parent if path else Path.cwd()), (Path(path) if path else None)


def _resolve(root: Path, value: str | Path) -> Path:
    path = Path(value)
    return path if path.is_absolute() else root / path


def _pyscprior_stream(config: Mapping[str, Any], root: Path, path: Path | None, workers: int,
                      prefetch: int) -> Callable[[int, int], Iterable]:
    """Tasks [start, stop) of the run's stream (``pyscprior``; resumable at any task index)."""
    import pyscprior

    if path is not None:
        run = pyscprior.load_run(path)
    else:  # a config dict without its file: the prior path is relative to the working directory
        tasks = config["tasks"]
        run = pyscprior.Run(prior=pyscprior.load_prior(_resolve(root, config["prior"]["config"])),
                            schedule=pyscprior.TaskSchedule.from_config(tasks), start=int(tasks["start_task"]),
                            stop=int(tasks["stop_task"]),
                            observation_mode_policy=str(tasks.get("observation_mode_policy",
                                                                  "count70_processed30_v1")))
    return lambda start, stop: run.stream(start=start, stop=stop, workers=workers, prefetch=prefetch)


def _start(config: Mapping[str, Any], root: Path, resume: str | Path | None, device: torch.device,
           per_update: int) -> tuple[CellPFN, torch.optim.AdamW, int]:
    """Model, optimizer and completed updates at the start of this invocation."""
    init = config.get("init") or {}
    set_seeds(int(init.get("seed", 42)))  # also seeds the operator's first layer in a fork
    model = CellPFN(**config["model"]).to(device)
    optimizer = build_optimizer(model, config["optimizer"], device)
    source = resume if resume is not None else (
        _resolve(root, init["state"]) if init.get("from", "scratch") == "state" else None)
    if source is None:
        if init.get("from", "scratch") != "scratch":
            raise ValueError("init.from must be 'scratch' or 'state'")
        return model, optimizer, int(config["tasks"]["start_task"]) // per_update
    state = load_state(source)
    operator = model.gene_gene_parameter_names()
    if operator and not set(operator) & set(state["model_state_dict"]):  # zero-initialised operator fork
        if resume is not None:
            raise ValueError("--resume needs a state of this run's own architecture")
        model.load_pre_extension_state_dict(state["model_state_dict"])
        optimizer.load_state_dict(_fork_optimizer_state(state["optimizer_state_dict"], len(operator)))
        check_operator_fork(model, state["model_state_dict"], device)
    else:
        model.load_state_dict(state["model_state_dict"])
        optimizer.load_state_dict(state["optimizer_state_dict"])
    for group in optimizer.param_groups:  # the config's weight decay (the paper's runs: the state's own value)
        group["weight_decay"] = float(config["optimizer"]["weight_decay"])
    _restore_rng(state.get("rng_state"), device)
    step = int(state["completed_updates"])
    if int(state.get("completed_tasks", step * per_update)) != step * per_update:
        raise ValueError(f"{source}: the task cursor is not {per_update} tasks per update")
    return model, optimizer, step


def train(config: Mapping[str, Any] | str | Path, resume: str | Path | None = None, max_updates: int | None = None,
          *, device: str | torch.device | None = None, tasks: Callable[[int, int], Iterable] | None = None,
          workers: int = 4, prefetch: int = 4) -> list[dict[str, Any]]:
    """Run (or resume) the training run of a config; returns the log records of this invocation.

    ``config``: the run config (path, or dict with optional ``config_path``); ``resume``: a state of this run;
    ``max_updates``: stop after this many updates; ``tasks(start, stop)``: the task source (default: the config's
    pyscprior stream with ``workers`` simulator processes and ``prefetch`` datasets simulated ahead)."""
    config, root, path = _read_config(config)
    settings, output = config["optimizer"], config["output"]
    per_update = int(settings.get("tasks_per_update", 4))
    first, last = int(config["tasks"]["start_task"]), int(config["tasks"]["stop_task"])
    if first % per_update or last % per_update:
        raise ValueError(f"the task window must hold whole updates of {per_update} tasks")
    device = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
    torch.get_num_threads()  # fix the intra-op thread pool before the stream sets OMP_NUM_THREADS for its workers
    model, optimizer, step = _start(config, root, resume, device, per_update)
    if not first <= step * per_update <= last or (resume is None and step * per_update != first):
        raise ValueError(f"update {step} lies outside the run's window (tasks {first}-{last})")
    stop = last // per_update if max_updates is None else min(last // per_update, step + int(max_updates))
    out = _resolve(root, output["dir"])
    for name in ("checkpoints", "states"):
        (out / name).mkdir(parents=True, exist_ok=True)
    checkpoint_steps = {int(value) for value in output.get("checkpoint_steps", ())}
    state_every = int(output.get("state_every", 0))

    def save_checkpoint() -> None:
        _save(out / "checkpoints" / f"checkpoint_{step:04d}.pt",
              {"model_kwargs": model.model_kwargs, "model_state_dict": model.state_dict(), "step": step,
               "completed_tasks": step * per_update})

    def save_state(name: str) -> None:
        _save(out / "states" / name,
              {"kind": STATE_KIND, "completed_updates": step, "completed_tasks": step * per_update,
               "model_kwargs": model.model_kwargs, "model_state_dict": model.state_dict(),
               "optimizer_state_dict": optimizer.state_dict(), "rng_state": _rng_state(device)})

    log_path = out / "train_log.jsonl"
    lines = log_path.read_text().splitlines() if log_path.exists() else []
    kept = [line for line in lines if json.loads(line)["step"] <= step]
    if len(kept) < len(lines) and resume is None:
        raise FileExistsError(f"{out} holds a later part of this run; resume it with --resume <state>")
    log_path.write_text("".join(line + "\n" for line in kept))
    if step in checkpoint_steps and not (out / "checkpoints" / f"checkpoint_{step:04d}.pt").exists():
        save_checkpoint()
    if resume is None:  # the start of the run, so that an interrupted run can always be resumed
        save_state(f"state_{step:06d}.pt")
    records: list[dict[str, Any]] = []
    print(f"{out}: updates {step + 1}-{stop} of {first // per_update + 1}-{last // per_update} on {device}", flush=True)
    if step >= stop:
        return records
    source = tasks or _pyscprior_stream(config, root, path, workers, prefetch)
    with log_path.open("a") as log, closing(iter(source(step * per_update, stop * per_update))) as stream:
        while step < stop:
            batch = [next(stream) for _ in range(per_update)]
            if [int(task.spec.index) for task in batch] != list(range(step * per_update, (step + 1) * per_update)):
                raise RuntimeError(f"the task stream is out of order at update {step + 1}")
            record = train_update(model, optimizer, batch, step + 1, settings, device)
            step += 1
            records.append(record)
            log.write(json.dumps(record) + "\n")
            log.flush()
            print(f"update {step} loss {record['loss']:.4f} lr {record['lr']:.3e} "
                  f"gradient norm {record['gradient_norm']:.4f} admitted {record['admitted']}/{len(batch)}",
                  flush=True)
            if step in checkpoint_steps:
                save_checkpoint()
            if step in checkpoint_steps or step == stop:
                save_state(f"state_{step:06d}.pt")
            elif state_every and step % state_every == 0:
                save_state("latest.pt")
    return records
