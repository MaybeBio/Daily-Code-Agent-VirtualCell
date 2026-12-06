"""Training loop (scpfn.train) on CPU: learning-rate schedule, update rules, checkpoints, resume and operator fork."""

from __future__ import annotations

import json
import math
import sys
from pathlib import Path
from types import SimpleNamespace

import numpy as np
import pytest
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))  # test the source tree

import scpfn.train as scpfn_train  # noqa: E402
from scpfn.model import load_checkpoint  # noqa: E402
from scpfn.train import load_state, log1p_cp10k, lr_multiplier, operator_lr_factor, train  # noqa: E402

TINY = {"relation_dim": 16, "relation_hidden_dim": 24, "model_dim": 32, "num_program_tokens": 4, "num_heads": 4,
        "program_layers": 1, "ff_multiplier": 2, "pair_chunk_size": 32, "gene_chunk_size": 1024,
        "checkpoint_relation_chunks": True, "num_active_class_summaries": 4, "support_router_layers": 2}


def original_lr_multiplier(step, max_updates, warmup_updates, min_lr_ratio=0.0):
    """``_lr_multiplier`` of the original trainer (experiments/run_program_pfn_synthetic.py), verbatim."""
    if not 0.0 <= float(min_lr_ratio) < 1.0:
        raise ValueError("min_lr_ratio must be in [0, 1).")
    if step <= int(warmup_updates):
        return float(step / max(int(warmup_updates), 1))
    progress = (step - int(warmup_updates)) / max(int(max_updates) - int(warmup_updates), 1)
    cosine = 0.5 * (1.0 + math.cos(math.pi * min(max(progress, 0.0), 1.0)))
    return float(min_lr_ratio + (1.0 - min_lr_ratio) * cosine)


def test_lr_schedule_equals_original_and_training_logs():
    for step in [0, 1, 2, 7999, 8000, 8001, 40000, 40001, 64001, 80001, 96001, 100000, 199999, 200000, 250000]:
        assert lr_multiplier(step, 200000, 8000, 0.1) == original_lr_multiplier(step, 200000, 8000, 0.1)
    # learning rates logged by the original runs (H100): (update, base lr, logged lr)
    for step, base, logged in [(1, 1e-4, 1.2500000000000001e-08), (2, 1e-4, 2.5000000000000002e-08),
                               (8000, 1e-4, 0.0001), (8001, 1e-4, 9.999999999397608e-05),
                               (40000, 1e-4, 9.397114317029975e-05), (40001, 1e-5, 9.397077500969379e-06),
                               (64001, 1e-5, 8.239368014710996e-06), (80001, 1e-5, 7.222007419166628e-06),
                               (96001, 1e-5, 6.087294863757867e-06), (100000, 1e-5, 5.7943140815356445e-06)]:
        assert float(base) * lr_multiplier(step, 200000, 8000, 0.1) * 1.0 == logged
    operator = {"lr_scale": 10.0, "start_update": 80000, "warmup_updates": 1000}
    for step, factor in [(80000, 0.0), (80001, 0.01), (80500, 5.0), (81000, 10.0), (96001, 10.0)]:
        assert operator_lr_factor(step, operator) == factor


def test_processed_view():
    counts = torch.tensor([[1.0, 3.0, 0.0], [0.0, 0.0, 0.0]])
    expected = torch.log1p(torch.tensor([[2500.0, 7500.0, 0.0], [0.0, 0.0, 0.0]]))
    assert torch.equal(log1p_cp10k(counts), expected)


def tiny_tasks(start, stop):
    """Synthetic tasks: 2-3 classes, 16 genes; tasks 8-11 (update 3) and every task 7k+5 are rejected."""
    for index in range(start, stop):
        rng = np.random.default_rng(index)
        classes, support = 2 + index % 2, 1 + index % 3
        rate = rng.gamma(1.0, 2.0, size=(classes, 16)) * (1.0 + 4.0 * np.eye(classes, 16))
        support_y, query_y = np.repeat(np.arange(classes), support), np.repeat(np.arange(classes), 3)
        yield SimpleNamespace(support_x=rng.poisson(rate[support_y]).astype(np.float32), support_y=support_y,
                              query_x=rng.poisson(rate[query_y]).astype(np.float32), query_y=query_y,
                              num_classes=classes, observation_mode="processed" if index % 3 == 0 else "count",
                              admitted=not (8 <= index < 12 or index % 7 == 5), spec=SimpleNamespace(index=index))


def tiny_config(directory, operator="none", init=None, window=(0, 32), steps=(0, 2, 3, 6)):
    optimizer = {"lr": 1.0e-3, "weight_decay": 1.0e-4, "warmup_updates": 3, "horizon_updates": 12,
                 "min_lr_ratio": 0.1, "gradient_clip_norm": 0.5, "tasks_per_update": 4}
    if operator != "none":
        optimizer["operator"] = {"lr_scale": 10.0, "start_update": window[0] // 4, "warmup_updates": 2}
    return {"tasks": {"start_task": window[0], "stop_task": window[1]},
            "model": {**TINY, "gene_gene_operator": operator}, "optimizer": optimizer,
            "init": init or {"from": "scratch", "seed": 7},
            "output": {"dir": str(directory), "checkpoint_steps": list(steps), "state_every": 2}}


def run(config, **kwargs):
    return train(config, device="cpu", tasks=tiny_tasks, **kwargs)


def assert_states_equal(a, b):
    assert a["completed_updates"] == b["completed_updates"]
    assert list(a["model_state_dict"]) == list(b["model_state_dict"])
    assert all(torch.equal(a["model_state_dict"][k], b["model_state_dict"][k]) for k in a["model_state_dict"])
    oa, ob = a["optimizer_state_dict"], b["optimizer_state_dict"]
    assert oa["param_groups"] == ob["param_groups"] and set(oa["state"]) == set(ob["state"])
    for index in oa["state"]:
        assert all(torch.equal(oa["state"][index][k], ob["state"][index][k]) for k in oa["state"][index])


@pytest.fixture(scope="module")
def uninterrupted(tmp_path_factory):
    directory = tmp_path_factory.mktemp("uninterrupted")
    records = run(tiny_config(directory), max_updates=6)
    return directory, records


def test_resume_equals_uninterrupted_run(uninterrupted, tmp_path):
    directory, records = uninterrupted
    config = tiny_config(tmp_path)
    first = run(config, max_updates=2)
    second = run(config, resume=tmp_path / "states" / "state_000002.pt", max_updates=4)
    assert [(r["loss"], r["gradient_norm"], r["lr"]) for r in first + second] == [
        (r["loss"], r["gradient_norm"], r["lr"]) for r in records]
    assert_states_equal(load_state(tmp_path / "states" / "state_000006.pt"),
                        load_state(directory / "states" / "state_000006.pt"))
    logged = [json.loads(line) for line in (tmp_path / "train_log.jsonl").read_text().splitlines()]
    assert [r["step"] for r in logged] == [1, 2, 3, 4, 5, 6]


def test_update_rules_checkpoints_and_rejections(uninterrupted):
    directory, records = uninterrupted
    assert [r["admitted"] for r in records] == [4, 3, 0, 3, 3, 4]  # tasks 5, 8-11, 12 and 19 rejected
    for record in records:
        assert record["lr"] == 1.0e-3 * lr_multiplier(record["step"], 12, 3, 0.1)
        assert record["loss"] > 0.0 if record["admitted"] else record["loss"] == record["gradient_norm"] == 0.0
    before, after = (load_state(directory / "states" / f"state_00000{k}.pt") for k in (2, 3))
    # update 3 has no admitted task: no optimizer step (weights and AdamW step counts unchanged)
    assert all(torch.equal(before["model_state_dict"][k], after["model_state_dict"][k])
               for k in before["model_state_dict"])
    assert all(torch.equal(before["optimizer_state_dict"]["state"][i]["step"],
                           after["optimizer_state_dict"]["state"][i]["step"])
               for i in before["optimizer_state_dict"]["state"])
    assert sorted(p.name for p in (directory / "checkpoints").iterdir()) == [
        "checkpoint_0000.pt", "checkpoint_0002.pt", "checkpoint_0003.pt", "checkpoint_0006.pt"]
    model = load_checkpoint(directory / "checkpoints" / "checkpoint_0006.pt")
    final = load_state(directory / "states" / "state_000006.pt")["model_state_dict"]
    assert all(torch.equal(value, final[name]) for name, value in model.state_dict().items())
    with pytest.raises(FileExistsError):  # a fresh start never overwrites a later part of the run
        run(tiny_config(directory), max_updates=1)


def test_operator_fork(uninterrupted, tmp_path, monkeypatch):
    monkeypatch.setattr(scpfn_train, "FORK_CHECK_CASES", ((4, 1, 300), (2, 10, 1500)))  # small on CPU
    directory, _ = uninterrupted
    parent = load_state(directory / "states" / "state_000006.pt")
    init = {"from": "state", "state": str(directory / "states" / "state_000006.pt"), "seed": 7}
    config = tiny_config(tmp_path, operator="pooled_whiten_v2", init=init, window=(24, 32), steps=(6, 7))
    records = run(config, max_updates=1)  # passes the update-0 equality check of the fork
    fork = torch.load(tmp_path / "checkpoints" / "checkpoint_0006.pt", weights_only=True)["model_state_dict"]
    for name, value in fork.items():
        if name.startswith(("relation_mlp.extra_stem.", "lcs_pair_head.2.")):
            assert not value.any(), name  # zero-initialised: the fork starts as the parent
        elif not name.startswith("lcs_pair_head."):
            assert torch.equal(value, parent["model_state_dict"][name]), name
    state = load_state(tmp_path / "states" / "state_000007.pt")
    groups = state["optimizer_state_dict"]["param_groups"]
    assert [len(g["params"]) for g in groups] == [len(parent["model_state_dict"]), 5]
    # update 7 of the fork: base lr x schedule x (lr_scale 10 x ramp (7 - 6) / 2)
    assert records[0]["operator_lr"] == 1.0e-3 * lr_multiplier(7, 12, 3, 0.1) * 5.0
    assert records[0]["operator_gradient_norm"] > 0.0
