"""CellPFN against reference outputs of the original implementation (tests/data)."""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import pytest
import torch
import torch.nn.functional as F

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))  # test the source tree

from scpfn.model import (  # noqa: E402
    RELEASE_FORMAT,
    CellPFN,
    DenseEpisodeBatch,
    load_checkpoint,
    save_release,
)

REFERENCE = json.loads((Path(__file__).parent / "data" / "cellpfn_reference.json").read_text())
OPERATORS = ("none", "pooled_whiten_v2", "pooled_whiten_diag_v2")
MODES = ("count", "processed")


def _log1p_cp10k(values: torch.Tensor) -> torch.Tensor:
    depths = values.sum(dim=1, keepdim=True)
    scale = torch.where(
        depths > 0, values.new_tensor(10_000.0) / depths.clamp_min(1.0), torch.zeros_like(depths)
    )
    return torch.log1p(values * scale)


def _inputs(mode: str) -> tuple[torch.Tensor, ...]:
    data = REFERENCE["inputs"]
    support_x = torch.tensor(data["support_x"], dtype=torch.float32)
    query_x = torch.tensor(data["query_x"], dtype=torch.float32)
    if mode == "processed":
        support_x, query_x = _log1p_cp10k(support_x), _log1p_cp10k(query_x)
    return support_x, torch.tensor(data["support_y"]), query_x, torch.tensor(data["query_y"])


def _tiny(operator: str) -> CellPFN:
    """Tiny model with the reference's platform-independent uniform weights."""

    model = CellPFN(**REFERENCE["tiny_kwargs"], gene_gene_operator=operator)
    generator = torch.Generator().manual_seed(REFERENCE["weight_seed"])
    with torch.no_grad():
        for _, parameter in model.named_parameters():
            parameter.copy_((torch.rand(parameter.shape, generator=generator) - 0.5) * 0.5)
    return model


def _logits(model: CellPFN, mode: str) -> torch.Tensor:
    support_x, support_y, query_x, _ = _inputs(mode)
    model.eval()
    with torch.inference_mode():
        state = model.fit_support(support_x, support_y, torch.arange(3), observation_mode=mode)
        logits, _ = model.score_inductive(state, query_x, observation_mode=mode)
    return logits


@pytest.mark.parametrize("operator", OPERATORS)
def test_parameter_count_and_order_match_original(operator: str) -> None:
    with torch.device("meta"):
        model = CellPFN(**REFERENCE["full_kwargs"], gene_gene_operator=operator)
    assert (
        sum(p.numel() for p in model.parameters()) == REFERENCE["full_parameter_counts"][operator]
    )
    names = [[name, list(p.shape)] for name, p in model.named_parameters()]
    assert names == REFERENCE["full_parameter_names"][operator]
    added = model.gene_gene_parameter_names()
    assert (len(added) == 0) == (operator == "none")
    assert all(name.startswith(("relation_mlp.extra_stem.", "lcs_pair_head.")) for name in added)


def test_published_parameter_counts() -> None:
    counts = REFERENCE["full_parameter_counts"]
    assert counts == {
        "none": 11_925_345,
        "pooled_whiten_v2": 12_329_889,
        "pooled_whiten_diag_v2": 12_329_889,
    }


@pytest.mark.parametrize("operator", OPERATORS)
def test_seeded_initialisation_matches_original(operator: str) -> None:
    torch.manual_seed(REFERENCE["init_seed"])
    model = CellPFN(**REFERENCE["tiny_kwargs"], gene_gene_operator=operator)
    sums = [float(p.detach().double().sum()) for _, p in model.named_parameters()]
    np.testing.assert_allclose(
        sums, REFERENCE["seeded_parameter_sums"][operator], rtol=1e-5, atol=1e-5
    )
    if operator != "none":  # the operator starts as an exact no-op
        assert not model.relation_mlp.extra_stem.weight.any()
        assert not model.lcs_pair_head[-1].weight.any() and not model.lcs_pair_head[-1].bias.any()


@pytest.mark.parametrize("operator", OPERATORS)
@pytest.mark.parametrize("mode", MODES)
def test_logits_match_original_and_are_deterministic(operator: str, mode: str) -> None:
    model = _tiny(operator)
    first, second = _logits(model, mode), _logits(model, mode)
    assert torch.equal(first, second)
    expected = torch.tensor(
        REFERENCE["expected"][operator][mode]["eval_logits"], dtype=torch.float64
    )
    torch.testing.assert_close(first.double(), expected, rtol=1e-5, atol=1e-5)


@pytest.mark.parametrize("operator", OPERATORS)
@pytest.mark.parametrize("mode", MODES)
def test_training_step_matches_original(operator: str, mode: str) -> None:
    model = _tiny(operator).train()
    support_x, support_y, query_x, query_y = _inputs(mode)
    episode = DenseEpisodeBatch(support_x, support_y, query_x, query_y, torch.arange(3))
    before = torch.random.get_rng_state()
    output = model(episode, observation_mode=mode)
    loss = F.cross_entropy(output.logits.float(), output.y_q)
    loss.backward()
    expected = REFERENCE["expected"][operator][mode]
    assert torch.equal(before, torch.random.get_rng_state()) == (
        not expected["training_step_consumes_rng"]
    )
    assert torch.equal(output.proto_loss, loss) and output.aux_losses == {}
    assert torch.equal(output.debug_tensors["direct_logits"], output.logits.detach())
    torch.testing.assert_close(
        output.logits.detach().double(),
        torch.tensor(expected["train_logits"], dtype=torch.float64),
        rtol=1e-5,
        atol=1e-5,
    )
    assert loss.item() == pytest.approx(expected["train_loss"], rel=1e-5)
    norms = [
        None if p.grad is None else float(p.grad.double().norm())
        for _, p in model.named_parameters()
    ]
    assert [n is None for n in norms] == [n is None for n in expected["grad_norms"]]
    np.testing.assert_allclose(
        [n for n in norms if n is not None],
        [n for n in expected["grad_norms"] if n is not None],
        rtol=1e-4,
        atol=1e-7,
    )


def test_observation_mode_is_bound_to_the_support_state() -> None:
    model = _tiny("none").eval()
    support_x, support_y, query_x, _ = _inputs("count")
    with torch.inference_mode():
        state = model.fit_support(support_x, support_y, observation_mode="count")
        with pytest.raises(ValueError, match="observation mode mismatch"):
            model.score_inductive(state, query_x, observation_mode="processed")
        with pytest.raises(ValueError, match="observation_mode"):
            model.fit_support(support_x, support_y, observation_mode="raw")


@pytest.mark.parametrize("operator", ("none", "pooled_whiten_v2"))
def test_release_round_trip(tmp_path: Path, operator: str) -> None:
    from safetensors import safe_open

    model = _tiny(operator).eval()
    path = save_release(
        model, tmp_path / "model.safetensors", extra_metadata={"checkpoint_id": "tiny", "step": 3}
    )
    with safe_open(str(path), framework="pt") as handle:
        metadata = handle.metadata()
    assert (
        metadata["format"] == RELEASE_FORMAT
        and metadata["checkpoint_id"] == "tiny"
        and metadata["step"] == "3"
    )
    assert json.loads(metadata["model_kwargs"]) == model.model_kwargs
    loaded = load_checkpoint(path)
    assert not loaded.training
    assert list(loaded.state_dict()) == list(model.state_dict())
    reference = model.state_dict()
    assert all(torch.equal(value, reference[name]) for name, value in loaded.state_dict().items())
    for mode in MODES:
        assert torch.equal(_logits(loaded, mode), _logits(model, mode))


def test_load_training_checkpoint(tmp_path: Path) -> None:
    model = _tiny("pooled_whiten_diag_v2")
    kwargs = {k: v for k, v in model.model_kwargs.items() if k != "eps"}
    torch.save(
        {
            "model_kwargs": kwargs,
            "model_state_dict": model.state_dict(),
            "optimizer_state_dict": {},
            "step": 1,
        },
        tmp_path / "checkpoint.pt",
    )
    loaded = load_checkpoint(tmp_path / "checkpoint.pt")
    assert not loaded.training and loaded.gene_gene_operator == "pooled_whiten_diag_v2"
    assert torch.equal(_logits(loaded, "count"), _logits(model, "count"))


def test_pre_extension_state_loads_into_operator_model() -> None:
    parent = _tiny("none")
    child = CellPFN(**REFERENCE["tiny_kwargs"], gene_gene_operator="pooled_whiten_v2")
    missing = child.load_pre_extension_state_dict(parent.state_dict())
    assert missing == tuple(sorted(child.gene_gene_parameter_names()))
    for mode in MODES:  # zero-initialised operator: identical logits to the parent
        assert torch.equal(_logits(child, mode), _logits(parent, mode))
