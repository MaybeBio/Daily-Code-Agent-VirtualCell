"""CPU unit tests for modeling_projector across all 9 released task specs and architectures."""

import pytest
import torch

from modeling_projector import (
    AtomProjector,
    AtomSetProjector,
    BondResidualBlock,
    ClassificationReadout,
    ContextResidual,
    LeadProjector,
    OutputNorm,
    ResidualBlock,
    build,
    load_initial,
)

# Public projector specs matching the 9 released task configurations (output_dim=4096).
PUBLIC_SPECS: list[tuple[str, dict, int]] = [
    (
        "cif/jarvis",
        {
            "hidden_dim": 1024,
            "id": "scientific-cif-positions",
            "kind": "atom",
            "modality": "cif",
            "feature_dim": 64,
            "tokens": None,
            "index_dim": 32,
            "max_atoms": 512,
        },
        4096,
    ),
    (
        "dna/splice",
        {
            "id": "dna-readout-probability",
            "kind": "atom",
            "modality": "dna",
            "feature_dim": 3,
            "tokens": None,
            "hidden_dim": 256,
            "index_dim": 8,
            "max_atoms": 1,
        },
        4096,
    ),
    (
        "ecg/phu01",
        {
            "id": "scientific-ecg-positions",
            "kind": "atom",
            "modality": "ecg",
            "feature_dim": 768,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 512,
        },
        4096,
    ),
    (
        "eeg/neu06",
        {
            "id": "scientific-eeg-positions",
            "kind": "atom",
            "modality": "eeg",
            "feature_dim": 512,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 512,
        },
        4096,
    ),
    (
        "protein-seq/mpbind",
        {
            "id": "scientific-protein-seq-positions",
            "kind": "atom",
            "modality": "protein-seq",
            "feature_dim": 1280,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 512,
            "task_head_outputs": 1,
            "readout_classes": 1,
            "readout_uses_side": False,
            "side_dim": 2,
            "side_hidden_dim": 128,
        },
        4096,
    ),
    (
        "protein-struct/psr",
        {
            "id": "scientific-protein-struct-positions",
            "kind": "atom",
            "modality": "protein-struct",
            "feature_dim": 384,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 512,
            "task_head_outputs": 1,
        },
        4096,
    ),
    (
        "rna/ncrna",
        {
            "id": "scientific-rna-positions",
            "kind": "atom",
            "modality": "rna",
            "feature_dim": 640,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 1024,
            "side_dim": 13,
            "side_hidden_dim": 128,
        },
        4096,
    ),
    (
        "spectra/qm9s",
        {
            "id": "spectra-patch-index32",
            "kind": "atom",
            "modality": "spectra",
            "feature_dim": 50,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 384,
            "discrete_dim": 16,
            "discrete_sizes": [3],
        },
        4096,
    ),
    (
        "xrd/simxrd",
        {
            "id": "scientific-xrd-positions",
            "kind": "atom",
            "modality": "xrd",
            "feature_dim": 512,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 110,
        },
        4096,
    ),
]

PUBLIC_SPECS_BY_TASK = {task: (spec, output_dim) for task, spec, output_dim in PUBLIC_SPECS}


def _make_inputs(spec: dict, n: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor | None, dict]:
    values = torch.randn(n, spec["feature_dim"])
    atom_indices = torch.arange(n)
    discrete = None
    if spec.get("discrete_sizes"):
        discrete = torch.stack(
            [torch.randint(0, size, (n,)) for size in spec["discrete_sizes"]], dim=-1
        )
    kwargs: dict = {}
    if spec.get("side_dim"):
        kwargs["side"] = torch.randn(n, spec["side_dim"])
    if spec.get("context_layers") or spec.get("readout_classes"):
        kwargs["counts"] = torch.tensor([n])
    return values, atom_indices, discrete, kwargs


@pytest.mark.parametrize(("task", "spec", "output_dim"), PUBLIC_SPECS, ids=[s[0] for s in PUBLIC_SPECS])
def test_public_specs_build_and_forward(task: str, spec: dict, output_dim: int) -> None:
    torch.manual_seed(0)
    model = build(spec, output_dim)
    assert isinstance(model, AtomProjector)
    assert sum(p.numel() for p in model.parameters()) > 0

    n = min(4, spec["max_atoms"])
    values, atom_indices, discrete, kwargs = _make_inputs(spec, n)
    out = model(values, atom_indices, discrete, **kwargs)
    assert out.shape == (n, output_dim)
    assert torch.isfinite(out).all()

    if spec.get("task_head_outputs"):
        assert hasattr(model, "task_head")
        head_out = model.task_head(out)
        assert head_out.shape == (n, spec["task_head_outputs"])
        assert torch.isfinite(head_out).all()


def test_discrete_channel_validation() -> None:
    spec, output_dim = PUBLIC_SPECS_BY_TASK["spectra/qm9s"]
    model = build(spec, output_dim)
    values = torch.randn(3, spec["feature_dim"])
    atom_indices = torch.arange(3)

    with pytest.raises(ValueError, match="discrete"):
        model(values, atom_indices, None)
    with pytest.raises(ValueError, match="discrete"):
        model(values, atom_indices, torch.zeros((3, 2), dtype=torch.long))


def test_side_channel_and_train_side_only() -> None:
    spec, output_dim = PUBLIC_SPECS_BY_TASK["rna/ncrna"]
    model = build(spec, output_dim, train_side_only=True)
    assert model.needs_side
    side_params = set(model.side.parameters())
    assert all(p.requires_grad is (p in side_params) for p in model.parameters())

    out = model(torch.randn(3, spec["feature_dim"]), torch.arange(3), side=torch.randn(3, spec["side_dim"]))
    assert out.shape == (3, output_dim)
    assert torch.isfinite(out).all()

    no_side_spec, no_side_dim = PUBLIC_SPECS_BY_TASK["cif/jarvis"]
    with pytest.raises(ValueError, match="side-only"):
        build(no_side_spec, no_side_dim, train_side_only=True)


def test_readout_side_counts_and_task_head_modes() -> None:
    spec, output_dim = PUBLIC_SPECS_BY_TASK["protein-seq/mpbind"]

    frozen_core = build(spec, output_dim, train_core=False)
    bridge_params = set(frozen_core.readout.bridge.parameters())
    assert all(p.requires_grad is (p in bridge_params) for p in frozen_core.parameters())

    trainable_core = build(spec, output_dim, train_core=True)
    classifier_params = set(trainable_core.readout.classifier.parameters())
    head_params = set(trainable_core.task_head.parameters())
    assert all(not p.requires_grad for p in classifier_params | head_params)
    assert all(p.requires_grad for p in trainable_core.readout.bridge.parameters())
    assert all(p.requires_grad for p in trainable_core.layers.parameters())

    out = frozen_core(
        torch.randn(4, spec["feature_dim"]),
        torch.arange(4),
        side=torch.randn(4, spec["side_dim"]),
        counts=torch.tensor([2, 2]),
    )
    assert out.shape == (4, output_dim)
    assert frozen_core.task_head(out).shape == (4, 1)

    for uses_side in (False, True):
        readout = ClassificationReadout(feature_dim=16, output_dim=12, classes=3, side_dim=4 if uses_side else 0)
        counts = torch.tensor([2, 3])
        side = torch.randn(5, 4) if uses_side else None
        res = readout(torch.randn(5, 16), counts, side=side)
        assert res.shape == (5, 12)
        assert torch.isfinite(res).all()
        empty_side = torch.empty((0, 4)) if uses_side else None
        empty = readout(torch.empty((0, 16)), torch.empty((0,), dtype=torch.long), side=empty_side)
        assert empty.shape == (0, 12)


def test_task_head_only_spec() -> None:
    spec, output_dim = PUBLIC_SPECS_BY_TASK["protein-struct/psr"]
    model = build(spec, output_dim)
    assert hasattr(model, "task_head")
    out = model(torch.randn(2, spec["feature_dim"]), torch.arange(2))
    pred = model.task_head(out)
    assert pred.shape == (2, 1)
    assert torch.isfinite(pred).all()


def test_lead_projector_and_output_norm() -> None:
    norm = OutputNorm(scale=3.0)
    normed = norm(torch.randn(5, 12))
    assert normed.shape == (5, 12)
    assert torch.allclose(normed.norm(dim=-1), torch.full((5,), 3.0), atol=1e-5)

    scaled = build(
        {"kind": "lead", "feature_dim": 16, "tokens": 4, "hidden_dim": 32, "output_scale": 2.5},
        output_dim=12,
    )
    assert isinstance(scaled, LeadProjector)
    out = scaled(torch.randn(4, 16))
    assert out.shape == (4, 12)
    assert torch.allclose(out.norm(dim=-1), torch.full((4,), 2.5), atol=1e-5)

    plain = build({"kind": "lead", "feature_dim": 16, "tokens": 4, "hidden_dim": 32}, output_dim=12)
    assert isinstance(plain, LeadProjector)
    assert plain(torch.randn(4, 16)).shape == (4, 12)


def test_atom_set_projector_isolation_and_validation() -> None:
    spec = {
        "kind": "atom-set",
        "feature_dim": 8,
        "index_dim": 4,
        "max_atoms": 16,
        "model_dim": 16,
        "layers": 1,
        "heads": 2,
        "ffn_dim": 32,
        "output_scale": 1.5,
    }
    model = build(spec, output_dim=12).eval()
    assert isinstance(model, AtomSetProjector)
    assert model.needs_counts is True

    values = torch.randn(5, 8)
    indices = torch.tensor([0, 1, 0, 1, 2])
    batched = model(values, indices, torch.tensor([2, 3]))
    assert batched.shape == (5, 12)
    assert torch.allclose(batched.norm(dim=-1), torch.full((5,), 1.5), atol=1e-5)

    first_alone = model(values[:2], indices[:2], torch.tensor([2]))
    assert torch.allclose(batched[:2], first_alone, atol=1e-6)

    empty = model(torch.empty((0, 8)), torch.empty((0,), dtype=torch.long), torch.empty((0,), dtype=torch.long))
    assert empty.shape == (0, 12)

    with pytest.raises(ValueError, match="counts"):
        model(values, indices, torch.tensor([2, 2]))
    with pytest.raises(ValueError, match="counts"):
        model(values, indices, torch.tensor([5, 0]))


def test_residual_context_and_bond_blocks() -> None:
    x = torch.randn(4, 16)
    res_block = ResidualBlock(hidden_dim=16, mult=2)
    assert torch.equal(res_block(x), x)

    deep_model = build(
        {
            "kind": "atom",
            "feature_dim": 8,
            "index_dim": 4,
            "max_atoms": 16,
            "hidden_dim": 16,
            "depth": 2,
            "block_exit_norm": True,
        },
        output_dim=12,
    )
    assert deep_model(torch.randn(3, 8), torch.arange(3)).shape == (3, 12)

    ctx = ContextResidual(hidden_dim=16, model_dim=8, layers=1, heads=2)
    assert torch.equal(ctx(x, torch.tensor([2, 2])), x)
    assert ctx(torch.empty((0, 16)), torch.empty((0,), dtype=torch.long)).shape == (0, 16)

    ctx_model = build(
        {
            "kind": "atom",
            "feature_dim": 8,
            "index_dim": 4,
            "max_atoms": 16,
            "hidden_dim": 16,
            "context_layers": 1,
            "context_dim": 16,
            "context_heads": 2,
        },
        output_dim=12,
    )
    assert ctx_model.needs_counts
    assert ctx_model(torch.randn(3, 8), torch.arange(3), counts=torch.tensor([2, 1])).shape == (3, 12)

    bond = BondResidualBlock(feature_dim=8, hidden_dim=16)
    edge_index = torch.tensor([[0, 1, 2], [1, 2, 0]])
    bond_types = torch.tensor([0, 1, 2])
    node_vals = torch.randn(3, 8)
    assert torch.equal(bond(node_vals, edge_index, bond_types), node_vals)

    graph_model = build(
        {
            "kind": "atom",
            "feature_dim": 8,
            "index_dim": 4,
            "max_atoms": 16,
            "hidden_dim": 16,
            "graph_layers": 1,
            "graph_hidden_dim": 16,
        },
        output_dim=12,
    )
    assert graph_model.needs_graph
    with pytest.raises(ValueError, match="graph edges"):
        graph_model(node_vals, torch.arange(3))
    out = graph_model(node_vals, torch.arange(3), edge_index=edge_index, bond_types=bond_types)
    assert out.shape == (3, 12) and torch.isfinite(out).all()


def test_load_initial_accepts_core_only_and_rejects_partial_or_unexpected() -> None:
    base_spec = {
        "kind": "atom",
        "feature_dim": 8,
        "index_dim": 4,
        "max_atoms": 16,
        "hidden_dim": 16,
    }
    extended_spec = {
        **base_spec,
        "graph_layers": 1,
        "graph_hidden_dim": 16,
        "side_dim": 3,
        "side_hidden_dim": 8,
        "context_layers": 1,
        "context_dim": 16,
        "context_heads": 2,
        "readout_classes": 2,
        "task_head_outputs": 1,
    }
    core = build(base_spec, output_dim=12)
    core_state = {k: v.clone() for k, v in core.state_dict().items()}

    extended = build(extended_spec, output_dim=12)
    load_initial(extended, core_state)
    for k, v in core_state.items():
        assert torch.equal(extended.state_dict()[k], v)

    partial = {**core_state, "graph.0.norm.weight": extended.state_dict()["graph.0.norm.weight"].clone()}
    with pytest.raises(ValueError, match="incomplete"):
        load_initial(extended, partial)

    missing_core = dict(core_state)
    missing_core.pop("atom_index.weight")
    with pytest.raises(ValueError, match="incomplete"):
        load_initial(extended, missing_core)

    unexpected = {**core_state, "nonexistent.weight": torch.zeros(1)}
    with pytest.raises(ValueError, match="incomplete"):
        load_initial(extended, unexpected)


@pytest.mark.parametrize("kind", ["lead", "atom-set"])
@pytest.mark.parametrize(
    "option",
    [
        {"graph_layers": 1},
        {"side_dim": 4},
        {"context_layers": 1},
        {"readout_classes": 2},
    ],
)
def test_build_rejects_atom_only_options_for_other_kinds(kind: str, option: dict) -> None:
    if kind == "lead":
        spec = {"kind": "lead", "feature_dim": 8, "tokens": 2, "hidden_dim": 16, **option}
    else:
        spec = {
            "kind": "atom-set",
            "feature_dim": 8,
            "index_dim": 4,
            "max_atoms": 8,
            "model_dim": 16,
            "layers": 1,
            "heads": 2,
            "ffn_dim": 32,
            **option,
        }
    with pytest.raises(ValueError, match="atom projector"):
        build(spec, output_dim=12)
