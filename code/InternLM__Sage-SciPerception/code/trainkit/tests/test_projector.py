import importlib.util
from pathlib import Path
import sys
from types import ModuleType, SimpleNamespace
from typing import Any

import pytest

torch = pytest.importorskip("torch")

from trainkit.xtuner_ext import projector  # noqa: E402

ALL_NINE_SPECS: dict[str, dict[str, Any]] = {
    "cif/jarvis": {
        "kind": "atom", "feature_dim": 64, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 512, "tokens": None,
    },
    "dna/splice": {
        "kind": "atom", "feature_dim": 3, "hidden_dim": 256, "index_dim": 8, "max_atoms": 1, "tokens": None,
    },
    "ecg/phu01": {
        "kind": "atom", "feature_dim": 768, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 512, "tokens": None,
    },
    "eeg/neu06": {
        "kind": "atom", "feature_dim": 512, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 512, "tokens": None,
    },
    "protein-seq/mpbind": {
        "kind": "atom", "feature_dim": 1280, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 512, "tokens": None,
        "task_head_outputs": 1, "readout_classes": 1, "readout_uses_side": False, "side_dim": 2, "side_hidden_dim": 128,
    },
    "protein-struct/psr": {
        "kind": "atom", "feature_dim": 384, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 512, "tokens": None,
        "task_head_outputs": 1,
    },
    "rna/ncrna": {
        "kind": "atom", "feature_dim": 640, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 1024, "tokens": None,
        "side_dim": 13, "side_hidden_dim": 128,
    },
    "spectra/qm9s": {
        "kind": "atom", "feature_dim": 50, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 384, "tokens": None,
        "discrete_dim": 16, "discrete_sizes": [3],
    },
    "xrd/simxrd": {
        "kind": "atom", "feature_dim": 512, "hidden_dim": 1024, "index_dim": 32, "max_atoms": 110, "tokens": None,
    },
}


@pytest.mark.parametrize(("task", "spec"), sorted(ALL_NINE_SPECS.items()))
def test_all_nine_modalities_build_forward_and_load_state(task: str, spec: dict[str, Any]) -> None:
    model = projector.build(spec, output_dim=64)
    n_rows = 1 if spec["max_atoms"] == 1 else 6
    values = torch.randn(n_rows, spec["feature_dim"])
    indices = torch.zeros(n_rows, dtype=torch.long) if spec["max_atoms"] == 1 else torch.arange(n_rows)
    discrete = (
        torch.stack([torch.randint(0, s, (n_rows,)) for s in spec["discrete_sizes"]], dim=-1)
        if spec.get("discrete_sizes")
        else None
    )
    side = torch.randn(n_rows, spec["side_dim"]) if spec.get("side_dim") else None

    out = model(values, indices, discrete, side=side)
    assert out.shape == (n_rows, 64), f"{task}: bad output shape {out.shape}"

    if spec.get("readout_classes"):
        trainable = {name for name, p in model.named_parameters() if p.requires_grad}
        assert trainable == {name for name, _ in model.readout.bridge.named_parameters(prefix="readout.bridge")}
        assert "readout.feature_mean" in model.state_dict()
        assert "readout.feature_std" in model.state_dict()

    clone = projector.build(spec, output_dim=64)
    projector.load_state(clone, {k: v.clone() for k, v in model.state_dict().items()})
    assert torch.allclose(out, clone(values, indices, discrete, side=side))


def test_deep_output_scale_and_multiclass_readout(tmp_path: Path) -> None:
    spec = {
        "kind": "atom", "feature_dim": 16, "hidden_dim": 32, "index_dim": 8, "max_atoms": 64,
        "depth": 2, "block_mult": 2, "block_exit_norm": True, "output_scale": 1.5,
        "readout_classes": 4, "readout_uses_side": True, "side_dim": 3, "side_hidden_dim": 16,
    }
    model = projector.build(spec, output_dim=24)
    values = torch.randn(10, 16)
    indices = torch.cat([torch.arange(4), torch.arange(6)])
    side = torch.randn(10, 3)
    counts = torch.tensor([4, 6])
    out = model(values, indices, side=side, counts=counts)
    assert out.shape == (10, 24)
    norms = out.norm(dim=-1)
    assert torch.allclose(norms, torch.full_like(norms, 1.5), atol=1e-4)

    exported = projector.export(
        model,
        tmp_path / "exp",
        {"weights": "projector.safetensors", "projector": spec, "output_dim": 24},
        {"step": 1},
    )
    loaded = projector.read_state(exported / "projector.safetensors")
    assert set(loaded) == set(model.state_dict())


def test_unsupported_architectures_fail_explicitly() -> None:
    base = {"kind": "atom", "feature_dim": 8, "hidden_dim": 16, "index_dim": 4, "max_atoms": 8}
    with pytest.raises(ValueError, match="only the atom projector"):
        projector.build({**base, "kind": "atom-set"}, 16)
    for field in ("graph_layers", "context_layers", "stem_dims", "tokens"):
        with pytest.raises(ValueError, match=field):
            projector.build({**base, field: 1}, 16)


def test_hpancreas_side_only_freezes_core() -> None:
    model = projector.build({
        "kind": "atom", "feature_dim": 512, "index_dim": 32, "max_atoms": 33,
        "hidden_dim": 1024, "side_dim": 10, "side_hidden_dim": 128,
    }, output_dim=4096, train_side_only=True)
    frozen = {name for name, param in model.named_parameters() if not param.requires_grad}
    assert frozen == {
        "atom_index.weight", "layers.0.weight", "layers.0.bias", "layers.1.weight",
        "layers.1.bias", "layers.3.weight", "layers.3.bias",
    }
    trainable = {name: param for name, param in model.named_parameters() if param.requires_grad}
    assert trainable.keys() == {"side.0.weight", "side.2.weight"}
    assert sum(param.numel() for param in trainable.values()) == 525_568


@pytest.fixture
def frozen_fp8(monkeypatch: pytest.MonkeyPatch) -> ModuleType:
    def init_grouped_linear(
        self: Any, parts: int = 1, *, tp_enabled: bool = False, moe_bias: bool = False,
        inputs: int = 128, width: int | None = None,
    ) -> None:
        torch.nn.Module.__init__(self)
        self.tp_enabled = tp_enabled
        self.moe_bias = moe_bias
        self.num_routed_experts = 4
        self.local_expert_start, self.local_expert_end = 1, 3
        self.local_num_routed_experts = 2
        self.local_in_features = inputs
        self.local_out_features = parts * 128 if width is None else width

    def stub(name: str, **attrs: Any) -> None:
        module = ModuleType(name)
        module.__dict__.update(attrs)
        monkeypatch.setitem(sys.modules, name, module)

    stub("xtuner.v1.engine.train_engine", HFCheckpointLoader=object)
    stub("xtuner.v1.float8", float8_gmm_tile_wise=ModuleType("float8_gmm_tile_wise"))
    grouped_linear = type("GroupedLinear", (torch.nn.Module,), {"__init__": init_grouped_linear})
    stub("xtuner.v1.module.grouped_linear.moe_group_linear", GroupedLinear=grouped_linear)
    stub("xtuner.v1.model.base", BaseModel=type("BaseModel", (torch.nn.Module,), {}))
    spec = importlib.util.find_spec("trainkit.xtuner_ext.frozen_fp8")
    assert spec is not None and spec.loader is not None
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.mark.parametrize("option", ["tp_enabled", "moe_bias"])
def test_frozen_experts_reject_tp_and_bias(frozen_fp8: ModuleType, option: str) -> None:
    with pytest.raises(ValueError, match="without expert TP or bias"):
        frozen_fp8.FrozenExperts(frozen_fp8.GroupedLinear(**{option: True}), ["weight"] * 4)


@pytest.mark.parametrize("num_keys", [0, 5, 12])
def test_frozen_experts_reject_bad_key_mapping(frozen_fp8: ModuleType, num_keys: int) -> None:
    with pytest.raises(ValueError, match="unexpected Hugging Face projection mapping"):
        frozen_fp8.FrozenExperts(frozen_fp8.GroupedLinear(), ["weight"] * num_keys)


@pytest.mark.parametrize("parts", [1, 2])
def test_frozen_experts_load_rank_local_blocks(frozen_fp8: ModuleType, parts: int) -> None:
    keys = [f"expert.{i}.part.{j}.weight" for i in range(4) for j in range(parts)]
    experts = frozen_fp8.FrozenExperts(frozen_fp8.GroupedLinear(parts), keys)
    local_keys = keys[parts:3 * parts]
    assert experts.parts == parts
    assert experts.keys == local_keys
    tensors = {}
    for i, key in enumerate(local_keys, start=1):
        tensors[key] = torch.full((128, 128), i).to(torch.float8_e4m3fn)
        tensors[key + "_scale_inv"] = torch.tensor([[i / 2]], dtype=torch.float32)
    experts.load(SimpleNamespace(load=tensors.__getitem__), torch.device("cpu"))

    assert experts.weight.dtype == torch.float8_e4m3fn
    assert experts.scale.dtype == torch.float32
    assert experts.weight.shape == (2, parts * 128, 128)
    assert experts.scale.shape == (2, parts, 1)
    for i, key in enumerate(local_keys):
        expert, part = divmod(i, parts)
        torch.testing.assert_close(
            experts.weight[expert, part * 128:(part + 1) * 128].float(), tensors[key].float(),
        )
        torch.testing.assert_close(experts.scale[expert, part:part + 1], tensors[key + "_scale_inv"])


@pytest.mark.parametrize(("inputs", "width"), [(127, 256), (128, 254), (128, 257)])
def test_frozen_experts_reject_unaligned_load(frozen_fp8: ModuleType, inputs: int, width: int) -> None:
    original = frozen_fp8.GroupedLinear(parts=2, inputs=inputs, width=width)
    experts = frozen_fp8.FrozenExperts(original, ["weight"] * 8)
    with pytest.raises(ValueError, match="do not align to 128-element blocks"):
        experts.load(SimpleNamespace(), torch.device("cpu"))


@pytest.mark.parametrize(("field", "problem"), [
    ("weight", "missing"), ("weight", "shape"), ("weight", "dtype"),
    ("weight_scale_inv", "missing"), ("weight_scale_inv", "shape"), ("weight_scale_inv", "dtype"),
])
def test_frozen_experts_reject_invalid_checkpoint_tensors(frozen_fp8: ModuleType, field: str, problem: str) -> None:
    experts = frozen_fp8.FrozenExperts(frozen_fp8.GroupedLinear(), ["weight"] * 4)
    tensors = {
        "weight": torch.zeros(128, 128).to(torch.float8_e4m3fn),
        "weight_scale_inv": torch.ones(1, 1, dtype=torch.float32),
    }
    if problem == "missing":
        del tensors[field]
    elif problem == "shape":
        tensors[field] = tensors[field].flatten()
    else:
        tensors[field] = tensors[field].to(torch.bfloat16)
    with pytest.raises(ValueError, match="checkpoint tensor or block scales do not match weight"):
        experts.load(SimpleNamespace(load=tensors.get), torch.device("cpu"))


def test_empty_frozen_grouped_gemm_returns_bfloat16(frozen_fp8: ModuleType) -> None:
    inputs = torch.empty(0, 128, dtype=torch.float32)
    weights = torch.empty(2, 256, 128, dtype=torch.float8_e4m3fn)
    scales = torch.ones(2, 2, 1)
    counts = torch.zeros(2, dtype=torch.int32)
    op = frozen_fp8.FrozenGroupedGemm
    output = op.apply(inputs, weights, scales, counts)
    assert output.shape == (0, 256) and output.dtype == torch.bfloat16
    ctx = SimpleNamespace(saved_tensors=(weights, scales, counts))
    grad_input, *unused = op.backward(ctx, output.float())
    assert grad_input.shape == inputs.shape and grad_input.dtype == torch.bfloat16
    assert unused == [None, None, None]


def test_replace_experts_preserves_module_structure(frozen_fp8: ModuleType) -> None:
    original = frozen_fp8.GroupedLinear()
    untouched = torch.nn.Identity()
    block = torch.nn.ModuleDict({"experts": original, "keep": untouched})
    model = torch.nn.Sequential(block)
    keys = {"0.experts.weight": [f"expert.{i}.weight" for i in range(4)]}
    replacements = frozen_fp8.replace_experts(model, keys.__getitem__)
    assert model[0] is block and list(block) == ["experts", "keep"] and block["keep"] is untouched
    assert replacements == [block["experts"]]
    assert isinstance(block["experts"], frozen_fp8.FrozenExperts)
    assert block["experts"].keys == ["expert.1.weight", "expert.2.weight"]


def test_bf16_frozen_weights_preserves_trainable_pinned_and_gate_weights(frozen_fp8: ModuleType) -> None:
    base = sys.modules["xtuner.v1.model.base"].BaseModel()
    base.precision = SimpleNamespace(param_names=("weight", "pinned.weight"))
    base.register_parameter("weight", torch.nn.Parameter(torch.ones(1), requires_grad=False))
    for name in ("ordinary", "trainable", "pinned", "gate"):
        base.add_module(name, torch.nn.Linear(2, 2, bias=False).requires_grad_(name == "trainable"))
    original = dict(base.named_parameters())
    frozen_fp8.bf16_frozen_weights(base)
    assert base.ordinary.weight.dtype == torch.bfloat16
    assert not base.ordinary.weight.requires_grad
    torch.testing.assert_close(base.ordinary.weight, original["ordinary.weight"].to(torch.bfloat16))
    for name in ("weight", "trainable.weight", "pinned.weight", "gate.weight"):
        param = base.get_parameter(name)
        assert param is original[name] and param.dtype == torch.float32
    assert base.trainable.weight.requires_grad
