"""CPU unit tests for load_projector.py (offline loading and index resolution)."""

import json
from pathlib import Path

import pytest
from safetensors.torch import save_file
import torch

from load_projector import download_projector, load_projector
from modeling_projector import build

SPECS = [
    (
        "cif_jarvis",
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
        "spectra_qm9s",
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
        "sc_rna_hpancreas",
        {
            "id": "hpancreas-scgpt-readout",
            "kind": "atom",
            "modality": "sc-rna",
            "feature_dim": 512,
            "tokens": None,
            "hidden_dim": 1024,
            "index_dim": 32,
            "max_atoms": 33,
            "side_dim": 10,
            "side_hidden_dim": 128,
        },
        4096,
    ),
]


def _write_checkpoint(directory: Path, spec: dict, output_dim: int) -> torch.nn.Module:
    directory.mkdir(parents=True, exist_ok=True)
    model = build(spec, output_dim).eval()
    save_file(model.state_dict(), str(directory / "projector.safetensors"))
    (directory / "config.json").write_text(
        json.dumps({"projector": spec, "output_dim": output_dim, "weights": "projector.safetensors"})
    )
    return model


@pytest.mark.parametrize(("name", "spec", "output_dim"), SPECS, ids=[s[0] for s in SPECS])
def test_load_projector_returns_frozen_eval_model_and_enforces_strict_keys(
    tmp_path: Path, name: str, spec: dict, output_dim: int
) -> None:
    ckpt_dir = tmp_path / name
    ref_model = _write_checkpoint(ckpt_dir, spec, output_dim)

    loaded, loaded_cfg = load_projector(ckpt_dir, device="cpu")
    assert loaded_cfg["output_dim"] == output_dim
    assert not loaded.training
    assert all(not p.requires_grad for p in loaded.parameters())

    values = torch.randn(3, spec["feature_dim"])
    atom_indices = torch.arange(3)
    discrete = (
        torch.zeros((3, len(spec["discrete_sizes"])), dtype=torch.long)
        if spec.get("discrete_sizes")
        else None
    )
    side = torch.zeros((3, spec["side_dim"]), dtype=torch.float32) if spec.get("side_dim") else None
    with torch.inference_mode():
        assert torch.allclose(
            loaded(values, atom_indices, discrete, side=side),
            ref_model(values, atom_indices, discrete, side=side),
        )

    state = dict(ref_model.state_dict())
    missing_key = next(iter(state))
    state.pop(missing_key)
    save_file(state, str(ckpt_dir / "projector.safetensors"))
    with pytest.raises(RuntimeError):
        load_projector(ckpt_dir, device="cpu")

    unexpected_state = dict(ref_model.state_dict())
    unexpected_state["extra.unexpected"] = torch.zeros(1)
    save_file(unexpected_state, str(ckpt_dir / "projector.safetensors"))
    with pytest.raises(RuntimeError):
        load_projector(ckpt_dir, device="cpu")


def test_download_projector_resolves_index_pins_snapshot_and_writes_local_dir(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    snapshot_rev = "snap_deadbeef1234"
    snapshot_dir = tmp_path / "hub" / "snapshots" / snapshot_rev
    component_rel = "projectors/glm-5.3-flash/cif/jarvis"
    projector_id = "glm-5.3-flash/cif/jarvis"

    snapshot_dir.mkdir(parents=True)
    (snapshot_dir / "config.json").write_text(
        json.dumps({"projectors": {projector_id: component_rel}})
    )
    _, cif_spec, output_dim = SPECS[0]
    _write_checkpoint(snapshot_dir / component_rel, cif_spec, output_dim)

    calls: list[dict] = []

    def fake_hf_hub_download(
        repo_id: str,
        filename: str,
        *,
        revision: str = "main",
        local_dir: Path | str | None = None,
        cache_dir: Path | str | None = None,
    ) -> str:
        calls.append(
            {
                "repo_id": repo_id,
                "filename": filename,
                "revision": revision,
                "local_dir": local_dir,
                "cache_dir": cache_dir,
            }
        )
        src = snapshot_dir / filename
        if local_dir is not None:
            dst = Path(local_dir) / filename
            dst.parent.mkdir(parents=True, exist_ok=True)
            dst.write_bytes(src.read_bytes())
            return str(dst)
        return str(src)

    monkeypatch.setattr("huggingface_hub.hf_hub_download", fake_hf_hub_download)

    local_out = tmp_path / "downloaded"
    result_dir = download_projector(
        projector_id,
        repo_id="internlm/Sage-SciPerception",
        revision="main",
        local_dir=local_out,
        cache_dir=tmp_path / "hub",
    )

    assert result_dir == local_out / component_rel
    assert (local_out / "config.json").is_file()
    assert (result_dir / "config.json").is_file()
    assert (result_dir / "projector.safetensors").is_file()

    assert [c["filename"] for c in calls] == [
        "config.json",
        f"{component_rel}/config.json",
        f"{component_rel}/projector.safetensors",
    ]
    assert calls[0]["revision"] == "main"
    assert calls[1]["revision"] == snapshot_rev
    assert calls[2]["revision"] == snapshot_rev
    assert all(c["repo_id"] == "internlm/Sage-SciPerception" for c in calls)

    loaded, _ = load_projector(result_dir, device="cpu")
    assert not loaded.training
