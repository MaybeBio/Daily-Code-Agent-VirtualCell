"""CPU unit tests for examples/vllm_projector.py across all prompt/channel variants."""

import base64
import io
import json
from pathlib import Path
import urllib.request

import numpy as np
import pytest
from safetensors.torch import save_file
import torch

from examples.vllm_projector import build_parser, run
from modeling_projector import build
from tests.test_vllm_cif import StubTokenizer


class _SessionStubTokenizer(StubTokenizer):
    pad_token_id = 0


def _write_base_model(tmp_path: Path, vocab_size: int = 128, hidden_size: int = 16) -> tuple[Path, torch.Tensor]:
    base_model = tmp_path / "base_model"
    base_model.mkdir()
    embed_table = torch.arange(vocab_size * hidden_size, dtype=torch.float32).reshape(vocab_size, hidden_size) / 100.0
    (base_model / "config.json").write_text(json.dumps({"eos_token_id": [2]}))
    save_file({"model.embed_tokens.weight": embed_table}, str(base_model / "model-00001-of-00001.safetensors"))
    (base_model / "model.safetensors.index.json").write_text(
        json.dumps({"weight_map": {"model.embed_tokens.weight": "model-00001-of-00001.safetensors"}})
    )
    return base_model, embed_table


def _write_component(
    tmp_path: Path,
    name: str,
    *,
    task: str,
    spec: dict[str, object],
    prompt: dict[str, object],
    hidden_size: int = 16,
) -> Path:
    ckpt_dir = tmp_path / name
    ckpt_dir.mkdir()
    model = build(spec, hidden_size).eval()
    save_file(model.state_dict(), str(ckpt_dir / "projector.safetensors"))
    (ckpt_dir / "config.json").write_text(
        json.dumps(
            {
                "task": task,
                "projector": spec,
                "output_dim": hidden_size,
                "weights": "projector.safetensors",
                "base_model": {"repo_id": "stub/glm"},
                "prompt": prompt,
            }
        )
    )
    return ckpt_dir


def test_vllm_projector_sample_dir_discrete_and_dry_run(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    base_model, _ = _write_base_model(tmp_path)
    monkeypatch.setattr("transformers.AutoTokenizer.from_pretrained", lambda *a, **kw: _SessionStubTokenizer())

    spec = {
        "kind": "atom",
        "modality": "spectra",
        "feature_dim": 6,
        "tokens": None,
        "hidden_dim": 16,
        "index_dim": 4,
        "max_atoms": 16,
        "discrete_dim": 4,
        "discrete_sizes": [3],
    }
    prompt = {
        "system": "Read spectra.",
        "names": [["Spectra"], ["First spectra", "Second spectra"]],
        "template_kwargs": {"reasoning_effort": "low"},
        "atom_numbering": True,
    }
    ckpt = _write_component(tmp_path, "spectra", task="spectra/qm9s", spec=spec, prompt=prompt)

    sample = tmp_path / "sample_spectra"
    feat_dir = sample / "features"
    feat_dir.mkdir(parents=True)
    np.save(feat_dir / "nodes.npy", np.random.default_rng(0).normal(size=(4, 6)).astype(np.float16))
    np.save(feat_dir / "offsets.npy", np.array([0, 4], dtype=np.int64))
    np.save(feat_dir / "modality.npy", np.array([[0], [1], [2], [0]], dtype=np.int16))
    (feat_dir / "features.json").write_text(
        json.dumps({"feature_dim": 6, "discrete": "modality.npy"})
    )
    (sample / "train.jsonl").write_text(
        json.dumps({"array_index": [0], "question": "Identify the molecule."}) + "\n"
    )
    (sample / "dataset.json").write_text(
        json.dumps(
            {
                "schema": "sage-training-data-v1",
                "features": "features/features.json",
                "splits": {"train": ["train.jsonl"]},
            }
        )
    )

    args = build_parser().parse_args([
        "--component", str(ckpt),
        "--base-model", str(base_model),
        "--sample-dir", str(sample),
        "--dry-run",
    ])
    summary = run(args)
    assert summary["task"] == "spectra/qm9s"
    assert summary["payload_lengths"] == [4]
    assert summary["has_discrete"] is True
    assert summary["has_side"] is False
    assert "[0]<1 payload vectors> [1]<1 payload vectors>" in summary["prompt_text"]


def test_vllm_projector_sample_dir_side_per_object_and_completion(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    base_model, _ = _write_base_model(tmp_path)
    monkeypatch.setattr("transformers.AutoTokenizer.from_pretrained", lambda *a, **kw: _SessionStubTokenizer())

    spec = {
        "kind": "atom",
        "modality": "rna",
        "feature_dim": 8,
        "tokens": None,
        "hidden_dim": 16,
        "index_dim": 4,
        "max_atoms": 16,
        "side_dim": 3,
        "side_hidden_dim": 8,
    }
    prompt = {
        "system": "Read RNA.",
        "names": [["RNA sequence"], ["First RNA", "Second RNA"]],
        "template_kwargs": {"reasoning_effort": "low"},
        "atom_numbering": False,
    }
    ckpt = _write_component(tmp_path, "rna", task="rna/ncrna", spec=spec, prompt=prompt)

    sample = tmp_path / "sample_rna"
    feat_dir = sample / "features"
    feat_dir.mkdir(parents=True)
    np.save(feat_dir / "nodes.npy", np.ones((5, 8), dtype=np.float16))
    np.save(feat_dir / "offsets.npy", np.array([0, 2, 5], dtype=np.int64))
    np.save(feat_dir / "side.npy", np.array([[0.1, 0.2, 0.7], [0.8, 0.1, 0.1]], dtype=np.float32))
    (feat_dir / "features.json").write_text(json.dumps({"feature_dim": 8}))
    (sample / "train.jsonl").write_text(
        json.dumps({"array_index": [1], "question": "Classify this RNA."}) + "\n"
    )
    (sample / "dataset.json").write_text(
        json.dumps(
            {
                "schema": "sage-training-data-v1",
                "features": "features/features.json",
                "side_features": "features/side.npy",
                "side_features_per_object": True,
                "splits": {"train": ["train.jsonl"]},
            }
        )
    )

    captured: dict[str, object] = {}

    class _FakeResponse(io.BytesIO):
        status = 200

    def fake_urlopen(request: urllib.request.Request, timeout: float = 0.0) -> io.BytesIO:
        captured["body"] = json.loads(request.data.decode("utf-8"))
        payload = {"choices": [{"text": "<answer>tRNA</answer>", "finish_reason": "stop"}]}
        return _FakeResponse(json.dumps(payload).encode())

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)

    args = build_parser().parse_args([
        "--component", str(ckpt),
        "--base-model", str(base_model),
        "--sample-dir", str(sample),
        "--api-base", "http://127.0.0.1:8000/v1",
        "--model", "sage-sciperception",
    ])
    result = run(args)
    assert result["content"] == "<answer>tRNA</answer>"
    raw_bytes = base64.b64decode(captured["body"]["prompt_embeds"])  # type: ignore[index]
    decoded = torch.load(io.BytesIO(raw_bytes), map_location="cpu", weights_only=True)
    assert decoded.ndim == 2 and decoded.shape[1] == 16


def test_vllm_projector_direct_files_multi_object_and_labels(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch
) -> None:
    base_model, _ = _write_base_model(tmp_path)
    monkeypatch.setattr("transformers.AutoTokenizer.from_pretrained", lambda *a, **kw: _SessionStubTokenizer())

    spec = {
        "kind": "atom",
        "modality": "protein-seq",
        "feature_dim": 8,
        "tokens": None,
        "hidden_dim": 16,
        "index_dim": 4,
        "max_atoms": 16,
        "task_head_outputs": 1,
        "readout_classes": 1,
        "readout_uses_side": False,
        "side_dim": 2,
        "side_hidden_dim": 8,
    }
    prompt = {
        "system": "Read protein sequence.",
        "names": [["protein sequence"], ["First protein", "Second protein"]],
        "template_kwargs": {"reasoning_effort": "low"},
        "atom_numbering": True,
    }
    ckpt = _write_component(tmp_path, "mpbind", task="protein-seq/mpbind", spec=spec, prompt=prompt)

    feat_path = tmp_path / "nodes.npy"
    side_path = tmp_path / "side.npy"
    np.save(feat_path, np.ones((5, 8), dtype=np.float32))
    np.save(side_path, np.full((5, 2), 0.25, dtype=np.float32))

    args = build_parser().parse_args([
        "--component", str(ckpt),
        "--base-model", str(base_model),
        "--features", str(feat_path),
        "--side", str(side_path),
        "--payload-tokens", "2,3",
        "--payload-labels", "[[10, 11], [20, 21, 22]]",
        "--question", "Predict interface residues.",
        "--dry-run",
    ])
    summary = run(args)
    assert summary["payload_lengths"] == [2, 3]
    assert len(summary["payload_spans"]) == 5
    assert "[10]<1 payload vectors> [11]<1 payload vectors>" in summary["prompt_text"]
    assert "[20]<1 payload vectors> [21]<1 payload vectors> [22]<1 payload vectors>" in summary["prompt_text"]
