import base64
from collections import Counter
from collections.abc import Iterator
from contextlib import contextmanager
import hashlib
import io
import json
from pathlib import Path
import sys
import types
from typing import Any

import pytest

from evalkit.glm_prompt_embeds import (
    MARKER,
    GlmProjectorPrompt,
    GlmProjectorSession,
    build_prompt_messages,
    payload_pieces,
    tokenize_payload_prefix,
)

SPEC = {
    "system": "Read the scientific payload.",
    "names": [["Spectra"], ["First spectra", "Second spectra"]],
    "template_kwargs": {"reasoning_effort": "low"},
}


class StubTokenizer:
    pad_token_id: int | None = 0

    def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
        return {"input_ids": [100 + index for index, _ in enumerate(text.split())]}


def test_payload_pieces_respects_numbering_and_labels() -> None:
    assert payload_pieces(4, False) == [("", 4)]
    assert payload_pieces(3, True) == [("[0]", 1), (" [1]", 1), (" [2]", 1)]
    assert payload_pieces(3, True, numbering_start=5) == [("[5]", 1), (" [6]", 1), (" [7]", 1)]
    assert payload_pieces(3, True, labels=["IR", None, "UV"]) == [("[IR]", 1), ("", 1), (" [UV]", 1)]
    with pytest.raises(ValueError, match="payload labels length"):
        payload_pieces(2, True, labels=[0])


def test_tokenize_payload_prefix_supports_numbering_labels_and_multi_objects() -> None:
    messages = build_prompt_messages(SPEC, "Compare peaks.", 2)
    assert messages[1]["content"] == f"First spectra:\n{MARKER}\nSecond spectra:\n{MARKER}\n\nQuestion: Compare peaks."
    rendered = f"<sys> {messages[0]['content']} <user> {messages[1]['content']} <assistant>"

    ids, spans, text = tokenize_payload_prefix(
        StubTokenizer(),
        rendered,
        [2, 3],
        numbering=True,
        labels=[[10, 11], [0, None, 2]],
    )
    assert spans == [
        (spans[0][0], 1),
        (spans[0][0] + 2, 1),
        (spans[2][0], 1),
        (spans[2][0] + 1, 1),
        (spans[2][0] + 3, 1),
    ]
    for start, count in spans:
        assert ids[start : start + count] == [0] * count
    assert "[10]<1 payload vectors> [11]<1 payload vectors>" in text
    assert "[0]<1 payload vectors><1 payload vectors> [2]<1 payload vectors>" in text


def test_tokenize_payload_prefix_rejects_mismatched_markers_and_labels() -> None:
    with pytest.raises(ValueError, match="payload marker"):
        tokenize_payload_prefix(StubTokenizer(), "no marker here", [2])
    with pytest.raises(ValueError, match="payload labels"):
        tokenize_payload_prefix(StubTokenizer(), f"a {MARKER} b", [2], numbering=True, labels=[[0]])


def test_glm_projector_prompt_body_end_to_end(tmp_path: Path, monkeypatch: pytest.MonkeyPatch) -> None:
    torch = pytest.importorskip("torch")
    import sys
    import types

    class FakeAutoTokenizer:
        pad_token_id = 0

        @classmethod
        def from_pretrained(cls, *args: Any, **kwargs: Any) -> "FakeAutoTokenizer":
            return cls()

        def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
            return {"input_ids": [1 + (sum(map(ord, tok)) % 7) for tok in text.split()]}

        def apply_chat_template(self, messages: Any, tokenize: bool = False,
                                add_generation_prompt: bool = True, **kwargs: Any) -> str:
            return " ".join(m["content"] for m in messages) + " <assistant>"

        def decode(self, ids: list[int]) -> str:
            return " ".join(map(str, ids))

    monkeypatch.setitem(sys.modules, "transformers", types.SimpleNamespace(AutoTokenizer=FakeAutoTokenizer))

    base_model = tmp_path / "base"
    base_model.mkdir()
    (base_model / "config.json").write_text(json.dumps({"eos_token_id": [2]}))

    projector_dir = tmp_path / "projector"
    projector_dir.mkdir()
    (projector_dir / "config.json").write_text(
        json.dumps({
            "weights": "weights.bin",
            "output_dim": 4,
            "base_model": "stub",
            "projector": {"kind": "atom", "feature_dim": 3, "discrete_sizes": [3], "side_dim": 2},
            "prompt": {**SPEC, "atom_numbering": True},
        })
    )
    (projector_dir / "weights.bin").write_bytes(b"stub")

    code_path = tmp_path / "modeling_projector.py"
    code_path.write_text("# stub\n")

    class FakeModel:
        needs_side = True
        needs_counts = True

        def __init__(self) -> None:
            self.discrete = [object()]
            self.called_with: dict[str, Any] = {}

        def __call__(self, values: Any, atom_indices: Any, discrete: Any = None, *,
                     side: Any = None, counts: Any = None) -> Any:
            self.called_with = {"atom_indices": atom_indices, "discrete": discrete, "side": side, "counts": counts}
            return torch.full((values.shape[0], 4), 9.0)

    fake_model = FakeModel()
    prompt = GlmProjectorPrompt(
        base_model, projector_dir, code_path, "Predict.", [2, 3],
        payload_labels=[["A", "B"], ["C", None, "D"]],
    )
    prompt._model = fake_model
    prompt._text = torch.zeros((len(prompt.ids), 4), dtype=torch.float32)

    body = prompt.body(
        torch.ones((5, 3)),
        discrete=torch.zeros((5, 1), dtype=torch.long),
        side=torch.ones((5, 2)),
        temperature=0.0,
    )
    assert fake_model.called_with["counts"].tolist() == [2, 3]
    assert fake_model.called_with["atom_indices"].tolist() == [0, 1, 0, 1, 2]
    loaded = torch.load(io.BytesIO(base64.b64decode(body["prompt_embeds"])))
    assert loaded.shape == (len(prompt.ids), 4)
    for start, count in prompt.spans:
        assert torch.all(loaded[start : start + count] == 9.0)
    assert body["stop_token_ids"] == [2]


@pytest.mark.parametrize("preload_rows", [False, True])
def test_glm_projector_session_reuses_resources(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch, preload_rows: bool,
) -> None:
    torch = pytest.importorskip("torch")
    safetensors = pytest.importorskip("safetensors")
    from safetensors import torch as safetensors_torch

    tokenizer_loads: list[Path] = []
    token_ids: dict[str, int] = {}

    class Tokenizer(StubTokenizer):
        @classmethod
        def from_pretrained(cls, path: Path, *, local_files_only: bool) -> "Tokenizer":
            assert local_files_only
            tokenizer_loads.append(path)
            return cls()

        def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
            assert not add_special_tokens
            return {"input_ids": [token_ids.setdefault(word, len(token_ids) + 1) for word in text.split()]}

        def apply_chat_template(
            self, messages: list[dict[str, str]], *, tokenize: bool, add_generation_prompt: bool,
            reasoning_effort: str,
        ) -> str:
            assert not tokenize and add_generation_prompt and reasoning_effort == "low"
            return " ".join(message["content"] for message in messages) + " <assistant>"

    monkeypatch.setitem(sys.modules, "transformers", types.SimpleNamespace(AutoTokenizer=Tokenizer))

    base_model = tmp_path / "base"
    base_model.mkdir()
    (base_model / "config.json").write_text(json.dumps({"text_config": {"eos_token_id": 8}}))
    projector = tmp_path / "projector"
    projector.mkdir()
    prompt_config = {**SPEC, "atom_numbering": True, "numbering_start": 5}
    projector_config = {"kind": "atom"}
    weights_path = projector / "projector.safetensors"
    (projector / "config.json").write_text(json.dumps({
        "base_model": "stub", "weights": weights_path.name, "output_dim": 4, "task": "example",
        "projector": projector_config, "prompt": prompt_config,
    }))
    safetensors_torch.save_file({"bias": torch.arange(4, dtype=torch.float32)}, str(weights_path))
    code = tmp_path / "modeling_projector.py"
    code.write_text(
        """import torch

class Projector(torch.nn.Module):
    needs_side = True
    needs_counts = True
    discrete = (object(),)

    def __init__(self, width):
        super().__init__()
        self.bias = torch.nn.Parameter(torch.zeros(width))

    def forward(self, features, atom_indices, discrete, *, side, counts):
        assert not self.training and not self.bias.requires_grad
        assert features.dtype == torch.float32
        count_per_row = counts.repeat_interleave(counts)[:, None]
        return self.bias + features[:, :1] + atom_indices[:, None] + discrete + side[:, :1] + count_per_row

def build(spec, width):
    assert spec == {"kind": "atom"}
    return Projector(width)
"""
    )

    vocabulary_size = 64
    rows = torch.arange(vocabulary_size * 4, dtype=torch.bfloat16).reshape(-1, 4)
    saved_rows = None
    shard = base_model / "embeddings.safetensors"
    key = "model.embed_tokens.weight"
    if preload_rows:
        saved_rows = tmp_path / "rows.safetensors"
        safetensors_torch.save_file({"ids": torch.arange(vocabulary_size), "rows": rows}, str(saved_rows))
    else:
        safetensors_torch.save_file({key: rows}, str(shard))
        (base_model / "model.safetensors.index.json").write_text(json.dumps({"weight_map": {key: shard.name}}))

    real_safe_open = safetensors.safe_open
    real_load_file = safetensors_torch.load_file
    shard_opens: list[Path] = []
    weight_loads: list[Path] = []
    row_reads: Counter[int] = Counter()

    class TrackedSlice:
        def __init__(self, tensor_slice: Any) -> None:
            self.tensor_slice = tensor_slice

        def __getitem__(self, row: slice) -> Any:
            assert row.stop == row.start + 1
            row_reads[row.start] += 1
            return self.tensor_slice[row]

    @contextmanager
    def track_open(path: str, **kwargs: Any) -> Iterator[Any]:
        shard_opens.append(Path(path))
        with real_safe_open(path, **kwargs) as handle:
            yield types.SimpleNamespace(get_slice=lambda name: TrackedSlice(handle.get_slice(name)))

    def track_load(path: str) -> Any:
        weight_loads.append(Path(path))
        return real_load_file(path)

    monkeypatch.setattr(safetensors, "safe_open", track_open)
    monkeypatch.setattr(safetensors_torch, "load_file", track_load)
    session = GlmProjectorSession(base_model, projector, code, embedding_rows=saved_rows)
    assert session.identity() == {
        "adapter": "glm-projector-prompt-embeds-session",
        "base_model": "stub",
        "projector_sha256": hashlib.sha256(weights_path.read_bytes()).hexdigest(),
        "projector_code_sha256": hashlib.sha256(code.read_bytes()).hexdigest(),
        "task": "example",
        "prompt": prompt_config,
        "projector": projector_config,
    }
    assert not (tokenizer_loads or weight_loads or shard_opens)

    def check_body(
        body: dict[str, Any], ids: list[int], spans: list[tuple[int, int]], values: list[int],
    ) -> None:
        embedding = torch.load(io.BytesIO(base64.b64decode(body["prompt_embeds"])))
        expected = rows[ids]
        assert embedding.shape == (len(ids), 4)
        for (start, count), value in zip(spans, values, strict=True):
            assert count == 1
            expected[start] = torch.arange(4) + value
        torch.testing.assert_close(embedding, expected)
        assert body["stop_token_ids"] == [8]
        assert body["skip_special_tokens"] is False

    question = "Identify the peaks."
    ids, spans, lengths, text = session.prompt_spec(question, 2)
    assert lengths == [2]
    assert text.startswith(str(SPEC["system"]))
    assert "[5]<1 payload vectors> [6]<1 payload vectors>" in text
    assert not (weight_loads or shard_opens)
    with pytest.raises(ValueError, match="do not match 2 feature rows"):
        session.body(torch.ones((2, 3)), question=question, payload_tokens=3)
    assert not (weight_loads or shard_opens)
    body = session.body(
        torch.ones((2, 3), dtype=torch.int32), question=question,
        discrete=torch.tensor([[0], [1]]), side=torch.full((2, 2), 3.0), temperature=0.0,
    )
    check_body(body, ids, spans, [6, 8])
    assert body["temperature"] == 0.0
    if not preload_rows:
        assert row_reads == Counter(set(ids))

    other_question = "Compare intensities."
    other_system = "Use the alternate instructions."
    labels: list[list[str | None]] = [["A", None], ["B", "C", "D"]]
    other_ids, other_spans, lengths, text = session.prompt_spec(
        other_question, [2, 3], payload_labels=labels, system=other_system,
    )
    assert lengths == [2, 3]
    assert set(other_ids).difference(ids)
    assert other_system in text and other_question in text
    assert "[A]<1 payload vectors><1 payload vectors>" in text
    assert "[B]<1 payload vectors> [C]<1 payload vectors> [D]<1 payload vectors>" in text
    other_body = session.body(
        torch.full((5, 3), 2), question=other_question, payload_tokens=[2, 3],
        payload_labels=labels, system=other_system, discrete=torch.ones((5, 1), dtype=torch.long),
        side=torch.ones((5, 2)), counts=torch.tensor([1, 4]), atom_indices=torch.arange(5),
    )
    check_body(other_body, other_ids, other_spans, [5, 9, 10, 11, 12])
    assert tokenizer_loads == [base_model]
    assert weight_loads == ([weights_path, saved_rows] if preload_rows else [weights_path])
    assert shard_opens == ([] if preload_rows else [shard])
    assert row_reads == (Counter() if preload_rows else Counter(set(ids + other_ids)))


def test_projector_session_supports_single_file_non_glm_backbone(
    tmp_path: Path, monkeypatch: pytest.MonkeyPatch,
) -> None:
    torch = pytest.importorskip("torch")
    from safetensors import torch as safetensors_torch

    from evalkit.glm_prompt_embeds import ProjectorSession

    token_ids: dict[str, int] = {}

    class QwenStyleTokenizer(StubTokenizer):
        @classmethod
        def from_pretrained(cls, path: Path, *, local_files_only: bool) -> "QwenStyleTokenizer":
            assert local_files_only
            return cls()

        def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
            assert not add_special_tokens
            return {"input_ids": [token_ids.setdefault(word, len(token_ids) + 1) for word in text.split()]}

        def apply_chat_template(
            self, messages: list[dict[str, str]], *, tokenize: bool, add_generation_prompt: bool,
        ) -> str:
            assert not tokenize and add_generation_prompt
            return " ".join(message["content"] for message in messages) + " <|im_start|>assistant"

    monkeypatch.setitem(sys.modules, "transformers", types.SimpleNamespace(AutoTokenizer=QwenStyleTokenizer))

    base_model = tmp_path / "qwen_stub"
    base_model.mkdir()
    (base_model / "config.json").write_text(json.dumps({"eos_token_id": 151645}))
    rows = torch.arange(32 * 4, dtype=torch.float32).reshape(32, 4)
    safetensors_torch.save_file({"transformer.wte.weight": rows}, str(base_model / "model.safetensors"))

    projector = tmp_path / "proj"
    projector.mkdir()
    weights_path = projector / "projector.safetensors"
    safetensors_torch.save_file({"bias": torch.zeros(4)}, str(weights_path))
    (projector / "config.json").write_text(json.dumps({
        "base_model": "Qwen/Qwen3-Stub",
        "weights": weights_path.name,
        "output_dim": 4,
        "task": "cif/jarvis",
        "projector": {"kind": "atom"},
        "prompt": {**SPEC, "atom_numbering": False},
    }))
    code = tmp_path / "modeling_projector.py"
    code.write_text(
        "import torch\n"
        "class P(torch.nn.Module):\n"
        "    def __init__(self, w):\n"
        "        super().__init__()\n"
        "        self.bias = torch.nn.Parameter(torch.zeros(w))\n"
        "    def forward(self, features, atom_indices):\n"
        "        return features[:, :4] + self.bias\n"
        "def build(spec, w):\n"
        "    return P(w)\n"
    )

    session = ProjectorSession(
        base_model, projector, code, embed_key="transformer.wte.weight", template_kwargs={},
    )
    body = session.body(torch.ones((2, 4)), question="Predict formation energy.")
    loaded = torch.load(io.BytesIO(base64.b64decode(body["prompt_embeds"])))
    assert loaded.shape[1] == 4
    assert body["stop_token_ids"] == [151645]
