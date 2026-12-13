"""CPU unit tests for examples/vllm_cif.py (prompt_embeds assembly and completion payload)."""

import base64
import io
import json
from pathlib import Path
import urllib.request

import pytest
from safetensors.torch import save_file
import torch

from examples.vllm_cif import MARKER, build_prompt_embeds, complete
from load_projector import load_projector
from modeling_projector import build

CIF_PROMPT = {
    "system": (
        "You are reading one crystal. Answer from the supplied scientific payload. "
        "Give brief reasoning and then the requested answer format."
    ),
    "names": [["crystal"], ["First crystal", "Second crystal"]],
    "template_kwargs": {"reasoning_effort": "low"},
    "include_reasoning": True,
    "atom_numbering": False,
}


class StubTokenizer:
    """Minimal chat-template tokenizer mapping distinct words to fixed embedding rows."""

    def __init__(self) -> None:
        self._vocab: dict[str, int] = {}

    def apply_chat_template(
        self,
        messages: list[dict[str, str]],
        tokenize: bool = False,
        add_generation_prompt: bool = False,
        **kwargs: object,
    ) -> str:
        assert tokenize is False
        assert add_generation_prompt is True
        assert kwargs == {"reasoning_effort": "low"}
        sys_msg, user_msg = messages
        assert sys_msg["role"] == "system" and user_msg["role"] == "user"
        return f"<sys> {sys_msg['content']} </sys> <usr> {user_msg['content']} </usr> <asst>"

    def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
        assert add_special_tokens is False
        ids = []
        for token in text.split():
            if token not in self._vocab:
                self._vocab[token] = len(self._vocab)
            ids.append(self._vocab[token])
        return {"input_ids": ids}


def test_build_prompt_embeds_concatenates_prefix_scientific_and_suffix(tmp_path: Path) -> None:
    vocab_size, hidden_size = 64, 16
    embed_table = torch.arange(vocab_size * hidden_size, dtype=torch.float32).reshape(vocab_size, hidden_size) / 100.0

    base_model = tmp_path / "base_model"
    base_model.mkdir()
    (base_model / "config.json").write_text(json.dumps({"eos_token_id": [2]}))
    save_file({"model.embed_tokens.weight": embed_table}, str(base_model / "model-00001-of-00001.safetensors"))
    (base_model / "model.safetensors.index.json").write_text(
        json.dumps({"weight_map": {"model.embed_tokens.weight": "model-00001-of-00001.safetensors"}})
    )

    ckpt_dir = tmp_path / "cif_jarvis"
    ckpt_dir.mkdir()
    spec = {
        "hidden_dim": 32,
        "id": "scientific-cif-positions",
        "kind": "atom",
        "modality": "cif",
        "feature_dim": 64,
        "tokens": None,
        "index_dim": 8,
        "max_atoms": 32,
    }
    ref_model = build(spec, hidden_size).eval()
    save_file(ref_model.state_dict(), str(ckpt_dir / "projector.safetensors"))
    (ckpt_dir / "config.json").write_text(
        json.dumps(
            {
                "task": "cif/jarvis",
                "projector": spec,
                "output_dim": hidden_size,
                "weights": "projector.safetensors",
                "prompt": CIF_PROMPT,
            }
        )
    )

    projector, config = load_projector(ckpt_dir, device="cpu")
    tokenizer = StubTokenizer()
    features = torch.randn(5, 64)
    question = "Predict band gap."

    embeds = build_prompt_embeds(projector, config, features, tokenizer, base_model, question)

    prompt_text = tokenizer.apply_chat_template(
        [
            {"role": "system", "content": CIF_PROMPT["system"]},
            {"role": "user", "content": f"crystal:\n{MARKER}\n\nQuestion: {question}"},
        ],
        tokenize=False,
        add_generation_prompt=True,
        **CIF_PROMPT["template_kwargs"],
    )
    before, after = prompt_text.split(MARKER)
    prefix_ids = tokenizer(before, add_special_tokens=False)["input_ids"]
    suffix_ids = tokenizer(after, add_special_tokens=False)["input_ids"]

    assert embeds.is_contiguous()
    assert embeds.dtype == embed_table.dtype
    assert embeds.shape == (len(prefix_ids) + len(features) + len(suffix_ids), hidden_size)

    with torch.inference_mode():
        expected_scientific = projector(features.float(), torch.arange(len(features)))

    assert torch.equal(embeds[: len(prefix_ids)], embed_table[prefix_ids])
    assert torch.allclose(
        embeds[len(prefix_ids) : len(prefix_ids) + len(features)],
        expected_scientific,
    )
    assert torch.equal(embeds[len(prefix_ids) + len(features) :], embed_table[suffix_ids])


def test_complete_posts_roundtrip_prompt_embeds_offline(monkeypatch: pytest.MonkeyPatch) -> None:
    captured: dict = {}

    def fake_urlopen(request: urllib.request.Request, timeout: int = 0) -> io.BytesIO:
        captured["url"] = request.full_url
        captured["headers"] = dict(request.header_items())
        captured["body"] = json.loads(request.data.decode("utf-8"))
        captured["timeout"] = timeout
        return io.BytesIO(json.dumps({"choices": [{"text": "-1.42 eV/atom"}]}).encode("utf-8"))

    monkeypatch.setattr(urllib.request, "urlopen", fake_urlopen)

    prompt_embeds = torch.randn(7, 16)
    result = complete(
        api_base="http://127.0.0.1:8000/v1/",
        model="sage-sciperception",
        prompt_embeds=prompt_embeds,
        stop_token_ids=[2, 151645],
        max_tokens=128,
    )

    assert result == "-1.42 eV/atom"
    assert captured["url"] == "http://127.0.0.1:8000/v1/completions"
    assert captured["headers"]["Content-type"] == "application/json"
    body = captured["body"]
    assert body["model"] == "sage-sciperception"
    assert body["max_tokens"] == 128
    assert body["temperature"] == 0
    assert body["stop_token_ids"] == [2, 151645]
    assert body["skip_special_tokens"] is False

    raw_bytes = base64.b64decode(body["prompt_embeds"])
    decoded = torch.load(io.BytesIO(raw_bytes), map_location="cpu", weights_only=True)
    assert torch.equal(decoded, prompt_embeds)
