"""GLM chat prompt with a scientific projector payload, encoded as vLLM `prompt_embeds`.

The prefix follows the historical training and evaluation layout: checkpoint system text, one or more
`<payload name>:\\n<payload vectors>` turns, `Question: <question>`, the chat template with the
checkpoint's template arguments, and the generation prompt. Supports single/multi-object payloads,
`atom_numbering`, `numbering_start`, `payload_labels`, and optional `discrete`/`side`/`counts`.
Needs torch, transformers and safetensors at run time; scoring never imports this module.
"""

import base64
from collections.abc import Mapping, Sequence
import hashlib
import importlib.util
import io
import json
from pathlib import Path
import threading
from typing import Any

MARKER = "￰SAGE_PAYLOAD￱"


def file_sha256(path: Path) -> str:
    digest = hashlib.sha256()
    with Path(path).open("rb") as stream:
        for block in iter(lambda: stream.read(1 << 20), b""):
            digest.update(block)
    return digest.hexdigest()


def payload_pieces(
    count: int,
    numbering: bool,
    labels: Sequence[Any] | None = None,
    numbering_start: int = 0,
) -> list[tuple[str, int]]:
    """Return `(text_label, span_length)` pieces for one scientific object."""
    if count <= 0:
        raise ValueError(f"every scientific object needs at least one payload row, got {count}")
    if not numbering:
        return [("", count)]
    resolved: Sequence[Any] = range(numbering_start, numbering_start + count) if labels is None else labels
    if len(resolved) != count:
        raise ValueError(f"payload labels length {len(resolved)} differs from payload count {count}")
    return [
        ("" if label is None else f"[{label}]" if index == 0 else f" [{label}]", 1)
        for index, label in enumerate(resolved)
    ]


def build_prompt_messages(
    spec: Mapping[str, Any],
    question: str,
    objects: int,
    *,
    system: str | None = None,
) -> list[dict[str, str]]:
    """Build system + user messages with one payload marker per scientific object."""
    if objects < 1 or objects > len(spec["names"]):
        raise ValueError(f"prompt names do not support {objects} objects")
    names = spec["names"][objects - 1]
    if len(names) != objects:
        raise ValueError(f"prompt names {names} do not cover {objects} objects")
    body = "\n".join(f"{name}:\n{MARKER}" for name in names)
    sys_text = spec["system"] if system is None else system
    return [{"role": "system", "content": sys_text}, {"role": "user", "content": f"{body}\n\nQuestion: {question}"}]


def tokenize_payload_prefix(
    tokenizer: Any,
    text: str,
    lengths: Sequence[int],
    *,
    numbering: bool = False,
    labels: Sequence[Sequence[Any]] | None = None,
    numbering_start: int = 0,
) -> tuple[list[int], list[tuple[int, int]], str]:
    """Tokenize rendered template text and replace each payload marker with placeholder spans."""
    pieces = text.split(MARKER)
    if len(pieces) - 1 != len(lengths):
        raise ValueError("chat template did not preserve one payload marker per object")
    if labels is not None and (
        len(labels) != len(lengths)
        or any(len(values) != count for values, count in zip(labels, lengths, strict=True))
    ):
        raise ValueError("payload labels do not match feature positions")

    placeholder = tokenizer.pad_token_id or 0
    ids: list[int] = []
    spans: list[tuple[int, int]] = []
    prompt_parts: list[str] = []
    for position, piece in enumerate(pieces):
        prompt_parts.append(piece)
        ids.extend(tokenizer(piece, add_special_tokens=False)["input_ids"])
        if position < len(lengths):
            pos_labels = labels[position] if labels is not None else None
            for label, count in payload_pieces(lengths[position], numbering, pos_labels, numbering_start):
                if label:
                    ids.extend(tokenizer(label, add_special_tokens=False)["input_ids"])
                    prompt_parts.append(label)
                spans.append((len(ids), count))
                ids.extend([placeholder] * count)
                prompt_parts.append(f"<{count} payload vectors>")
    return ids, spans, "".join(prompt_parts)


def _payload_lengths(payload_tokens: int | Sequence[int]) -> list[int]:
    lengths = [payload_tokens] if isinstance(payload_tokens, int) else list(payload_tokens)
    if not lengths or any(length <= 0 for length in lengths):
        raise ValueError(f"payload_tokens must be positive, got {payload_tokens!r}")
    return lengths


class _EmbeddingRows:
    """Cache CPU token rows. The adapter holds its lock during lookup."""

    def __init__(self, base_model: Path, embedding_rows: Path | None, embed_key: str | None = None) -> None:
        self._slice: Any = None
        self._rows: dict[int, Any] = {}
        if embedding_rows is not None:
            from safetensors.torch import load_file

            saved = load_file(str(embedding_rows))
            self._rows = dict(zip(saved["ids"].tolist(), saved["rows"].unsqueeze(1), strict=True))
        else:
            from safetensors import safe_open

            index_file = base_model / "model.safetensors.index.json"
            if index_file.is_file():
                index = json.loads(index_file.read_text())["weight_map"]
                key = embed_key or next(name for name in index if name.endswith("embed_tokens.weight"))
                weights_file = base_model / index[key]
            else:
                weights_file = base_model / "model.safetensors"
                key = embed_key or ""
            with safe_open(str(weights_file), framework="pt", device="cpu") as weights:
                resolved = key or next(
                    name for name in list(weights.keys()) if name.endswith("embed_tokens.weight")
                )
                # The slice owns the memory mapping for the lifetime of the lookup.
                self._slice = weights.get_slice(resolved)

    def text(self, ids: list[int]) -> Any:
        import torch

        if self._slice is not None:
            for token in set(ids).difference(self._rows):
                self._rows[token] = self._slice[token : token + 1]
        return torch.cat([self._rows[token] for token in ids])


class _ProjectorAdapter:
    def __init__(
        self,
        base_model: Path,
        projector: Path,
        projector_code: Path,
        embedding_rows: Path | None,
        *,
        embed_key: str | None = None,
        template_kwargs: Mapping[str, Any] | None = None,
    ) -> None:
        self.config = json.loads((projector / "config.json").read_text())
        self.projector_dir, self.projector_code = projector, projector_code
        self.base_model, self.embedding_rows = base_model, embedding_rows
        self.embed_key = embed_key
        self.template_kwargs = dict(template_kwargs) if template_kwargs is not None else None
        language = json.loads((base_model / "config.json").read_text())
        eos = language.get("text_config", language).get("eos_token_id")
        self.stop_token_ids = eos if isinstance(eos, list) else ([eos] if eos is not None else [])
        self._model: Any = None
        self._lock = threading.Lock()

    def _load_tokenizer(self) -> Any:
        from transformers import AutoTokenizer

        return AutoTokenizer.from_pretrained(self.base_model, local_files_only=True)

    def _format_prompt(
        self,
        tokenizer: Any,
        question: str,
        lengths: list[int],
        *,
        payload_labels: Sequence[Sequence[Any]] | None,
        system: str | None,
    ) -> tuple[list[int], list[tuple[int, int]], str, str]:
        spec = self.config["prompt"]
        messages = build_prompt_messages(spec, question, len(lengths), system=system)
        tpl_kwargs = spec.get("template_kwargs", {}) if self.template_kwargs is None else self.template_kwargs
        rendered = tokenizer.apply_chat_template(
            messages, tokenize=False, add_generation_prompt=True, **tpl_kwargs
        )
        ids, spans, prompt_text = tokenize_payload_prefix(
            tokenizer, rendered, lengths, numbering=bool(spec.get("atom_numbering", False)),
            labels=payload_labels, numbering_start=int(spec.get("numbering_start", 0)),
        )
        return ids, spans, prompt_text, rendered

    def _build_projector(self) -> Any:
        from safetensors.torch import load_file

        spec = importlib.util.spec_from_file_location("modeling_projector", self.projector_code)
        if spec is None or spec.loader is None:
            raise ImportError(self.projector_code)
        module = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(module)
        model = module.build(self.config["projector"], self.config["output_dim"])
        model.load_state_dict(load_file(str(self.projector_dir / self.config["weights"])), strict=True)
        return model.requires_grad_(False).eval()

    def _projector_hashes(self) -> dict[str, str]:
        return {
            "projector_sha256": file_sha256(self.projector_dir / self.config["weights"]),
            "projector_code_sha256": file_sha256(self.projector_code),
        }

    def _body(
        self,
        model: Any,
        text: Any,
        features: Any,
        lengths: list[int],
        spans: list[tuple[int, int]],
        *,
        discrete: Any,
        side: Any,
        counts: Any,
        atom_indices: Any,
        decoding: dict[str, Any],
    ) -> dict[str, Any]:
        import torch

        indices = (
            torch.cat([torch.arange(count, dtype=torch.long) for count in lengths])
            if atom_indices is None
            else atom_indices
        )
        args: list[Any] = [features.float(), indices]
        if discrete is not None:
            args.append(discrete)
        elif getattr(model, "discrete", None) and len(model.discrete) > 0:
            raise ValueError("projector requires discrete atom features")
        extra: dict[str, Any] = {}
        if getattr(model, "needs_side", False):
            if side is None:
                raise ValueError("projector requires side features")
            extra["side"] = side
        if getattr(model, "needs_counts", False):
            extra["counts"] = torch.tensor(lengths, dtype=torch.long) if counts is None else counts
        with torch.inference_mode():
            payload = model(*args, **extra)
        expected = sum(lengths)
        if payload.shape[0] != expected:
            raise ValueError(f"projected {payload.shape[0]} rows, expected {expected}")
        embeds = text.clone()
        offset = 0
        for start, count in spans:
            embeds[start : start + count] = payload[offset : offset + count].to(embeds.dtype)
            offset += count
        buffer = io.BytesIO()
        torch.save(embeds.contiguous(), buffer)
        return {
            **decoding,
            "prompt_embeds": base64.b64encode(buffer.getvalue()).decode(),
            "stop_token_ids": self.stop_token_ids,
            "skip_special_tokens": False,
        }


class GlmProjectorPrompt(_ProjectorAdapter):
    def __init__(
        self,
        base_model: Path,
        projector: Path,
        projector_code: Path,
        question: str,
        payload_tokens: int | Sequence[int],
        *,
        embedding_rows: Path | None = None,
        payload_labels: Sequence[Sequence[Any]] | None = None,
        system: str | None = None,
    ) -> None:
        self.lengths = _payload_lengths(payload_tokens)
        super().__init__(base_model, projector, projector_code, embedding_rows)
        tokenizer = self._load_tokenizer()
        self.ids, self.spans, prompt_text, rendered = self._format_prompt(
            tokenizer, question, self.lengths, payload_labels=payload_labels, system=system,
        )
        self.start = self.spans[0][0]
        self.payload_tokens = sum(self.lengths)
        if len(self.lengths) == 1 and not self.config["prompt"].get("atom_numbering", False):
            before, after = rendered.split(MARKER)
            prefix = tokenizer(before, add_special_tokens=False)["input_ids"]
            suffix = tokenizer(after, add_special_tokens=False)["input_ids"]
            self.template = tokenizer.decode(prefix) + "<payload>" + tokenizer.decode(suffix)
        else:
            self.template = prompt_text
        self._text: Any = None

    def identity(self) -> dict[str, Any]:
        """Model part of a run identity: prompt token IDs, text embedding rows, projector weights and code."""
        import torch

        _, text = self.load()
        rows = text.contiguous().view(-1).view(torch.int16).numpy().tobytes()
        return {
            "adapter": "glm-projector-prompt-embeds",
            "base_model": self.config["base_model"],
            "prompt_ids_sha256": hashlib.sha256(json.dumps(self.ids).encode()).hexdigest(),
            "text_embeddings_sha256": hashlib.sha256(rows).hexdigest(),
            **self._projector_hashes(),
        }

    def body(
        self,
        features: Any,
        *,
        discrete: Any = None,
        side: Any = None,
        counts: Any = None,
        atom_indices: Any = None,
        **decoding: Any,
    ) -> dict[str, Any]:
        """Completions request body for one or more objects' encoder states [payload_tokens, feature_dim]."""
        model, text = self.load()
        return self._body(
            model, text, features, self.lengths, self.spans, discrete=discrete, side=side, counts=counts,
            atom_indices=atom_indices, decoding=decoding,
        )

    def load(self) -> tuple[Any, Any]:
        """Load the projector and the needed text embedding rows once."""
        with self._lock:
            if self._model is None:
                model = self._build_projector()
                self._text = _EmbeddingRows(self.base_model, self.embedding_rows).text(self.ids)
                self._model = model
            return self._model, self._text


class GlmProjectorSession(_ProjectorAdapter):
    """Reuse a projector, tokenizer and token rows across variable prompts."""

    def __init__(
        self,
        base_model: Path,
        projector: Path,
        projector_code: Path,
        *,
        embedding_rows: Path | None = None,
        embed_key: str | None = None,
        template_kwargs: Mapping[str, Any] | None = None,
    ) -> None:
        super().__init__(
            base_model, projector, projector_code, embedding_rows,
            embed_key=embed_key, template_kwargs=template_kwargs,
        )
        self._tokenizer: Any = None
        self._embedding_lookup: _EmbeddingRows | None = None

    def prompt_spec(
        self,
        question: str,
        payload_tokens: int | Sequence[int],
        *,
        payload_labels: Sequence[Sequence[Any]] | None = None,
        system: str | None = None,
    ) -> tuple[list[int], list[tuple[int, int]], list[int], str]:
        """Return token IDs, payload spans, per-object lengths and rendered text."""
        lengths = _payload_lengths(payload_tokens)
        with self._lock:
            if self._tokenizer is None:
                self._tokenizer = self._load_tokenizer()
            ids, spans, prompt_text, _ = self._format_prompt(
                self._tokenizer, question, lengths, payload_labels=payload_labels, system=system,
            )
        return ids, spans, lengths, prompt_text

    def body(
        self,
        features: Any,
        *,
        question: str,
        payload_tokens: int | Sequence[int] | None = None,
        payload_labels: Sequence[Sequence[Any]] | None = None,
        system: str | None = None,
        discrete: Any = None,
        side: Any = None,
        counts: Any = None,
        atom_indices: Any = None,
        **decoding: Any,
    ) -> dict[str, Any]:
        """Build a completions request for this item's features and prompt."""
        rows = int(features.shape[0])
        ids, spans, lengths, _ = self.prompt_spec(
            question, rows if payload_tokens is None else payload_tokens,
            payload_labels=payload_labels, system=system,
        )
        if sum(lengths) != rows:
            raise ValueError(f"payload lengths {lengths} do not match {rows} feature rows")
        with self._lock:
            if self._model is None:
                self._model = self._build_projector()
            if self._embedding_lookup is None:
                self._embedding_lookup = _EmbeddingRows(self.base_model, self.embedding_rows, self.embed_key)
            text = self._embedding_lookup.text(ids)
        return self._body(
            self._model, text, features, lengths, spans, discrete=discrete, side=side, counts=counts,
            atom_indices=atom_indices, decoding=decoding,
        )

    def identity(self) -> dict[str, Any]:
        """Identify the checkpoint and prompt configuration shared by all items."""
        return {
            "adapter": "glm-projector-prompt-embeds-session",
            "base_model": self.config["base_model"],
            **self._projector_hashes(),
            "task": self.config.get("task"),
            "prompt": self.config["prompt"],
            "projector": self.config["projector"],
        }


ProjectorSession = GlmProjectorSession
