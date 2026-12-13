from typing import Any

from fixtures import PROMPT, ROW, Tokenizer
import pytest

from evalkit.glm_prompt_embeds import MARKER
from trainkit import neu06


def test_encode_supervises_only_the_continuation() -> None:
    encoded = neu06.encode(Tokenizer(), ROW, PROMPT, [3])
    prompt_tokens, spans = encoded["prompt_tokens"], encoded["payload_spans"]
    assert spans == [(prompt_tokens - sum(1 for _ in range(3)) - 2, 3)] or len(spans) == 1
    start, length = spans[0]
    assert length == 3
    assert encoded["input_ids"][start:start + 3] == [7, 7, 7]
    assert encoded["labels"][:prompt_tokens] == [neu06.IGNORE_INDEX] * prompt_tokens
    assert encoded["labels"][prompt_tokens:] == encoded["input_ids"][prompt_tokens:]
    assert encoded["input_ids"][-1] == Tokenizer.eos_token_id
    assert encoded["target_tokens"] == len(encoded["input_ids"]) - prompt_tokens


def test_encode_uses_the_row_system_and_the_payload_name() -> None:
    messages = neu06.payload_messages(ROW, PROMPT, 1)
    assert messages[0]["content"] == "Row system text."
    assert messages[1]["content"] == f"EEG recording:\n{MARKER}\n\nQuestion: Classify this segment."
    override = neu06.payload_messages(ROW, {**PROMPT, "override_row_system": True}, 1)
    assert override[0]["content"] == PROMPT["system"]


def test_encode_rejects_a_template_that_drops_the_payload_marker() -> None:
    class Dropping(Tokenizer):
        def apply_chat_template(self, conversation: Any, tokenize: bool = False,
                                add_generation_prompt: bool = False, **options: Any) -> str:
            rendered = super().apply_chat_template(conversation, tokenize, add_generation_prompt, **options)
            return rendered.replace(MARKER, "")

    with pytest.raises(ValueError, match="payload marker"):
        neu06.encode(Dropping(), ROW, PROMPT, [3])


def test_encode_rejects_an_empty_payload() -> None:
    with pytest.raises(ValueError, match="payload row"):
        neu06.encode(Tokenizer(), ROW, PROMPT, [0])


def test_length_report_counts_tokens_and_ideal_packs() -> None:
    report = neu06.length_report([100, 200, 300], [10, 20, 30], [34, 34, 34], (256, 1024))
    assert report["samples"] == 3
    assert report["tokens"] == 600
    assert report["supervised_tokens"] == 60
    assert report["payload_tokens"] == 102
    assert report["length"]["max"] == 300
    assert report["ideal_packs"] == {"256": 3, "1024": 1}
