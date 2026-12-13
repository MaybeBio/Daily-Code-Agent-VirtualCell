from typing import Any

import pytest

from evalkit.glm_prompt_embeds import MARKER
from trainkit import neu06, prompt

NUMBERED_PROMPT = {
    "system": "Read the spectra.",
    "names": [["Spectra"], ["First spectra", "Second spectra"]],
    "template_kwargs": {"reasoning_effort": "low"},
    "include_reasoning": True,
    "atom_numbering": True,
    "numbering_start": 1,
}


class NumberingTokenizer:
    eos_token_id: int | None = 9
    pad_token_id: int | None = 0

    def __call__(self, text: str, add_special_tokens: bool = True) -> dict[str, list[int]]:
        return {"input_ids": [100 + index for index, _ in enumerate(text.split())]}

    def apply_chat_template(self, conversation: Any, tokenize: bool = False,
                            add_generation_prompt: bool = False, **options: Any) -> str:
        del tokenize
        effort = options["reasoning_effort"]
        parts = [f"effort {effort}"]
        for m in conversation:
            if m["role"] == "assistant":
                parts.append(f"<assistant> reasoning {m.get('reasoning_content', '')} {m['content']}")
            else:
                parts.append(f"<{m['role']}> {m['content']}")
        if add_generation_prompt:
            parts.append("<assistant>")
        return " ".join(parts)


def test_encode_supports_atom_numbering_numbering_start_and_payload_labels() -> None:
    row = {
        "question": "Identify functional groups.",
        "answer": "<answer>ketone</answer>",
        "think": "Check C=O peak.",
        "payload_labels": [["IR0", None, "UV2"]],
    }
    encoded = prompt.encode(NumberingTokenizer(), row, NUMBERED_PROMPT, [3])
    assert len(encoded["payload_spans"]) == 3
    for start, length in encoded["payload_spans"]:
        assert length == 1
        assert encoded["input_ids"][start] == 0
    assert encoded["labels"][: encoded["prompt_tokens"]] == [prompt.IGNORE_INDEX] * encoded["prompt_tokens"]
    assert encoded["input_ids"][-1] == NumberingTokenizer.eos_token_id

    # Default numbering_start=1 when payload_labels is absent
    plain_row = {"question": "Count peaks.", "answer": "3"}
    default_num = prompt.encode(NumberingTokenizer(), plain_row, NUMBERED_PROMPT, [2])
    assert [length for _, length in default_num["payload_spans"]] == [1, 1]


def test_encode_supports_multi_object_and_dialogue_rows() -> None:
    row = {
        "dialogue": [
            {"role": "user", "content": "First?", "payload_count": 1},
            {"role": "assistant", "content": "Noted."},
            {"role": "user", "content": "Compare both.", "payload_count": 1},
        ],
        "answer": "Second is higher.",
    }
    encoded = prompt.encode(NumberingTokenizer(), row, {**NUMBERED_PROMPT, "atom_numbering": False}, [2, 4])
    assert [length for _, length in encoded["payload_spans"]] == [2, 4]


def test_encode_rejects_bad_payload_labels_and_dialogue() -> None:
    with pytest.raises(ValueError, match="payload labels"):
        prompt.encode(
            NumberingTokenizer(),
            {"question": "Q", "answer": "A", "payload_labels": [[0]]},
            NUMBERED_PROMPT,
            [2],
        )
    with pytest.raises(ValueError, match="dialogue"):
        prompt.encode(
            NumberingTokenizer(),
            {"dialogue": [{"role": "user", "content": f"bad {MARKER}", "payload_count": 1}], "answer": "A"},
            NUMBERED_PROMPT,
            [1],
        )
    with pytest.raises(ValueError, match="bind every feature object"):
        prompt.encode(
            NumberingTokenizer(),
            {"dialogue": [{"role": "user", "content": "ok", "payload_count": 1}], "answer": "A"},
            NUMBERED_PROMPT,
            [1, 2],
        )


def test_neu06_reexports_prompt_symbols() -> None:
    assert neu06.encode is prompt.encode
    assert neu06.step_plan is prompt.step_plan
    assert neu06.length_report is prompt.length_report
    assert neu06.payload_messages is prompt.payload_messages
