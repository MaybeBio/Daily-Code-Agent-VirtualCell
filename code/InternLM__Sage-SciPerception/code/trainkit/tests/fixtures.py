"""A tiny tokenizer and prompt layout shared by the prompt tests and the reader test."""

from typing import Any

PROMPT = {
    "system": "You are reading one EEG recording.",
    "names": [["EEG recording"], ["First EEG recording", "Second EEG recording"]],
    "template_kwargs": {"reasoning_effort": "low"},
    "include_reasoning": True,
}
ROW = {"question": "Classify this segment.", "answer": "<answer>N2</answer>",
       "think": "Compare slow-wave power.", "system": "Row system text.", "array_index": [0]}


class Tokenizer:
    """One token per word; the chat template is explicit so the layout under test is visible."""

    eos_token_id: int | None = 9
    pad_token_id: int | None = 7

    def __call__(self, text: str, add_special_tokens: bool = True) -> Any:
        return {"input_ids": [100 + index for index, _ in enumerate(text.split())]}

    def apply_chat_template(self, conversation: Any, tokenize: bool = False,
                            add_generation_prompt: bool = False, **options: Any) -> str:
        effort = options["reasoning_effort"]
        text = f"effort {effort} " + " ".join(f"<{m['role']}> {m['content']}" for m in conversation)
        for message in conversation:
            if message["role"] == "assistant":
                text += f" reasoning {message['reasoning_content']}"
        return text + (" <assistant>" if add_generation_prompt else "")
