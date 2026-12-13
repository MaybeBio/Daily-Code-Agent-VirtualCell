"""General scientific projector SFT prompt layout, supervision mask and sizing helpers (no Torch).

`encode` reproduces the checkpoint's prompt and supervision mask across single- or multi-object
inputs, optional `atom_numbering` / `numbering_start` / per-sample `payload_labels`, and multi-turn
`dialogue` rows. The manifest, split rows and frozen feature cache are read through `trainkit.dataset`.
"""

from collections.abc import Sequence
from typing import Any, Protocol

import numpy as np

from evalkit.glm_prompt_embeds import MARKER, build_prompt_messages, tokenize_payload_prefix

IGNORE_INDEX = -100
# The recipe's LR warmup fraction; the preflight turns it into a step count.
WARMUP_RATIO = 0.1


class Tokenizer(Protocol):
    eos_token_id: int | None
    pad_token_id: int | None

    def __call__(self, text: str, add_special_tokens: bool = ...) -> Any: ...

    def apply_chat_template(self, conversation: Any, **kwargs: Any) -> Any: ...


def payload_messages(row: dict[str, Any], prompt: dict[str, Any], objects: int) -> list[dict[str, str]]:
    """Checkpoint system text plus user turn(s) with one payload marker per scientific object."""
    system = prompt["system"] if prompt.get("override_row_system") else row.get("system", prompt["system"])
    if "dialogue" not in row:
        return build_prompt_messages(prompt, row["question"], objects, system=system)

    dialogue = row["dialogue"]
    if not dialogue or len(dialogue) % 2 != 1:
        raise ValueError("dialogue must end in a user turn")
    messages: list[dict[str, str]] = [{"role": "system", "content": system}]
    used = 0
    for index, message in enumerate(dialogue):
        role = "user" if index % 2 == 0 else "assistant"
        if message["role"] != role or MARKER in message["content"]:
            raise ValueError("dialogue roles or reserved payload marker are invalid")
        content = message["content"]
        if role == "user":
            count = message.get("payload_count")
            if type(count) is not int or count < 0 or used + count > objects:
                raise ValueError("each user turn must explicitly bind its payload_count")
            if count:
                names = prompt["names"][count - 1]
                if len(names) != count:
                    raise ValueError(f"prompt names {names} do not cover {count} objects")
                body = "\n".join(f"{name}:\n{MARKER}" for name in names)
                content = f"{body}\n\nQuestion: {content}"
            used += count
        elif "payload_count" in message:
            raise ValueError("assistant history cannot inject payloads")
        messages.append({**{k: v for k, v in message.items() if k != "payload_count"}, "content": content})
    if used != objects:
        raise ValueError("dialogue did not bind every feature object")
    return messages


def encode(
    tokenizer: Tokenizer,
    row: dict[str, Any],
    prompt: dict[str, Any],
    lengths: Sequence[int],
) -> dict[str, Any]:
    """Token ids, labels and payload spans of one training row."""
    if not lengths or any(length <= 0 for length in lengths):
        raise ValueError(f"every scientific object needs at least one payload row: {lengths}")
    messages = payload_messages(row, prompt, len(lengths))
    options = prompt["template_kwargs"]
    prefix = tokenizer.apply_chat_template(messages, tokenize=False, add_generation_prompt=True, **options)
    ids, spans, _ = tokenize_payload_prefix(
        tokenizer,
        prefix,
        lengths,
        numbering=bool(prompt.get("atom_numbering", False)),
        labels=row.get("payload_labels"),
        numbering_start=int(prompt.get("numbering_start", 0)),
    )

    think = row.get("think", "") if prompt.get("include_reasoning", True) else ""
    assistant = {"role": "assistant", "content": row["answer"], "reasoning_content": think}
    full = tokenizer.apply_chat_template([*messages, assistant], tokenize=False, add_generation_prompt=False, **options)
    if not full.startswith(prefix):
        raise ValueError("training template does not preserve the generation prefix")
    target = list(tokenizer(full[len(prefix) :], add_special_tokens=False)["input_ids"])
    if tokenizer.eos_token_id is None:
        raise ValueError("the tokenizer has no EOS token; the supervised span would never terminate")
    if not target or target[-1] != tokenizer.eos_token_id:
        target.append(tokenizer.eos_token_id)
    return {
        "input_ids": [*ids, *target],
        "labels": [IGNORE_INDEX] * len(ids) + target,
        "payload_spans": spans,
        "prompt_tokens": len(ids),
        "target_tokens": len(target),
    }


def length_report(
    lengths: list[int],
    supervised: list[int],
    payload: list[int],
    pack_max_lengths: tuple[int, ...],
) -> dict[str, Any]:
    """Token statistics of a split and the pack count each candidate pack length implies."""
    values = np.asarray(lengths, dtype=np.int64)
    if not len(values):
        raise ValueError("no samples to report")
    total = int(values.sum())
    return {
        "samples": len(values),
        "tokens": total,
        "supervised_tokens": int(sum(supervised)),
        "payload_tokens": int(sum(payload)),
        "length": {
            "min": int(values.min()),
            "max": int(values.max()),
            "mean": round(float(values.mean()), 2),
            "p50": int(np.percentile(values, 50)),
            "p99": int(np.percentile(values, 99)),
        },
        "ideal_packs": {str(cap): -(-total // cap) for cap in pack_max_lengths},
    }


def step_plan(
    packs: int,
    sampled_packs: int,
    global_batch_size: int,
    total_epoch: int,
    pack_max_length: int,
    sp_size: int,
    warmup_ratio: float = WARMUP_RATIO,
) -> dict[str, Any]:
    """Steps, warmup and per-rank tokens, given what the native sampler already decided."""
    if sp_size < 1 or pack_max_length % sp_size:
        raise ValueError(f"pack_max_length {pack_max_length} is not divisible by sp_size {sp_size}")
    steps_per_epoch = sampled_packs // global_batch_size
    total_step = steps_per_epoch * total_epoch
    return {
        "packs": packs,
        "sampled_packs": sampled_packs,
        "dropped_tail_packs": packs - sampled_packs,
        "steps_per_epoch": steps_per_epoch,
        "total_step": total_step,
        "warmup_steps": int(warmup_ratio * total_step),
        "tokens_per_step": pack_max_length * global_batch_size,
        "sp_size": sp_size,
        "tokens_per_rank_per_micro_batch": pack_max_length // sp_size,
    }
