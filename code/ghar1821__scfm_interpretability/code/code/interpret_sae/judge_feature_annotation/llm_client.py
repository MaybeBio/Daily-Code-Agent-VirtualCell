"""Send annotation prompts through Anthropic's batch API, caching every response.

The batch API costs half the normal price and returns within 24 hours. Every
response is saved to cache_dir/<key>.json, where the key is a hash of the model and
the prompt, so a prompt that already has a response is never sent again. Re-running
after an interrupted run therefore only pays for what is missing.

Model: claude-sonnet-5-5. It needs ANTHROPIC_API_KEY (or an `ant auth login` profile).
No sampling settings are passed: the model accepts no temperature, and the variation
between runs is part of what an LLM annotation is.

The model thinks before it answers, and the thinking counts toward
MAX_OUTPUT_TOKENS, so it is set well above the length of the answer itself.
"""

import hashlib
import json
import time
from pathlib import Path

import anthropic
from anthropic.types.message_create_params import MessageCreateParamsNonStreaming
from anthropic.types.messages.batch_create_params import Request

MODEL = "claude-sonnet-5-5"
MAX_OUTPUT_TOKENS = 16_000
POLL_SECONDS = 30


def cache_key(prompt: str) -> str:
    """Return the cache key for a prompt sent to MODEL."""
    return hashlib.sha256(f"{MODEL}\n{prompt}".encode()).hexdigest()[:32]


def run_batch(prompts: dict[str, str], cache_dir: Path) -> dict[str, dict]:
    """Get a response for every prompt, sending only those not already cached.

    prompts maps each prompt's cache key to the prompt. Returns the cache entry for
    each key: {"model", "prompt", "response", "stop_reason"}, where response is the
    model's text answer and stop_reason Anthropic's reason for stopping.
    """
    cache_dir.mkdir(parents=True, exist_ok=True)
    uncached = {key: prompt for key, prompt in prompts.items() if not (cache_dir / f"{key}.json").exists()}
    print(
        f"[llm] {len(prompts) - len(uncached)}/{len(prompts)} prompts already cached, "
        f"{len(uncached)} to send to {MODEL}",
        flush=True,
    )
    if uncached:
        _submit_anthropic(uncached, cache_dir)
    return {key: json.loads((cache_dir / f"{key}.json").read_text()) for key in prompts}


def _save_response(cache_dir: Path, key: str, model: str, prompt: str, response: str, stop_reason: str) -> None:
    entry = {"model": model, "prompt": prompt, "response": response, "stop_reason": stop_reason}
    (cache_dir / f"{key}.json").write_text(json.dumps(entry))


def _submit_anthropic(prompts: dict[str, str], cache_dir: Path) -> None:
    """Send prompts through Anthropic's Message Batches API and cache each response."""
    client = anthropic.Anthropic()
    batch = client.messages.batches.create(
        requests=[
            Request(
                custom_id=key,
                params=MessageCreateParamsNonStreaming(
                    model=MODEL,
                    max_tokens=MAX_OUTPUT_TOKENS,
                    messages=[{"role": "user", "content": prompt}],
                ),
            )
            for key, prompt in prompts.items()
        ]
    )
    print(f"[llm] Anthropic batch {batch.id}: {len(prompts)} requests", flush=True)

    while batch.processing_status != "ended":
        time.sleep(POLL_SECONDS)
        batch = client.messages.batches.retrieve(batch.id)
        print(f"[llm] status={batch.processing_status} counts={batch.request_counts}", flush=True)

    # Cache every request that succeeded before reporting the ones that didn't, so a
    # rerun only resends the failures.
    failures = []
    for result in client.messages.batches.results(batch.id):
        if result.result.type != "succeeded":
            failures.append(f"{result.custom_id}: {result.result.type}")
            continue
        message = result.result.message
        text = "".join(block.text for block in message.content if block.type == "text")
        _save_response(cache_dir, result.custom_id, MODEL, prompts[result.custom_id], text, message.stop_reason)
    if failures:
        raise RuntimeError(f"Anthropic batch {batch.id}: {len(failures)} requests failed, e.g. {failures[:5]}")

