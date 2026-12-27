"""Load a C2S-Scale model and generate answers in batches.

torch and transformers are imported inside the functions so that the rest of
the package (data loading, scoring, tests) works without them.
"""

from __future__ import annotations

from typing import Iterator, Sequence

from .prompts import clean_answer

MODEL_2B = "vandijklab/C2S-Scale-Gemma-2-2B"
MODEL_27B = "vandijklab/C2S-Scale-Gemma-2-27B"


def load_model(model_id: str = MODEL_2B, quantization: str = "none"):
    """Return (tokenizer, model).

    quantization: "none" (bfloat16), "8bit" or "4bit". The 27B model needs
    "4bit" to fit on a 32 GB GPU.
    """
    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer, BitsAndBytesConfig

    if quantization not in ("none", "8bit", "4bit"):
        raise ValueError(f"unknown quantization: {quantization}")

    tokenizer = AutoTokenizer.from_pretrained(model_id)
    tokenizer.padding_side = "left"  # required for batched generation

    kwargs: dict = {"device_map": "auto"}
    if quantization == "4bit":
        kwargs["quantization_config"] = BitsAndBytesConfig(
            load_in_4bit=True,
            bnb_4bit_quant_type="nf4",
            bnb_4bit_compute_dtype=torch.bfloat16,
        )
    elif quantization == "8bit":
        kwargs["quantization_config"] = BitsAndBytesConfig(load_in_8bit=True)
    else:
        kwargs["torch_dtype"] = torch.bfloat16 if torch.cuda.is_available() else torch.float32

    model = AutoModelForCausalLM.from_pretrained(model_id, **kwargs)
    model.eval()
    return tokenizer, model


def generate_answers(
    tokenizer,
    model,
    prompts: Sequence[str],
    batch_size: int = 8,
    max_new_tokens: int = 20,
) -> Iterator[list[str]]:
    """Yield the cleaned answers of one batch at a time (greedy decoding)."""
    import torch

    # Stop at the model's own end-of-answer token as well as the usual one.
    stop_ids = [tokenizer.eos_token_id]
    end_of_answer = tokenizer.convert_tokens_to_ids("<ctrl100>")
    if isinstance(end_of_answer, int) and end_of_answer not in (tokenizer.unk_token_id, None):
        stop_ids.append(end_of_answer)

    for start in range(0, len(prompts), batch_size):
        batch = list(prompts[start : start + batch_size])
        inputs = tokenizer(batch, return_tensors="pt", padding=True).to(model.device)
        with torch.inference_mode():
            output = model.generate(
                **inputs, max_new_tokens=max_new_tokens, do_sample=False, eos_token_id=stop_ids
            )
        new_tokens = output[:, inputs["input_ids"].shape[1] :]
        texts = tokenizer.batch_decode(new_tokens, skip_special_tokens=True)
        yield [clean_answer(text) for text in texts]
