"""Generate NEU06 answers from the released EEG projector through a vLLM server with --enable-prompt-embeds.

Binds the NEU06 features and task question to the GLM projector prompt adapter and the shared run loop.
Greedy decoding, 8,192 output tokens, per-question seeds, one attempt per question.

python generate_neu06.py --features <dir> --projector <dir> --projector-code <modeling_projector.py>
    --base-model <tokenizer/config dir> [--embedding-rows <file>] --api-base URL --model NAME --out responses.jsonl
"""
import argparse
import json
from pathlib import Path

from safetensors.torch import load_file

from evalkit import generation
from evalkit.datasets import scits
from evalkit.glm_prompt_embeds import GlmProjectorPrompt, file_sha256

SEED = 20261103


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    for name in ("--features", "--projector", "--projector-code", "--base-model"):
        parser.add_argument(name, type=Path, required=True)
    parser.add_argument("--embedding-rows", type=Path, help="safetensors with `ids` and `rows` from embed_tokens")
    parser.add_argument("--api-base")
    parser.add_argument("--model", help="served model name")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--limit", type=int, help="first N questions in SciTS order (fixed small batch)")
    parser.add_argument("--max-tokens", type=int, default=8192)
    parser.add_argument("--workers", type=int, default=16)
    parser.add_argument("--timeout", type=float, default=600)
    parser.add_argument("--dry-run", action="store_true", help="print prompt tokens and template only")
    args = parser.parse_args()

    meta = json.loads((args.features / "features.json").read_text())
    features = load_file(str(args.features / "features.safetensors"))["features"]
    prompt = GlmProjectorPrompt(args.base_model, args.projector, args.projector_code, scits.NEU06_QUESTION,
                                features.shape[1], embedding_rows=args.embedding_rows)
    if args.dry_run:
        print(json.dumps({"prompt_tokens": len(prompt.ids), "payload_start": prompt.start,
                          "template": prompt.template}, indent=2))
        return
    decoding = {"max_tokens": args.max_tokens, "temperature": 0.0, "top_p": 1.0, "seed_base": SEED}
    identity = {
        "task": "scits-neu06", "protocol": scits.NEU06_PROTOCOL, "question": scits.NEU06_QUESTION,
        "inputs": {**generation.input_binding(meta["eval_ids"], features.shape[0],
                                              file_sha256(args.features / "features.safetensors")),
                   "encoder": meta["encoder"], "preprocessing": meta["preprocessing"]},
        "model": prompt.identity(),
        "service": generation.service_identity(args.api_base, args.model),
        "decoding": decoding,
    }
    row = {eval_id: index for index, eval_id in enumerate(meta["eval_ids"])}
    sampling = {key: value for key, value in decoding.items() if key != "seed_base"}

    def generate(eval_id: str) -> dict[str, object]:
        seed = generation.question_seed(SEED, eval_id)
        body = prompt.body(features[row[eval_id]], model=args.model, seed=seed, **sampling)
        return {"seed": seed, **generation.completion(args.api_base, body, args.timeout)}

    eval_ids = meta["eval_ids"][: args.limit] if args.limit else meta["eval_ids"]
    print(json.dumps(generation.run(eval_ids, generate, args.out, identity, workers=args.workers)))


if __name__ == "__main__":
    main()
