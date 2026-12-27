"""Annotate gene sets with an LLM, from the genes alone.

Takes one gene set per feature (build_sampled_ora_gene_sets.py or
build_selective_gene_sets.py writes them) and annotates
each with the context-free prompt (prompts/llm_context_free.md): the prompt holds
only the gene list, and asks for an annotation of at most --max_words words.

Responses are cached (llm_client.py), so a rerun only sends prompts that have no
response yet, and --output is rewritten from scratch each time.

The API key (ANTHROPIC_API_KEY) is read from the repo's .env, or from the shell
if exported there.

Input:
  --gene_sets   CSV with columns feature and genes (gene symbols joined by ", ")
  --max_words   the word limit the prompt asks for (default: DEFAULT_MAX_WORDS)
  --cache_dir   where responses are cached
  --output      annotations CSV to write

Output, in run_pathway_analysis.py's annotations.csv columns
(feature, method, annotation, ora_adj_pval, llm_confidence), method
llm_context_free. ora_adj_pval is always empty. Besides an annotation, a row's
annotation can be one of these, each reported when it happens:
  "Refused"             the model declined to answer
  "Truncated"           the answer hit MAX_OUTPUT_TOKENS
  "Unparseable response"  the answer had no ANNOTATION line
"""

import argparse
from pathlib import Path

import pandas as pd
from dotenv import load_dotenv

import interpret_sae.judge_feature_annotation.prompts as prompts
from interpret_sae.judge_feature_annotation import llm_client
from interpret_sae.judge_feature_annotation.run_pathway_analysis import ANNOTATION_COLUMNS

# The repo's .env, which holds the API key (it is git-ignored).
ENV_FILE = Path(__file__).resolve().parents[3] / ".env"

METHOD = "llm_context_free"
# The word limit the main pipeline's annotations were made with.
DEFAULT_MAX_WORDS = 40
REFUSED = "Refused"
TRUNCATED = "Truncated"
UNPARSEABLE = "Unparseable response"

# Anthropic's stop reasons, sorted by what they mean for the annotation.
FINISHED_STOP_REASON = "end_turn"
REFUSAL_STOP_REASON = "refusal"
TRUNCATED_STOP_REASON = "max_tokens"


def parse_response(response: str) -> tuple[str | None, float | None]:
    """Return (annotation, confidence) from a context-free response.

    annotation is None if the response has no ANNOTATION line. confidence is None
    if the CONFIDENCE line is missing or isn't a number, which is printed.
    """
    annotation, confidence = None, None
    for line in response.strip().splitlines():
        if line.startswith("ANNOTATION:"):
            annotation = line.removeprefix("ANNOTATION:").strip()
        elif line.startswith("CONFIDENCE:"):
            try:
                confidence = float(line.removeprefix("CONFIDENCE:").strip())
            except ValueError:
                print(f"[llm] unparseable CONFIDENCE line: {line!r}", flush=True)
    return annotation, confidence


def run_llm_annotations(
    gene_sets_path: Path,
    cache_dir: Path,
    output_path: Path,
    max_words: int = DEFAULT_MAX_WORDS,
) -> None:
    gene_sets = pd.read_csv(gene_sets_path)
    print(f"[llm] {len(gene_sets)} gene sets to annotate", flush=True)

    # One prompt per feature, keyed by its cache key.
    template = prompts.load("llm_context_free")
    feature_keys = {}
    prompts_to_send = {}
    for feature, genes in zip(gene_sets["feature"], gene_sets["genes"]):
        prompt = template.format(genes=genes, max_words=max_words)
        key = llm_client.cache_key(prompt)
        feature_keys[int(feature)] = key
        prompts_to_send[key] = prompt

    responses = llm_client.run_batch(prompts_to_send, cache_dir)

    rows = []
    for feature, key in feature_keys.items():
        cached = responses[key]
        stop_reason = cached["stop_reason"]
        if stop_reason == REFUSAL_STOP_REASON:
            print(f"[llm] feature {feature}: the model refused", flush=True)
            rows.append(_annotation_row(feature, REFUSED, None))
        elif stop_reason == TRUNCATED_STOP_REASON:
            print(f"[llm] feature {feature}: the answer hit the output token limit", flush=True)
            rows.append(_annotation_row(feature, TRUNCATED, None))
        elif stop_reason == FINISHED_STOP_REASON:
            annotation, confidence = parse_response(cached["response"])
            if annotation is None:
                print(f"[llm] feature {feature}: no ANNOTATION line in {cached['response']!r}", flush=True)
                rows.append(_annotation_row(feature, UNPARSEABLE, None))
            else:
                rows.append(_annotation_row(feature, annotation, confidence))
        else:
            raise ValueError(f"feature {feature}: unexpected stop reason {stop_reason!r}")

    output_path.parent.mkdir(parents=True, exist_ok=True)
    pd.DataFrame(rows, columns=ANNOTATION_COLUMNS).to_csv(output_path, index=False)
    print(f"[llm] results written to {output_path}", flush=True)


def _annotation_row(feature: int, annotation: str, confidence: float | None) -> dict:
    return {
        "feature": feature,
        "method": METHOD,
        "annotation": annotation,
        "ora_adj_pval": None,
        "llm_confidence": confidence,
    }


def _build_arg_parser() -> argparse.ArgumentParser:
    p = argparse.ArgumentParser(description="Annotate gene sets with an LLM (context-free prompt).")
    p.add_argument(
        "--gene_sets", required=True,
        help="CSV with columns feature and genes, from build_sampled_ora_gene_sets.py or build_selective_gene_sets.py",
    )
    p.add_argument(
        "--max_words", type=int, default=DEFAULT_MAX_WORDS,
        help=f"The word limit the prompt asks for (default: {DEFAULT_MAX_WORDS})",
    )
    p.add_argument("--cache_dir", required=True, help="Directory for cached responses")
    p.add_argument("--output", required=True, help="Annotations CSV to write")
    return p


def main() -> None:
    args = _build_arg_parser().parse_args()
    # Put the API key from .env into the environment, where the Anthropic SDK looks
    # for it. A key already exported in the shell takes precedence.
    if load_dotenv(ENV_FILE):
        print(f"[llm] loaded the API key from {ENV_FILE}", flush=True)
    else:
        print(f"[llm] no {ENV_FILE}; using the API key exported in the shell", flush=True)
    run_llm_annotations(
        gene_sets_path=Path(args.gene_sets),
        cache_dir=Path(args.cache_dir),
        output_path=Path(args.output),
        max_words=args.max_words,
    )


if __name__ == "__main__":
    main()
