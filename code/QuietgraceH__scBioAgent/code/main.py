"""
scBioAgent: Command-line interface for single-cell RNA-seq analysis.
"""

import argparse
import json
import os
from pathlib import Path

import scanpy as sc
from dotenv import load_dotenv
from openai import OpenAI

from agent.harness import run_agent


PROJECT_DIR = Path(__file__).resolve().parent


def parse_args():

    parser = argparse.ArgumentParser(
        description="scBioAgent: LLM-powered single-cell analysis"
    )

    parser.add_argument(
        "--data",
        type=Path,
        required=True,
        help="Path to the input H5AD dataset"
    )

    parser.add_argument(
        "--question",
        type=str,
        required=True,
        help="Natural language analysis instruction"
    )

    parser.add_argument(
        "--model",
        type=str,
        default=None,
        help="Override the model configured in .env"
    )

    parser.add_argument(
        "--max-steps",
        type=int,
        default=12,
        help="Maximum number of LLM decision steps"
    )

    parser.add_argument(
        "--max-tool-calls",
        type=int,
        default=16,
        help="Maximum number of tool calls"
    )

    parser.add_argument(
        "--no-verifier",
        action="store_true",
        help="Disable scientific verification"
    )

    parser.add_argument(
        "--trajectory-dir",
        type=Path,
        default=PROJECT_DIR / "trajectories",
        help="Directory for execution trajectories"
    )

    args = parser.parse_args()

    if args.max_steps < 1 or args.max_tool_calls < 1:
        parser.error("Execution budgets must be positive.")

    if not args.question.strip():
        parser.error("Question cannot be empty.")

    return args


def main():

    args = parse_args()

    load_dotenv(PROJECT_DIR / ".env")

    api_key = os.getenv("LLM_API_KEY")
    base_url = os.getenv("LLM_BASE_URL")
    model = args.model or os.getenv("LLM_MODEL")

    if not api_key:
        raise SystemExit("Missing LLM_API_KEY in .env")

    if not base_url:
        raise SystemExit("Missing LLM_BASE_URL in .env")

    if not model:
        raise SystemExit("Missing LLM_MODEL in .env")

    data_path = args.data.expanduser().resolve()

    if not data_path.is_file():
        raise SystemExit(f"Dataset not found: {data_path}")

    print("=" * 60)
    print("scBioAgent")
    print("=" * 60)

    print(f"Model: {model}")
    print(f"Dataset: {data_path.name}")
    print(f"Verifier enabled: {not args.no_verifier}")

    print("\nLoading dataset...")

    adata = sc.read_h5ad(data_path)

    print(f"Cells: {adata.n_obs:,}")
    print(f"Genes: {adata.n_vars:,}")

    client = OpenAI(
        api_key=api_key,
        base_url=base_url
    )

    print(f"\nQuestion: {args.question}")

    print("\nStarting agent execution...")

    state, summary = run_agent(
        question=args.question,
        adata=adata,
        client=client,
        model=model,
        trajectory_dir=args.trajectory_dir,
        max_steps=args.max_steps,
        max_tool_calls=args.max_tool_calls,
        enable_verifier=not args.no_verifier
    )

    print("\n" + "=" * 60)
    print("Final Answer")
    print("=" * 60)

    print(summary["answer"])

    print("\n" + "=" * 60)
    print("Execution Summary")
    print("=" * 60)

    print(
        json.dumps(
            {
                key: value
                for key, value in summary.items()
                if key not in {"answer", "question"}
            },
            ensure_ascii=False,
            indent=2
        )
    )

    return 0 if summary["status"] == "completed" else 1


if __name__ == "__main__":
    raise SystemExit(main())
