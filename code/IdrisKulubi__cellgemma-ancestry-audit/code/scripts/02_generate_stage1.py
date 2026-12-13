"""The only GPU step: generate and cache Stage 1 outputs.

Generation is autoregressive and is the sole compute-heavy part of the project. Cache the
+GENE / -GENE sequences to Parquet once, and every decoder ablation, loss experiment and
fold afterwards runs on CPU in seconds.

Two things not to get wrong:

  - Sampling. Temperature is 0.7, so one run is one draw. Generate config.N_SAMPLES_PER_PROMPT
    samples per prompt and keep them all. Rank stability across samples goes in the report;
    without it you cannot tell a calibration effect from sampling noise.
  - Validation. Call prompts.validate_prompt on every prompt before generating, count the
    failures, and record the count. The preregistration excludes failed prompts and requires
    reporting how many there were.

Input Parquet/JSONL schema (one row per run/prompt):
  run_id, fold, prior_type ('western'|'african'), donor, cell_type, condition,
  perturbation, prompt_text

Usage:
    python scripts/02_generate_stage1.py --prompts results/stage1_cache/prompts.parquet
"""

from __future__ import annotations

import argparse
import hashlib
import json
import sys
from datetime import datetime, timezone
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config, prompts  # noqa: E402
from cellgemma_audit.decoder_io import require_pinned_revision  # noqa: E402

DEFAULT_OUT = ROOT / "results" / "stage1_cache"


def _sha256(s: str) -> str:
    return hashlib.sha256(s.encode("utf-8")).hexdigest()


def _parse_signed_tokens(text: str) -> tuple[list[str], list[str]]:
    toks = text.split()
    up = [t[1:].upper() for t in toks if t.startswith("+") and len(t) > 1]
    down = [t[1:].upper() for t in toks if t.startswith("-") and len(t) > 1]
    return up, down


def validate_prompt_table(df: pd.DataFrame) -> tuple[pd.DataFrame, list[dict]]:
    """Validate every prompt before generation; return (valid_df, excluded_records)."""
    valid_rows = []
    excluded = []
    for row in df.to_dict(orient="records"):
        text = str(row["prompt_text"])
        try:
            prompts.validate_prompt(text)
            row["prompt_sha256"] = _sha256(text)
            valid_rows.append(row)
        except ValueError as exc:
            excluded.append(
                {
                    "run_id": row.get("run_id"),
                    "prior_type": row.get("prior_type"),
                    "fold": row.get("fold"),
                    "reason": str(exc),
                }
            )
    return pd.DataFrame(valid_rows), excluded


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--prompts", required=True, help="Input prompts .parquet or .jsonl file")
    ap.add_argument("--out-dir", default=str(DEFAULT_OUT))
    ap.add_argument("--n-samples", type=int, default=config.N_SAMPLES_PER_PROMPT)
    ap.add_argument("--resume", action="store_true", help="Skip (run_id, prior_type, fold, sample_idx) already cached")
    args = ap.parse_args()

    rev = require_pinned_revision()
    in_path = Path(args.prompts)
    df = pd.read_parquet(in_path) if in_path.suffix == ".parquet" else pd.read_json(in_path, lines=True)

    valid_df, excluded = validate_prompt_table(df)
    out_dir = Path(args.out_dir)
    out_dir.mkdir(parents=True, exist_ok=True)
    excl_path = out_dir / "excluded_prompts.json"
    excl_path.write_text(
        json.dumps(
            {
                "utc": datetime.now(timezone.utc).isoformat(timespec="seconds"),
                "model_revision": rev,
                "n_total": int(len(df)),
                "n_valid": int(len(valid_df)),
                "n_excluded": len(excluded),
                "excluded": excluded,
            },
            indent=2,
        ),
        encoding="utf-8",
    )
    print(f"Prompt validation: {len(valid_df)}/{len(df)} valid, {len(excluded)} excluded -> {excl_path}")
    if valid_df.empty:
        return 0

    import torch
    from transformers import AutoModelForCausalLM, AutoTokenizer

    if not torch.cuda.is_available():
        raise SystemExit("02_generate_stage1.py requires a CUDA GPU.")

    out_parquet = out_dir / "generations.parquet"
    existing_rows: list[dict] = []
    done_keys: set[tuple] = set()
    if args.resume and out_parquet.exists():
        prev = pd.read_parquet(out_parquet)
        existing_rows = prev.to_dict(orient="records")
        done_keys = {
            (str(r["run_id"]), str(r["prior_type"]), int(r["fold"]), int(r["sample_idx"]))
            for r in existing_rows
        }
        print(f"Resuming from {len(done_keys)} cached samples in {out_parquet}")

    tok = AutoTokenizer.from_pretrained(config.MODEL_ID, revision=rev)
    model = AutoModelForCausalLM.from_pretrained(
        config.MODEL_ID, revision=rev, device_map="auto", dtype=torch.bfloat16
    ).eval()
    eot = tok.convert_tokens_to_ids("<turn|>")

    records = list(existing_rows)
    for row in valid_df.to_dict(orient="records"):
        wrapped = prompts.wrap_turn(str(row["prompt_text"]))
        inputs = tok(wrapped, return_tensors="pt", add_special_tokens=False).to(model.device)
        for s in range(args.n_samples):
            key = (str(row["run_id"]), str(row["prior_type"]), int(row["fold"]), s)
            if key in done_keys:
                continue
            seed = config.SEED + s
            torch.manual_seed(seed)
            with torch.no_grad():
                out_ids = model.generate(
                    **inputs,
                    max_new_tokens=config.MAX_NEW_TOKENS,
                    do_sample=True,
                    temperature=config.TEMPERATURE,
                    pad_token_id=tok.pad_token_id,
                    eos_token_id=[tok.eos_token_id, eot],
                )
            gen_text = tok.decode(out_ids[0, inputs["input_ids"].shape[1] :], skip_special_tokens=True).strip()
            up, down = _parse_signed_tokens(gen_text)
            records.append(
                {
                    "run_id": str(row["run_id"]),
                    "fold": int(row["fold"]),
                    "prior_type": str(row["prior_type"]),
                    "donor": str(row["donor"]),
                    "cell_type": str(row["cell_type"]),
                    "condition": str(row["condition"]),
                    "perturbation": str(row["perturbation"]),
                    "sample_idx": s,
                    "seed": seed,
                    "raw_text": gen_text,
                    "up_genes": up,
                    "down_genes": down,
                    "model_revision": rev,
                    "prompt_sha256": row["prompt_sha256"],
                }
            )
        pd.DataFrame(records).to_parquet(out_parquet, index=False)

    print(f"Cached {len(records)} total Stage 1 samples -> {out_parquet}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
