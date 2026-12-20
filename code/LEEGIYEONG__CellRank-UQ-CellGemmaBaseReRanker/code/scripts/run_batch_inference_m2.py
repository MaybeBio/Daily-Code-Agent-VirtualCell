"""Milestone 2: Checkpointed batch inference for Track A (60 drugs) and Track B (30 drugs)."""

from __future__ import annotations

import argparse
import json
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import pandas as pd
import yaml

from cellrank_uq.decoder import load_decoder
from cellrank_uq.llama_client import InferenceCache, LlamaServerClient
from cellrank_uq.paths import DATA_DIR, DEFAULT_CONFIG_PATH
from cellrank_uq.prompt_builder import (
    build_prompt,
    drug_perturbation_text,
    load_control_cell,
    load_controls_sample,
)


def _run_one_with_retry(
    client: LlamaServerClient,
    cache: InferenceCache,
    task: dict[str, Any],
    sampling: dict[str, Any],
    max_retries: int = 3,
) -> tuple[dict[str, Any], bool]:
    last_err: Exception | None = None
    for attempt in range(1, max_retries + 1):
        try:
            return client.run_or_load(
                cache=cache,
                drug_id=task["drug_id"],
                drug_name=task["drug_name"],
                smiles=task["smiles"],
                dose_um=float(task["dose_um"]),
                seed=int(task["seed"]),
                prompt=task["prompt"],
                track=task["track"],
                n_predict=int(sampling["n_predict"]),
                temperature=float(sampling["temperature"]),
                top_k=int(sampling["top_k"]),
                top_p=float(sampling["top_p"]),
                min_p=float(sampling["min_p"]),
                samplers=list(sampling["samplers"]),
            )
        except Exception as exc:
            last_err = exc
            if attempt < max_retries:
                time.sleep(2.0 * attempt)
    raise RuntimeError(
        f"Failed {task['drug_id']} seed={task['seed']} after {max_retries} attempts: {last_err}"
    )


def main() -> int:
    parser = argparse.ArgumentParser(
        description="Run checkpointed Track A + Track B inference on llama-server."
    )
    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
    )
    parser.add_argument(
        "--data-dir",
        default=str(DATA_DIR),
    )
    parser.add_argument("--concurrency", type=int, default=1)
    args = parser.parse_args()

    with open(args.config, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    data_dir = Path(args.data_dir)
    track_a = pd.read_parquet(data_dir / "track_a_drugs.parquet")
    track_b = pd.read_parquet(data_dir / "track_b_fda_ood.parquet")
    all_drugs = pd.concat(
        [
            track_a[["drug_id", "drug_name", "smiles", "dose_um", "track"]],
            track_b[["drug_id", "drug_name", "smiles", "dose_um", "track"]],
        ],
        ignore_index=True,
    )

    base_repo = cfg["model"]["hf_base_repo"]
    dataset = cfg["model"]["decoder_dataset"]
    cell_idx = int(cfg["model"]["control_cell_idx"])

    _, mean_deltas = load_decoder(dataset, repo_id=base_repo)
    controls_data = load_controls_sample(repo_id=base_repo)
    genes, ctrl_expr, baseline = load_control_cell(
        dataset, cell_idx=cell_idx, mean_deltas=mean_deltas, controls_data=controls_data
    )

    sampling = cfg["sampling"]
    seeds = [int(s) for s in sampling["seeds"]]
    cache = InferenceCache(cfg["cache"]["drive_jsonl_path"])
    client = LlamaServerClient(cfg["llama_server"]["url"])

    tasks: list[dict[str, Any]] = []
    for _, row in all_drugs.iterrows():
        pert = drug_perturbation_text(
            drug_name=str(row["drug_name"]),
            smiles=str(row["smiles"]),
            concentration_um=float(row["dose_um"]),
            canonicalize=False,  # Already RDKit-canonicalized in prepare_tahoe_a549.py
        )
        prompt = build_prompt(pert, genes, ctrl_expr, baseline)
        for seed in seeds:
            tasks.append(
                {
                    "drug_id": str(row["drug_id"]),
                    "drug_name": str(row["drug_name"]),
                    "smiles": str(row["smiles"]),
                    "dose_um": float(row["dose_um"]),
                    "track": str(row["track"]),
                    "seed": seed,
                    "prompt": prompt,
                }
            )

    pending = [
        t for t in tasks if not cache.has(t["drug_id"], float(t["dose_um"]), int(t["seed"]))
    ]
    hits_initial = len(tasks) - len(pending)
    print(
        f"Batch M2: total={len(tasks)} tasks ({len(track_a)}x{len(seeds)} Track A, "
        f"{len(track_b)}x{len(seeds)} Track B) | cached={hits_initial} | pending={len(pending)}"
    )

    if pending and not client.health():
        print(
            f"ERROR: llama-server at {client.base_url} is not healthy!",
            file=sys.stderr,
        )
        return 1

    t0 = time.perf_counter()
    completed_live = 0
    consecutive_errors = 0
    errors: list[str] = []

    def _report_progress(rec: dict[str, Any]) -> None:
        done_cnt = completed_live
        if done_cnt == 1 or done_cnt % 5 == 0 or done_cnt == len(pending):
            elapsed = time.perf_counter() - t0
            rate = done_cnt / elapsed if elapsed > 0 else 0.0
            eta = (len(pending) - done_cnt) / rate if rate > 0 else 0.0
            print(
                f"Progress: {done_cnt}/{len(pending)} live "
                f"({hits_initial + done_cnt}/{len(tasks)} total) | "
                f"elapsed={elapsed:.1f}s | ETA={eta:.1f}s | last={rec['drug_name']} s={rec['seed']}"
            )

    if pending:
        if args.concurrency <= 1:
            for t in pending:
                try:
                    rec, hit = _run_one_with_retry(client, cache, t, sampling)
                    consecutive_errors = 0
                    if not hit:
                        completed_live += 1
                    _report_progress(rec)
                except Exception as exc:
                    consecutive_errors += 1
                    err_msg = f"{t['drug_id']} seed={t['seed']}: {exc}"
                    errors.append(err_msg)
                    print(f"ERROR: {err_msg}", file=sys.stderr)
                    if consecutive_errors >= 3:
                        print("Aborting: 3 consecutive errors encountered.", file=sys.stderr)
                        break
        else:
            with ThreadPoolExecutor(max_workers=args.concurrency) as pool:
                futs = {
                    pool.submit(_run_one_with_retry, client, cache, t, sampling): t
                    for t in pending
                }
                for fut in as_completed(futs):
                    t = futs[fut]
                    try:
                        rec, hit = fut.result()
                        consecutive_errors = 0
                        if not hit:
                            completed_live += 1
                        _report_progress(rec)
                    except Exception as exc:
                        consecutive_errors += 1
                        err_msg = f"{t['drug_id']} seed={t['seed']}: {exc}"
                        errors.append(err_msg)
                        print(f"ERROR: {err_msg}", file=sys.stderr)
                        if consecutive_errors >= 3:
                            print("Aborting: 3 consecutive errors encountered.", file=sys.stderr)
                            pool.shutdown(wait=False, cancel_futures=True)
                            break

    if errors:
        print(f"Batch finished with {len(errors)} errors:", file=sys.stderr)
        for e in errors:
            print(f"  - {e}", file=sys.stderr)
        return 1

    # Export clean Track A + Track B snapshot to repo data/cached_predictions/ for CPU reproducibility
    ab_records = []
    for t in tasks:
        rec = cache.get(t["drug_id"], float(t["dose_um"]), int(t["seed"]))
        if rec is None:
            print(f"Missing record after run: {t['drug_id']} seed={t['seed']}", file=sys.stderr)
            return 1
        ab_records.append(rec)

    repo_cache_path = data_dir / "inference_cache_ab.jsonl"
    with open(repo_cache_path, "w", encoding="utf-8") as f:
        for rec in ab_records:
            f.write(json.dumps(rec, ensure_ascii=False) + "\n")

    print(
        f"Batch M2 complete! {len(ab_records)} Track A+B records verified and exported to {repo_cache_path}"
    )
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
