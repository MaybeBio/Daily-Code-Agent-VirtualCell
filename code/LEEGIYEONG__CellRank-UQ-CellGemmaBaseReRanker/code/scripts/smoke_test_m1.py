"""Milestone 1: 5-drug A549 smoke test and Verification Gate M1 runner."""

from __future__ import annotations

import argparse
import sys
import time
from pathlib import Path

SRC_DIR = Path(__file__).resolve().parents[1] / "src"
if str(SRC_DIR) not in sys.path:
    sys.path.insert(0, str(SRC_DIR))

import numpy as np
import yaml

from cellrank_uq.decoder import (
    analyze_parsed_tokens,
    load_decoder,
    reconstruct_expression,
)
from cellrank_uq.llama_client import InferenceCache, LlamaServerClient
from cellrank_uq.paths import DEFAULT_CONFIG_PATH
from cellrank_uq.prompt_builder import (
    build_prompt,
    drug_perturbation_text,
    load_control_cell,
    load_controls_sample,
)


def main() -> int:
    parser = argparse.ArgumentParser(description="Run CellRank-UQ Milestone 1 smoke test.")
    parser.add_argument(
        "--config",
        default=str(DEFAULT_CONFIG_PATH),
        help="Path to experiment YAML config.",
    )
    args = parser.parse_args()

    t_start = time.perf_counter()
    with open(args.config, encoding="utf-8") as f:
        cfg = yaml.safe_load(f)

    base_repo = cfg["model"]["hf_base_repo"]
    dataset = cfg["model"]["decoder_dataset"]
    cell_idx = int(cfg["model"]["control_cell_idx"])

    decoder, mean_deltas = load_decoder(dataset, repo_id=base_repo)
    controls_data = load_controls_sample(repo_id=base_repo)
    genes, ctrl_expr, baseline = load_control_cell(
        dataset, cell_idx=cell_idx, mean_deltas=mean_deltas, controls_data=controls_data
    )
    gene_to_idx = {g: i for i, g in enumerate(genes)}

    t_cache_start = time.perf_counter()
    cache = InferenceCache(cfg["cache"]["drive_jsonl_path"])
    client = LlamaServerClient(cfg["llama_server"]["url"])

    sampling = cfg["sampling"]
    drugs = cfg["smoke_test_drugs"]
    seeds = [int(s) for s in sampling["seeds"]]

    total_calls = len(drugs) * len(seeds)
    cache_hits = 0
    cache_lookup_s = 0.0
    failures: list[str] = []

    print(
        f"Running M1 Smoke Test: {len(drugs)} drugs x {len(seeds)} seeds = {total_calls} calls"
    )
    print(f"Cache file: {cache.path} (pre-loaded {len(cache)} entries)")
    print("-" * 105)
    print(
        f"{'Drug':<14} {'Seed':>4} {'Src':>6} {'HTTP':>4} {'Toks':>5} "
        f"{'Signed':>6} {'Valid%':>7} {'Finite':>6} {'MinLFC':>9} {'MaxLFC':>9}"
    )
    print("-" * 105)

    all_signed = 0
    all_valid = 0

    for drug in drugs:
        pert_text = drug_perturbation_text(
            drug_name=drug["drug_name"],
            smiles=drug["smiles"],
            concentration_um=float(drug["dose_um"]),
            canonicalize=True,
        )
        prompt = build_prompt(pert_text, genes, ctrl_expr, baseline)

        for seed in seeds:
            if not cache.has(drug["drug_id"], float(drug["dose_um"]), seed):
                if not client.health():
                    print("ERROR: llama-server is not healthy on cache miss!", file=sys.stderr)
                    return 1

            t_call0 = time.perf_counter()
            rec, hit = client.run_or_load(
                cache=cache,
                drug_id=drug["drug_id"],
                drug_name=drug["drug_name"],
                smiles=drug["smiles"],
                dose_um=float(drug["dose_um"]),
                seed=seed,
                prompt=prompt,
                track="smoke_test",
                n_predict=int(sampling["n_predict"]),
                temperature=float(sampling["temperature"]),
                top_k=int(sampling["top_k"]),
                top_p=float(sampling["top_p"]),
                min_p=float(sampling["min_p"]),
                samplers=list(sampling["samplers"]),
            )
            if hit:
                cache_hits += 1
                cache_lookup_s += time.perf_counter() - t_call0

            stats = analyze_parsed_tokens(rec["response_text"], gene_to_idx)
            pred_expr, pred_lfc = reconstruct_expression(
                response_text=rec["response_text"],
                gene_names=genes,
                ctrl_expr=ctrl_expr,
                baseline=baseline,
                decoder=decoder,
            )

            is_finite = bool(
                np.all(np.isfinite(pred_expr))
                and np.all(np.isfinite(pred_lfc))
                and np.all(pred_expr >= 0.0)
            )
            all_signed += stats["signed_tokens"]
            all_valid += stats["valid_count"]

            src_label = "CACHE" if hit else "LIVE"
            http_status = rec.get("http_status", 200)
            print(
                f"{drug['drug_name']:<14} {seed:>4} {src_label:>6} {http_status:>4} "
                f"{rec['tokens_predicted']:>5} {stats['signed_tokens']:>6} "
                f"{stats['valid_ratio']*100:>6.1f}% {str(is_finite):>6} "
                f"{float(pred_lfc.min()):>9.3f} {float(pred_lfc.max()):>9.3f}"
            )

            if http_status != 200:
                failures.append(f"{drug['drug_name']} seed={seed}: HTTP {http_status}")
            if stats["has_garbled"]:
                failures.append(f"{drug['drug_name']} seed={seed}: garbled/NaN tokens")
            if stats["signed_tokens"] == 0 or stats["valid_ratio"] < 0.90:
                failures.append(
                    f"{drug['drug_name']} seed={seed}: valid HGNC ratio {stats['valid_ratio']:.3f} < 0.90"
                )
            if not is_finite:
                failures.append(f"{drug['drug_name']} seed={seed}: non-finite decoder output")

    elapsed = time.perf_counter() - t_start
    cache_total_s = time.perf_counter() - t_cache_start
    overall_valid_ratio = (all_valid / all_signed) if all_signed > 0 else 0.0
    print("-" * 105)
    print(
        f"Summary: {total_calls} calls ({cache_hits} cache hits, lookup={cache_lookup_s:.4f}s, "
        f"post-load={cache_total_s:.3f}s), overall valid HGNC = {overall_valid_ratio*100:.2f}% "
        f"({all_valid}/{all_signed}), total elapsed = {elapsed:.3f}s"
    )

    if failures:
        print("GATE M1 FAILED:", file=sys.stderr)
        for msg in failures:
            print(f"  - {msg}", file=sys.stderr)
        return 1

    print("VERIFICATION GATE M1 PASSED!")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
