"""Run Dual-Modality Pathway GO ORA (FDR < 0.05) in parallel (4 workers) for MechCell-9B v5 models.

Evaluates the 3 new v5 models (SFT, s40, s60) across the 4 paper-aligned GO ORA suites:
  - val_hct116_120 (n=120)
  - test_hct116_160 (n=160)
  - ood_rpe1_120 (v3-aligned n=120)
  - drug_unseen_150 (v3-aligned n=150)
"""

from __future__ import annotations

import concurrent.futures
import json
import subprocess
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "evaluation"))

from analyze_full_census_v5 import load_jsonl, parse_pred_json

CENSUS_DIR = ROOT / "data/benchmark"
FULL_V5 = ROOT / "evaluation/results/full_census_v5"
GO_IN = FULL_V5 / "go_inputs"
GO_OUT = FULL_V5 / "go_results"


def build_go_jsonl(
    out_path: Path,
    pred_path: Path,
    gt_map: dict[tuple[str, str], dict[str, Any]],
    allowed_keys: set[tuple[str, str]] | None = None,
) -> int:
    out_path.parent.mkdir(parents=True, exist_ok=True)
    n = 0
    with out_path.open("w", encoding="utf-8") as fout:
        for pr in load_jsonl(pred_path):
            key = (pr["cell_line"], pr.get("gene_target", pr.get("drug_name", "")))
            if key not in gt_map:
                continue
            if allowed_keys is not None and key not in allowed_keys:
                continue
            gt_row = gt_map[key]
            gt_obj = json.loads(gt_row["ground_truth_json"])
            _, up, dn, _ = parse_pred_json(pr.get("raw_content", ""))
            rec = {
                "cell_line": key[0],
                "gene_target": key[1],
                "gene_split": gt_row.get("gene_split", "all"),
                "pred_json": {"upregulated": up, "downregulated": dn},
                "gt_json": {"upregulated": gt_obj["upregulated"], "downregulated": gt_obj["downregulated"]},
            }
            fout.write(json.dumps(rec, ensure_ascii=False) + "\n")
            n += 1
    return n


def run_suite(args_tuple: tuple[str, str, str | None]) -> str:
    suite_tag, census_suite, key_filter = args_tuple
    gt_rows = load_jsonl(CENSUS_DIR / f"{census_suite}.jsonl")
    gt_map = {(r["cell_line"], r.get("gene_target", r.get("drug_name", ""))): r for r in gt_rows}

    allowed_keys: set[tuple[str, str]] | None = None
    if key_filter == "v3_subset":
        allowed_keys = {k for k, r in gt_map.items() if r.get("in_v3_subset")}

    candidates = [
        ("MechCell-9B-v5-SFT", FULL_V5 / f"llms/mechcell_9b_v5_sft/{census_suite}/predictions.jsonl"),
        ("MechCell-9B-v5-s40", FULL_V5 / f"llms/mechcell_9b_v5_s40/{census_suite}/predictions.jsonl"),
        ("MechCell-9B-v5-s60", FULL_V5 / f"llms/mechcell_9b_v5_s60/{census_suite}/predictions.jsonl"),
    ]
    model_args: list[str] = []
    for name, p in candidates:
        if not p.exists():
            continue
        out_in = GO_IN / f"{suite_tag}_{name}.jsonl"
        n = build_go_jsonl(out_in, p, gt_map, allowed_keys=allowed_keys)
        if n > 0:
            model_args.extend(["--model_file", f"{name}={out_in}"])
            print(f"[{suite_tag}] prepared {name}: n={n}", flush=True)

    out_dir = GO_OUT / suite_tag
    cmd = [
        sys.executable,
        str(ROOT / "evaluation/go_enrichment_eval.py"),
        *model_args,
        "--output_dir",
        str(out_dir),
    ]
    print(f"[{suite_tag}] Launching GO ORA -> {out_dir}", flush=True)
    subprocess.run(cmd, check=True)
    return f"{suite_tag}: DONE"


def main() -> None:
    jobs = [
        ("val_hct116_120", "val_hct116_120", None),
        ("test_hct116_160", "test_hct116_160", None),
        ("ood_rpe1_120", "ood_rpe1_full_903", "v3_subset"),
        ("drug_unseen_150", "drug_unseen_full_400", "v3_subset"),
    ]
    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:
        for res in ex.map(run_suite, jobs):
            print(res, flush=True)


if __name__ == "__main__":
    main()
