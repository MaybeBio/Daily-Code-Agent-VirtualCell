"""
VirtualCellAtHome — Stratified Fast-Screen Recall Evaluation Harness (A549)
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)

Purpose:
  Measure what the 2-step Fast Logit Screen misses compared to full 8,192-token
  CellGemma runs and a simple panel mean-shift baseline, stratified across
  TOP / MIDDLE / BOTTOM fast-screen strata (avoiding top-only selection bias).

Usage:
  # CPU-only verification against live published A549 5 uM receipts (0 GPU usage):
  python tools/eval_fast_screen_recall.py --dry-run-live

  # Full evaluation against a local fast-screen JSONL/JSON file + live full runs:
  python tools/eval_fast_screen_recall.py --fast-screen-json path/to/a549_fast_screen.json
"""
import argparse
import base64
import gzip
import json
import math
import statistics
import struct
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
HEADERS = {"User-Agent": "VirtualCellAtHome-RecallEval/1.0"}


def fetch_json(url: str):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def unpack_stage1(b64_str: str, genes: list[str]) -> tuple[list[str], list[str]]:
    raw = gzip.decompress(base64.b64decode(b64_str))
    vals = struct.unpack(f"<{len(raw)//2}h", raw)
    up = [genes[v - 1] for v in vals if v > 0 and (v - 1) < len(genes)]
    dn = [genes[(-v) - 1] for v in vals if v < 0 and ((-v) - 1) < len(genes)]
    return up, dn


def dedup_first_k(seq: list[str], k: int) -> list[str]:
    seen = set()
    out = []
    for g in seq[:k]:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def build_mean_shift_baseline(runs: list[dict], k: int = 20) -> set[str]:
    """Simple panel mean-shift baseline: top-k most frequent +UP and -DOWN genes across the cohort."""
    up_c = Counter(g for r in runs for g in dedup_first_k(r["up"], k))
    dn_c = Counter(g for r in runs for g in dedup_first_k(r["dn"], k))
    top_up = {f"+{g}" for g, _ in up_c.most_common(k)}
    top_dn = {f"-{g}" for g, _ in dn_c.most_common(k)}
    return top_up | top_dn


def stratify_runs(scored_runs: list[tuple[float, dict]]) -> dict[str, list[dict]]:
    """Split scored panel into top / middle / bottom thirds."""
    ordered = [r for _, r in sorted(scored_runs, key=lambda x: -x[0])]
    n = len(ordered)
    t1 = max(1, n // 3)
    t2 = max(t1 + 1, (2 * n) // 3)
    return {
        "top_third": ordered[:t1],
        "middle_third": ordered[t1:t2],
        "bottom_third": ordered[t2:],
    }


def evaluate_panel(runs: list[dict], fast_scores: dict[str, float], k: int = 20) -> dict:
    baseline = build_mean_shift_baseline(runs, k=k)
    # Full-run "distinctive signal strength" = how many of a run's top-K signed genes differ from the panel mean-shift baseline
    scored_pairs = []
    for r in runs:
        signed_k = {f"+{g}" for g in dedup_first_k(r["up"], k)} | {f"-{g}" for g in dedup_first_k(r["dn"], k)}
        non_baseline = len(signed_k - baseline)
        r["full_distinctive_genes"] = non_baseline
        r["baseline_overlap"] = len(signed_k & baseline)
        score = fast_scores.get(r["drug"].lower(), float(r["n_up"] + r["n_down"]))
        r["screen_score"] = score
        scored_pairs.append((score, r))

    strata = stratify_runs(scored_pairs)
    strong_threshold = statistics.median([r["full_distinctive_genes"] for r in runs]) if runs else 0

    report_strata = {}
    for name, group in strata.items():
        if not group:
            continue
        strong_hits = sum(1 for r in group if r["full_distinctive_genes"] > strong_threshold)
        report_strata[name] = {
            "n_drugs": len(group),
            "strong_full_hits": strong_hits,
            "strong_hit_rate": round(strong_hits / len(group), 3),
            "median_distinctive_genes": float(statistics.median([r["full_distinctive_genes"] for r in group])),
            "median_baseline_overlap": float(statistics.median([r["baseline_overlap"] for r in group])),
        }

    return {
        "n_runs": len(runs),
        "k_per_direction": k,
        "strong_threshold_distinctive_genes": strong_threshold,
        "strata": report_strata,
    }


def main():
    parser = argparse.ArgumentParser(description="Stratified Fast-Screen Recall Evaluation Harness (A549)")
    parser.add_argument("--dry-run-live", action="store_true", help="CPU-only check on live published A549 5 uM receipts")
    parser.add_argument("--fast-screen-json", type=str, default="", help="Optional JSON file mapping drug_name -> fast-screen score")
    parser.add_argument("--k", type=int, default=20, help="Top-K genes per direction")
    args = parser.parse_args()

    tahoe_genes = json.loads(
        Path(__file__).resolve().parent.parent / "worker/public/assets/data/tahoe_genes.json".read_text(encoding="utf-8")
    )
    atlas = fetch_json(f"{API_BASE}/api/atlas?limit=500")
    tasks = [
        t for t in (atlas.get("tasks") or [])
        if str(t.get("cell_context", "")).upper() == "A549"
        and str(t.get("perturbation_type", "")).lower() == "drug"
    ]

    with ThreadPoolExecutor(max_workers=12) as ex:
        details = [d for d in ex.map(lambda t: fetch_json(f"{API_BASE}/api/atlas/{urllib.request.quote(t['id'])}"), tasks) if d]

    runs = []
    for d in details:
        b64 = d.get("consensus_stage1_b64") or d.get("stage1_b64")
        if not b64:
            continue
        up, dn = unpack_stage1(b64, tahoe_genes)
        if len(up) < 10 or len(dn) < 10:
            continue
        label = d.get("label") or d["id"]
        if "5 uM" not in label and "5 µM" not in label:
            continue
        drug = label.split("(")[0].strip()
        runs.append({"id": d["id"], "drug": drug, "label": label, "up": up, "dn": dn, "n_up": len(up), "n_down": len(dn)})

    fast_scores = {}
    if args.fast_screen_json:
        raw_fs = json.loads(Path(args.fast_screen_json).read_text(encoding="utf-8"))
        fast_scores = {str(k).lower(): float(v) for k, v in raw_fs.items()}

    report = evaluate_panel(runs, fast_scores, k=args.k)
    report["mode"] = "cpu_dry_run_proxy_length" if (args.dry_run_live or not fast_scores) else "fast_screen_scores"
    print(json.dumps(report, indent=2))


if __name__ == "__main__":
    main()
