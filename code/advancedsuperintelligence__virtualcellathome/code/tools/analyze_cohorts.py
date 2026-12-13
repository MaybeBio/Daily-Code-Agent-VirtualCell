"""
VirtualCellAtHome — Deterministic CPU Cohort Analyzer ("What We Learned")
Public Identity: @advancedsuperintelligence
License: 0BSD (code) / CC0-1.0 (data)

Fetches all live published A549 receipts from the VirtualCellAtHome API,
unpacks their lossless Stage-1 int16 gene rankings on CPU (< 4s), and computes:
  1. Panel-wide background gene frequencies (e.g., -FTH1 in >=50% of runs)
  2. Pairwise signed-gene overlap distributions (median, p90, p99, max) across
     multiple ranking depths (K = 10, 20, 40 genes per direction, deduplicated
     within the first K positions), both raw and background-filtered (>=50%).
  3. 199-panel Strona et al. (2014) Curveball degree-preserving null baseline
     (separately for +UP and -DOWN incidence matrices, seed=42) with plus-one
     empirical exceedance count and explicit methodological caveat.
  4. Output-length / 8,192-token cap confounder metadata per run + compact
     top-40 signed tails so visitors can challenge findings live in-browser
     (e.g., excluding 8,192-cap truncated runs) or download a self-contained
     "Recompute Locally" evidence packet.
"""
import base64
import gzip
import json
import random
import re
import statistics
import struct
import time
import urllib.request
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
from datetime import datetime, timezone
from itertools import combinations
from pathlib import Path

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
HEADERS = {"User-Agent": "VirtualCellAtHome-CohortAnalyzer/1.1"}
CUTOFFS = (10, 20, 40)
BG_THRESHOLD = 0.50
CAP_THRESHOLD_GENES = 2040  # ~8,192-token generation cap (2,048 signed pairs)


def fetch_json(url: str):
    req = urllib.request.Request(url, headers=HEADERS)
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def unpack_stage1_int16_gz(b64_str: str, genes: list[str]) -> tuple[list[str], list[str]]:
    raw_bytes = base64.b64decode(b64_str)
    if len(raw_bytes) >= 2 and raw_bytes[0] == 0x1F and raw_bytes[1] == 0x8B:
        raw = gzip.decompress(raw_bytes)
        vals = struct.unpack(f"<{len(raw)//2}h", raw)
        up = [genes[v - 1] for v in vals if v > 0 and (v - 1) < len(genes)]
        dn = [genes[(-v) - 1] for v in vals if v < 0 and ((-v) - 1) < len(genes)]
        return up, dn
    return [], []


def dedup_first_k(seq: list[str], k: int) -> list[str]:
    """Keep unique gene symbols within the first k emitted positions (order-preserving)."""
    seen = set()
    out = []
    for g in seq[:k]:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def extract_dose_um(pert: dict, label: str) -> str:
    doses = pert.get("doses")
    if isinstance(doses, list) and doses:
        return str(doses[0]).strip()
    if pert.get("dose"):
        return str(pert["dose"]).strip()
    m = re.search(r"(\d+(?:\.\d+)?)\s*(?:uM|µM)", label, re.I)
    return f"{m.group(1)} uM" if m else "unknown"


def curveball_step(adj: list[set[str]], rng: random.Random, n_trades: int) -> None:
    """Strona et al. (2014) Curveball bipartite degree-preserving randomization."""
    n = len(adj)
    if n < 2:
        return
    for _ in range(n_trades):
        i = rng.randrange(n)
        j = rng.randrange(n - 1)
        if j >= i:
            j += 1
        a, b = adj[i], adj[j]
        only_a = list(a - b)
        only_b = list(b - a)
        if not only_a or not only_b:
            continue
        la = len(only_a)
        pool = only_a + only_b
        rng.shuffle(pool)
        shared = a & b
        adj[i] = shared | set(pool[:la])
        adj[j] = shared | set(pool[la:])


def run_curveball_null_k20(
    records: list[dict],
    obs_raw_max: int,
    obs_flt_max: int,
    n_panels: int = 199,
    seed: int = 42,
) -> dict:
    t0 = time.perf_counter()
    n = len(records)
    rng = random.Random(seed)
    k = 20

    up_sets = [set(dedup_first_k(r["up"], k)) for r in records]
    dn_sets = [set(dedup_first_k(r["dn"], k)) for r in records]

    # Degree-preserving Curveball preserves column (gene) frequencies, so the >=50% bg mask is invariant.
    up_counts = Counter(g for s in up_sets for g in s)
    dn_counts = Counter(g for s in dn_sets for g in s)
    up_bg = {g for g, c in up_counts.items() if (c / max(1, n)) >= BG_THRESHOLD}
    dn_bg = {g for g, c in dn_counts.items() if (c / max(1, n)) >= BG_THRESHOLD}

    n_trades_burnin = max(5 * n, 320)
    n_trades_step = max(2 * n, 128)

    up_cur = [set(s) for s in up_sets]
    dn_cur = [set(s) for s in dn_sets]
    curveball_step(up_cur, rng, n_trades_burnin)
    curveball_step(dn_cur, rng, n_trades_burnin)

    raw_maxes = []
    flt_maxes = []
    for _ in range(n_panels):
        curveball_step(up_cur, rng, n_trades_step)
        curveball_step(dn_cur, rng, n_trades_step)
        up_flt = [s - up_bg for s in up_cur]
        dn_flt = [s - dn_bg for s in dn_cur]

        r_max = 0
        f_max = 0
        for i in range(n):
            ui, di = up_cur[i], dn_cur[i]
            ufi, dfi = up_flt[i], dn_flt[i]
            for j in range(i + 1, n):
                ov_r = len(ui & up_cur[j]) + len(di & dn_cur[j])
                if ov_r > r_max:
                    r_max = ov_r
                ov_f = len(ufi & up_flt[j]) + len(dfi & dn_flt[j])
                if ov_f > f_max:
                    f_max = ov_f
        raw_maxes.append(r_max)
        flt_maxes.append(f_max)

    raw_exceed = sum(1 for m in raw_maxes if m >= obs_raw_max)
    flt_exceed = sum(1 for m in flt_maxes if m >= obs_flt_max)
    elapsed_ms = round((time.perf_counter() - t0) * 1000.0, 1)

    return {
        "method": "Strona et al. (2014) Curveball degree-preserving null (separate +UP / -DOWN matrices)",
        "k_per_direction": k,
        "n_panels": n_panels,
        "seed": seed,
        "elapsed_ms": elapsed_ms,
        "raw": {
            "observed_max": obs_raw_max,
            "null_median_max": float(statistics.median(raw_maxes)) if raw_maxes else 0.0,
            "null_largest_max": max(raw_maxes) if raw_maxes else 0,
            "exceedances": raw_exceed,
            "plus_one_p": round((raw_exceed + 1) / (n_panels + 1), 4),
        },
        "filtered_50pct": {
            "observed_max": obs_flt_max,
            "null_median_max": float(statistics.median(flt_maxes)) if flt_maxes else 0.0,
            "null_largest_max": max(flt_maxes) if flt_maxes else 0,
            "exceedances": flt_exceed,
            "plus_one_p": round((flt_exceed + 1) / (n_panels + 1), 4),
        },
        "caveat": (
            "Curveball holds row and column degrees fixed but breaks correlated gene modules; "
            "it tests whether the max pair exceeds marginal-degree chance, NOT biological significance "
            "or replicate stability."
        ),
    }


def analyze_cohort(cohort_id: str, title: str, description: str, records: list[dict]) -> dict:
    n = len(records)
    n_pairs = n * (n - 1) // 2

    # Background frequency at each K using dedup_first_k (matching assessment spec)
    bg_by_k = {}
    bg_table_k20 = []
    bg_lookup_k20 = {}

    for k in CUTOFFS:
        counts = Counter()
        for r in records:
            for g in dedup_first_k(r["up"], k):
                counts[f"+{g}"] += 1
            for g in dedup_first_k(r["dn"], k):
                counts[f"-{g}"] += 1
        bg_set = {sg for sg, c in counts.items() if (c / max(1, n)) >= BG_THRESHOLD}
        bg_by_k[k] = bg_set

        if k == 20:
            for sg, c in counts.most_common(40):
                pct = round(100.0 * c / max(1, n), 1)
                if pct >= 25.0:
                    bg_table_k20.append({
                        "signed_gene": sg,
                        "gene": sg[1:],
                        "direction": "up" if sg.startswith("+") else "down",
                        "count": c,
                        "total": n,
                        "pct": pct,
                        "is_high_bg": (c / max(1, n)) >= BG_THRESHOLD,
                    })
                    bg_lookup_k20[sg] = {"count": c, "total": n, "pct": pct}

    cutoffs_out = {}
    for k in CUTOFFS:
        bg_set = bg_by_k[k]
        for filtered in (False, True):
            key = f"k{k}_{'filtered' if filtered else 'raw'}"
            sets = []
            for r in records:
                s = {f"+{g}" for g in dedup_first_k(r["up"], k)} | {f"-{g}" for g in dedup_first_k(r["dn"], k)}
                if filtered:
                    s -= bg_set
                sets.append(s)

            overlaps = []
            pair_rows = []
            for i, j in combinations(range(n), 2):
                shared = sets[i] & sets[j]
                cnt = len(shared)
                overlaps.append(cnt)
                pair_rows.append((cnt, i, j, shared))

            if overlaps:
                overlaps_sorted = sorted(overlaps)
                med = float(statistics.median(overlaps_sorted))
                mean_val = round(float(statistics.mean(overlaps_sorted)), 2)
                p90 = overlaps_sorted[int(0.90 * (len(overlaps_sorted) - 1))]
                p99 = overlaps_sorted[int(0.99 * (len(overlaps_sorted) - 1))]
                max_val = overlaps_sorted[-1]
            else:
                med = mean_val = p90 = p99 = max_val = 0

            pair_rows.sort(key=lambda x: (-x[0], records[x[1]]["label"], records[x[2]]["label"]))
            top_pairs = []
            for cnt, i, j, shared in pair_rows[:15]:
                ra, rb = records[i], records[j]

                def avg_rank(sg: str) -> float:
                    g = sg[1:]
                    lst_a = ra["up"] if sg.startswith("+") else ra["dn"]
                    lst_b = rb["up"] if sg.startswith("+") else rb["dn"]
                    ia = lst_a.index(g) + 1 if g in lst_a else k + 1
                    ib = lst_b.index(g) + 1 if g in lst_b else k + 1
                    return 0.5 * (ia + ib)

                shared_up = sorted([sg[1:] for sg in shared if sg.startswith("+")], key=lambda g: avg_rank(f"+{g}"))
                shared_dn = sorted([sg[1:] for sg in shared if sg.startswith("-")], key=lambda g: avg_rank(f"-{g}"))
                top_pairs.append({
                    "task_a": ra["id"],
                    "label_a": ra["label"],
                    "drug_a": ra["drug"],
                    "total_tokens_a": ra["total_tokens"],
                    "hit_8192_cap_a": ra["hit_8192_cap"],
                    "task_b": rb["id"],
                    "label_b": rb["label"],
                    "drug_b": rb["drug"],
                    "total_tokens_b": rb["total_tokens"],
                    "hit_8192_cap_b": rb["hit_8192_cap"],
                    "shared_count": cnt,
                    "possible_max": 2 * k,
                    "ratio_vs_median": round(cnt / max(med, 0.5), 2),
                    "shared_up": shared_up,
                    "shared_down": shared_dn,
                })

            cutoffs_out[key] = {
                "k_per_direction": k,
                "filtered_bg_50pct": filtered,
                "bg_genes_removed": len(bg_set) if filtered else 0,
                "median": med,
                "mean": mean_val,
                "p90": p90,
                "p99": p99,
                "max": max_val,
                "top_pairs": top_pairs,
            }

    curveball_k20 = run_curveball_null_k20(
        records,
        obs_raw_max=cutoffs_out["k20_raw"]["max"],
        obs_flt_max=cutoffs_out["k20_filtered"]["max"],
        n_panels=199,
        seed=42,
    )

    token_lengths = [r["total_tokens"] for r in records]
    n_capped = sum(1 for r in records if r["hit_8192_cap"])

    runs_compact = [
        {
            "id": r["id"],
            "label": r["label"],
            "drug": r["drug"],
            "dose": r["dose"],
            "n_up": len(r["up"]),
            "n_down": len(r["dn"]),
            "total_tokens": r["total_tokens"],
            "hit_8192_cap": r["hit_8192_cap"],
            "top40_up": dedup_first_k(r["up"], 40),
            "top40_dn": dedup_first_k(r["dn"], 40),
        }
        for r in sorted(records, key=lambda x: x["drug"].lower())
    ]

    return {
        "cohort_id": cohort_id,
        "title": title,
        "description": description,
        "n_runs": n,
        "n_pairs": n_pairs,
        "n_capped_runs": n_capped,
        "median_total_tokens": int(statistics.median(token_lengths)) if token_lengths else 0,
        "max_total_tokens": max(token_lengths) if token_lengths else 0,
        "receipt_ids": [r["id"] for r in records],
        "curveball_k20": curveball_k20,
        "background_k20": bg_table_k20,
        "background_lookup_k20": bg_lookup_k20,
        "cutoffs": cutoffs_out,
        "runs": runs_compact,
    }


def main():
    tahoe_genes = json.loads(
        Path(__file__).resolve().parent.parent / "worker/public/assets/data/tahoe_genes.json".read_text(encoding="utf-8")
    )
    print(f"Fetching live published tasks from {API_BASE}/api/atlas ...")
    atlas = fetch_json(f"{API_BASE}/api/atlas?limit=500")
    tasks = atlas.get("tasks") or atlas.get("results") or []
    print(f"Fetched {len(tasks)} published tasks. Fetching A549 single-drug receipts in parallel...")

    a549_candidates = [
        t for t in tasks
        if str(t.get("cell_context", "")).upper() == "A549"
        and str(t.get("perturbation_type", "")).lower() == "drug"
    ]

    def fetch_detail(t_summary: dict):
        try:
            return fetch_json(f"{API_BASE}/api/atlas/{urllib.request.quote(t_summary['id'])}")
        except Exception:
            return None

    with ThreadPoolExecutor(max_workers=12) as ex:
        details = [d for d in ex.map(fetch_detail, a549_candidates) if d]

    a549_all = []
    a549_5um = []
    for t in details:
        b64 = t.get("consensus_stage1_b64") or t.get("stage1_b64")
        if not b64:
            continue
        up, dn = unpack_stage1_int16_gz(b64, tahoe_genes)
        if len(up) < 10 or len(dn) < 10:
            continue
        pert = t.get("perturbation") or {}
        if isinstance(pert, str):
            try:
                pert = json.loads(pert)
            except Exception:
                pert = {}
        label = t.get("label") or pert.get("label") or t["id"]
        drugs = pert.get("drugs") or ([pert["drug"]] if pert.get("drug") else [])
        drug = drugs[0] if drugs else label.split("(")[0].strip()
        dose = extract_dose_um(pert, label)
        # Stage-1 stores ~1 signed int16 per emitted gene token pair (2 tokens per signed entry)
        total_tokens = 2 * (len(up) + len(dn))
        hit_cap = (len(up) >= CAP_THRESHOLD_GENES) or (len(dn) >= CAP_THRESHOLD_GENES) or (total_tokens >= 8160)
        rec = {
            "id": t["id"],
            "label": label,
            "drug": drug,
            "dose": dose,
            "up": up,
            "dn": dn,
            "total_tokens": total_tokens,
            "hit_8192_cap": hit_cap,
        }
        a549_all.append(rec)
        if dose.lower().replace(" ", "") in ("5um", "5.0um", "5µm"):
            a549_5um.append(rec)

    print(f"Parsed {len(a549_all)} A549 single-drug runs ({len(a549_5um)} at 5 uM).")

    cohorts = []
    if len(a549_5um) >= 5:
        cohorts.append(
            analyze_cohort(
                "a549-5um",
                f"A549 Lung Cancer · 5 uM Single-Drug Panel ({len(a549_5um)} Runs)",
                "Comparable single-drug runs in A549 at uniform 5 uM concentration using the same cached Tahoe control baseline.",
                a549_5um,
            )
        )
    if len(a549_all) >= 5:
        cohorts.append(
            analyze_cohort(
                "a549-all",
                f"A549 Lung Cancer · All Single-Drug Doses ({len(a549_all)} Runs)",
                "All published A549 single-drug runs across concentrations (0.5 uM, 1 uM, 2 uM, 5 uM, etc.) on the cached Tahoe control baseline.",
                a549_all,
            )
        )

    out = {
        "schema": "vcah-cohort-findings-v1",
        "generated_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source_api": f"{API_BASE}/api/atlas",
        "method": (
            "Deterministic signed-gene top-K overlap (dedup_first_k at K=10, 20, 40 per direction), "
            ">=50% panel-background sensitivity filtering, 199-panel Strona Curveball degree-preserving null (seed=42), "
            "and 8,192-token output-cap confounder tracking"
        ),
        "reproduce_command": "python tools/verify_a549_curveball.py",
        "cohorts": cohorts,
    }
    out_path = Path(__file__).resolve().parent.parent / "worker/public/assets/data/cohort_findings.json"
    out_path.write_text(json.dumps(out, indent=2), encoding="utf-8")
    print(f"Wrote {out_path} ({out_path.stat().st_size:,} bytes)")

    for c in cohorts:
        k20_raw = c["cutoffs"]["k20_raw"]
        k20_flt = c["cutoffs"]["k20_filtered"]
        k10_flt = c["cutoffs"]["k10_filtered"]
        k40_flt = c["cutoffs"]["k40_filtered"]
        cb = c["curveball_k20"]
        print(f"\n=== {c['title']} ({c['n_pairs']} pairs, {c['n_capped_runs']} hit 8192-cap, med {c['median_total_tokens']} tok) ===")
        if c["background_k20"]:
            top_bg = c["background_k20"][0]
            print(f"  Top BG (K=20):          {top_bg['signed_gene']} in {top_bg['count']}/{top_bg['total']} ({top_bg['pct']}%)")
        if k20_raw["top_pairs"]:
            p = k20_raw["top_pairs"][0]
            print(f"  K=20 RAW top pair:      {p['drug_a']} / {p['drug_b']} -> {p['shared_count']}/40 (med={k20_raw['median']})")
        if k20_flt["top_pairs"]:
            p = k20_flt["top_pairs"][0]
            print(f"  K=20 FILTERED top pair: {p['drug_a']} / {p['drug_b']} -> {p['shared_count']}/40 (med={k20_flt['median']})")
        if k10_flt["top_pairs"]:
            p = k10_flt["top_pairs"][0]
            print(f"  K=10 FILTERED top pair: {p['drug_a']} / {p['drug_b']} -> {p['shared_count']}/20 (med={k10_flt['median']})")
        if k40_flt["top_pairs"]:
            p = k40_flt["top_pairs"][0]
            print(f"  K=40 FILTERED top pair: {p['drug_a']} / {p['drug_b']} -> {p['shared_count']}/80 (med={k40_flt['median']})")
        print(
            f"  Curveball 199-panel K=20 ({cb['elapsed_ms']} ms): "
            f"raw max {cb['raw']['observed_max']} vs null med {cb['raw']['null_median_max']} (largest {cb['raw']['null_largest_max']}, {cb['raw']['exceedances']}/199) | "
            f"flt max {cb['filtered_50pct']['observed_max']} vs null med {cb['filtered_50pct']['null_median_max']} (largest {cb['filtered_50pct']['null_largest_max']}, {cb['filtered_50pct']['exceedances']}/199)"
        )


if __name__ == "__main__":
    main()
