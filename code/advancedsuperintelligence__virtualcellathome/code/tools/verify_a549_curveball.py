"""
Independent CPU Verification & Local Challenge Script for VirtualCellAtHome A549 Cohort Findings.
Implements:
  - Exact tail-deduplicated top-K (K=10, 20, 40 per polarity) raw & >=50% prevalence-filtered overlap
  - Exact Strona et al. (2014) Curveball trades separately by polarity (199 simulated panels)
    preserving every run's tail size and every signed gene's cohort prevalence
  - Confounder check: total output length (n_up, n_down) of top pairs vs cohort median
  - Re-runnable locally by any visitor in < 5 seconds on CPU with zero GPU needed.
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
from itertools import combinations
from pathlib import Path

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
HEADERS = {"User-Agent": "VirtualCellAtHome-LocalChallenge/1.0"}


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
    """Deduplicate within the truncated first-K positions (exact method in major_assessment.md L217)."""
    out, seen = [], set()
    for g in seq[:k]:
        if g not in seen:
            seen.add(g)
            out.append(g)
    return out


def curveball_randomize(adj: list[set[int]], rng: random.Random, n_trades: int) -> list[set[int]]:
    """Strona et al. (2014) Curveball algorithm preserving row degrees (tail sizes) and col degrees (gene prevalence)."""
    rows = [set(s) for s in adj]
    n = len(rows)
    if n < 2:
        return rows
    for _ in range(n_trades):
        i = rng.randrange(n)
        j = rng.randrange(n - 1)
        if j >= i:
            j += 1
        a, b = rows[i], rows[j]
        a_only = a - b
        b_only = b - a
        if not a_only or not b_only:
            continue
        pool = list(a_only | b_only)
        rng.shuffle(pool)
        ka = len(a_only)
        common = a & b
        rows[i] = common | set(pool[:ka])
        rows[j] = common | set(pool[ka:])
    return rows


def max_pairwise_overlap(up_sets: list[set[int]], dn_sets: list[set[int]]) -> int:
    n = len(up_sets)
    best = 0
    for i in range(n):
        ui, di = up_sets[i], dn_sets[i]
        for j in range(i + 1, n):
            ov = len(ui & up_sets[j]) + len(di & dn_sets[j])
            if ov > best:
                best = ov
    return best


def run_curveball_null(
    records: list[dict], k: int = 20, bg_threshold: float = 0.50, n_sims: int = 199, seed: int = 42
) -> dict:
    t0 = time.time()
    n = len(records)
    # Build integer-encoded presence sets per polarity (raw AND >=50% filtered)
    up_vocab, dn_vocab = {}, {}
    up_raw, dn_raw = [], []
    up_counts, dn_counts = Counter(), Counter()
    for r in records:
        u = dedup_first_k(r["up"], k)
        d = dedup_first_k(r["dn"], k)
        u_ids, d_ids = set(), set()
        for g in u:
            gid = up_vocab.setdefault(g, len(up_vocab))
            u_ids.add(gid)
            up_counts[gid] += 1
        for g in d:
            gid = dn_vocab.setdefault(g, len(dn_vocab))
            d_ids.add(gid)
            dn_counts[gid] += 1
        up_raw.append(u_ids)
        dn_raw.append(d_ids)

    up_bg = {gid for gid, c in up_counts.items() if (c / max(1, n)) >= bg_threshold}
    dn_bg = {gid for gid, c in dn_counts.items() if (c / max(1, n)) >= bg_threshold}
    up_flt = [s - up_bg for s in up_raw]
    dn_flt = [s - dn_bg for s in dn_raw]

    obs_raw_max = max_pairwise_overlap(up_raw, dn_raw)
    obs_flt_max = max_pairwise_overlap(up_flt, dn_flt)

    rng = random.Random(seed)
    n_trades = max(5 * n, 300)
    sim_raw_maxes = []
    sim_flt_maxes = []
    cur_up_raw = [set(s) for s in up_raw]
    cur_dn_raw = [set(s) for s in dn_raw]
    cur_up_flt = [set(s) for s in up_flt]
    cur_dn_flt = [set(s) for s in dn_flt]

    for _ in range(n_sims):
        cur_up_raw = curveball_randomize(cur_up_raw, rng, n_trades)
        cur_dn_raw = curveball_randomize(cur_dn_raw, rng, n_trades)
        sim_raw_maxes.append(max_pairwise_overlap(cur_up_raw, cur_dn_raw))

        cur_up_flt = curveball_randomize(cur_up_flt, rng, n_trades)
        cur_dn_flt = curveball_randomize(cur_dn_flt, rng, n_trades)
        sim_flt_maxes.append(max_pairwise_overlap(cur_up_flt, cur_dn_flt))

    return {
        "n_sims": n_sims,
        "seed": seed,
        "k_per_direction": k,
        "elapsed_sec": round(time.time() - t0, 2),
        "raw": {
            "observed_max": obs_raw_max,
            "null_median_max": float(statistics.median(sim_raw_maxes)),
            "null_largest_max": max(sim_raw_maxes),
            "exceedance_count": sum(1 for x in sim_raw_maxes if x >= obs_raw_max),
        },
        "filtered_50pct": {
            "observed_max": obs_flt_max,
            "null_median_max": float(statistics.median(sim_flt_maxes)),
            "null_largest_max": max(sim_flt_maxes),
            "exceedance_count": sum(1 for x in sim_flt_maxes if x >= obs_flt_max),
        },
        "caveat": (
            "Curveball preserves each profile's tail size and each signed gene's prevalence, "
            "but disrupts correlated gene modules and batch structure. It is a descriptive "
            "surprise benchmark, NOT a biological significance test or independent confirmation."
        ),
    }


def main():
    tahoe_genes = json.loads(
        Path(__file__).resolve().parent.parent / "worker/public/assets/data/tahoe_genes.json".read_text(encoding="utf-8")
    )
    atlas = fetch_json(f"{API_BASE}/api/atlas?limit=500")
    tasks = atlas.get("tasks") or []
    a549_cands = [
        t for t in tasks
        if str(t.get("cell_context", "")).upper() == "A549"
        and str(t.get("perturbation_type", "")).lower() == "drug"
    ]

    def fetch_detail(t_sum):
        try:
            return fetch_json(f"{API_BASE}/api/atlas/{urllib.request.quote(t_sum['id'])}")
        except Exception:
            return None

    with ThreadPoolExecutor(max_workers=12) as ex:
        details = [d for d in ex.map(fetch_detail, a549_cands) if d]

    records_5um = []
    for t in details:
        b64 = t.get("consensus_stage1_b64") or t.get("stage1_b64")
        if not b64:
            continue
        up, dn = unpack_stage1_int16_gz(b64, tahoe_genes)
        if len(up) < 10 or len(dn) < 10:
            continue
        pert = t.get("perturbation") or {}
        label = t.get("label") or pert.get("label") or t["id"]
        drugs = pert.get("drugs") or ([pert["drug"]] if pert.get("drug") else [])
        drug = drugs[0] if drugs else label.split("(")[0].strip()
        doses = pert.get("doses")
        dose = str(doses[0]).strip() if isinstance(doses, list) and doses else str(pert.get("dose") or "")
        if not dose:
            m = re.search(r"(\d+(?:\.\d+)?)\s*(?:uM|µM)", label, re.I)
            dose = f"{m.group(1)} uM" if m else ""
        if dose.lower().replace(" ", "") in ("5um", "5.0um", "5µm"):
            records_5um.append({
                "id": t["id"],
                "drug": drug,
                "label": label,
                "up": up,
                "dn": dn,
                "total_tokens": 2 * (len(up) + len(dn)),
            })

    n = len(records_5um)
    n_pairs = n * (n - 1) // 2
    print(f"Live A549 5 uM cohort: N={n} runs, {n_pairs} pairs")
    med_len = statistics.median([r["total_tokens"] for r in records_5um])
    print(f"Cohort total output tokens median: {med_len:.0f}")

    # Check specific pairs & exact counts at K=10, 20, 40
    for k in (10, 20, 40):
        counts = Counter()
        raw_sets = []
        for r in records_5um:
            s = {f"+{g}" for g in dedup_first_k(r["up"], k)} | {f"-{g}" for g in dedup_first_k(r["dn"], k)}
            raw_sets.append(s)
            for sg in s:
                counts[sg] += 1
        bg = {sg for sg, c in counts.items() if (c / n) >= 0.50}
        flt_sets = [s - bg for s in raw_sets]

        raw_ovs, flt_ovs = [], []
        bm_raw = bm_flt = oc_raw = oc_flt = bl_raw = bl_flt = None
        top_raw = (0, "", "")
        top_flt = (0, "", "")
        for i, j in combinations(range(n), 2):
            ro = len(raw_sets[i] & raw_sets[j])
            fo = len(flt_sets[i] & flt_sets[j])
            raw_ovs.append(ro)
            flt_ovs.append(fo)
            pair_names = {records_5um[i]["drug"].lower(), records_5um[j]["drug"].lower()}
            if ro > top_raw[0]:
                top_raw = (ro, records_5um[i]["drug"], records_5um[j]["drug"])
            if fo > top_flt[0]:
                top_flt = (fo, records_5um[i]["drug"], records_5um[j]["drug"])
            if pair_names == {"baclofen", "memantine"}:
                bm_raw, bm_flt = ro, fo
            if pair_names == {"carbamazepine", "oxcarbazepine"}:
                oc_raw, oc_flt = ro, fo
            if pair_names == {"bupropion", "lamotrigine"}:
                bl_raw, bl_flt = ro, fo
        print(
            f"  K={k:2d} (bg>50%={len(bg):2d}): "
            f"RAW med={statistics.median(raw_ovs):.1f} #1={top_raw[1]}/{top_raw[2]}({top_raw[0]}) | "
            f"FLT med={statistics.median(flt_ovs):.1f} #1={top_flt[1]}/{top_flt[2]}({top_flt[0]}) | "
            f"Bac/Mem={bm_raw}/{bm_flt} | Carb/Oxcarb={oc_raw}/{oc_flt} | Bup/Lam={bl_raw}/{bl_flt}"
        )

    # Check output-length confounder for Baclofen, Memantine, Carbamazepine, Oxcarbazepine
    for name in ("Baclofen", "Memantine", "Carbamazepine", "Oxcarbazepine", "Bupropion", "Lamotrigine"):
        hits = [r for r in records_5um if r["drug"].lower() == name.lower()]
        if hits:
            r = hits[0]
            print(f"  Confounder check {r['drug']:14s}: +{len(r['up'])}/-{len(r['dn'])} ({r['total_tokens']} tok vs cohort med {med_len:.0f}) id={r['id']}")

    # Run 199-panel Curveball null at K=20!
    cb = run_curveball_null(records_5um, k=20, bg_threshold=0.50, n_sims=199, seed=42)
    print("\n199-Panel Curveball Null (K=20):")
    print(json.dumps(cb, indent=2))


if __name__ == "__main__":
    main()
