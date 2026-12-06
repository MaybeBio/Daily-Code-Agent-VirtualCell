#!/usr/bin/env python
"""Recover per-method runtimes at each subsample size from logs and outputs."""

import argparse
import glob
import os
import re
from datetime import datetime

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
LOGS = os.path.join(HERE, "logs")
DATA = os.path.join(HERE, "data")
OUT_DIR = os.path.join(HERE, "results", "subsample_sweep")

# file prefix each model writes into the subsample dir
MODEL_PREFIX = {
    "scgpt": "scgpt", "geneformer": "geneformer", "scfoundation": "scfoundation",
    "genecompass": "genecompass", "regformer": "regformer", "scprint": "scprint",
}

SIZE_RE = re.compile(r"^=== n=(\d+)\s+(.*?)\s*===\s*$")
STAMP_RE = re.compile(r"^(?:Start|End):\s*(.*\S)\s*$")
DATASET_RE = re.compile(r"^\[[^\]\s]+\]\s*$")


def parse_stamp(text):
    """'Wed Aug 19 16:26:27 EDT 2026' -> datetime."""
    parts = text.split()
    if len(parts) == 6:
        parts = parts[:4] + parts[5:]
    try:
        return datetime.strptime(" ".join(parts), "%a %b %d %H:%M:%S %Y")
    except ValueError:
        return None


def read_segments(path):
    """[(size, start, end, n_dataset_lines, closed)] for one driver log."""
    head, segs = {}, []
    cur = None
    with open(path, errors="replace") as fh:
        for line in fh:
            m = SIZE_RE.match(line)
            if m:
                if cur:
                    cur["end"] = parse_stamp(m.group(2))
                    segs.append(cur)
                cur = {"size": int(m.group(1)), "start": parse_stamp(m.group(2)),
                       "end": None, "n_lines": 0}
                continue
            m = STAMP_RE.match(line)
            if m:
                key = line.split(":", 1)[0].strip().lower()
                stamp = parse_stamp(m.group(1))
                if key == "end" and cur:
                    cur["end"] = stamp
                head.setdefault(key, stamp)
                continue
            if cur is not None and DATASET_RE.match(line):
                cur["n_lines"] += 1
            elif ":" in line and cur is None:
                k, v = line.split(":", 1)
                head.setdefault(k.strip().lower(), v.strip())
    if cur:
        segs.append(cur)
    return head, segs


def model_of(head, path):
    """`Model: scprint (scPRINT/contextual_attention.py)` -> scprint."""
    raw = head.get("model")
    if isinstance(raw, str):
        return raw.split()[0]
    return os.path.basename(path)


def dataset_timings(model, size, seg):
    """Per-dataset seconds inside one (model, size) pass, from artifact mtimes."""
    prefix = MODEL_PREFIX[model]
    stamps = []
    for d in sorted(os.listdir(DATA)):
        p = os.path.join(DATA, d, f"subsample_{size}", f"{prefix}_hidden_states.npz")
        if os.path.exists(p):
            stamps.append((datetime.fromtimestamp(os.path.getmtime(p)), d))
    if not stamps or seg["start"] is None:
        return []
    end = seg["end"] or datetime.now()
    stamps = [(t, d) for t, d in stamps
              if seg["start"] <= t.replace(microsecond=0) <= end]
    stamps.sort()
    rows, prev = [], seg["start"]
    for t, d in stamps:
        rows.append({"model": model, "subsample_cells": size, "dataset": d,
                     "seconds": (t - prev).total_seconds(),
                     "first_in_pass": prev == seg["start"]})
        prev = t
    return rows


def collect_models():
    by_size, by_dataset = [], []
    for path in sorted(glob.glob(os.path.join(LOGS, "subsweep.*.out"))):
        head, segs = read_segments(path)
        model = model_of(head, path)
        if model not in MODEL_PREFIX:
            continue
        for seg in segs:
            if seg["start"] is None:
                continue
            done = seg["end"] is not None
            end = seg["end"] or datetime.now()
            wall = (end - seg["start"]).total_seconds()
            by_size.append({
                "model": model, "subsample_cells": seg["size"],
                "wall_seconds": round(wall, 1),
                "wall_minutes": round(wall / 60, 2),
                "n_datasets": seg["n_lines"],
                "sec_per_dataset": round(wall / seg["n_lines"], 1) if seg["n_lines"] else np.nan,
                "complete": done,
                "job": os.path.basename(path).split(".")[1],
            })
            by_dataset.extend(dataset_timings(model, seg["size"], seg))

    df = pd.DataFrame(by_size)
    if df.empty:
        return df, pd.DataFrame(by_dataset)
    df = (df.sort_values(["model", "subsample_cells", "job"])
            .drop_duplicates(["model", "subsample_cells"], keep="last"))
    # the rate that makes sizes comparable: a pass is linear in cells if this is flat
    df["sec_per_1000_cells"] = (df["wall_seconds"] / df["n_datasets"]
                                / df["subsample_cells"] * 1000).round(2)
    return df.sort_values(["model", "subsample_cells"]), pd.DataFrame(by_dataset)


def collect_pert_val():
    rows = []
    for path in sorted(glob.glob(os.path.join(LOGS, "pvsweep.*.out"))):
        head, segs = read_segments(path)
        dataset = head.get("host")  # placeholder; the real key is parsed below
        dataset = None
        with open(path, errors="replace") as fh:
            for line in fh:
                if line.startswith("Host:") and "Dataset:" in line:
                    dataset = line.split("Dataset:")[1].strip()
                    break
        for seg in segs:
            if seg["start"] is None or seg["end"] is None:
                continue
            wall = (seg["end"] - seg["start"]).total_seconds()
            rows.append({"dataset": dataset, "subsample_cells": seg["size"],
                         "wall_seconds": round(wall, 1),
                         "wall_minutes": round(wall / 60, 2),
                         "job": os.path.basename(path).split(".")[1]})
    df = pd.DataFrame(rows)
    return df.sort_values(["dataset", "subsample_cells"]) if not df.empty else df


def main():
    ap = argparse.ArgumentParser(description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--out", default=OUT_DIR)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)

    by_size, by_dataset = collect_models()
    if by_size.empty:
        raise SystemExit(f"no subsweep logs parsed in {LOGS}/")

    by_size.to_csv(os.path.join(args.out, "timings_by_model_size.csv"), index=False)
    if not by_dataset.empty:
        by_dataset.to_csv(os.path.join(args.out, "timings_by_dataset.csv"), index=False)

    # a pass still running would otherwise print as if it were a finished time
    by_size["cell"] = [f"{m:.2f}" + ("*" if not c else "")
                       for m, c in zip(by_size["wall_minutes"], by_size["complete"])]
    piv = by_size.pivot(index="model", columns="subsample_cells", values="cell")
    print("Wall minutes for one 17-dataset pass (blank = not run at that size):")
    print(piv.to_string(na_rep="-"))
    incomplete = by_size[~by_size["complete"]]
    if not incomplete.empty:
        print("\n* STILL RUNNING — elapsed so far over a partial pass, not a final time:")
        print(incomplete[["model", "subsample_cells", "wall_minutes",
                          "n_datasets"]].to_string(index=False))

    rate = by_size.pivot(index="model", columns="subsample_cells",
                         values="sec_per_1000_cells")
    print("\nSeconds per dataset per 1000 cells (flat = linear in cells):")
    print(rate.to_string(na_rep="-"))

    total = by_size["wall_seconds"].sum() / 3600
    print(f"\nTotal GPU time over the ladder: {total:.1f} h")

    pv = collect_pert_val()
    if not pv.empty:
        pv.to_csv(os.path.join(args.out, "timings_pert_val.csv"), index=False)
        print(f"\npert_val evaluation: {len(pv)} (dataset, size) passes, "
              f"{pv['wall_seconds'].sum()/3600:.1f} h total, "
              f"median {pv['wall_minutes'].median():.1f} min")
    print(f"\nwrote -> {args.out}")


if __name__ == "__main__":
    main()
