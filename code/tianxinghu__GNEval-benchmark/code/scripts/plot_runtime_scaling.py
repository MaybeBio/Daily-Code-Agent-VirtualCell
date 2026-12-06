#!/usr/bin/env python
"""Plot runtime against cell count for the contextual models and CS-CORE."""

import glob
import os
import re
from collections import defaultdict

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
TIMINGS = os.path.join(HERE, "results", "subsample_sweep", "timings_by_model_size.csv")
LOGDIR = os.path.join(HERE, "logs")
FIGDIR = os.path.join(HERE, "paper", "figures")

MODELS = [
    ("scprint",      "scPRINT",      "#2a78d6"),
    ("genecompass",  "GeneCompass",  "#eb6834"),
    ("scgpt",        "scGPT",        "#1baf7a"),
    ("geneformer",   "Geneformer",   "#eda100"),
    ("regformer",    "RegFormer",    "#e87ba4"),
    ("scfoundation", "scFoundation", "#008300"),
]
INK, MUTED, GRID = "#0b0b0b", "#52514e", "#e3e2de"
CS_COLOR = MUTED
# Above this the CS-CORE curve reads as noise -- see the module docstring.
CS_MAX_CELLS = 10000

LABEL_DY = {"scPRINT": 0, "GeneCompass": -7, "scGPT": 5,
            "Geneformer": -3, "RegFormer": 1, "scFoundation": 0}


def cscore_timings():
    """Per-dataset CS-CORE fit times, recovered from the pert_val logs."""
    per_ds = defaultdict(list)
    cells, iters = {}, {}
    for path in glob.glob(os.path.join(LOGDIR, "*.out")):
        with open(path, errors="ignore") as fh:
            text = fh.read()
        ds = re.search(r"Dataset: (\S+)", text)
        hit = re.search(r"CSCORE \((\d+) genes, (\d+) cells\): ([\d.]+)s", text)
        if not (ds and hit):
            continue
        per_ds[ds.group(1)].append(float(hit.group(3)))
        cells[ds.group(1)] = int(hit.group(2))
        # the convergence line is printed by CS-CORE just before the timing line
        it = re.search(r"IRLS converged after (\d+) iterations", text[:hit.start()])
        if it:
            iters[ds.group(1)] = int(it.group(1))
    rows = [{"dataset": d, "cells": cells[d], "sec": float(np.median(v)),
             "iters": iters.get(d, np.nan), "raw": sorted(v)}
            for d, v in per_ds.items()]
    return pd.DataFrame(rows).sort_values("cells").reset_index(drop=True)


def main():
    tim = pd.read_csv(TIMINGS)
    cs_all = cscore_timings()
    cs = cs_all[cs_all["cells"] <= CS_MAX_CELLS].reset_index(drop=True)

    fig, ax = plt.subplots(figsize=(7.4, 5.0))
    ax.set_xscale("log")
    ax.set_yscale("log")

    ax.axvline(1000, color=GRID, lw=1.2, zorder=1)

    for key, label, color in MODELS:
        d = tim[tim["model"] == key].sort_values("subsample_cells")
        ax.plot(d["subsample_cells"], d["sec_per_dataset"], "-o", color=color,
                lw=2, ms=5, mec="white", mew=1.2, zorder=3, clip_on=False)
        last = d.iloc[-1]
        ax.annotate(label, xy=(last["subsample_cells"], last["sec_per_dataset"]),
                    xytext=(9, LABEL_DY[label]), textcoords="offset points",
                    ha="left", va="center", fontsize=9.5, color=INK)

    # every CS-CORE measurement, including the repeats, behind the median line
    for _, r in cs.iterrows():
        ax.plot([r["cells"]] * len(r["raw"]), r["raw"], "o", color=CS_COLOR,
                ms=3.5, alpha=0.35, mew=0, zorder=2)
    ax.plot(cs["cells"], cs["sec"], "--", color=CS_COLOR, lw=2, dashes=(4.5, 2.5),
            zorder=4)
    ax.annotate("CS-CORE\n(CPU, all control cells)",
                xy=(cs["cells"].iloc[-1], cs["sec"].iloc[-1]),
                xytext=(9, 0), textcoords="offset points", ha="left", va="center",
                fontsize=9.5, color=CS_COLOR, linespacing=1.35)

    ax.set_xlabel("No. of cells", fontsize=10, color=INK)
    ax.set_ylabel("Time", fontsize=10, color=INK)
    ax.set_xticks([250, 500, 1000, 2000, 4000, 8000])
    ax.set_xticklabels(["250", "500", "1000", "2000", "4000", "8000"])
    ax.set_yticks([0.1, 1, 10, 100, 1000])
    ax.set_yticklabels(["0.1 s", "1 s", "10 s", "1 min", "10 min"])
    ax.set_xlim(220, 9000)
    ax.set_ylim(0.15, 1200)
    ax.tick_params(labelsize=9, colors=MUTED, length=3)
    ax.grid(True, which="major", color=GRID, lw=0.8, zorder=0)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(GRID)


    fig.subplots_adjust(right=0.80)
    for a4 in (False, True):
        path = os.path.join(FIGDIR, "a4" if a4 else "", "runtime_scaling.png")
        fig.savefig(path, dpi=300 if a4 else 150, bbox_inches="tight")
        print("saved ->", os.path.relpath(path, HERE))
    plt.close(fig)

    print("\nCS-CORE per dataset:")
    out = cs[["dataset", "cells", "iters", "sec"]].copy()
    out["sec_per_iter"] = (out["sec"] / out["iters"]).round(3)
    print(out.to_string(index=False))


if __name__ == "__main__":
    main()
