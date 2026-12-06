"""
Stage 7 -- which geometry should discrimination be measured in?

Every discrimination number in this repo so far ranks candidate profiles by
correlation, i.e. cosine after z-scoring each profile. That is one choice among
several, and the choice is not ours to make freely: the challenge's own
`cell-eval` VCC profile scores `mae`, `overlap_at_N` and
**`discrimination_score_l1`** -- L1 on the raw perturbation effects, magnitude
included. Arc's published numbers show the geometries disagree by a lot on the
same predictions (zeroshot K562: cosine 0.732, L2 0.677, L1 0.656).

So this step measures, under five geometries at once:

  l1            official VCC metric, raw effects, magnitude matters
  l2            raw effects, magnitude matters, squared
  cosine        direction only, no centring
  z-cosine      centre each profile, then cosine == Pearson correlation
                (L2 on z-scored profiles gives the same ranking, so it is not
                 computed twice)
  z-l1          centre and scale each profile, then L1 -- robust to outlier genes

for three things that have to be compared in the same units:
  - the replicate ceiling (the same perturbation from disjoint cells)
  - Stage 5's predictions, within line and across lines
  - the constant mean-profile baseline

The question this answers: is the headroom under the metric we are scored on
the same as the headroom under the metric we have been optimising?

Run: python -m src.stage7_geometry
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1r import halves_cp10k
from src.stage1c import centred

PROC = Path("data/proc")
REPORTS = Path("reports")
MIN_CELLS_HALF = 10
LINES = ["K562_essential", "RPE1"]
GEOMETRIES = ("l1", "l2", "cosine", "z-cosine", "z-l1")


def _prep(M: np.ndarray, geom: str) -> np.ndarray:
    if geom in ("z-cosine", "z-l1"):
        M = (M - M.mean(1, keepdims=True)) / (M.std(1, keepdims=True) + 1e-12)
    if geom in ("cosine", "z-cosine"):
        M = M / (np.linalg.norm(M, axis=1, keepdims=True) + 1e-12)
    return M


def pdisc_geom(P: np.ndarray, Y: np.ndarray, geom: str, block: int = 8) -> dict:
    """Normalised rank of the true profile. 0 = perfect, 0.5 = chance.

    Same convention as everywhere else in this repo; cell-eval reports
    1 - this number.
    """
    A = _prep(np.asarray(P, np.float32), geom)
    B = _prep(np.asarray(Y, np.float32), geom)
    n = len(A)
    ranks = np.zeros(n)
    if geom in ("cosine", "z-cosine", "l2"):
        # both are one matrix product: ||a-b||^2 = |a|^2 + |b|^2 - 2 a.b, and
        # cosine is the product itself once the rows are unit length
        G = A @ B.T
        D = -G if geom != "l2" else ((A ** 2).sum(1)[:, None] + (B ** 2).sum(1)[None] - 2 * G)
        own = np.diag(D)
        ranks = (D < own[:, None]).sum(1) / (n - 1)
    else:                                   # L1 has no such identity: chunk it
        for i in range(0, n, block):
            a = A[i:i + block]
            d = np.abs(a[:, None, :] - B[None, :, :]).sum(-1)
            own = d[np.arange(len(a)), np.arange(i, i + len(a))]
            ranks[i:i + len(a)] = (d < own[:, None]).sum(1) / (n - 1)
    return {"pdisc": float(ranks.mean()), "first": float((ranks == 0).mean())}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=10)
    args = ap.parse_args()
    rows = []

    # ---- replicate ceiling, per geometry ----------------------------------
    for line in LINES:
        (A, B), n_half = halves_cp10k(line)
        ok = n_half >= MIN_CELLS_HALF
        Ya, Yb = centred(A[0], ok)[ok], centred(B[0], ok)[ok]
        for g in GEOMETRIES:
            r = pdisc_geom(Ya, Yb, g)
            rows.append({"what": "replicate ceiling", "line": line, "geometry": g, **r})
            print(f"  ceiling {line:15s} {g:9s} pdisc {r['pdisc']:.4f} first {r['first']:.3f}")

    # ---- Stage 5 predictions, per geometry --------------------------------
    for tag, f in [("Stage 5 within-line", "{line}_stage5_pred_k{k}_all.npz"),
                   ("Stage 5 cross-line", "crossline_stage5_pred_k{k}_all.npz")]:
        for line in (LINES if "{line}" in f else ["K562_essential -> RPE1"]):
            path = PROC / f.format(line=line, k=args.k)
            if not path.exists():
                print(f"  (missing {path.name}; run src.stage5 first)")
                continue
            z = np.load(path, allow_pickle=True)
            P, Y = z["W_pred"] @ z["H"], z["Y"]
            for g in GEOMETRIES:
                r = pdisc_geom(P, Y, g)
                rows.append({"what": tag, "line": line, "geometry": g, **r})
                print(f"  {tag:22s} {line:15s} {g:9s} pdisc {r['pdisc']:.4f}")
            Pm = np.repeat(Y.mean(0)[None], len(Y), axis=0)
            for g in GEOMETRIES:
                r = pdisc_geom(Pm, Y, g)
                rows.append({"what": f"mean baseline ({tag})", "line": line,
                             "geometry": g, **r})

    df = pd.DataFrame(rows)
    piv = df.pivot_table(index=["what", "line"], columns="geometry", values="pdisc")
    print("\n" + piv.round(4).to_string())
    df.to_csv(REPORTS / "stage7_geometry.csv", index=False, float_format="%.4f")
    with open(REPORTS / "stage7_geometry.json", "w") as fh:
        json.dump(df.to_dict("records"), fh, indent=1, default=str)
    print("wrote reports/stage7_geometry.csv/json")


if __name__ == "__main__":
    main()
