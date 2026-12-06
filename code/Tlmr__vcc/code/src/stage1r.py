"""
Which parameterisation of the target is most reproducible: log ratio, or level?

The submission format is raw counts, so the object finally handed in is an
expression level, not a fold change. That raises a fair question: why model
logFC at all? Expression = control + effect, and the control cells are given
with the challenge data, so the two parameterisations carry the SAME
information. What differs is how measurement noise lands on the target, and
that is measurable rather than arguable.

Every variant below is built from the SAME half-split pseudobulk sums, so the
cells, the batch-matched control and the depth normalisation are identical and
only the transform changes:

  lfc_eps0.1     log2((x_p + 0.1) / (x_c + 0.1))     what this track has used
  lfc_eps1/5     the same with a heavier pseudocount  (shrinkage on low counts)
  dlog1p         log1p(x_p) - log1p(x_c)              the usual scanpy-style delta
  sqrt           sqrt(x_p) - sqrt(x_c)                variance-stabilising for Poisson
  level_log1p    log1p(x_p)                           the LEVEL, no control at all
  level_centred  log1p(x_p) - per-gene mean over perturbations

Scored the way a target should be scored: how well does one half of a
perturbation's cells reproduce the other half (correlation), and can a
replicate be told apart from the other ~1,900 perturbations (pdisc)?

Run: python -m src.stage1r --line K562_essential
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1m import line_tables          # cached half-split sums
from src.stage1q import replicate_scores

PROC = Path("data/proc")
REPORTS = Path("reports")
MIN_CELLS_HALF = 10


def halves_cp10k(line: str):
    """Mean CP10k per perturbation and its batch-matched control, per half."""
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    c = np.load(PROC / f"{line}_halfsplit_sums.npz")
    expressed = z["expressed"]
    ps, pn = c["pert_sum"].astype(np.float64), c["pert_n"]
    ns, nn, pb = c["ntc_sum"].astype(np.float64), c["ntc_n"], c["pert_batch_n"]
    out = []
    for h in (0, 1):
        mean = ps[:, h] / np.maximum(pn[:, h], 1)[:, None]
        ntc = ns[:, h] / np.maximum(nn[:, h], 1)[:, None]
        ok = nn[:, h] > 0
        w = pb[:, ok, h].astype(np.float64)
        ref = (w @ ntc[ok]) / np.maximum(w.sum(1, keepdims=True), 1e-12)
        out.append((mean[:, expressed], ref[:, expressed]))
    return out, pn.min(1)


def variants(xp: np.ndarray, xc: np.ndarray) -> dict[str, np.ndarray]:
    v = {}
    for eps in (0.1, 1.0, 5.0):
        v[f"lfc_eps{eps:g}"] = np.log2((xp + eps) / (xc + eps))
    v["dlog1p"] = np.log1p(xp) - np.log1p(xc)
    v["sqrt (variance-stabilising)"] = np.sqrt(xp) - np.sqrt(xc)
    v["level_log1p (no control)"] = np.log1p(xp)
    return v


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    args = ap.parse_args()
    (A, B), n_half = halves_cp10k(args.line)
    ok = n_half >= MIN_CELLS_HALF
    print(f"[{args.line}] {int(ok.sum())} perturbations with >= {MIN_CELLS_HALF} cells per half")

    va, vb = variants(*A), variants(*B)
    # centring the LEVEL across perturbations, per gene: the same information as
    # a fold change, reached without ever dividing by a control
    mu = va["level_log1p (no control)"][ok].mean(0)
    va["level_centred over perturbations"] = va["level_log1p (no control)"] - mu
    mu_b = vb["level_log1p (no control)"][ok].mean(0)
    vb["level_centred over perturbations"] = vb["level_log1p (no control)"] - mu_b

    # the two knobs are independent, so cross them: shrinkage strength c, and
    # WHICH reference the profile is measured against (the perturbation's own
    # matched control, or the average over all perturbations)
    for c in (0.1, 1.0, 5.0, 10.0):
        la, lb = np.log2(A[0] + c), np.log2(B[0] + c)
        va[f"level centred, c={c:g}"] = la - la[ok].mean(0)
        vb[f"level centred, c={c:g}"] = lb - lb[ok].mean(0)
        ra = np.log2((A[0] + c) / (A[1] + c))
        rb = np.log2((B[0] + c) / (B[1] + c))
        va[f"lfc centred, c={c:g}"] = ra - ra[ok].mean(0)
        vb[f"lfc centred, c={c:g}"] = rb - rb[ok].mean(0)

    rows = []
    for name in va:
        r = {"target": name, **replicate_scores(va[name], vb[name], ok)}
        rows.append(r)
        print(f"  {name:36s} r_half {r['r_half_median']:+.3f}  full {r['r_full_spearman_brown']:+.3f}  "
              f"pdisc {r['pdisc_replicate']:.3f}  first {r['frac_ranked_first']:.3f}")
    df = pd.DataFrame(rows)
    df.to_csv(REPORTS / f"stage1r_target_form_{args.line}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage1r_target_form_{args.line}.json", "w") as fh:
        json.dump({"line": args.line, "rows": rows}, fh, indent=1)
    print(f"wrote reports/stage1r_target_form_{args.line}.csv/json")


if __name__ == "__main__":
    main()
