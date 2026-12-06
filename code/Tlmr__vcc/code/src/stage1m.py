"""
Per-module MRA: GATE 1b on subsystems that ARE fully perturbed.

Stage 1 failed on the 1,835-gene subsystem and the synthetic self-test says
held-out perturbations are hopeless without a support constraint at ANY
coverage below 100% -- even at 95%, with noiseless data, the dense estimator
predicts a held-out column at col_corr 0.002. So held-out prediction is the
wrong question to ask of a Jacobian fitted this way.

What IS identified is J itself, on a subsystem where every gene is perturbed.
`stage1p.py` found 187 such modules (curated complexes give 51 fully perturbed
ones, Reactome 1 + 55 at 80%, KEGG none). On each of those, R is square and
fully covered, J = -R^-1 row-normalised is exact up to noise, and the two
questions the plan calls load-bearing can be asked directly:

  within-line   J from half the cells vs J from the other half, same line.
                This is the noise ceiling for everything below it.
  across lines  J_K562 vs J_RPE1 on the same module. THIS IS GATE 1b.

Cross-line agreement is only meaningful as a fraction of the within-line
ceiling, so both are measured here on exactly the same modules and genes.

Run: python -m src.stage1m
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1j import mra_dense

PROC = Path("data/proc")
REPORTS = Path("reports")
EPS = 0.1
MIN_M, MAX_M = 4, 40          # inverting a noisy matrix larger than this is hopeless
RIDGE = 1e-3                  # relative to the Gram's scale
LINES = ["K562_essential", "RPE1"]


def line_tables(line: str):
    """Y_A, Y_B and Y_full (perturbations x expressed genes) from the cached
    half-split sums, so every matrix here is built the same way."""
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    c = np.load(PROC / f"{line}_halfsplit_sums.npz")
    expressed = z["expressed"]
    genes = z["var_symbols"].astype(str)[expressed]
    perts = z["pert_names"].astype(str)
    ps, pn = c["pert_sum"].astype(np.float64), c["pert_n"]
    ns, nn, pb = c["ntc_sum"].astype(np.float64), c["ntc_n"], c["pert_batch_n"]

    def build(psum, pnum, nsum, nnum, pbn):
        mean = psum / np.maximum(pnum, 1)[:, None]
        ntc = nsum / np.maximum(nnum, 1)[:, None]
        ok = nnum > 0
        w = pbn[:, ok].astype(np.float64)
        ref = (w @ ntc[ok]) / np.maximum(w.sum(1, keepdims=True), 1e-12)
        return np.log2((mean[:, expressed] + EPS) / (ref[:, expressed] + EPS))

    YA = build(ps[:, 0], pn[:, 0], ns[:, 0], nn[:, 0], pb[:, :, 0])
    YB = build(ps[:, 1], pn[:, 1], ns[:, 1], nn[:, 1], pb[:, :, 1])
    Yf = build(ps.sum(1), pn.sum(1), ns.sum(1), nn.sum(1), pb.sum(2))
    uniq, counts = np.unique(genes, return_counts=True)
    gmap = {g: i for i, g in enumerate(genes) if counts[np.searchsorted(uniq, g)] == 1}
    pmap = {p: i for i, p in enumerate(perts)}
    return {"YA": YA, "YB": YB, "Yf": Yf, "gmap": gmap, "pmap": pmap,
            "n_cells": pn.sum(1), "n_half": pn.min(1)}


def fit_module(Y, gmap, pmap, members):
    """J for one module: R is |M| x |M|, every column a perturbation of a row."""
    gi = [gmap[g] for g in members]
    pi = [pmap[g] for g in members]
    R = Y[np.ix_(pi, gi)].T                       # genes x perturbations
    if not np.isfinite(R).all():
        return None
    lam = RIDGE * float(np.mean(np.sum(R ** 2, axis=1)))
    return mra_dense(R, np.arange(len(members)), np.ones(len(members)), lam)


def agree(J1, J2) -> dict:
    off = ~np.eye(len(J1), dtype=bool)
    a, b = J1[off], J2[off]
    if a.std() < 1e-12 or b.std() < 1e-12:
        return {"r": np.nan, "sign_top": np.nan}
    thr_a, thr_b = np.quantile(np.abs(a), 0.75), np.quantile(np.abs(b), 0.75)
    big = (np.abs(a) >= thr_a) & (np.abs(b) >= thr_b)
    return {"r": float(np.corrcoef(a, b)[0, 1]),
            "sign_top": float((np.sign(a[big]) == np.sign(b[big])).mean()) if big.sum() else np.nan}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--modules-from", default="K562_essential")
    args = ap.parse_args()
    mod = np.load(PROC / f"{args.modules_from}_pathway_modules.npz", allow_pickle=True)
    names = mod["names"].astype(str)
    members = [m.split() for m in mod["members"].astype(str)]

    data = {ln: line_tables(ln) for ln in LINES}
    rows = []
    for nm, mem in zip(names, members):
        mem = sorted(set(mem))
        usable = {}
        for ln in LINES:
            d = data[ln]
            keep = [g for g in mem if g in d["gmap"] and g in d["pmap"]]
            usable[ln] = keep
        common = sorted(set(usable[LINES[0]]) & set(usable[LINES[1]]))
        if not (MIN_M <= len(common) <= MAX_M):
            continue
        Js = {}
        ok = True
        for ln in LINES:
            d = data[ln]
            JA = fit_module(d["YA"], d["gmap"], d["pmap"], common)
            JB = fit_module(d["YB"], d["gmap"], d["pmap"], common)
            Jf = fit_module(d["Yf"], d["gmap"], d["pmap"], common)
            if JA is None or JB is None or Jf is None:
                ok = False
                break
            Js[ln] = (JA, JB, Jf)
        if not ok:
            continue
        r = {"module": nm, "n_genes": len(common),
             "source": nm.split(":")[0]}
        for ln in LINES:
            w = agree(Js[ln][0], Js[ln][1])
            r[f"within_{ln}_r"] = w["r"]
            r[f"within_{ln}_sign"] = w["sign_top"]
            r[f"median_cells_{ln}"] = float(np.median(
                [data[ln]["n_cells"][data[ln]["pmap"][g]] for g in common]))
        x = agree(Js[LINES[0]][2], Js[LINES[1]][2])
        r["cross_r"], r["cross_sign"] = x["r"], x["sign_top"]
        rows.append(r)

    df = pd.DataFrame(rows)
    print(f"{len(df)} modules usable in both lines "
          f"(size {df.n_genes.min()}-{df.n_genes.max()}, median {df.n_genes.median():.0f})")
    summary = {
        "n_modules": int(len(df)),
        "median_module_size": float(df.n_genes.median()),
        "within_K562_r_median": float(df.within_K562_essential_r.median()),
        "within_RPE1_r_median": float(df.within_RPE1_r.median()),
        "cross_line_r_median": float(df.cross_r.median()),
        "within_K562_sign_median": float(df.within_K562_essential_sign.median()),
        "within_RPE1_sign_median": float(df.within_RPE1_sign.median()),
        "cross_line_sign_median": float(df.cross_sign.median()),
        "frac_modules_within_K562_r_above_0.3": float((df.within_K562_essential_r > 0.3).mean()),
        "frac_modules_cross_r_above_0.3": float((df.cross_r > 0.3).mean()),
    }
    ceiling = np.nanmean([summary["within_K562_r_median"], summary["within_RPE1_r_median"]])
    summary["cross_over_within_ceiling"] = float(summary["cross_line_r_median"] / ceiling) \
        if ceiling > 0 else float("nan")
    print(json.dumps(summary, indent=1))
    big = df[df.n_genes >= 10]
    if len(big):
        print(f"\nmodules with >= 10 genes (n={len(big)}): within K562 r "
              f"{big.within_K562_essential_r.median():.3f}, within RPE1 "
              f"{big.within_RPE1_r.median():.3f}, cross {big.cross_r.median():.3f}")
    df.sort_values("cross_r", ascending=False).to_csv(
        REPORTS / "stage1m_modules.csv", index=False, float_format="%.4f")
    with open(REPORTS / "stage1m_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print("wrote reports/stage1m_modules.csv, reports/stage1m_summary.json")


if __name__ == "__main__":
    main()
