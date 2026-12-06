"""
How reproducible is a single perturbation's profile? (the ceiling for Stage 1)

Stage 1's estimator recovers a known Jacobian exactly on synthetic data and
scores at chance on the real matrix. Before concluding anything about the
method, the measurement itself has to be bounded: if the SAME perturbation
measured twice does not reproduce, no estimator can predict it.

Construction: every perturbation's cells are split into two halves, stratified
by gem_group so the batch mix matches, and each half is turned into a logFC
profile against a batch-matched NTC reference built from the NTC cells of the
SAME half. Nothing is shared between the halves -- not the cells, not the
control. The correlation between the two profiles is the reliability of a
half-sized profile; Spearman-Brown lifts it to the full-sized one.

This is the number every later score has to be read against, and it is the
Stage 4 calibration item pulled forward because Stage 1 needs it now.

Run: python -m src.stage1j_reliability --line K562_essential
"""
import argparse
import json
from pathlib import Path

import h5py
import numpy as np
import pandas as pd

from src.stage0b import CHUNK, PROC, REPORTS, SC_FILES, normalize_log, open_matrix

EPS = 0.1
TOP_GENES = 200                # genes selected on one half, scored on the other
MIN_CELLS = 20
SEED = 0


def assign_halves(cell_pert, cell_batch, is_ntc, rng):
    """Split each (perturbation, gem_group) group in two, so both halves carry
    the same batch mix. NTC cells are split the same way."""
    half = np.zeros(len(cell_pert), dtype=np.int8)
    key = np.where(is_ntc, -1, cell_pert).astype(np.int64) * 10_000 + cell_batch
    order = np.argsort(key, kind="stable")
    ks = key[order]
    bounds = np.flatnonzero(np.r_[True, ks[1:] != ks[:-1], True])
    for a, b in zip(bounds[:-1], bounds[1:]):
        idx = order[a:b].copy()
        rng.shuffle(idx)
        half[idx[len(idx) // 2:]] = 1
    return half


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    line = args.line

    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    cell_pert, cell_batch = z["cell_pert"], z["cell_batch"].astype(int)
    is_ntc, expressed = z["cell_is_ntc"], z["expressed"]
    pert_names, genes = z["pert_names"].astype(str), z["var_symbols"].astype(str)
    n_pert, n_batch = len(pert_names), len(z["batches"])
    half = assign_halves(cell_pert, cell_batch, is_ntc, rng)

    cache = PROC / f"{line}_halfsplit_sums.npz"
    if cache.exists():
        c = np.load(cache)
        pert_sum, pert_n = c["pert_sum"].astype(np.float64), c["pert_n"]
        ntc_sum, ntc_n = c["ntc_sum"].astype(np.float64), c["ntc_n"]
        pert_batch_n = c["pert_batch_n"]
        print(f"[{line}] reusing the cached half-split sums")
    else:
        path = SC_FILES[line]
        with h5py.File(path, "r") as f:
            read, n_obs, n_var = open_matrix(f)
            pert_sum = np.zeros((n_pert, 2, n_var), dtype=np.float64)
            pert_n = np.zeros((n_pert, 2), dtype=np.int64)
            ntc_sum = np.zeros((n_batch, 2, n_var), dtype=np.float64)
            ntc_n = np.zeros((n_batch, 2), dtype=np.int64)
            pert_batch_n = np.zeros((n_pert, n_batch, 2), dtype=np.int64)
            for i in range(0, n_obs, CHUNK):
                j = min(i + CHUNK, n_obs)
                _, cp, _ = normalize_log(read(i, j))
                pc, bc, nt, hf = cell_pert[i:j], cell_batch[i:j], is_ntc[i:j], half[i:j]
                for h in (0, 1):
                    m = (hf == h) & ~nt
                    if m.any():
                        np.add.at(pert_sum[:, h], pc[m], cp[m])
                        np.add.at(pert_n[:, h], pc[m], 1)
                        np.add.at(pert_batch_n[:, :, h], (pc[m], bc[m]), 1)
                    m = (hf == h) & nt
                    if m.any():
                        np.add.at(ntc_sum[:, h], bc[m], cp[m])
                        np.add.at(ntc_n[:, h], bc[m], 1)
                print(f"  {j}/{n_obs}", end="\r", flush=True)
        print()

        np.savez_compressed(PROC / f"{line}_halfsplit_sums.npz", pert_sum=pert_sum.astype(np.float32),
                            pert_n=pert_n, ntc_sum=ntc_sum.astype(np.float32), ntc_n=ntc_n,
                            pert_batch_n=pert_batch_n)

    Ys = []
    for h in (0, 1):
        mean = pert_sum[:, h] / np.maximum(pert_n[:, h], 1)[:, None]
        ntc_mean = ntc_sum[:, h] / np.maximum(ntc_n[:, h], 1)[:, None]
        ok_b = ntc_n[:, h] > 0
        w = pert_batch_n[:, ok_b, h].astype(np.float64)
        ref = (w @ ntc_mean[ok_b]) / np.maximum(w.sum(1, keepdims=True), 1e-12)
        Ys.append(np.log2((mean[:, expressed] + EPS) / (ref[:, expressed] + EPS)))
    A, B = Ys
    sym = genes[expressed]
    # gene symbols are not unique in the panel; an ambiguous symbol simply gets
    # no self-effect masking rather than being matched to an arbitrary row
    uniq, counts = np.unique(sym, return_counts=True)
    gmap = {g: i for i, g in enumerate(sym) if counts[np.searchsorted(uniq, g)] == 1}
    self_idx = np.array([gmap.get(t, -1) for t in pert_names])

    ok = (pert_n.min(1) >= MIN_CELLS // 2) & np.isfinite(A).all(1) & np.isfinite(B).all(1)
    rows = []
    for k in np.where(ok)[0]:
        a, b = A[k].copy(), B[k].copy()
        if self_idx[k] >= 0:
            a[self_idx[k]] = b[self_idx[k]] = 0.0                  # self-effect excluded
        if a.std() < 1e-12 or b.std() < 1e-12:
            continue
        r = float(np.corrcoef(a, b)[0, 1])
        # a whole-panel correlation is diluted by the thousands of genes that do
        # not move. Select on ONE half and test on the other -- the selection
        # cannot inflate the second half, which is measured from disjoint cells.
        top = np.argsort(-np.abs(a))[:TOP_GENES]
        r_top = float(np.corrcoef(a[top], b[top])[0, 1]) if b[top].std() > 1e-12 else np.nan
        sign50 = float((np.sign(a[top[:50]]) == np.sign(b[top[:50]])).mean())
        rows.append({"target": pert_names[k], "cells_half_min": int(pert_n[k].min()),
                     "r_half": r, "r_full_spearman_brown": 2 * r / (1 + r) if r > -1 else np.nan,
                     "r_half_top_genes": r_top, "sign_agreement_top50": sign50,
                     "rms_A": float(np.sqrt((a ** 2).mean())), "rms_B": float(np.sqrt((b ** 2).mean()))})
    df = pd.DataFrame(rows)

    # The discrimination ceiling, with no selection bias anywhere: can a
    # perturbation's own independent replicate be picked out of the crowd?
    # This is what pdisc would score for a PERFECT predictor of these profiles.
    kk = np.where(ok)[0]
    P, Q = A[kk].copy(), B[kk].copy()
    for r_, k in enumerate(kk):
        if self_idx[k] >= 0:
            P[r_, self_idx[k]] = Q[r_, self_idx[k]] = 0.0
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-12)
    Qz = (Q - Q.mean(1, keepdims=True)) / (Q.std(1, keepdims=True) + 1e-12)
    Sim = Pz @ Qz.T / P.shape[1]
    ranks = (Sim > np.diag(Sim)[:, None]).sum(1) / (len(kk) - 1)
    pdisc_ceiling = float(ranks.mean())
    top1 = float((ranks == 0).mean())

    q = df.r_half.quantile([0.1, 0.25, 0.5, 0.75, 0.9]).round(4).to_dict()
    strong = df.nlargest(len(df) // 10, "rms_A")
    summary = {
        "line": line, "n_perturbations_scored": int(len(df)),
        "median_cells_per_half": float(df.cells_half_min.median()),
        "r_half_quantiles": {str(k): float(v) for k, v in q.items()},
        "r_full_spearman_brown_median": float(df.r_full_spearman_brown.median()),
        "r_half_median_top_response_decile": float(strong.r_half.median()),
        "r_full_median_top_response_decile": float(strong.r_full_spearman_brown.median()),
        "frac_r_half_above_0.3": float((df.r_half > 0.3).mean()),
        "frac_r_half_above_0.5": float((df.r_half > 0.5).mean()),
        "top_genes_selected_per_perturbation": TOP_GENES,
        "r_half_top_genes_median": float(df.r_half_top_genes.median()),
        "r_full_top_genes_median": float((2 * df.r_half_top_genes /
                                          (1 + df.r_half_top_genes)).median()),
        "pdisc_replicate_ceiling": pdisc_ceiling,
        "frac_replicate_ranked_first": top1,
        "sign_agreement_top50_median": float(df.sign_agreement_top50.median()),
        "frac_sign_agreement_top50_above_0.8": float((df.sign_agreement_top50 > 0.8).mean()),
    }
    df.to_csv(REPORTS / f"stage1j_reliability_{line}.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage1j_reliability_{line}.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    print(json.dumps(summary, indent=1))
    print(f"wrote reports/stage1j_reliability_{line}.csv/json")


if __name__ == "__main__":
    main()
