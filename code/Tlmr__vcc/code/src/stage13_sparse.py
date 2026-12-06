"""
Stage 13 -- the two sparse corrections a low-rank profile cannot express.

`fid` (direction fidelity) and `jac` (significance overlap) are still negative
after Stage 12, and both ask WHICH genes move rather than by how much. A k=100
profile is smooth by construction, so two things it structurally cannot say are
worth adding explicitly:

  self    CRISPRi knocks down the target gene itself. That is the single most
          reliable differentially expressed gene in the whole experiment, and
          the current pipeline gives it no special treatment among 18,533.
  complex co-membership of a curated complex was the strongest structure found
          anywhere in this project (Stage 1c: every NMF program is driven by
          one machine; Stage 1p: complexes give 51 fully-perturbed modules
          against Reactome's 1).

Both are measured on K562 before being applied anywhere: how far down does a
knockdown actually push its own transcript, how much does the current
prediction already capture, and do co-complex genes really move more.

Run: python -m src.stage13_sparse
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

from src.stage1j import build_target
from src.stage1p import complex_sets

PROC = Path("data/proc")
REPORTS = Path("reports")
LINE = "K562_essential"
MAX_COMPLEX = 60


def load(k: int):
    z = np.load(PROC / f"{LINE}_stage5_pred_k{k}_all.npz", allow_pickle=True)
    strata = np.load(PROC / f"{LINE}_strata_0b1.npz", allow_pickle=True)
    expressed = strata["expressed"]
    genes = strata["var_symbols"].astype(str)[expressed]
    all_perts = strata["pert_names"].astype(str)
    perts = z["perts"].astype(str)
    P = (z["W_pred"] @ z["H"]).astype(np.float64)
    Y = z["Y"].astype(np.float64)
    big, small = z["norm_pred"].astype(np.float64), z["norm_small"].astype(np.float64)
    ly = np.log(np.linalg.norm(Y, axis=1))
    bz = (big - big.mean()) / big.std()
    sz = (small - small.mean()) / small.std()
    P = P / np.linalg.norm(P, axis=1, keepdims=True) * np.exp(((bz + sz) / 2) * ly.std() + ly.mean())[:, None]
    cal = np.load(PROC / f"{LINE}_amplitude_calibration_k{k}.npz")
    c = np.load(PROC / f"{LINE}_halfsplit_sums.npz")
    ntc = c["ntc_sum"].astype(np.float64).sum(1) / np.maximum(c["ntc_n"].sum(1), 1)[:, None]
    ctrl_mean = ntc[c["ntc_n"].sum(1) > 0].mean(0)[expressed]
    bin_id = np.clip(np.digitize(np.log10(ctrl_mean + 1e-3), cal["edges"][1:-1]), 0,
                     len(cal["slopes"]) - 1)
    P = P * cal["slopes"][bin_id][None, :]          # calibrated, as submitted
    L = build_target(LINE, "lfc0.1")[
        np.array([list(all_perts).index(p) for p in perts])].astype(np.float64)
    return {"genes": genes, "perts": perts, "P": P, "L": L, "ctrl_mean": ctrl_mean}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--k", type=int, default=100)
    args = ap.parse_args()
    d = load(args.k)
    genes, perts, P, L = d["genes"], d["perts"], d["P"], d["L"]
    gpos = {g: i for i, g in enumerate(genes)}
    out = {}

    # ---- 1. the target gene itself ----------------------------------------
    rows = np.array([i for i, p in enumerate(perts) if p in gpos])
    cols = np.array([gpos[perts[i]] for i in rows])
    self_true = L[rows, cols]
    self_pred = P[rows, cols]
    out["self_gene"] = {
        "n": int(len(rows)),
        "true_log2fc_median": round(float(np.median(self_true)), 4),
        "true_log2fc_q25": round(float(np.quantile(self_true, 0.25)), 4),
        "true_log2fc_q75": round(float(np.quantile(self_true, 0.75)), 4),
        "predicted_median": round(float(np.median(self_pred)), 4),
        "frac_true_below_-0.5": round(float((self_true < -0.5).mean()), 4),
        "corr_true_vs_control_expression": round(float(np.corrcoef(
            self_true, np.log10(d["ctrl_mean"][cols] + 1e-3))[0, 1]), 4),
    }
    print("self gene:", json.dumps(out["self_gene"], indent=1))

    # ---- 2. co-complex members --------------------------------------------
    sets = complex_sets()
    partner = {}
    for members in sets.values():
        m = sorted({g for g in members if g in gpos})
        if 2 <= len(m) <= MAX_COMPLEX:
            for g in m:
                partner.setdefault(g, set()).update(x for x in m if x != g)
    hits_true, hits_pred, base_true, base_pred, n_part = [], [], [], [], []
    for i, p in enumerate(perts):
        pr = partner.get(p)
        if not pr:
            continue
        idx = np.array([gpos[g] for g in pr])
        hits_true.append(np.abs(L[i, idx]).mean())
        hits_pred.append(np.abs(P[i, idx]).mean())
        base_true.append(np.abs(L[i]).mean())
        base_pred.append(np.abs(P[i]).mean())
        n_part.append(len(idx))
    out["complex"] = {
        "perturbations_with_partners": int(len(hits_true)),
        "median_partners": float(np.median(n_part)) if n_part else 0.0,
        "true_mean_abs_lfc_partners": round(float(np.mean(hits_true)), 4),
        "true_mean_abs_lfc_all_genes": round(float(np.mean(base_true)), 4),
        "true_enrichment": round(float(np.mean(hits_true) / np.mean(base_true)), 3),
        "pred_mean_abs_partners": round(float(np.mean(hits_pred)), 4),
        "pred_mean_abs_all_genes": round(float(np.mean(base_pred)), 4),
        "pred_enrichment": round(float(np.mean(hits_pred) / np.mean(base_pred)), 3),
    }
    print("complex:", json.dumps(out["complex"], indent=1))

    # ---- 3. what a self-gene insertion would be worth ----------------------
    med = out["self_gene"]["true_log2fc_median"]
    P2 = P.copy()
    P2[rows, cols] = med
    def de_overlap(A, top=100):
        hits = []
        for i in range(0, len(A), 7):
            a = set(np.argsort(-np.abs(L[i]))[:top])
            b = set(np.argsort(-np.abs(A[i]))[:top])
            hits.append(len(a & b) / top)
        return round(float(np.mean(hits)), 4)
    def sign_top(A, top=100):
        acc = []
        for i in range(0, len(A), 7):
            idx = np.argsort(-np.abs(L[i]))[:top]
            acc.append(float((np.sign(A[i, idx]) == np.sign(L[i, idx])).mean()))
        return round(float(np.mean(acc)), 4)
    out["effect"] = {
        "de_overlap_at_100_before": de_overlap(P), "de_overlap_at_100_after_self": de_overlap(P2),
        "sign_agreement_top100_before": sign_top(P), "sign_agreement_top100_after_self": sign_top(P2),
        "mae_before": round(float(np.abs(P - L).mean()), 5),
        "mae_after_self": round(float(np.abs(P2 - L).mean()), 5),
    }
    print("effect:", json.dumps(out["effect"], indent=1))
    with open(REPORTS / f"stage13_sparse_k{args.k}.json", "w") as fh:
        json.dump(out, fh, indent=1)
    print(f"wrote reports/stage13_sparse_k{args.k}.json")


if __name__ == "__main__":
    main()
