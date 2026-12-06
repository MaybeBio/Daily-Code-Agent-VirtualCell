"""
Stage 1c -- response programs (PLAN.md, Stage 1c; primary route since GATE 1).

Three questions, in the order that decides whether the route is worth taking:

  1. Is there low-rank structure, and is it the REPRODUCIBLE part of the data?
     Fit the basis on training perturbations only, project a held-out
     perturbation's half-A profile onto it, and score against its half-B
     profile. If the projection reproduces better than the raw profile, the
     basis is a denoiser; if not, it is fitting noise. The same measurement
     that the curated gene sets scored 0.41 on (K562) and 0.72 (RPE1), so the
     learned and the curated basis are directly comparable here.

  2. Do the same programs appear in both lines? Components are matched between
     K562 and RPE1 by cosine similarity of their gene loadings (Hungarian
     assignment), against a gene-permutation null and, more importantly,
     against the WITHIN-line ceiling: the same matching between a basis fit on
     half the cells and a basis fit on the other half.

  3. Does a perturbation's coefficient vector transfer? Correlate coefficients
     across lines over the 2,055 shared target genes, again against the
     within-line ceiling.

Target: the per-gene-centred level with shrinkage c=5, which stage1r.py
measured to be the most discriminative form (replicate pdisc 0.033 vs 0.075
for the log ratio this track started with). NMF needs a non-negative matrix, so
it is fitted on the [positive part ; negative part] stack and the signed
loading is recovered as the difference; PCA is run on the same matrix as the
comparison that has no such requirement.

Run: python -m src.stage1c
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment
from sklearn.decomposition import NMF, PCA

from src.stage1r import halves_cp10k

PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
SEED = 0
SHRINK = 5.0
MIN_CELLS_HALF = 10
K_GRID = (5, 10, 20, 50, 100)
LINES = ["K562_essential", "RPE1"]


def centred(x: np.ndarray, ok: np.ndarray, c: float = SHRINK) -> np.ndarray:
    lv = np.log2(x + c)
    return lv - lv[ok].mean(0)


def line_target(line: str):
    """Half-A, half-B and full-data targets in the centred c=5 form."""
    (A, B), n_half = halves_cp10k(line)
    ok = n_half >= MIN_CELLS_HALF
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    genes = z["var_symbols"].astype(str)[z["expressed"]]
    perts = z["pert_names"].astype(str)
    # a few symbols appear twice in the panel; they cannot be aligned between
    # lines, so they are dropped rather than matched to an arbitrary row
    uniq, counts = np.unique(genes, return_counts=True)
    unique_mask = np.isin(genes, uniq[counts == 1])
    full = (A[0] + B[0]) / 2.0
    return {"A": centred(A[0], ok), "B": centred(B[0], ok), "full": centred(full, ok),
            "ok": ok, "genes": genes, "perts": perts, "unique_mask": unique_mask}


def fit_basis(Y: np.ndarray, k: int, method: str, seed: int = SEED):
    """Return (H, project) -- k x genes loadings and a projector onto them."""
    if method == "pca":
        m = PCA(n_components=k, random_state=seed).fit(Y)
        H = m.components_
        mu = m.mean_
        return H, (lambda X: (X - mu) @ H.T @ H + mu)
    P = np.concatenate([np.maximum(Y, 0), np.maximum(-Y, 0)], axis=1)
    m = NMF(n_components=k, init="nndsvda", random_state=seed, max_iter=400, tol=1e-3).fit(P)
    Hs = m.components_
    g = Y.shape[1]
    H = Hs[:, :g] - Hs[:, g:]

    def project(X):
        Q = np.concatenate([np.maximum(X, 0), np.maximum(-X, 0)], axis=1)
        W = m.transform(Q)
        return W @ H
    return H, project


def replicate_scores(A: np.ndarray, B: np.ndarray) -> dict:
    rs = []
    for a, b in zip(A, B):
        if a.std() > 1e-12 and b.std() > 1e-12:
            rs.append(np.corrcoef(a, b)[0, 1])
    r = float(np.median(rs))
    Az = (A - A.mean(1, keepdims=True)) / (A.std(1, keepdims=True) + 1e-12)
    Bz = (B - B.mean(1, keepdims=True)) / (B.std(1, keepdims=True) + 1e-12)
    S = Az @ Bz.T / A.shape[1]
    rank = (S > np.diag(S)[:, None]).sum(1) / (len(A) - 1)
    return {"r_half": r, "r_full": 2 * r / (1 + r), "pdisc": float(rank.mean()),
            "first": float((rank == 0).mean())}


def match_bases(H1: np.ndarray, H2: np.ndarray, rng=None) -> float:
    """Mean cosine of Hungarian-matched components (optionally under a gene permutation)."""
    A = H1 / (np.linalg.norm(H1, axis=1, keepdims=True) + 1e-12)
    B = H2 / (np.linalg.norm(H2, axis=1, keepdims=True) + 1e-12)
    if rng is not None:
        B = B[:, rng.permutation(B.shape[1])]
    C = np.abs(A @ B.T)
    r, c = linear_sum_assignment(-C)
    return float(C[r, c].mean())


def coefficients(Y: np.ndarray, H: np.ndarray) -> np.ndarray:
    """Least-squares coefficients of each profile in a fixed basis."""
    return np.linalg.lstsq(H.T, Y.T, rcond=None)[0].T


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--folds", type=int, default=5)
    ap.add_argument("--reuse-denoise", action="store_true")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    FIGS.mkdir(parents=True, exist_ok=True)
    d = {ln: line_target(ln) for ln in LINES}
    for ln in LINES:
        print(f"[{ln}] {int(d[ln]['ok'].sum())} perturbations, {len(d[ln]['genes'])} genes")

    # ---- 1. is the low-rank structure the reproducible part? ---------------
    rows = []
    cache = REPORTS / "stage1c_denoising.csv"
    if args.reuse_denoise and cache.exists():
        rows = pd.read_csv(cache).to_dict("records")
        print(f"  reusing {cache}")
    for ln in (LINES if not rows else []):
        t = d[ln]
        idx = np.where(t["ok"])[0]
        A, B = t["A"][idx], t["B"][idx]
        base = replicate_scores(A, B)
        rows.append({"line": ln, "basis": "none (raw profile)", "k": np.nan, **base})
        print(f"  {ln} raw: r_full {base['r_full']:.3f} pdisc {base['pdisc']:.4f}")
        folds = np.array_split(rng.permutation(len(idx)), args.folds)
        for method in ("pca", "nmf"):
            for k in K_GRID:
                Ahat = np.zeros_like(A)
                for f in folds:                       # basis never sees the held-out rows
                    train = np.setdiff1d(np.arange(len(idx)), f)
                    H, project = fit_basis(t["full"][idx][train], k, method)
                    Ahat[f] = project(A[f])
                s = replicate_scores(Ahat, B)
                rows.append({"line": ln, "basis": method, "k": k, **s})
                print(f"  {ln} {method} k={k}: r_full {s['r_full']:.3f} pdisc {s['pdisc']:.4f}")
    denoise = pd.DataFrame(rows)
    denoise.to_csv(REPORTS / "stage1c_denoising.csv", index=False, float_format="%.4f")

    # ---- 2 & 3. do programs and coefficients transfer between lines? -------
    g1 = d[LINES[0]]["genes"][d[LINES[0]]["unique_mask"]]
    g2 = d[LINES[1]]["genes"][d[LINES[1]]["unique_mask"]]
    shared_g = np.array(sorted(set(g1) & set(g2)))
    gi = {ln: np.array([{g: i for i, g in enumerate(d[ln]["genes"])
                         if d[ln]["unique_mask"][i]}[g] for g in shared_g]) for ln in LINES}
    ok_p = {ln: set(d[ln]["perts"][d[ln]["ok"]]) for ln in LINES}
    shared_p = np.array(sorted(ok_p[LINES[0]] & ok_p[LINES[1]]))
    pi = {ln: np.array([{p: i for i, p in enumerate(d[ln]["perts"])}[p] for p in shared_p])
          for ln in LINES}
    print(f"\nshared: {len(shared_g)} genes, {len(shared_p)} perturbations")

    # A curated basis is the same object in both lines by construction, so its
    # only transfer question is whether the COEFFICIENTS agree -- measured the
    # same way, against the same within-line half-vs-half ceiling.
    from src.stage1p import all_sources
    from src.stage1q import pathway_matrix
    crows = []
    gmap_shared = {g: i for i, g in enumerate(shared_g)}
    for label, sets in all_sources().items():
        names, M = pathway_matrix(sets, gmap_shared, len(shared_g))
        if len(names) < 5:
            continue
        H = M                                   # sets x shared genes, row-normalised
        wf, wa, wb = {}, {}, {}
        for ln in LINES:
            t = d[ln]
            wf[ln] = coefficients(t["full"][np.ix_(pi[ln], gi[ln])], H)
            wa[ln] = coefficients(t["A"][np.ix_(pi[ln], gi[ln])], H)
            wb[ln] = coefficients(t["B"][np.ix_(pi[ln], gi[ln])], H)
        def med(X, Y):
            return float(np.median([abs(np.corrcoef(X[:, j], Y[:, j])[0, 1])
                                    for j in range(X.shape[1])
                                    if X[:, j].std() > 1e-12 and Y[:, j].std() > 1e-12]))
        within = np.mean([med(wa[ln], wb[ln]) for ln in LINES])
        cross = med(wf[LINES[0]], wf[LINES[1]])
        crows.append({"basis": label, "n_sets": len(names), "within_coef": within,
                      "cross_coef": cross,
                      "cross_over_ceiling": cross / within if within else np.nan})
        print(f"  curated {label:44s} {len(names):5d} sets  coef cross {cross:.3f} "
              f"vs within {within:.3f}  ({cross / within if within else float('nan'):.0%})")
    pd.DataFrame(crows).to_csv(REPORTS / "stage1c_curated_transfer.csv", index=False,
                               float_format="%.4f")

    trows = []
    for method in ("pca", "nmf"):
        for k in K_GRID:
            H, W = {}, {}
            within = {}
            for ln in LINES:
                t = d[ln]
                Yf = t["full"][np.ix_(pi[ln], gi[ln])]
                H[ln], _ = fit_basis(Yf, k, method)
                W[ln] = coefficients(Yf, H[ln])
                HA, _ = fit_basis(t["A"][np.ix_(pi[ln], gi[ln])], k, method)
                HB, _ = fit_basis(t["B"][np.ix_(pi[ln], gi[ln])], k, method)
                within[ln] = {
                    "basis": match_bases(HA, HB),
                    "coef": float(np.median([
                        abs(np.corrcoef(coefficients(t["A"][np.ix_(pi[ln], gi[ln])], HA)[:, j],
                                        coefficients(t["B"][np.ix_(pi[ln], gi[ln])], HA)[:, j])[0, 1])
                        for j in range(k)])),
                }
            cross_basis = match_bases(H[LINES[0]], H[LINES[1]])
            null = float(np.mean([match_bases(H[LINES[0]], H[LINES[1]], rng) for _ in range(5)]))
            # coefficients of BOTH lines in the SAME (K562) basis, so they are comparable
            Wk = coefficients(d[LINES[0]]["full"][np.ix_(pi[LINES[0]], gi[LINES[0]])], H[LINES[0]])
            Wr = coefficients(d[LINES[1]]["full"][np.ix_(pi[LINES[1]], gi[LINES[1]])], H[LINES[0]])
            cross_coef = float(np.median([abs(np.corrcoef(Wk[:, j], Wr[:, j])[0, 1])
                                          for j in range(k)]))
            ceil_b = np.mean([within[ln]["basis"] for ln in LINES])
            ceil_c = np.mean([within[ln]["coef"] for ln in LINES])
            trows.append({"method": method, "k": k,
                          "within_basis_K562": within[LINES[0]]["basis"],
                          "within_basis_RPE1": within[LINES[1]]["basis"],
                          "cross_basis": cross_basis, "permuted_null": null,
                          "cross_over_ceiling_basis": cross_basis / ceil_b if ceil_b else np.nan,
                          "within_coef_K562": within[LINES[0]]["coef"],
                          "within_coef_RPE1": within[LINES[1]]["coef"],
                          "cross_coef": cross_coef,
                          "cross_over_ceiling_coef": cross_coef / ceil_c if ceil_c else np.nan})
            print(f"  {method} k={k}: basis cross {cross_basis:.3f} vs within "
                  f"{ceil_b:.3f} (null {null:.3f}); coef cross {cross_coef:.3f} vs within {ceil_c:.3f}")
    transfer = pd.DataFrame(trows)

    denoise.to_csv(REPORTS / "stage1c_denoising.csv", index=False, float_format="%.4f")
    transfer.to_csv(REPORTS / "stage1c_transfer.csv", index=False, float_format="%.4f")
    best = denoise.dropna(subset=["k"]).sort_values("pdisc").iloc[0]
    summary = {
        "target": f"per-gene-centred level, shrinkage c={SHRINK:g}",
        "shared_genes": int(len(shared_g)), "shared_perturbations": int(len(shared_p)),
        "raw_pdisc": {ln: float(denoise[(denoise.line == ln) & denoise.k.isna()].pdisc.iloc[0])
                      for ln in LINES},
        "raw_r_full": {ln: float(denoise[(denoise.line == ln) & denoise.k.isna()].r_full.iloc[0])
                       for ln in LINES},
        "best_denoiser": {"line": best.line, "basis": best.basis, "k": int(best.k),
                          "pdisc": float(best.pdisc), "r_full": float(best.r_full)},
        "transfer": trows,
    }
    with open(REPORTS / "stage1c_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    print("\nwrote reports/stage1c_denoising.csv, stage1c_transfer.csv, stage1c_summary.json")


if __name__ == "__main__":
    main()
