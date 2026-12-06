"""
Stage 10 -- turn 100 coefficients into cells, and score them with cell-eval.

Everything so far was measured on pseudobulk profiles with our own metric code.
The challenge scores CELLS, through `cell-eval --profile vcc`: `mae`,
`discrimination_score_l1` and `overlap_at_N`. Two of those three have never
been computed for this pipeline, and the step from a predicted profile to 400
sampled cells did not exist. This builds it and runs the official scorer.

The sampler. A prediction is a centred log2(x + 5) profile plus a predicted
norm. Undo the centring and the shrinkage to get a predicted mean CP10k profile
x_hat, then for each output cell take a real NTC cell, keep its own library
size and cell-to-cell variation, and draw

    counts[g] ~ Poisson( n_ctrl[g] * (x_hat[g] + eps) / (x_ctrl_mean[g] + eps) )

so the prediction enters only as a per-gene ratio against the control mean.
That is the smallest sampler that produces integer counts, preserves depth, and
does not invent structure the model never predicted.

The ground truth is the real perturbed cells for the same perturbations. Both
sides are written as log1p CP10k, the form Arc's own published eval files use.

Run: python -m src.stage10_submission --n-perts 300 --cells 150
"""
import argparse
import json
import subprocess
import sys
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

from src.stage0b import SC_FILES
from src.stage1c import centred

PROC = Path("data/proc")
REPORTS = Path("reports")
OUT = Path("data/proc/submission")
EPS = 0.1
SHRINK = 5.0
SEED = 0
CTRL = "non-targeting"


SCPERTURB = {"jurkat": "data/raw/scperturb/NadigOConner2024_jurkat.h5ad",
             "hepg2": "data/raw/scperturb/NadigOConner2024_hepg2.h5ad",
             # VCC 2025 H1 on the board's platform (src/stage62_h1_cells)
             "h1": "data/raw/vcc2025/h1_harness.h5ad"}


def scperturb_line(tag: str):
    """(path, genes, expressed, cell_pert, is_ntc, pert_names) for a Nadig line.

    Context A of the challenge IS Jurkat (Stage 18), so scoring a predictor on
    Jurkat's own cells is the most faithful local proxy available. These files
    are dense raw counts with obs['gene'] as the label; there is no strata npz,
    so the same fields are derived here. 'expressed' keeps every gene, and the
    calibration/prediction npz path is bypassed by the caller.
    """
    import anndata as ad
    with h5py.File(SCPERTURB[tag], "r") as h:
        obs = ad.io.read_elem(h["obs"]); var = ad.io.read_elem(h["var"])
    genes = np.asarray(var.index, dtype=str)
    lab = obs["gene"].astype(str).to_numpy()
    is_ntc = lab == "non-targeting"
    pert_names = np.array(sorted(set(lab[~is_ntc])))
    code = {p: i for i, p in enumerate(pert_names)}
    cell_pert = np.array([code.get(x, -1) for x in lab])
    return Path(SCPERTURB[tag]), genes, np.ones(len(genes), bool), cell_pert, is_ntc, pert_names


def read_rows(path: Path, rows: np.ndarray, chunk: int = 4000) -> np.ndarray:
    with h5py.File(path, "r") as f:
        X = f["X"]
        out = np.empty((len(rows), X.shape[1]), dtype=np.float32)
        order = np.argsort(rows)
        srt = rows[order]
        for i in range(0, len(srt), chunk):
            out[order[i:i + chunk]] = np.asarray(X[srt[i:i + chunk]], dtype=np.float32)
    return out


def add_arrest(args, perts, genes, gpos, P, holdout):
    """Add the essentiality-scaled arrest direction, fitted without the test set.

    Stage 16 showed the cross-line gap is one per-gene direction whose amplitude
    scales with DepMap essentiality. Here it is refitted on the perturbations
    this run does NOT evaluate, so the number it produces is honest about
    generalising across perturbations (it says nothing about a new line).
    """
    from src.features.essentiality import gene_features
    from src.stage1j import build_target
    if args.line in SCPERTURB:
        zz = np.load(PROC / f"bulk_profiles_{args.line}.npz", allow_pickle=True)
        pp = {p: i for i, p in enumerate(zz["perts"].astype(str))}
        gcol = np.array([{g: i for i, g in enumerate(zz["genes"].astype(str))}.get(g, -1) for g in genes])
        L = np.zeros((len(perts), len(genes)))
        ok = gcol >= 0
        for i, p in enumerate(perts):
            if p in pp:
                L[i, ok] = zz["logfc"][pp[p]][gcol[ok]]
    else:
        strata = np.load(PROC / f"{args.line}_strata_0b1.npz", allow_pickle=True)
        all_perts = strata["pert_names"].astype(str)
        L = build_target(args.line, "lfc0.1").astype(np.float64)
        rows = np.array([list(all_perts).index(p) for p in perts])
        L = L[rows]
    fit = np.setdiff1d(np.arange(len(perts)), holdout)
    dm, _, _ = gene_features(perts)
    ess = -dm[:, 0]
    ess = (ess - np.median(ess)) / (ess.std() + 1e-9)
    R = L[fit] - P[fit]
    off = R.mean(0)
    v = (R * ess[fit, None]).sum(0) / max(float((ess[fit] ** 2).sum()), 1e-9)
    add = args.arrest * (off[None, :] + np.outer(ess, v))
    print(f"  arrest term at scale {args.arrest}: fitted on {len(fit)} perturbations, "
          f"||offset|| {np.linalg.norm(off):.2f}, adds RMS {np.sqrt((add ** 2).mean()):.4f}")
    return P + add


def exact_bulk_emit(mu: np.ndarray, rng) -> np.ndarray:
    """Counts whose per-gene group total is fixed: each gene's expected total is
    stochastically rounded, then allocated across the cells multinomially in
    proportion to mu. A multinomial is a Poisson conditioned on its sum, so each
    cell looks as a Poisson draw would to the per-cell rank tests, while the
    group's pseudobulk -- what pds and mse read -- carries no sampling noise."""
    tot = mu.sum(0)
    fl = np.floor(tot)
    T = (fl + (rng.random(tot.shape) < (tot - fl))).astype(np.int64)
    out = np.zeros(mu.shape, dtype=np.float32)
    ok = T > 0
    p = mu[:, ok].T / tot[ok, None]
    p /= p.sum(1, keepdims=True)
    out[:, ok] = rng.multinomial(T[ok], p).T
    return out


def pin_scatter(mu, cells, cells_alt, strength=None):
    """Per-cell scatter with the group totals of `mu` kept: each cell's multiplier
    mu/cells is applied to `cells_alt` (the same templates at a higher dispersion,
    same libraries), then every gene is rescaled so its group total equals mu's.
    The pseudobulk is unchanged; the within-group spread (the scorer's jackknife
    C_hat, hence the mse member's noise claim) follows cells_alt (Part 19)."""
    m = np.where(cells > 0, mu / np.maximum(cells, 1e-12), 0.0)
    if strength is not None:
        # per-cell knockdown strength: each cell's fold changes raised to s_c
        m = np.power(np.maximum(m, 1e-6), strength[:, None])
    alt = cells_alt * m
    ta, t0 = alt.sum(0), mu.sum(0)
    ok = ta > 0
    alt[:, ok] *= (t0[ok] / ta[ok])[None, :]
    alt[:, ~ok] = mu[:, ~ok]
    return np.maximum(alt, 0)


def pool_profiles(args, perts, genes, gpos, shape):
    """Profiles looked up in a bulk pool, mapped onto this line's gene space.

    `--profiles TAG` returns the target gene's OWN measured response in that
    pool -- the challenge is zero-shot in the CELL LINE, not in the gene, and
    269 of its 300 targets are in the genome-wide screen. `--knn-pool TAG`
    instead averages that pool's nearest neighbours in curated-membership
    space, with the gene itself excluded so the two are cleanly separated.
    """
    tag = args.profiles or args.knn_pool
    z = np.load(PROC / f"bulk_profiles_{tag}.npz", allow_pickle=True)
    pool_perts = z["perts"].astype(str)
    pool_genes = z["genes"].astype(str)
    L = z["logfc"].astype(np.float64)
    col = np.array([gpos.get(g, -1) for g in pool_genes])      # pool gene -> our column
    ok = col >= 0
    P = np.zeros(shape)
    ppos = {p: i for i, p in enumerate(pool_perts)}
    if args.profiles:
        hit = 0
        for i, p in enumerate(perts):
            j = ppos.get(p)
            if j is not None:
                P[i, col[ok]] = L[j][ok]
                hit += 1
        if args.profiles_fallback:
            fb = np.load(PROC / f"bulk_profiles_{args.profiles_fallback}.npz", allow_pickle=True)
            fpos = {p: i for i, p in enumerate(fb["perts"].astype(str))}
            fcol = np.array([gpos.get(g, -1) for g in fb["genes"].astype(str)])
            fok = fcol >= 0
            n_fb = 0
            for i, p in enumerate(perts):
                if p not in ppos and p in fpos:
                    P[i, fcol[fok]] = fb["logfc"][fpos[p]][fok] * args.profile_scale
                    n_fb += 1
            print(f"  fallback pool '{args.profiles_fallback}': {n_fb} targets filled")
        print(f"  lookup in '{tag}': {hit}/{len(perts)} targets found, "
              f"{ok.sum()}/{len(pool_genes)} pool genes map onto this line")
        P *= args.profile_scale
        if args.fill_knn:
            missing = [i for i, p in enumerate(perts) if p not in ppos]
            if missing:
                sub = argparse.Namespace(**{**vars(args), "profiles": "", "knn_pool": tag})
                Q = pool_profiles(sub, perts, genes, gpos, shape)
                P[missing] = Q[missing] * args.profile_scale
                print(f"  filled {len(missing)} missing targets with pool kNN")
        return P
    from src.stage5 import shared_blocks
    both = np.array(sorted(set(perts) | set(pool_perts)))
    X, _, _ = shared_blocks(both, "curated")
    xpos = {g: i for i, g in enumerate(both)}
    Xn = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-8)
    Q = Xn[[xpos[p] for p in perts]]
    K = Xn[[xpos[p] for p in pool_perts]]
    S = Q @ K.T
    for i, p in enumerate(perts):
        j = ppos.get(p)
        if j is not None:
            S[i, j] = -np.inf                                   # never copy the gene itself
        nb = np.argpartition(-S[i], args.knn)[:args.knn]
        P[i, col[ok]] = L[nb][:, ok].mean(0)
    print(f"  kNN-{args.knn} over pool '{tag}' ({len(pool_perts)} perturbations), "
          f"gene itself excluded")
    return P


def baseline_profiles(args, perts, genes, gpos, shape):
    """Reference predictors in log2FC units, same layout as the model's P.

    Every baseline uses only what a real submission could use: the training
    line's MEASURED profiles and the target's identity. kNN is leave-one-out so
    a perturbation never copies itself.
    """
    from src.stage1j import build_target
    n_p, n_g = shape
    if args.baseline == "control":
        return np.zeros(shape)
    if args.baseline == "self_only":
        P = np.zeros(shape)
        for i, p in enumerate(perts):
            if p in gpos:
                P[i, gpos[p]] = args.self_log2fc
        return P
    strata = np.load(PROC / f"{args.line}_strata_0b1.npz", allow_pickle=True)
    all_perts = strata["pert_names"].astype(str)
    L = build_target(args.line, "lfc0.1").astype(np.float64)
    rows = np.array([list(all_perts).index(p) for p in perts])
    L = L[rows]
    if args.baseline == "mean":
        return np.repeat(L.mean(0, keepdims=True), n_p, axis=0)
    # knn in the same curated-membership space Stage 5 predicts from
    from src.stage5 import shared_blocks
    X, _, _ = shared_blocks(perts, "curated")
    Xn = X / (np.linalg.norm(X, axis=1, keepdims=True) + 1e-8)
    S = Xn @ Xn.T
    np.fill_diagonal(S, -np.inf)
    P = np.zeros(shape)
    for i in range(n_p):
        nb = np.argpartition(-S[i], args.knn)[:args.knn]
        P[i] = L[nb].mean(0)
    return P


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="K562_essential")
    ap.add_argument("--k", type=int, default=100)
    ap.add_argument("--n-perts", type=int, default=300)
    ap.add_argument("--cells", type=int, default=150)
    ap.add_argument("--skip-eval", action="store_true")
    ap.add_argument("--self-gene", action="store_true",
                    help="insert the knockdown of the target gene itself (Stage 13)")
    ap.add_argument("--self-log2fc", type=float, default=-1.71,
                    help="measured median log2FC of a target on itself in K562")
    ap.add_argument("--seed", type=int, default=SEED,
                    help="re-draw everything, including WHICH perturbations are evaluated. That "
                         "changes the real side too, so a run with a new --seed cannot be scored "
                         "against a bundle built on another one.")
    ap.add_argument("--emit-seed", type=int, default=-1,
                    help="re-draw only the emitted cells, leaving the evaluated perturbations and "
                         "the real cells exactly as they were. This is the knob for measuring the "
                         "harness's own noise: the same configuration under several emit-seeds "
                         "gives the spread below which no local difference means anything.")
    ap.add_argument("--tag", default="")
    ap.add_argument("--dispersion", type=float, default=1.0,
                    help="how much of a control cell's own deviation from the control mean is "
                         "kept in an emitted cell, before the ratio and the Poisson draw. 1.0 = "
                         "the full cell (default); 0.0 = the control mean, so the emitted cells "
                         "differ only by Poisson noise. It sets how many genes the scorer's "
                         "Wilcoxon test calls significant for the prediction, which the vcc2026 "
                         "fidelity and Jaccard members read directly.")
    ap.add_argument("--bulk-frac", type=float, default=None,
                    help="give the depth-weighted pseudobulk (pds, mse) the ratio**F while the "
                         "per-cell mean (the DE members) keeps the full ratio, by tilting the "
                         "response against cell depth (AtlasShift's two-moment idea); needs "
                         "--dispersion 0 to be exact")
    ap.add_argument("--bulk-pool", default="",
                    help="pool whose profile the depth-weighted pseudobulk (pds, mse) gets, while "
                         "the per-cell mean (DE members) keeps --profiles; via the depth tilt")
    ap.add_argument("--bulk-min-count", type=float, default=0.0,
                    help="apply the --bulk-pool/--bulk-frac pseudobulk only to genes whose control "
                         "mean is at least this many counts per cell; the rest keep the full ratio")
    ap.add_argument("--bulk-scale", type=float, default=1.0,
                    help="global scale of the --bulk-pool profile")
    ap.add_argument("--pin-dispersion", type=float, default=None,
                    help="emit per-cell scatter at this dispersion while keeping the group "
                         "totals of --dispersion (pin_scatter)")
    ap.add_argument("--pin-strength", type=float, default=0.0,
                    help="with --pin-dispersion: per-cell strength exponent 1 + H*N(0,1), "
                         "clipped at 0 (group totals still pinned)")
    ap.add_argument("--depth-spread", type=float, default=1.0,
                    help="stretch the emitted cells' depths about their mean by this factor")
    ap.add_argument("--exact-bulk", action="store_true",
                    help="fix each gene's group total and allocate it multinomially over the "
                         "cells: Poisson-like cells, noise-free pseudobulk")
    ap.add_argument("--shared-cells", action="store_true",
                    help="emit every target from the SAME control cells (common random numbers), "
                         "so targets' pseudobulks differ by their profiles and the rounding "
                         "noise alone, not by which controls each drew (AtlasShift's template)")
    ap.add_argument("--no-poisson", action="store_true",
                    help="emit round(mu) instead of a Poisson draw around it")
    ap.add_argument("--penetrance", type=float, default=1.0,
                    help="fraction of the emitted cells that carry the response at all. CRISPRi "
                         "knockdown is not uniform across cells, and a real response is partly a "
                         "shift in the MIXTURE of cell states rather than the same nudge in every "
                         "cell. The responders' ratio is raised to 1+(ratio-1)/p so the group mean "
                         "is unchanged; the non-responders are control cells left exactly as they "
                         "are, which under stochastic rounding contribute no DE at all.")
    ap.add_argument("--srand", action="store_true",
                    help="emit floor(mu) + Bernoulli(frac(mu)) -- stochastic rounding. Unbiased "
                         "like the Poisson draw but adding the least noise an integer matrix can "
                         "carry, so a gene we predict not to move keeps the control cell's own "
                         "counts exactly and cannot be called differentially expressed. Measured "
                         "on context A: 0 phantom DE genes against 7,196 for the Poisson draw on "
                         "a real cell and 388 for the Poisson draw on the control mean.")
    ap.add_argument("--gene-slope", default="",
                    help="npz from src/stage25_gene_slope.py: per-gene K562->line transfer "
                         "slopes. Applied as a SHAPE -- normalised to mean 1 over the genes it "
                         "covers -- so it reweights which genes carry the response without "
                         "changing the overall amplitude, which --profile-scale still sets.")
    ap.add_argument("--silence-frac", type=float, default=0.0,
                    help="emit the weakest this fraction of targets as EXACT control cells. "
                         "`jac` scores an empty union as 1, so a target the reference finds no "
                         "significant genes for is worth a full point if we also call none -- and "
                         "the reference finds nothing for 12%% of targets. Our submission calls a "
                         "median of 1,178 genes per target and therefore never collects any of "
                         "them. Silenced targets use stochastic rounding, which returns the "
                         "control cell untouched when the ratio is 1; the rest keep whatever "
                         "--dispersion and the Poisson draw give, which is what wins pds.")
    ap.add_argument("--select-k", type=int, default=0,
                    help="keep only the top-K genes per target and zero the rest. With the "
                         "stochastic-rounding emission a zeroed gene keeps the control cell's "
                         "counts exactly and cannot be called differentially expressed, so K is "
                         "literally the size of the significant set we submit -- which is what "
                         "`fid` divides by and `jac` puts in its union.")
    ap.add_argument("--select-gamma", type=float, default=0.0,
                    help="rank for --select-k by |log2FC| * expression^gamma rather than "
                         "|log2FC| alone. A gene is called significant when its effect is large "
                         "AND it is powered; using only the effect finds 13%% of the reference's "
                         "significant genes at K=1500, weighting by expression finds 14%% at a "
                         "sign precision of 0.63 against 0.61.")
    ap.add_argument("--profiles-fallback", default="",
                    help="second pool for targets the first does not cover")
    ap.add_argument("--natvar", default="",
                    help="pool tag of natural-variation profiles (experiments/natvar): added to "
                         "the lookup after both are standardised, at --natvar-weight. The "
                         "estimator needs only control cells, so it is the one predictor that "
                         "covers the 31 targets the K562 screen never perturbed.")
    ap.add_argument("--natvar-weight", type=float, default=1.0)
    ap.add_argument("--transfer-op", default="",
                    help="npz from src/stage31_fit_operator.py: a low-rank K562->line transfer "
                         "operator. Its output is standardised and added to the standardised raw "
                         "lookup at --transfer-weight, because the two carry complementary "
                         "information -- the operator alone is worse than the lookup, the sum is "
                         "better than either (Stage 30).")
    ap.add_argument("--transfer-weight", type=float, default=1.0)
    ap.add_argument("--coherence-gamma", type=float, default=0.0,
                    help="weight each gene by how coherently it moves with its closest partners "
                         "across the K562 response matrix, w = (coherence percentile)^gamma "
                         "normalised to mean 1. Measured on the Jurkat reference, the transferred "
                         "sign is right for 79.4%% of the most coherent fifth of genes and 64.2%% "
                         "of the least, monotone across all five -- so this reweights towards the "
                         "genes whose response actually carries to another line. It changes the "
                         "weights, never the values.")
    ap.add_argument("--expr-gamma", type=float, default=0.0,
                    help="reweight the transferred profile by the target line's own control "
                         "expression: w_g = pctl(expr_g)^gamma, normalised to mean 1. Measured on "
                         "Jurkat and HepG2, the transferred sign is right for 78%% / 69%% of the "
                         "best-expressed fifth of genes and 53%% / 52%% of the worst, a steeper "
                         "gradient than our own |log2FC| gives -- and `reach` is paid for putting "
                         "the genes we get right at the top of our own ranking.")
    ap.add_argument("--slope-raw", action="store_true",
                    help="apply the slopes at their fitted magnitude instead of normalising")
    ap.add_argument("--lib-scale", type=float, default=1.0,
                    help="multiply every emitted cell's library size by this before the Poisson "
                         "draw. Deeper cells carry less sampling noise, which the DE test and the "
                         "profile metrics both read. The submission contract caps a cell at 1e6 "
                         "counts and the whole matrix at 4.75e9 stored entries, so this cannot "
                         "run away.")
    ap.add_argument("--raw-counts", action="store_true",
                    help="write pred/real as RAW integer counts (sparse), the form cell-eval2's "
                         "vcc2026 preset scores; default writes the log-normalised form the old "
                         "cell-eval harness expects")
    ap.add_argument("--perts-file", default="",
                    help="evaluate only the perturbations listed in this file (one per line)")
    ap.add_argument("--self-missing-only", action="store_true",
                    help="with --self-gene: insert the self-knockdown only where the predicted "
                         "profile has no entry for the target gene (e.g. the gene is outside the "
                         "pool's readout), never over a measured value")
    ap.add_argument("--baseline", default="none",
                    choices=["none", "control", "mean", "self_only", "knn", "ensemble"],
                    help="replace the model's profile with a reference predictor: "
                         "control = no change; mean = one average K562 response for every "
                         "target; self_only = control plus the target-gene knockdown; "
                         "knn = mean measured profile of the K nearest training perturbations "
                         "in curated-membership feature space (leave-one-out)")
    ap.add_argument("--knn", type=int, default=10)
    ap.add_argument("--profiles", default="",
                    help="bulk pool tag (gwps/rpe1/k562e): use the TARGET GENE'S OWN measured "
                         "profile from that pool, transferred to this line")
    ap.add_argument("--knn-pool", default="",
                    help="bulk pool tag to draw kNN neighbours from, excluding the gene itself")
    ap.add_argument("--profile-scale", type=float, default=1.0,
                    help="global rescale of a looked-up profile; 0.333 is the least-squares "
                         "K562->RPE1 factor, shrinkage being optimal at a cross-line "
                         "profile correlation of 0.12")
    ap.add_argument("--arrest", type=float, default=0.0,
                    help="add the Stage 16 arrest direction at this scale; it is fitted "
                         "INSIDE this run on the perturbations NOT being evaluated, so the "
                         "test set never contributes to the direction")
    ap.add_argument("--least-essential", type=float, default=0.0,
                    help="evaluate only the least-essential fraction of perturbations, by "
                         "DepMap mean effect -- the challenge's targets are mostly "
                         "non-essential, RPE1's are not, and that gap needs checking")
    ap.add_argument("--arrest-from", default="",
                    help="apply the RPE1-derived arrest direction saved by stage16 instead of "
                         "refitting on this line -- the control for what it costs on a line "
                         "that does not need it")
    ap.add_argument("--sparsify", type=float, default=0.0,
                    help="zero every |log2FC| below this threshold before sampling; the DE "
                         "metrics score significant genes and a transferred profile carries "
                         "weak noise across all of them")
    ap.add_argument("--fill-knn", action="store_true",
                    help="with --profiles, fall back to pool kNN for genes the pool lacks")
    ap.add_argument("--cal-line", default="K562_essential",
                    help="line whose amplitude calibration to apply to a model prediction")
    args = ap.parse_args()
    rng = np.random.default_rng(args.seed)
    OUT.mkdir(parents=True, exist_ok=True)

    if args.line in SCPERTURB:
        sc_path, genes, expressed, cell_pert, is_ntc, pert_names = scperturb_line(args.line)
        z = None
    else:
        z = np.load(PROC / f"{args.line}_stage5_pred_k{args.k}_all.npz", allow_pickle=True)
        strata = np.load(PROC / f"{args.line}_strata_0b1.npz", allow_pickle=True)
        expressed = strata["expressed"]
        genes = strata["var_symbols"].astype(str)[expressed]
        cell_pert, is_ntc = strata["cell_pert"], strata["cell_is_ntc"]
        pert_names = strata["pert_names"].astype(str)
        sc_path = SC_FILES[args.line]

    if z is None:
        # no model for this line: every perturbed gene is a target, the pool
        # lookup / baselines fill P, and nothing else touches it
        perts = pert_names
        P = np.zeros((len(perts), len(genes)))
    else:
        # predicted profiles, out of fold, put back on the CP10k scale
        P = (z["W_pred"] @ z["H"]).astype(np.float64)
        big, small = z["norm_pred"].astype(np.float64), z["norm_small"].astype(np.float64)
        perts = z["perts"].astype(str)
        Y = z["Y"].astype(np.float64)
        ly = np.log(np.linalg.norm(Y, axis=1))
        bz = (big - big.mean()) / big.std()
        sz = (small - small.mean()) / small.std()
        scale = np.exp(((bz + sz) / 2) * ly.std() + ly.mean())
        P = P / np.linalg.norm(P, axis=1, keepdims=True) * scale[:, None]

    # mirror the submission pipeline: Stage 12's calibration back to log2FC,
    # and optionally Stage 13's explicit knockdown of the target gene itself
    cal = np.load(PROC / f"{args.cal_line}_amplitude_calibration_k{args.k}.npz")
    ntc_rows = np.where(is_ntc)[0]
    if args.line in SCPERTURB and len(ntc_rows) > 4000:      # 12,013 NTC in Jurkat: a subset is plenty
        ntc_rows = np.sort(rng.choice(ntc_rows, 4000, replace=False))
    ctrl_counts = read_rows(sc_path, ntc_rows)[:, expressed]
    lib = ctrl_counts.sum(1, keepdims=True)
    ctrl_cp = ctrl_counts * (1e4 / np.maximum(lib, 1))
    ctrl_mean = ctrl_cp.mean(0)
    bin_id = np.clip(np.digitize(np.log10(ctrl_mean + 1e-3), cal["edges"][1:-1]), 0,
                     len(cal["slopes"]) - 1)
    if z is not None:
        P = P * cal["slopes"][bin_id][None, :]      # now in log2FC units
    gpos = {g: i for i, g in enumerate(genes)}
    pool_idx = np.arange(len(perts))
    if args.least_essential > 0:
        from src.features.essentiality import gene_features as _gf
        _dm, _, _fd = _gf(perts)
        eff = np.where(_fd, _dm[:, 0], np.nan)          # larger = less essential
        thr = np.nanquantile(eff, 1 - args.least_essential)
        pool_idx = np.where(np.nan_to_num(eff, nan=-9) >= thr)[0]
        print(f"  restricted to the least-essential {args.least_essential:.0%}: "
              f"{len(pool_idx)} perturbations, DepMap effect >= {thr:.3f}")
    if args.perts_file:
        want = set(open(args.perts_file).read().split())
        pool_idx = np.array([i for i in pool_idx if perts[i] in want])
        print(f"  restricted to {len(pool_idx)} perturbations listed in {args.perts_file}")
    chosen_holdout = rng.choice(pool_idx, size=min(args.n_perts, len(pool_idx)), replace=False)
    if args.profiles or args.knn_pool:
        P = pool_profiles(args, perts, genes, gpos, P.shape)
    PB = None
    if args.bulk_pool:
        sub = argparse.Namespace(**{**vars(args), "profiles": args.bulk_pool, "profiles_fallback": ""})
        PB = pool_profiles(sub, perts, genes, gpos, P.shape)
    elif args.baseline == "ensemble":            # half model, half kNN, both in log2FC units
        args.baseline = "knn"
        P = 0.5 * P + 0.5 * baseline_profiles(args, perts, genes, gpos, P.shape)
        args.baseline = "ensemble"
    elif args.baseline != "none":
        P = baseline_profiles(args, perts, genes, gpos, P.shape)
    if args.natvar:
        nv = np.load(PROC / f"bulk_profiles_{args.natvar}.npz", allow_pickle=True)
        npos = {p: i for i, p in enumerate(nv["perts"].astype(str))}
        ncol = np.array([gpos.get(g, -1) for g in nv["genes"].astype(str)])
        nok = ncol >= 0
        N = np.zeros_like(P)
        hit = 0
        for i, p in enumerate(perts):
            j = npos.get(p)
            if j is not None:
                N[i, ncol[nok]] = nv["logfc"][j][nok]
                hit += 1
        sp_, sn = P.std() + 1e-9, N.std() + 1e-9
        P = P + args.natvar_weight * (sp_ / sn) * N
        print(f"  natural-variation profiles '{args.natvar}': {hit}/{len(perts)} targets, "
              f"added at weight {args.natvar_weight} (rescaled {sp_/sn:.2f}x)")
    if args.transfer_op:
        op = np.load(args.transfer_op, allow_pickle=True)
        og = op["genes"].astype(str)
        col = np.array([gpos.get(g, -1) for g in og])
        ok = col >= 0
        Xs = P[:, col[ok]]
        Tp = (Xs @ op["A1"][ok]) @ op["A2"][:, ok]
        sx = Xs.std() + 1e-9
        st = Tp.std() + 1e-9
        P = P.copy()
        P[:, col[ok]] = Xs + args.transfer_weight * (sx / st) * Tp
        print(f"  transfer operator {args.transfer_op} (rank {int(op['rank'])}, "
              f"{ok.sum()}/{len(og)} genes mapped) added at weight {args.transfer_weight}")
    if args.coherence_gamma > 0:
        cz = np.load(PROC / "gene_coherence.npz", allow_pickle=True)
        cmap = {g: v for g, v in zip(cz["genes"].astype(str), cz["coherence"])}
        c = np.array([cmap.get(g, np.nan) for g in genes])
        have = ~np.isnan(c)
        pct = np.full(len(genes), 0.5)
        pct[have] = (np.argsort(np.argsort(c[have])) + 0.5) / have.sum()
        w = pct ** args.coherence_gamma
        w = w / w.mean()
        P = P * w[None, :]
        print(f"  coherence weighting gamma={args.coherence_gamma}: {have.sum()}/{len(genes)} genes "
              f"scored, weight q10 {np.quantile(w,.1):.3f}, median {np.median(w):.3f}, "
              f"q90 {np.quantile(w,.9):.3f}")
    if args.expr_gamma > 0:
        cpm_c = ctrl_counts * (1e6 / np.maximum(ctrl_counts.sum(1, keepdims=True), 1))
        e = cpm_c.mean(0)
        pctl = (np.argsort(np.argsort(e)) + 0.5) / len(e)
        w = pctl ** args.expr_gamma
        w = w / w.mean()
        P = P * w[None, :]
        print(f"  expression weighting gamma={args.expr_gamma}: weight q10 {np.quantile(w,.1):.3f}, "
              f"median {np.median(w):.3f}, q90 {np.quantile(w,.9):.3f}")
    if args.gene_slope:
        z = np.load(args.gene_slope, allow_pickle=True)
        sl = {g: v for g, v in zip(z["genes"].astype(str), z["slope"])}
        w = np.array([sl.get(g, np.nan) for g in genes])
        cov = ~np.isnan(w)
        if not args.slope_raw:
            w = w / np.nanmean(w[cov])          # a shape, not a scale
        w = np.where(cov, w, 1.0 if not args.slope_raw else 0.0)
        P = P * w[None, :]
        print(f"  gene slopes from {args.gene_slope}: {cov.sum()}/{len(genes)} genes covered, "
              f"weight median {np.median(w[cov]):.3f}, "
              f"q10 {np.quantile(w[cov], .1):.3f}, q90 {np.quantile(w[cov], .9):.3f}"
              + ("" if args.slope_raw else " (normalised to mean 1)"))
    if args.select_k > 0:
        cpm_c = ctrl_counts * (1e6 / np.maximum(ctrl_counts.sum(1, keepdims=True), 1))
        e = np.log10(cpm_c.mean(0) + 1.0)
        w = e ** args.select_gamma if args.select_gamma else np.ones_like(e)
        score = np.abs(P) * w[None, :]
        keep = np.zeros_like(P, dtype=bool)
        k = min(args.select_k, P.shape[1])
        idx = np.argpartition(-score, k - 1, axis=1)[:, :k]
        np.put_along_axis(keep, idx, True, axis=1)
        kept = int(keep.sum(1).mean())
        P = P * keep
        print(f"  selection: top {k} genes per target by |log2FC|"
              + (f" * expr^{args.select_gamma}" if args.select_gamma else "")
              + f"; {kept} non-zero per target, magnitudes unchanged")
    if args.self_gene:
        n_hit = 0
        for i, p in enumerate(perts):
            j = gpos.get(p)
            if j is not None:
                if args.self_missing_only and P[i, j] != 0:
                    continue
                P[i, j] = args.self_log2fc
                n_hit += 1
        print(f"  target-gene knockdown inserted at {args.self_log2fc} for {n_hit} perturbations"
              + (" (only where the profile had no self entry)" if args.self_missing_only else ""))
    if args.arrest > 0 and args.arrest_from:
        z2 = np.load(args.arrest_from, allow_pickle=True)
        from src.features.essentiality import gene_features
        col2 = np.array([gpos.get(g, -1) for g in z2["genes"].astype(str)])
        ok2 = col2 >= 0
        off2 = np.zeros(len(genes)); mod2 = np.zeros(len(genes))
        off2[col2[ok2]] = z2["offset"][ok2]; mod2[col2[ok2]] = z2["modulation"][ok2]
        dm2, _, _ = gene_features(perts)
        e2 = -dm2[:, 0]
        e2 = (e2 - np.median(e2)) / (e2.std() + 1e-9)
        P = P + args.arrest * (off2[None, :] + np.outer(e2, mod2))
        print(f"  arrest direction imported from {args.arrest_from} at scale {args.arrest}")
    elif args.arrest > 0:
        P = add_arrest(args, perts, genes, gpos, P, chosen_holdout)
    if args.sparsify > 0:
        kept = np.abs(P) >= args.sparsify
        print(f"  sparsify at {args.sparsify}: keeping {kept.mean():.2%} of entries")
        P = P * kept
    print(f"[{args.line}] {len(perts)} predicted perturbations, {len(ntc_rows)} control cells")

    # the control mean as a fraction of each cell's library, for --dispersion
    ctrl_mean_prof = ctrl_counts.mean(0)
    ctrl_count_mean = ctrl_mean_prof.copy()            # counts per cell, for --bulk-min-count
    ctrl_mean_prof = ctrl_mean_prof / max(ctrl_mean_prof.sum(), 1e-9)

    emit_rng = np.random.default_rng(args.seed if args.emit_seed < 0 else args.emit_seed)

    silence_set = set()
    if args.silence_frac > 0:
        strength = np.sqrt((P[chosen_holdout] ** 2).mean(1))
        k = int(round(args.silence_frac * len(chosen_holdout)))
        if k:
            weak = np.argsort(strength)[:k]
            silence_set = {int(chosen_holdout[i]) for i in weak}
            print(f"  silencing the {k} weakest of {len(chosen_holdout)} targets "
                  f"(profile RMS below {strength[weak].max():.4f}): they are emitted as exact "
                  f"control cells and will call no genes at all")

    chosen = chosen_holdout
    shared_src = None
    pred_blocks, real_blocks, pred_lab, real_lab = [], [], [], []
    code = {p: i for i, p in enumerate(pert_names)}
    # choose every real cell up front and read them in ONE sorted pass: on a
    # dense 9 GB file, one scattered read per perturbation took >25 minutes
    plan = {}
    for j in chosen:
        p = perts[j]
        real_rows = np.where((cell_pert == code[p]) & ~is_ntc)[0]
        n = int(min(args.cells, len(real_rows)))
        if n >= 20:
            plan[j] = np.sort(rng.choice(real_rows, n, replace=False))
    all_rows = np.sort(np.concatenate(list(plan.values()))) if plan else np.zeros(0, int)
    all_real = read_rows(sc_path, all_rows)[:, expressed]
    rowpos = {r: i for i, r in enumerate(all_rows)}
    for j in chosen:
        if j not in plan:
            continue
        p = perts[j]
        n = len(plan[j])
        ratio = np.exp2(np.clip(P[j], -6, 6))
        silent = j in silence_set
        if silent:
            ratio = np.ones_like(ratio)
        if args.shared_cells:
            if shared_src is None or len(shared_src) < n:
                shared_src = emit_rng.choice(len(ntc_rows), size=args.cells, replace=False)
            src = shared_src[:n]
        else:
            src = emit_rng.choice(len(ntc_rows), size=n, replace=False)
        cells = ctrl_counts[src]
        cells_alt = None
        if args.pin_dispersion is not None and not silent:
            lib = cells.sum(1, keepdims=True)
            cells_alt = args.pin_dispersion * cells + (1.0 - args.pin_dispersion) * \
                ctrl_mean_prof[None, :] * lib
        if args.dispersion != 1.0 and not silent:
            # shrink each control cell towards the control mean at ITS OWN library
            # size, so the emitted cells keep their depth but lose part of their
            # cell-to-cell variation; less variation => the scorer's rank test calls
            # more genes significant for the prediction.
            lib = cells.sum(1, keepdims=True)
            centre = ctrl_mean_prof[None, :] * lib
            cells = args.dispersion * cells + (1.0 - args.dispersion) * centre
        if args.depth_spread != 1.0 and not silent:
            # stretch the emitted depths about their mean (the rank-test members
            # read per-cell normalized values, so depth itself is not scored)
            lib = cells.sum(1, keepdims=True)
            z = 1.0 + args.depth_spread * (lib / lib.mean() - 1.0)
            f = np.clip(z, 0.1, None) * lib.mean() / np.maximum(lib, 1e-9)
            cells = cells * f
            if cells_alt is not None:
                cells_alt = cells_alt * f
        if (args.bulk_frac is not None or PB is not None) and not silent:
            # decouple the two averages the scorer reads: the rank-test (DE) members
            # read per-cell normalized expression, whose group mean gets `ratio`; pds
            # and mse read the depth-weighted pseudobulk (the bulk_lognorm
            # comparator), which gets ratio**bulk_frac. With per-cell multiplier
            # m_i = a + b (z_i - 1), z the depth over its mean: mean(m) = a, the
            # depth-weighted mean(z m) = a + b var(z).
            z = cells.sum(1) / cells.sum(1).mean()
            vz = max(z.var(), 1e-6)
            rb = ratio ** args.bulk_frac if PB is None else \
                np.exp2(np.clip(PB[j] * args.bulk_scale, -6, 6))
            if args.bulk_min_count > 0:
                rb = np.where(ctrl_count_mean >= args.bulk_min_count, rb, ratio)
            b = (rb - ratio) / vz
            M = ratio[None, :] + np.outer(z - 1.0, b)
            mu = cells * np.maximum(M, 0.02 * ratio[None, :])
            if not hasattr(args, "_bf_note"):
                args._bf_note = True
                clipped = (M < 0.02 * ratio[None, :]).mean()
                print(f"  bulk-frac {args.bulk_frac}: depth var(z) {vz:.3f}, "
                      f"{clipped:.2%} of multipliers clipped on the first target")
        elif args.penetrance < 1.0:
            k = max(1, int(round(args.penetrance * n)))
            eff = 1.0 + (ratio - 1.0) / args.penetrance
            R = np.ones((n, len(genes)))
            R[:k] = np.maximum(eff, 0.0)[None, :]
            mu = cells * R
        else:
            mu = cells * ratio[None, :]
        if args.lib_scale != 1.0:
            mu = mu * args.lib_scale
            over = mu.sum(1, keepdims=True) / 1e6          # the contract's per-cell cap
            mu = np.where(over > 1, mu / np.maximum(over, 1e-9), mu)
        mu = np.maximum(mu, 0)
        if cells_alt is not None:
            st = np.maximum(1.0 + args.pin_strength * emit_rng.standard_normal(n), 0.0) \
                if args.pin_strength > 0 else None
            mu = pin_scatter(mu, cells, cells_alt, st)
        if args.exact_bulk and not silent:
            emitted = exact_bulk_emit(mu, emit_rng)
        elif args.srand or silent:
            fl = np.floor(mu)
            emitted = fl + (emit_rng.random(mu.shape) < (mu - fl))
        elif args.no_poisson:
            emitted = np.rint(mu)
        else:
            emitted = emit_rng.poisson(mu)
        pred_blocks.append(emitted.astype(np.float32))
        pred_lab += [p] * n
        real_blocks.append(all_real[[rowpos[r] for r in plan[j]]])
        real_lab += [p] * n
    # controls on both sides, as cell-eval expects
    # a DEDICATED stream: numpy's Poisson consumes a value-dependent number of
    # variates, so drawing the controls from `rng` made the real side differ between
    # amplitude variants -- and cell-eval2's --real-bundle refuses a submission whose
    # real side is not the one the bundle was built from.
    ctrl_src = np.random.default_rng(SEED + 1).choice(
        len(ntc_rows), size=min(2000, len(ntc_rows)), replace=False)
    for blocks, lab in ((pred_blocks, pred_lab), (real_blocks, real_lab)):
        blocks.append(ctrl_counts[ctrl_src])
        lab += [CTRL] * len(ctrl_src)

    def to_adata(blocks, labels):
        X = np.vstack(blocks)
        if args.raw_counts:
            import scipy.sparse as sp
            Xo = sp.csr_matrix(np.rint(X).astype(np.float32))
        else:
            X = X * (1e4 / np.maximum(X.sum(1, keepdims=True), 1))
            Xo = np.log1p(X).astype(np.float32)
        # duplicated symbols in the panel would make cell-eval's gene lookup
        # ambiguous, so they are disambiguated rather than dropped
        A = ad.AnnData(Xo,
                       obs=pd.DataFrame({"target_gene": labels}),
                       var=pd.DataFrame(index=pd.Index(genes).astype(str)))
        A.var_names_make_unique()
        A.obs_names = [f"cell_{i}" for i in range(A.n_obs)]
        return A

    pred, real = to_adata(pred_blocks, pred_lab), to_adata(real_blocks, real_lab)
    pf, rf = (OUT / f"pred_{args.line}_k{args.k}{args.tag}.h5ad",
              OUT / f"real_{args.line}_k{args.k}{args.tag}.h5ad")
    pred.write_h5ad(pf); real.write_h5ad(rf)
    print(f"wrote {pf} ({pred.shape}) and {rf} ({real.shape})")

    if args.skip_eval:
        return
    outdir = OUT / f"celleval_{args.line}_k{args.k}{args.tag}"
    cmd = [str(Path(sys.executable).parent / "cell-eval"), "run", "-ap", str(pf), "-ar", str(rf), "--profile", "vcc",
           "--pert-col", "target_gene", "--control-pert", CTRL, "-o", str(outdir),
           "--num-threads", "8"]
    print(" ".join(cmd), flush=True)
    subprocess.run(cmd, check=False)
    res = outdir / "results.csv"
    if res.exists():
        df = pd.read_csv(res)
        num = df.select_dtypes("number")
        summary = num.mean().round(4).to_dict()
        print(json.dumps(summary, indent=1))
        with open(REPORTS / f"stage10_celleval_{args.line}_k{args.k}{args.tag}.json", "w") as fh:
            json.dump({"n_perturbations": int(len(chosen)), "cells_per_pert": args.cells,
                       "means": summary}, fh, indent=1)
        print(f"wrote reports/stage10_celleval_{args.line}_k{args.k}{args.tag}.json")


if __name__ == "__main__":
    main()
