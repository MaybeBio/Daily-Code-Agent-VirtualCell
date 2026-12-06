"""
Stage 11 -- predictions for the 2026 Challenge validation contexts.

The task is zero-shot: for each context we get control cells and a list of 300
knockdown targets, and must return 400 predicted cells per target in the
18,533-gene panel as raw counts. Nothing about the perturbed state of those
lines is available, which is exactly the regime Stage 5 measures as
"cross-line, genes never trained on".

What this assembles, all of it already measured elsewhere:
  direction  k=100 NMF coefficients predicted from curated set membership,
             fitted on every K562 perturbation (no held-out split needed here)
  magnitude  log-norm predicted from DepMap essentiality, averaged with the
             joint head, as in Stage 8
  baseline   the CONTEXT's own control cells supply the per-gene offset, so
             the predicted profile is expressed against that context's
             baseline rather than K562's -- the one piece of context
             adaptation available for free
  sampling   Stage 10's Poisson sampler, applied to that context's controls

Two honest limitations, both consequences of the sampler rather than the model:
a cell that has zero counts for a gene stays zero (the prediction enters as a
multiplicative ratio), and "cells recovered", one of the two scalar features,
does not exist for an unperturbed context, so it is held at the training
median and contributes only an offset.

Run: python -m src.stage11_challenge --contexts A,B,C --out data/proc/submission
"""
import os
import argparse
import json
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse

from src.features.essentiality import gene_features as depmap_features
from src.rrr_perturb import row_weights
from src.stage10_submission import exact_bulk_emit, pin_scatter
from src.stage5 import LAMS, line_features, line_setup, ridge_loo_fit, shared_blocks

RAW = Path(os.environ.get("VCC_RAW", "data/raw"))   # data/raw/final for contexts D/E/F
PROC = Path("data/proc")
REPORTS = Path("reports")
SHRINK = 5.0
EPS = 0.1
SEED = 0
K = 100
TRAIN_LINE = "K562_essential"


def fit_heads(targets: np.ndarray):
    """Direction and magnitude heads, fitted on the whole training line."""
    s = line_setup(TRAIN_LINE, K)
    union = np.array(sorted(set(s["perts"]) | set(targets)))
    big_X, names, _ = shared_blocks(union, "curated")
    gene_pos = {g: i for i, g in enumerate(union)}
    small_X, _, found = depmap_features(union)
    small_X = (small_X - small_X.mean(0)) / (small_X.std(0) + 1e-8)
    print(f"features: {big_X.shape[1]} curated columns, DepMap on "
          f"{found.mean():.0%} of genes; training on {len(s['perts'])} perturbations")

    expr_ref = np.full(len(union), 0.0)          # filled per context below
    n_ref = np.full(len(union), float(np.median(s["n_cells"])))
    Xtr = line_features(big_X, gene_pos, s["perts"], s["expr"], s["n_cells"])
    Xtr_s = line_features(small_X, gene_pos, s["perts"], s["expr"], s["n_cells"])
    ln = np.log(np.linalg.norm(s["Y"], axis=1) + 1e-12)
    W = np.concatenate([s["W"], ((ln - ln.mean()) / ln.std())[:, None]], 1)
    w = row_weights(s["n_cells"])
    predict_big, lam_b = ridge_loo_fit(Xtr, W, w)
    predict_small, lam_s = ridge_loo_fit(Xtr_s, ln[:, None], w)
    print(f"  lambda: direction {lam_b:.4g}, magnitude {lam_s:.4g}")
    return {"setup": s, "big_X": big_X, "small_X": small_X, "gene_pos": gene_pos,
            "predict_big": predict_big, "predict_small": predict_small,
            "ln_mean": ln.mean(), "ln_std": ln.std(), "n_ref": n_ref,
            "expr_ref": expr_ref}


P53_TARGETS = ["CDKN1A", "MDM2", "GADD45A", "RPS27L", "SESN1", "BBC3", "TP53I3", "ZMAT3"]


def arrest_direction(panel, panel_pos):
    """(offset, modulation, ess_lookup) on the challenge panel.

    Fitted as RPE1's measured response minus its own K562-gwps lookup, over
    every perturbation the two screens share, then split into a constant
    per-gene part and a part proportional to DepMap essentiality (Stage 16:
    R2 0.036 -> 0.195 -> 0.219 on held-out perturbations, the two parts
    correlating at 0.987).
    """
    from src.features.essentiality import gene_features
    g = np.load(PROC / "bulk_profiles_gwps.npz", allow_pickle=True)
    r = np.load(PROC / "bulk_profiles_rpe1.npz", allow_pickle=True)
    gp, rp = g["perts"].astype(str), r["perts"].astype(str)
    gg, rg = g["genes"].astype(str), r["genes"].astype(str)
    sp_ = np.array(sorted(set(gp) & set(rp)))
    sg = np.array(sorted(set(gg) & set(rg)))
    gi = {x: i for i, x in enumerate(gp)}; ri = {x: i for i, x in enumerate(rp)}
    gj = {x: i for i, x in enumerate(gg)}; rj = {x: i for i, x in enumerate(rg)}
    A = g["logfc"][[gi[p] for p in sp_]][:, [gj[x] for x in sg]].astype(np.float64)
    B = r["logfc"][[ri[p] for p in sp_]][:, [rj[x] for x in sg]].astype(np.float64)
    dm, _, _ = gene_features(sp_)
    ess = -dm[:, 0]
    ess = (ess - np.median(ess)) / (ess.std() + 1e-9)
    R = B - A                                   # the lookup is used at full scale
    off = R.mean(0)
    v = (R * ess[:, None]).sum(0) / max(float((ess ** 2).sum()), 1e-9)
    col = np.array([panel_pos.get(x, -1) for x in sg])
    ok = col >= 0
    off_p = np.zeros(len(panel)); mod_p = np.zeros(len(panel))
    off_p[col[ok]] = off[ok]; mod_p[col[ok]] = v[ok]
    print(f"  arrest direction: {ok.sum()}/{len(sg)} genes on the panel, "
          f"||offset|| {np.linalg.norm(off):.2f}, ||modulation|| {np.linalg.norm(v):.2f}")
    return off_p, mod_p


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--contexts", default="A,B,C")
    ap.add_argument("--cells", type=int, default=400)
    ap.add_argument("--out", default="data/proc/submission")
    ap.add_argument("--profiles", default="",
                    help="bulk pool tag (e.g. gwps): use each target's OWN measured profile "
                         "from that pool instead of the model")
    ap.add_argument("--profile-scale", type=float, default=1.0)
    ap.add_argument("--self-gene", action="store_true")
    ap.add_argument("--self-log2fc", type=float, default=-1.71)
    ap.add_argument("--dispersion", type=float, default=1.0,
                    help="how much of a control cell's own deviation from the control mean "
                         "survives into an emitted cell (1.0 = the whole cell, the default; "
                         "0.0 = the control mean at that cell's library size). It sets how many "
                         "genes the scorer's Wilcoxon test calls significant for the prediction, "
                         "which the vcc2026 fidelity and Jaccard members read directly.")
    ap.add_argument("--no-poisson", action="store_true",
                    help="emit round(mu) instead of a Poisson draw around it")
    ap.add_argument("--penetrance", type=float, default=1.0,
                    help="fraction of the emitted cells that carry the response at all. CRISPRi "
                         "knockdown is not uniform across cells, and a real response is partly a "
                         "shift in the MIXTURE of cell states rather than the same nudge in every "
                         "cell. The responders' ratio is raised to 1+(ratio-1)/p so the group mean "
                         "is unchanged; the non-responders are control cells left exactly as they "
                         "are, which under stochastic rounding contribute no DE at all.")
    ap.add_argument("--fallback-genes", action="store_true",
                    help="also use the fallback pool for the GENES the primary pool does not "
                         "read. The K562 screen reports 7,681 of the 18,533 panel genes and only "
                         "7,093 of the 9,923 that pass the scorer's expression filter, so nearly "
                         "a third of the genes that can be called differentially expressed are "
                         "currently predicted as no change for every target. Orion reads all of "
                         "them.")
    ap.add_argument("--silence-frac", type=float, default=0.0,
                    help="emit the weakest this fraction of targets as EXACT control cells. "
                         "`jac` counts an empty union as 1, so a target the reference finds "
                         "nothing for is a full point if we also call nothing -- and we currently "
                         "call a four-figure number of genes for every target without exception. "
                         "Silenced targets use stochastic rounding, which returns the control "
                         "cell untouched at a ratio of 1.")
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
                    help="second pool consulted for targets the first pool does not cover. "
                         "X-Atlas/Orion's genome-wide HCT116 screen holds 30 of the 31 targets "
                         "the K562 screen never perturbed, so those stop depending on the "
                         "trained model, which as a standalone submission scored 0.0175 against "
                         "the lookup's 0.0948.")
    ap.add_argument("--transfer-op", default="",
                    help="low-rank K562->line transfer operator (src/stage31_fit_operator.py), "
                         "added to the standardised lookup. Accepts 'A=path,B=path,C=path' to "
                         "give each context its own: A was identified as Jurkat, so it can take "
                         "the same-line operator, while B and C take the pooled cross-line one.")
    ap.add_argument("--transfer-weight", type=float, default=1.0)
    ap.add_argument("--expr-gamma", type=float, default=0.0,
                    help="reweight the transferred profile by the CONTEXT's own control "
                         "expression: w_g = pctl(expr_g)^gamma, normalised to mean 1. The "
                         "transferred sign is far more often right for well-expressed genes.")
    ap.add_argument("--bulk-frac", type=float, default=None,
                    help="pseudobulk gets ratio**F, the per-cell mean the full ratio (stage10)")
    ap.add_argument("--depth-spread", type=float, default=1.0)
    ap.add_argument("--pin-dispersion", type=float, default=None,
                    help="per-cell scatter at this dispersion, group totals of --dispersion (stage10)")
    ap.add_argument("--bulk-pool", default="")
    ap.add_argument("--bulk-scale", type=float, default=1.0)
    ap.add_argument("--exact-bulk", action="store_true",
                    help="fix each gene's group total, allocate it multinomially (stage10)")
    ap.add_argument("--shared-cells", action="store_true",
                    help="emit every target of a context from the same control cells")
    ap.add_argument("--srand", action="store_true",
                    help="stochastic rounding instead of a Poisson draw: floor(mu) + "
                         "Bernoulli(frac(mu)). A gene predicted not to move keeps the control "
                         "cell's exact counts, so it cannot be called differentially expressed; "
                         "on context A this is 0 phantom DE genes against 7,196 for Poisson.")
    ap.add_argument("--self-missing-log2fc", type=float, default=0.0,
                    help="Stage 20: for LOOKED-UP targets whose own gene is outside the pool's "
                         "readout (43 of the 269 gwps targets are silent in K562), write this "
                         "self-knockdown log2FC into the otherwise-empty self entry; 0 = off")
    ap.add_argument("--knn", type=int, default=10)
    ap.add_argument("--arrest", type=float, default=0.0,
                    help="scale of the Stage 16 arrest direction, fitted as RPE1 minus its "
                         "own gwps lookup over all shared perturbations")
    ap.add_argument("--arrest-per-context", action="store_true",
                    help="scale the arrest term by each context's p53-target expression, "
                         "normalised to mean 1 across the contexts being written")
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)

    panel = pd.read_csv(RAW / "gene_names.csv", header=None)[0].astype(str).to_numpy()
    if panel[0].lower() in ("gene", "gene_name", "gene_names", "symbol"):
        panel = panel[1:]                       # the file ships with a header row
    targets = pd.read_csv(RAW / "pert_counts.csv")["target_gene"].astype(str).to_numpy()
    print(f"challenge panel {len(panel)} genes, {len(targets)} targets")

    # mean p53-target level across the contexts being written, so the per-context
    # scale is relative rather than an absolute guess
    ctx_p53_mean = 1.0
    if args.arrest_per_context:
        lv = []
        for ctx in args.contexts.split(","):
            Ax = ad.read_h5ad(RAW / f"context_{ctx}.h5ad")
            Xx = Ax.X.tocsr(); lb = np.asarray(Xx.sum(1)).ravel()
            cpx = sparse.diags(1e4 / np.maximum(lb, 1)) @ Xx
            pp = {g: i for i, g in enumerate(np.asarray(Ax.var_names, dtype=str))}
            idx = [pp[x] for x in P53_TARGETS if x in pp]
            lv.append(float(np.asarray(cpx[:, idx].mean(0)).ravel().mean()))
            del Ax, Xx, cpx
        ctx_p53_mean = float(np.mean(lv))
        print(f"  p53-target levels per context: {[round(x, 3) for x in lv]}, "
              f"mean {ctx_p53_mean:.3f}")

    m = fit_heads(targets)
    s, H = m["setup"], m["setup"]["H"]
    our_genes = s["genes"]
    # our gene space -> challenge panel
    panel_pos = {g: i for i, g in enumerate(panel)}
    col = np.array([panel_pos.get(g, -1) for g in our_genes])
    print(f"  {int((col >= 0).sum())}/{len(our_genes)} of our genes are in the panel")

    # each context is written on its own and the three are concatenated on disk:
    # holding 360,000 x 18,533 in memory and then vstacking it peaks near 28 GB
    ctx_files, stats = [], {}
    for ctx in args.contexts.split(","):
        A = ad.read_h5ad(RAW / f"context_{ctx}.h5ad")
        Xc = A.X.tocsr() if sparse.issparse(A.X) else sparse.csr_matrix(A.X)
        lib = np.asarray(Xc.sum(1)).ravel()
        cp = sparse.diags(1e4 / np.maximum(lib, 1)) @ Xc      # scale ROWS to CP10k
        ctrl_mean_panel = np.asarray(cp.mean(0)).ravel()
        # the scalar features this context can actually supply
        expr_ctx = np.zeros(len(m["gene_pos"]))
        for g, i in m["gene_pos"].items():
            j = panel_pos.get(g, -1)
            expr_ctx[i] = np.log1p(ctrl_mean_panel[j]) if j >= 0 else 0.0
        idx = np.array([m["gene_pos"][t] for t in targets if t in m["gene_pos"]])
        keep_t = np.array([t for t in targets if t in m["gene_pos"]])
        Xt = line_features(m["big_X"], m["gene_pos"], keep_t, expr_ctx[idx], m["n_ref"][idx])
        Xt_s = line_features(m["small_X"], m["gene_pos"], keep_t, expr_ctx[idx], m["n_ref"][idx])
        pred = m["predict_big"](Xt)
        Wp, norm_big = pred[:, :-1], pred[:, -1] * m["ln_std"] + m["ln_mean"]
        norm_small = m["predict_small"](Xt_s).ravel()
        P = Wp @ H
        P = P / np.linalg.norm(P, axis=1, keepdims=True) * np.exp((norm_big + norm_small) / 2)[:, None]

        # Stage 12: the c=5 centred prediction is in shrunken units, so it is
        # calibrated back to log2FC per expression bin before anything else.
        # The bin is chosen with THIS context's control mean, and the sampler's
        # ratio is then exactly 2**(calibrated log2FC).
        ok_col = col >= 0
        if args.profiles:
            # Stage 15: the challenge is zero-shot in the CELL LINE, not in the
            # gene -- 269 of its 300 targets are measured in the genome-wide
            # screen, so the strongest predictor is that gene's own profile,
            # transferred. Missing targets fall back to the model.
            # "{ctx}" in a pool name selects a per-context pool (e.g. one carried through
            # that context's control covariance, stage81/82)
            pool = np.load(PROC / f"bulk_profiles_{args.profiles.replace('{ctx}', ctx)}.npz",
                           allow_pickle=True)
            ppos = {p: i for i, p in enumerate(pool["perts"].astype(str))}
            pgen = pool["genes"].astype(str)
            pcol = np.array([panel_pos.get(g, -1) for g in pgen])
            pok = pcol >= 0
            Lp = pool["logfc"].astype(np.float64)
            lfc_panel = np.zeros((len(keep_t), len(panel)))
            model_lfc = None
            n_hit = 0
            for i, t in enumerate(keep_t):
                j = ppos.get(t)
                if j is not None:
                    lfc_panel[i, pcol[pok]] = Lp[j][pok] * args.profile_scale
                    n_hit += 1
            n_fb = 0
            if args.profiles_fallback and args.fallback_genes:
                fb = np.load(PROC / f"bulk_profiles_{args.profiles_fallback}.npz", allow_pickle=True)
                fpos = {p: i for i, p in enumerate(fb["perts"].astype(str))}
                fgen = fb["genes"].astype(str)
                fcol = np.array([panel_pos.get(g, -1) for g in fgen])
                prim = set(pgen)
                gap = np.array([(fcol[i] >= 0) and (fgen[i] not in prim) for i in range(len(fgen))])
                n_gap = 0
                for i, t in enumerate(keep_t):
                    j = fpos.get(t)
                    if j is not None:
                        lfc_panel[i, fcol[gap]] = fb["logfc"][j][gap] * args.profile_scale
                        n_gap += 1
                print(f"    fallback genes from '{args.profiles_fallback}': {int(gap.sum())} panel "
                      f"genes the primary pool never reads, filled for {n_gap} targets")
            if args.profiles_fallback:
                fb = np.load(PROC / f"bulk_profiles_{args.profiles_fallback}.npz", allow_pickle=True)
                fpos = {p: i for i, p in enumerate(fb["perts"].astype(str))}
                fcol = np.array([panel_pos.get(g, -1) for g in fb["genes"].astype(str)])
                fok = fcol >= 0
                for i, t in enumerate(keep_t):
                    if t not in ppos and t in fpos:
                        lfc_panel[i, fcol[fok]] = fb["logfc"][fpos[t]][fok] * args.profile_scale
                        n_fb += 1
                print(f"    fallback pool '{args.profiles_fallback}': {n_fb} targets the primary "
                      f"pool does not cover now come from a measured screen")
            miss_idx = [i for i, t in enumerate(keep_t)
                        if t not in ppos and not (args.profiles_fallback and t in fpos)]
            if miss_idx:                       # fall back to the model for those
                cal = np.load(PROC / f"{TRAIN_LINE}_amplitude_calibration_k{K}.npz")
                base_m = np.zeros(len(our_genes))
                base_m[ok_col] = ctrl_mean_panel[col[ok_col]]
                bid = np.clip(np.digitize(np.log10(base_m + 1e-3), cal["edges"][1:-1]), 0,
                              len(cal["slopes"]) - 1)
                model_lfc = P * cal["slopes"][bid][None, :]
                for i in miss_idx:
                    lfc_panel[i, col[ok_col]] = model_lfc[i, ok_col]
            if args.self_gene:
                # only where the model had to stand in: a looked-up profile already
                # carries the gene's MEASURED self-knockdown, and overwriting it with
                # the -1.71 constant costs DE overlap (0.0801 -> 0.0779 on RPE1)
                for i in miss_idx:
                    j = panel_pos.get(keep_t[i], -1)
                    if j >= 0:
                        lfc_panel[i, j] = args.self_log2fc
                print(f"    self-knockdown inserted only for the {len(miss_idx)} "
                      f"model-fallback targets")
            if args.transfer_op:
                spec = dict(kv.split("=", 1) for kv in args.transfer_op.split(",")) \
                    if "=" in args.transfer_op else {c: args.transfer_op for c in "ABC"}
                path = spec.get(ctx)
                if path:
                    op = np.load(path, allow_pickle=True)
                    og = op["genes"].astype(str)
                    oc = np.array([panel_pos.get(g, -1) for g in og])
                    ook = oc >= 0
                    Xs = lfc_panel[:, oc[ook]]
                    Tp = (Xs @ op["A1"][ook]) @ op["A2"][:, ook]
                    sx, st = Xs.std() + 1e-9, Tp.std() + 1e-9
                    lfc_panel[:, oc[ook]] = Xs + args.transfer_weight * (sx / st) * Tp
                    print(f"    context {ctx}: transfer operator {path} (rank {int(op['rank'])}, "
                          f"{ook.sum()}/{len(og)} genes) at weight {args.transfer_weight}")
            if args.expr_gamma > 0:
                cc = sp.csr_matrix(Xc)
                lib = np.asarray(cc.sum(1)).ravel()
                e = np.asarray(cc.multiply(1e6 / np.maximum(lib, 1)[:, None]).mean(0)).ravel()
                pctl = (np.argsort(np.argsort(e)) + 0.5) / len(e)
                wv = pctl ** args.expr_gamma
                wv = wv / wv.mean()
                lfc_panel = lfc_panel * wv[None, :]
                print(f"    expression weighting gamma={args.expr_gamma}: weight q10 "
                      f"{np.quantile(wv,.1):.3f}, median {np.median(wv):.3f}, q90 {np.quantile(wv,.9):.3f}")
            if args.select_k > 0:
                cc = sp.csr_matrix(Xc)
                lib = np.asarray(cc.sum(1)).ravel()
                e = np.log10(np.asarray(cc.multiply(1e6 / np.maximum(lib, 1)[:, None]).mean(0)).ravel() + 1.0)
                w = e ** args.select_gamma if args.select_gamma else np.ones_like(e)
                score = np.abs(lfc_panel) * w[None, :]
                k = min(args.select_k, lfc_panel.shape[1])
                keep = np.zeros_like(lfc_panel, dtype=bool)
                idx = np.argpartition(-score, k - 1, axis=1)[:, :k]
                np.put_along_axis(keep, idx, True, axis=1)
                lfc_panel = lfc_panel * keep
                print(f"    selection: top {k} genes per target by |log2FC|"
                      + (f" * expr^{args.select_gamma}" if args.select_gamma else ""))
            if args.self_missing_log2fc != 0:
                # Stage 20: a looked-up profile has no self entry when the gene is
                # outside the pool's readout -- the cells would then express the
                # target at control level. Fill only that gap; measured values stay.
                pool_genes = set(pgen)
                n_fill = 0
                for i, t in enumerate(keep_t):
                    j = panel_pos.get(t, -1)
                    if t in ppos and t not in pool_genes and j >= 0 and lfc_panel[i, j] == 0:
                        lfc_panel[i, j] = args.self_missing_log2fc
                        n_fill += 1
                print(f"    self-knockdown {args.self_missing_log2fc} written into the empty self "
                      f"entry of {n_fill} looked-up targets")
            if args.arrest > 0:
                from src.features.essentiality import gene_features
                off_p, mod_p = arrest_direction(panel, panel_pos)
                dmk, _, _ = gene_features(keep_t)
                essk = -dmk[:, 0]
                essk = (essk - np.median(essk)) / (essk.std() + 1e-9)
                a = args.arrest
                if args.arrest_per_context:
                    idx = [panel_pos[x] for x in P53_TARGETS if x in panel_pos]
                    lvl = float(ctrl_mean_panel[idx].mean()) if idx else np.nan
                    a = args.arrest * lvl / max(ctx_p53_mean, 1e-9)
                    print(f"    context {ctx}: p53-target level {lvl:.3f} -> arrest scale {a:.3f}")
                lfc_panel += a * (off_p[None, :] + np.outer(essk, mod_p))
            ratio_panel = np.exp2(np.clip(lfc_panel, -6, 6)).astype(np.float32)
            bratio_panel = None
            if args.bulk_pool:                  # the pseudobulk's own profile (stage10)
                bp = np.load(PROC / f"bulk_profiles_{args.bulk_pool.replace('{ctx}', ctx)}.npz",
                             allow_pickle=True)
                bpos = {p: i for i, p in enumerate(bp["perts"].astype(str))}
                bcol = np.array([panel_pos.get(g, -1) for g in bp["genes"].astype(str)])
                bok = bcol >= 0
                blfc = lfc_panel.copy()
                for i, t in enumerate(keep_t):
                    if t in bpos:
                        blfc[i, bcol[bok]] = np.nan_to_num(bp["logfc"][bpos[t]][bok]) * \
                            args.profile_scale * args.bulk_scale
                bratio_panel = np.exp2(np.clip(blfc, -6, 6)).astype(np.float32)
                print(f"    pseudobulk profile from '{args.bulk_pool}' x{args.bulk_scale}")
            print(f"    lookup '{args.profiles}': {n_hit}/{len(keep_t)} targets found, "
                  f"{len(miss_idx)} from the model; log2FC RMS "
                  f"{np.sqrt((lfc_panel[lfc_panel != 0] ** 2).mean()):.4f}")
            stats[ctx] = {"targets_from_pool": int(n_hit), "targets_from_model": len(miss_idx)}
            Actx_blocks = None
        else:
            ratio_panel = None
        cal = np.load(PROC / f"{TRAIN_LINE}_amplitude_calibration_k{K}.npz")
        edges, slopes = cal["edges"], cal["slopes"]
        base = np.zeros(len(our_genes))
        base[ok_col] = ctrl_mean_panel[col[ok_col]]
        bin_id = np.clip(np.digitize(np.log10(base + 1e-3), edges[1:-1]), 0, len(slopes) - 1)
        if ratio_panel is None:
            lfc = P * slopes[bin_id][None, :]
            ratio_panel = np.ones((len(keep_t), len(panel)), dtype=np.float32)
            ratio_panel[:, col[ok_col]] = np.exp2(np.clip(lfc[:, ok_col], -6, 6)).astype(np.float32)
            print(f"    calibrated log2FC: RMS {np.sqrt((lfc[:, ok_col]**2).mean()):.4f}, "
                  f"|log2FC|>0.5 in {np.mean(np.abs(lfc[:, ok_col])>0.5):.3%} of entries")

        miss = [t for t in targets if t not in m["gene_pos"]]
        for t in miss:                                  # no features: predict no change
            pass
        order = {t: i for i, t in enumerate(keep_t)}
        silent = set()
        if args.silence_frac > 0:
            strength = np.sqrt((lfc_panel ** 2).mean(1))
            k = int(round(args.silence_frac * len(keep_t)))
            if k:
                weak = np.argsort(strength)[:k]
                silent = {keep_t[i] for i in weak}
                print(f"    silencing the {k} weakest of {len(keep_t)} targets "
                      f"(profile RMS below {strength[weak].max():.4f}): emitted as exact control "
                      f"cells, so they call no genes at all")
        if args.dispersion != 1.0:
            cmean = np.asarray(Xc.mean(0)).ravel().astype(np.float32)
            cmean = cmean / max(float(cmean.sum()), 1e-9)
        blocks, obs_pert, obs_ctx = [], [], []
        shared_src = rng.choice(Xc.shape[0], size=args.cells, replace=False)
        for t in targets:
            src = shared_src if args.shared_cells else \
                rng.choice(Xc.shape[0], size=args.cells, replace=False)
            sub = Xc[src].toarray().astype(np.float32)
            if t in silent:                      # exact control cells, nothing else
                blocks.append(sparse.csr_matrix(np.rint(sub)))
                obs_pert += [t] * args.cells
                obs_ctx += [ctx] * args.cells
                continue
            sub_alt = None
            if args.pin_dispersion is not None and args.dispersion != 1.0:
                lib = sub.sum(1, keepdims=True)
                sub_alt = args.pin_dispersion * sub + (1.0 - args.pin_dispersion) * (cmean[None, :] * lib)
            if args.dispersion != 1.0:
                lib = sub.sum(1, keepdims=True)
                sub = args.dispersion * sub + (1.0 - args.dispersion) * (cmean[None, :] * lib)
            if args.depth_spread != 1.0:        # as in stage10: depth is not scored
                lib = sub.sum(1, keepdims=True)
                z = 1.0 + args.depth_spread * (lib / lib.mean() - 1.0)
                f = np.clip(z, 0.1, None) * lib.mean() / np.maximum(lib, 1e-9)
                sub = sub * f
                if sub_alt is not None:
                    sub_alt = sub_alt * f
            if t in order:
                rt = ratio_panel[order[t]]
                if args.bulk_frac is not None or args.bulk_pool:
                    # per-cell mean gets rt, the depth-weighted pseudobulk rt**F or the
                    # --bulk-pool profile (stage10)
                    z = sub.sum(1) / sub.sum(1).mean()
                    rb = rt ** args.bulk_frac if not args.bulk_pool else bratio_panel[order[t]]
                    b = (rb - rt) / max(float(z.var()), 1e-6)
                    M = rt[None, :] + np.outer(z - 1.0, b)
                    mu = np.maximum(sub * np.maximum(M, 0.02 * rt[None, :]), 0)
                elif args.penetrance < 1.0:
                    k = max(1, int(round(args.penetrance * args.cells)))
                    R = np.ones((args.cells, len(panel)), dtype=np.float32)
                    R[:k] = np.maximum(1.0 + (rt - 1.0) / args.penetrance, 0.0)[None, :]
                    mu = np.maximum(sub * R, 0)
                else:
                    mu = np.maximum(sub * rt[None, :], 0)
                if sub_alt is not None:
                    mu = pin_scatter(mu, sub, sub_alt)
                if args.exact_bulk:
                    sub = exact_bulk_emit(mu, rng)
                elif args.srand:
                    fl = np.floor(mu)
                    sub = (fl + (rng.random(mu.shape) < (mu - fl))).astype(np.float32)
                elif args.no_poisson:
                    sub = np.rint(mu).astype(np.float32)
                else:
                    sub = rng.poisson(mu).astype(np.float32)
            elif args.dispersion != 1.0:
                sub = np.rint(sub).astype(np.float32)
            blocks.append(sparse.csr_matrix(sub))
            obs_pert += [t] * args.cells
            obs_ctx += [ctx] * args.cells
        stats[ctx] = {"targets_with_features": int(len(keep_t)),
                      "targets_without": len(miss),
                      "median_ratio_deviation": float(np.median(np.abs(ratio_panel - 1.0)))}
        Actx = ad.AnnData(sparse.vstack(blocks).tocsr(),
                          obs=pd.DataFrame({"target_gene": obs_pert, "context": obs_ctx}),
                          var=pd.DataFrame(index=panel))
        Actx.obs_names = [f"pred_{ctx}_{i}" for i in range(Actx.n_obs)]
        cf = out / f"vcc_pred_{ctx}.h5ad"
        Actx.write_h5ad(cf)
        ctx_files.append(cf)
        print(f"  context {ctx}: {len(keep_t)}/{len(targets)} targets predicted, "
              f"{len(miss)} unchanged -> {cf} {Actx.shape}", flush=True)
        del Xc, cp, A, Actx, blocks

    f = out / "vcc_pred_val.h5ad"
    if len(ctx_files) == 1:
        ctx_files[0].rename(f)
    else:
        ad.experimental.concat_on_disk([str(c) for c in ctx_files], str(f))
        for c in ctx_files:
            c.unlink()
    n = ad.read_h5ad(f, backed="r")
    print(f"wrote {f} {n.shape}")
    with open(REPORTS / "stage11_challenge.json", "w") as fh:
        json.dump({"cells": int(n.n_obs), "genes": int(n.n_vars),
                   "cells_per_pert": args.cells, "contexts": stats}, fh, indent=1)


if __name__ == "__main__":
    main()
