"""THE FIX: keep the SIGN of the bilinear cross-term instead of collapsing it to a norm.

The shipped probe scores a pair by  ||W2[(W1a x_g) * (W1b x_h)]||  — a MAGNITUDE. Sign is the one
channel with demonstrated, nuisance-free signal (DoRothEA's activation/inhibition labels predict the
sign of a measured knockdown at 0.60 K562 / 0.67 RPE1 on strong effects, while co-expression cannot),
and the norm discards it by construction. This is the second time the norm threw away the informative
component: it also discarded the asymmetric half, which was the only place direction lived.

THE SIGNED READOUT. The interaction is a VECTOR in residual-stream space:

    I(g->h) = W2[(W1a x_g) * (W1b x_h)]                                    in R^d

and the model turns a residual-stream vector into a predicted expression value through its decoder
`dec: Linear(d,d) -> GELU -> Linear(d,1)`. So the effect of g on h's PREDICTED EXPRESSION is

    eff(g,h) = dec(x_h + alpha*I(g->h)) - dec(x_h)                        a signed scalar

alpha=1 because I is literally the vector the FFN would add. The finite difference (rather than a
linearisation) keeps the decoder's GELU nonlinearity.

SIGN CONVENTION, fixed in advance and never flipped post hoc: I is g's CONTRIBUTION to h, so KNOCKING
DOWN g REMOVES it, and the predicted response sign is  -sign(eff). The convention is additionally
calibrated on TRAIN TFs and applied to HELD-OUT TFs, so a global sign error cannot be laundered into
a positive result.

TWO EVALUATION SETS:
  A. annotated signed edges (top-decile |dE|) — head-to-head against the database, which scores
     0.60/0.67 here.
  B. ALL (perturbed TF, measured gene) pairs in the top decile — where the database has NO answer.
     Only 7.3% of DoRothEA edges are unambiguously signed, so this is 90%+ of the space and is where
     a model could genuinely complement curation rather than duplicate it.
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np, torch
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402
from db_perturb import load_omnipath  # noqa: E402


def balanced(hit, cls, rng, B=2000):
    """mean of per-class accuracy + bootstrap CI resampled WITHIN class."""
    ha, hb = hit[cls], hit[~cls]
    if len(ha) < 5 or len(hb) < 5:
        return float("nan"), float("nan"), float("nan"), float("nan"), float("nan")
    bs = [np.nanmean([ha[rng.integers(0, len(ha), len(ha))].mean(),
                      hb[rng.integers(0, len(hb), len(hb))].mean()]) for _ in range(B)]
    return (float(np.nanmean([ha.mean(), hb.mean()])), float(np.percentile(bs, 2.5)),
            float(np.percentile(bs, 97.5)), float(ha.mean()), float(hb.mean()))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--prep", required=True); ap.add_argument("--reps", required=True)
    ap.add_argument("--ckpt", required=True); ap.add_argument("--omnipath", required=True)
    ap.add_argument("--layers", default="6,9,12,16"); ap.add_argument("--alpha", type=float, default=1.0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    dev = "mps" if torch.backends.mps.is_available() else ("cuda" if torch.cuda.is_available()
                                                           else "cpu")

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by); ridx = {p: i for i, p in enumerate(names)}
    Rm = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            Rm[i, gpos[p]] = np.nan

    z = np.load(args.reps, allow_pickle=True)
    REPS = z["reps"]; rgen = [str(x) for x in z["genes"]]
    gi_rep = {g: i for i, g in enumerate(rgen)}
    d = np.load(args.prep, allow_pickle=True)
    COEX = np.asarray(d["coex"], float)            # SIGNED (adjacency() would strip it)
    tfs = [str(x) for x in d["tfs"]]; pool = [str(x) for x in d["pool"]]
    ti = {t: i for i, t in enumerate(tfs)}; ci = {g: j for j, g in enumerate(pool)}

    ck = torch.load(args.ckpt, map_location="cpu", weights_only=False); c = ck["config"]
    sd = {k.replace("_orig_mod.", ""): v for k, v in ck["model"].items()}   # torch.compile prefix
    m = ScratchSCGPT(sd["gene_emb.weight"].shape[0], "bilinear",
                     c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    m.load_state_dict(sd); del sd
    m.to(dev).eval(); del ck
    print(f"[model] d={c['d']} L={c['layers']} dff={c['dff']} | dev={dev}", flush=True)

    shared = [g for g in rgen if g in gpos and g in ci]
    cr = np.array([gpos[g] for g in shared]); cm = np.array([ci[g] for g in shared])
    crep = np.array([gi_rep[g] for g in shared])
    tl = [p for p in names if p in ti and p in gi_rep]
    rng.shuffle(tl)
    ntr = len(tl) // 2
    TR, TE = set(tl[:ntr]), set(tl[ntr:])
    print(f"[data] {len(shared):,} genes | {len(tl)} perturbed TFs -> {len(TR)} train / {len(TE)} test",
          flush=True)

    SGN = load_omnipath(args.omnipath)   # not used for edges; sign loaded below
    signed = {}
    import csv
    with open(args.omnipath) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            s = r.get("is_stimulation") == "True"; i = r.get("is_inhibition") == "True"
            if s != i:
                signed[(r.get("source_genesymbol"), r.get("target_genesymbol"))] = 1 if s else -1

    results = {}
    for L in [int(x) for x in args.layers.split(",")]:
        Xr = torch.from_numpy(REPS[L].astype(np.float32)).to(dev)
        Xr = Xr / (Xr.norm(dim=1, keepdim=True) + 1e-8)
        ff = m.blocks[L].ffn
        W1a, W1b, W2 = ff.linear1a, ff.linear1b, ff.linear2
        Xh = Xr[torch.from_numpy(crep).to(dev)]                     # (n_shared, d)
        with torch.no_grad():
            base = m.dec(Xh).squeeze(-1)                            # (n_shared,)
            Bh = W1b(Xh)                                            # (n_shared, dff)
        eff = np.zeros((len(tl), len(shared)), np.float32)
        with torch.no_grad():
            for k, p in enumerate(tl):
                xg = Xr[gi_rep[p]].unsqueeze(0)
                ag = W1a(xg)                                        # (1, dff)
                I = W2(ag * Bh)                                     # (n_shared, d)
                eff[k] = (m.dec(Xh + args.alpha * I).squeeze(-1) - base).float().cpu().numpy()
        del Xr, Xh, Bh
        # The raw readout is SIGN-DEGENERATE: I is dominated by a component that moves the decoder
        # the same way for essentially every pair (measured: 98-100% of pairs share one sign). Remove
        # the row and column main effects to isolate the PAIR-SPECIFIC part — the same two-way
        # centering that the rank-1 nuisance analysis required.
        eff_c = eff - eff.mean(1, keepdims=True)
        eff_c = eff_c - eff_c.mean(0, keepdims=True)
        VARIANTS = {"MODEL signed cross-term": eff, "MODEL signed, 2-way centred": eff_c}
        # ---- evaluate ----
        for setname in ("A: annotated signed edges", "B: ALL pairs (db has no sign)"):
            rows = []
            for k, p in enumerate(tl):
                i = ridx[p]
                v = Rm[i, cr]; ok = np.isfinite(v)
                if ok.sum() < 200:
                    continue
                thr = np.quantile(np.abs(v[ok]), 0.90)
                for j in np.flatnonzero(ok & (np.abs(v) >= thr)):
                    key = (p, shared[j])
                    has = key in signed
                    if setname.startswith("A") and not has:
                        continue
                    if setname.startswith("B") and has:
                        continue
                    rows.append((p, np.sign(v[j]), eff[k, j], COEX[ti[p], cm[j]],
                                 signed.get(key, 0), eff_c[k, j]))
            if len(rows) < 100:
                print(f"  L{L} {setname}: only {len(rows)} rows, skip"); continue
            who = np.array([r[0] for r in rows]); obs = np.array([r[1] for r in rows])
            ef = np.array([r[2] for r in rows]); cx = np.array([r[3] for r in rows])
            dbs = np.array([r[4] for r in rows]); efc = np.array([r[5] for r in rows])
            istr = np.array([w in TR for w in who])
            # calibrate the global sign on TRAIN TFs only
            conv = 1.0 if ((-np.sign(ef[istr]) == obs[istr]).mean() >= 0.5) else -1.0
            convc = 1.0 if ((-np.sign(efc[istr]) == obs[istr]).mean() >= 0.5) else -1.0
            te = ~istr
            cls = obs[te] > 0                     # class = observed up vs down (balanced accuracy)
            preds = {"MODEL signed cross-term": conv * -np.sign(ef[te]),
                     "MODEL signed, 2-way centred": convc * -np.sign(efc[te]),
                     "co-expression sign": np.sign(cx[te]),
                     "random": rng.choice([-1.0, 1.0], int(te.sum()))}
            if setname.startswith("A"):
                preds["DATABASE sign"] = -dbs[te]
            for nm, pr in preds.items():
                mm, lo, hi, aa, bb = balanced((pr == obs[te]).astype(float), cls, rng)
                star = "*" if lo > 0.5 else " "
                print(f"  L{L:2d} {setname:<30}{nm:<26}{mm:.4f} [{lo:.4f},{hi:.4f}]{star}"
                      f"  up {aa:.3f} down {bb:.3f}  n={int(te.sum()):,}", flush=True)
                results.setdefault(f"L{L}", {}).setdefault(setname, {})[nm] = \
                    dict(balanced=mm, ci=[lo, hi], n=int(te.sum()), conv=conv)
        del eff
    json.dump(results, open(args.out, "w"), indent=1, default=float)
    print(f"\nbalanced accuracy, chance 0.5; sign convention fixed on TRAIN TFs only\nwrote {args.out}")


if __name__ == "__main__":
    main()
