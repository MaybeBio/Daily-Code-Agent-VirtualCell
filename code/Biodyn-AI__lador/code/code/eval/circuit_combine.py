"""Replicate the TF-specificity result, and test the ONE combination with a mechanism behind it.

THE SETUP. On K562/cd34, the circuit edges were the only scores with a resolvable TF-SPECIFIC
component (+0.037..+0.039, CI clear of 0), while co-expression won RAW enrichment (1.127) with a
permuted-TF baseline of 1.119 — i.e. **99% of co-expression's performance is TF-agnostic**: it
predicts which genes respond to anything, not which TF you asked about.

Every previous combination attempt in this project failed for the same reason: the components all
estimated ONE quantity (how strongly h moves with g) at different accuracies, so mixing added noise.
These two provably do NOT — the permutation control is the proof, and it is what makes this the first
combination with a reason to be COMPLEMENTARY rather than redundant.

METRIC, for every method and every combination:
  raw       = fold-enrichment of the top-K nominated pairs in the top decile of |dE| (null 10%)
  permuted  = the same, scoring TF g's genes with a DIFFERENT TF's ranking (NPERM draws)
  TF-spec   = raw - permuted, PAIRED per TF, cluster-bootstrapped over TFs
A method can win `raw` while being useless (co-expression), so both are always reported.

Combinations tested (percentile scale, so the two are commensurable):
  sum        p_coexp + w * p_circuit          — additive, w swept
  gate       co-expression shortlists M, circuit re-ranks inside it
  product    p_coexp * p_circuit              — needs BOTH to agree
"""
import os, sys, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402


def response_top(rep_dir, line):
    f = os.path.join(rep_dir, "rpe1_normalized_bulk_01.h5ad" if line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by)
    R = np.array([X[np.array(by[p])].mean(0) for p in names]); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan
    TOP = np.zeros(R.shape, bool)
    for i in range(R.shape[0]):
        v = np.abs(R[i]); ok = np.isfinite(v)
        if ok.sum() > 200:
            TOP[i, np.flatnonzero(ok)] = v[ok] >= np.quantile(v[ok], 0.90)
    return TOP, names, genes, gpos


def pct(S):
    """row-wise percentile in [0,1]; puts any two scores on a common, monotone-invariant scale."""
    o = np.argsort(-S, axis=1)
    r = np.empty_like(o)
    np.put_along_axis(r, o, np.arange(S.shape[1])[None, :].repeat(S.shape[0], 0), axis=1)
    return 1.0 - r / max(1, S.shape[1] - 1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", required=True)
    ap.add_argument("--prep", required=True); ap.add_argument("--circuit", required=True)
    ap.add_argument("--kstep", default="", help="optional k-step npz (key 'edge')")
    ap.add_argument("--K", type=int, default=100); ap.add_argument("--nperm", type=int, default=20)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    TOP, names, genes, gpos = response_top(args.replogle, args.line)
    ridx = {p: i for i, p in enumerate(names)}
    A, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}
    shared = [g for g in pool if g in gpos]
    ci = {g: j for j, g in enumerate(pool)}
    cm = np.array([ci[g] for g in shared]); cr = np.array([gpos[g] for g in shared])
    tl = [p for p in names if p in ti]
    print(f"[{args.line}] {len(tl)} perturbed TFs | {len(shared)} shared genes | K={args.K}",
          flush=True)
    if len(tl) < 30:
        print("[abort] too few TFs"); return

    CIR = np.abs(np.nan_to_num(load_mat(args.circuit, "edge")))[:, cm]
    CX = np.abs(COEX)[:, cm]
    P_cir, P_cx = pct(CIR), pct(CX)
    cand = {"co-expression": P_cx, "circuit k=1": P_cir}
    if args.kstep and os.path.exists(args.kstep):
        K5 = np.abs(np.nan_to_num(load_mat(args.kstep, "edge")))[:, cm]
        P_k5 = pct(K5); cand["circuit k=5"] = P_k5
    else:
        P_k5 = P_cir
    for w in (0.25, 0.5, 1.0):
        cand[f"sum coexp+{w}*circ"] = P_cx + w * P_cir
    cand["product coexp*circ"] = P_cx * P_cir
    for M in (200, 500):
        g = np.where(P_cx >= 1 - M / P_cx.shape[1], P_cir, -1.0)   # circuit re-ranks coexp's top M
        cand[f"gate coexp{M}->circ"] = g
    cand["random"] = rng.random(P_cx.shape)

    def evaluate(S):
        top = {p: np.argsort(-S[ti[p]])[:args.K] for p in tl}
        real = np.array([TOP[ridx[p], cr[top[p]]].mean() for p in tl])
        perm = np.zeros(len(tl))
        for _ in range(args.nperm):
            sh = rng.permutation(len(tl))
            for i, p in enumerate(tl):
                q = tl[sh[i]]
                if q == p:
                    q = tl[(sh[i] + 1) % len(tl)]
                perm[i] += TOP[ridx[p], cr[top[q]]].mean()
        perm /= args.nperm
        d = real - perm
        bs = np.array([d[rng.integers(0, len(d), len(d))].mean() for _ in range(2000)])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        uniq = len({int(x) for p in tl for x in top[p]})
        return dict(raw=real.mean() / 0.1, perm=perm.mean() / 0.1, tfspec=d.mean() / 0.1,
                    lo=lo / 0.1, hi=hi / 0.1, distinct=uniq)

    out = {}
    print(f"\n{'method':<26}{'raw':>8}{'perm':>8}{'TF-spec':>9}{'95% CI':>20}{'distinct':>10}")
    print("-" * 82)
    for nm, S in cand.items():
        r = evaluate(S); out[nm] = r
        star = "SIG" if r["lo"] > 0 else "   "
        print(f"{nm:<26}{r['raw']:>8.3f}{r['perm']:>8.3f}{r['tfspec']:>+9.3f}"
              f"  [{r['lo']:+.3f},{r['hi']:+.3f}] {star}{r['distinct']:>8,}", flush=True)
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
