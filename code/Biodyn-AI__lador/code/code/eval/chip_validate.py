"""PUBLIC ChIP VALIDATION — are the model's NOVEL predicted edges supported by independent binding data?

The free version of the wet-lab experiment, and the gate for it. The model recovers DoRothEA-style
edges, which are built largely from BINDING (ChIP/motif/literature) — and we showed it does NOT
predict knockdown response. So binding is the assay aligned with what the model actually learned, and
ChIP-Atlas is a compendium far larger than what went into DoRothEA.

THE QUESTION: take the edges the model predicts that are NOT in DoRothEA — its "novel" calls — and ask
whether the TF actually binds those genes more often than it binds MATCHED control genes.

WHY MATCHED CONTROLS ARE NON-NEGOTIABLE. This project's central finding is that model scores are
dominated by gene POPULARITY, and popular genes are bound by everything. Without matching, a 30% hit
rate is meaningless — it may be the background rate for any popular, highly-expressed gene. Each
novel prediction is therefore paired with a control gene that is:
    * NOT annotated for this TF in DoRothEA and NOT predicted by the model
    * of EXACTLY equal DoRothEA in-degree (popularity)   <- exact, not nearest; see structure_budget
    * nearest available on co-expression with the TF and on expression abundance
so the only thing distinguishing prediction from control is the model's opinion.

A positive here means the model's novel edges carry binding evidence beyond popularity. A null means
do not go to the bench.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights  # noqa: E402
from structure_budget import match_nd  # noqa: E402  exact-degree matcher


def load_chip(path, min_score):
    """ChIP-Atlas target file -> {gene: average binding score}. Column 1 is '<TF>|Average'."""
    out = {}
    with open(path, errors="ignore") as fh:
        fh.readline()
        for ln in fh:
            p = ln.split("\t", 2)
            if len(p) < 2:
                continue
            try:
                v = float(p[1])
            except ValueError:
                continue
            if v >= min_score:
                out[p[0]] = v
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--chip-dir", required=True)
    ap.add_argument("--model", required=True, help="label=key=path")
    ap.add_argument("--topk", type=int, default=100)
    ap.add_argument("--min-score", type=float, default=50.0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    A, COEX, tfs, pool = adjacency(args.prep)
    ti = {t: i for i, t in enumerate(tfs)}; ci = {g: j for j, g in enumerate(pool)}
    indeg = A.sum(0).astype(float)
    d = np.load(args.prep, allow_pickle=True)
    ABUND = np.asarray(d["abund"], float)

    lab, key, path = args.model.split("=", 2)
    M = load_mat(path, key)
    if M.ndim == 3:
        w, _ = fit_weights(M, A, [r for r in range(A.shape[0])
                                  if 20 <= A[r].sum() <= A.shape[1] - 20], rng)
        S = np.tensordot(w, zrows(M, np.arange(M.shape[1])), axes=(0, 0))
    else:
        S = np.nan_to_num(M).astype(np.float32)
    del M

    files = [f for f in sorted(os.listdir(args.chip_dir)) if f.endswith(".tsv")]
    print(f"{'TF':<10}{'novel':>7}{'matched':>8}{'pred bound':>12}{'ctrl bound':>12}{'ratio':>8}")
    print("-" * 60)
    rows, allp, allc = [], [], []
    for f in files:
        tf = f[:-4]
        if tf not in ti:
            continue
        chip = load_chip(os.path.join(args.chip_dir, f), args.min_score)
        if len(chip) < 200:
            print(f"{tf:<10} (chip set too small: {len(chip)})"); continue
        g = ti[tf]
        ann = set(np.flatnonzero(A[g]).tolist())
        order = [j for j in np.argsort(-S[g]) if j not in ann]
        novel = np.array(order[:args.topk])
        # controls: not annotated, not predicted, exact-degree matched + nearest coexp/abundance
        predset = set(order[:max(args.topk * 5, 500)])
        cand = np.array([j for j in range(len(pool)) if j not in ann and j not in predset])
        if len(cand) < len(novel) * 3:
            continue
        pp, nn = match_nd(novel, cand,
                          [(COEX[g][novel], COEX[g][cand]), (ABUND[novel], ABUND[cand])],
                          rng, exact=(indeg[novel], indeg[cand]))
        if len(pp) < 20:
            print(f"{tf:<10} (only {len(pp)} matched)"); continue
        pb = np.array([1.0 if pool[j] in chip else 0.0 for j in pp])
        cb = np.array([1.0 if pool[j] in chip else 0.0 for j in nn])
        allp += pb.tolist(); allc += cb.tolist()
        r = pb.mean() / (cb.mean() + 1e-9)
        print(f"{tf:<10}{len(novel):>7}{len(pp):>8}{pb.mean():>11.1%}{cb.mean():>12.1%}{r:>8.2f}")
        rows.append(dict(tf=tf, n=len(pp), pred=float(pb.mean()), ctrl=float(cb.mean()), ratio=r))

    if not rows:
        print("no TFs scored"); return
    P = np.array(allp); C = np.array(allc)
    dif = P - C
    bs = np.array([dif[rng.integers(0, len(dif), len(dif))].mean() for _ in range(4000)])
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"\nPOOLED over {len(rows)} TFs, {len(P):,} matched pairs")
    print(f"  predicted-novel bound {P.mean():.1%}   matched control bound {C.mean():.1%}")
    print(f"  PAIRED difference {dif.mean():+.1%} [{lo:+.1%},{hi:+.1%}]  "
          f"{'SIGNIFICANT' if lo > 0 else 'n.s.'}")
    print(f"  ratio {P.mean()/(C.mean()+1e-9):.2f}x")
    json.dump(dict(per_tf=rows, pooled=dict(pred=float(P.mean()), ctrl=float(C.mean()),
                                            diff=float(dif.mean()), lo=float(lo), hi=float(hi),
                                            n=len(P))),
              open(args.out, "w"), indent=1)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
