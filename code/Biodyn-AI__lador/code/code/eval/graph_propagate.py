"""Use the inferred network AS A GRAPH: does multi-step influence predict perturbation better?

The FFN probe emits a dense weighted bipartite graph (654 TFs x 11,741 genes, 79% non-zero) but every
result so far reads it FIRST-ORDER ONLY: per TF, does S(g,.) rank annotated targets above matched
non-targets. No transitivity, no paths.

That is plausibly why the annotation and causal benchmarks dissociate. Knockdown response is dominated
by INDIRECT cascades: if g regulates h and h regulates k, knocking down g moves k — but S(g,k) has no
reason to be large, because the probe measures direct pairwise interaction. 653 of 654 TFs are
themselves in the target pool, so TF -> TF -> target paths are fully represented and simply unused.

Construction. Take the square TF->TF block A_tt, row-normalise it (random walk), and sum over path
lengths with decay alpha:

    Influence = A + a*A_tt*A + a^2*A_tt^2*A + ... = (I - a*A_tt)^-1 * A

a 654x654 solve. `--mode indirect` drops the direct term to isolate the multi-step part.

PROTOCOL. alpha is chosen on DoRothEA and then FIXED before Replogle is touched — the same discipline
as the layer choice. The full alpha curve is printed for BOTH benchmarks because the interesting
prediction is a crossover: propagation should HELP the causal benchmark and HURT the annotation one,
since DoRothEA edges are curated as direct.

DEGREE CONTROL. On a 79%-dense symmetric graph, propagation can collapse toward "every TF points at
the same hub genes". `degree` scores every TF by target degree alone — identical row for every TF — so
if propagation is merely recovering centrality, the degree control matches it.
"""
import os, sys, json, glob, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402
from score_2d import auroc  # noqa: E402


def dorothea_sets(prep, matsdir):
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    T, P = len(tfs), len(pool)
    COEX, ABUND = d["coex"], d["abund"]; tf2t = json.loads(str(d["tf2t"]))
    valid = np.ones((T, P), bool)
    for f in sorted(glob.glob(os.path.join(matsdir, "*.npz"))):
        z = np.load(f)
        if "cnt" in z:
            valid &= (z["cnt"] >= 3)
    sets = []
    for r in range(T):
        cols = set(tf2t.get(tfs[r], []))
        pos = [j for j in cols if valid[r, j]]
        neg = [j for j in range(P) if j not in cols and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
        if len(pr) >= 3:
            sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    return d, pool, tfs, sets


def replogle_sets(bulk, pool, tfs, top_frac=0.10):
    from perturb_full import load_bulk
    col = {g: j for j, g in enumerate(pool)}
    M, var, pert, isctrl = load_bulk(bulk)
    vcol = {g: j for j, g in enumerate(var)}
    fin = np.isfinite(M).all(0)
    usable = [g for g in pool if g in vcol and fin[vcol[g]]]
    ui = np.array([vcol[g] for g in usable]); uc = np.array([col[g] for g in usable])
    Ctrl = M[isctrl][:, ui] if isctrl.sum() >= 5 else M[:, ui]
    base = Ctrl.mean(0)
    ab = np.log1p(np.abs(Ctrl).mean(0) * 1e3)
    Cz = (Ctrl - Ctrl.mean(0)) / (Ctrl.std(0) + 1e-8)
    uidx = {g: i for i, g in enumerate(usable)}
    row = {t: i for i, t in enumerate(tfs)}
    out = []
    for t in [x for x in tfs if x in set(pert) and x in vcol]:
        eff = M[pert == t][:, ui].mean(0) - base
        eff = (eff - eff.mean()) / (eff.std() + 1e-8); de = np.abs(eff)
        thr = np.quantile(de, 1 - top_frac)
        pl = np.nonzero(de >= thr)[0]; nl = np.nonzero(de < thr)[0]
        if len(pl) < 5 or len(nl) < 5:
            continue
        tv = Ctrl[:, uidx[t]] if t in uidx else None
        cox = (np.zeros(len(usable)) if tv is None or tv.std() < 1e-8
               else ((tv - tv.mean()) / (tv.std() + 1e-8)) @ Cz / len(tv))
        pr = matched_pairs(cox[pl], cox[nl], list(pl), list(nl), ab[pl], ab[nl])
        if len(pr) >= 5:
            out.append((row[t], np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
    return out, uc


def score(S, sets, cols=None):
    S = np.nan_to_num(S)
    return float(np.mean([auroc((S[r, cols] if cols is not None else S[r])[p],
                                (S[r, cols] if cols is not None else S[r])[n])
                          for r, p, n in sets]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--prep", required=True); ap.add_argument("--mats", required=True)
    ap.add_argument("--ffn", required=True); ap.add_argument("--layer", type=int, required=True)
    ap.add_argument("--bulk", nargs="+", required=True, help="name=path.h5ad")
    ap.add_argument("--topk", type=int, default=0, help="sparsify to top-k per TF before propagating")
    ap.add_argument("--mode", default="full", choices=["full", "indirect"])
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    d, pool, tfs, dsets = dorothea_sets(args.prep, args.mats)
    T, P = len(tfs), len(pool)
    print(f"[gp] DoRothEA: {len(dsets)} TFs", flush=True)
    A0 = np.nan_to_num(np.load(args.ffn)["ffn"][args.layer]).astype(np.float64)

    if args.topk:
        keep = np.zeros_like(A0, bool)
        idx = np.argsort(-A0, axis=1)[:, :args.topk]
        np.put_along_axis(keep, idx, True, axis=1)
        A0 = A0 * keep
        print(f"[gp] sparsified to top-{args.topk} per TF ({100*keep.mean():.2f}% dense)", flush=True)

    ci = {g: j for j, g in enumerate(pool)}
    tf_col = np.array([ci.get(t, -1) for t in tfs])
    have = tf_col >= 0
    Att = np.zeros((T, T))
    Att[:, have] = A0[:, tf_col[have]]
    rs = Att.sum(1, keepdims=True); rs[rs == 0] = 1
    Att = Att / rs                                        # row-stochastic: spectral radius 1

    bulks = {}
    for spec in args.bulk:
        nm, path = spec.split("=", 1)
        bulks[nm] = replogle_sets(path, pool, tfs)
        print(f"[gp] {nm}: {len(bulks[nm][0])} TFs", flush=True)

    alphas = [0.0, 0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
    res = {"alphas": alphas, "dorothea": [], **{k: [] for k in bulks}}
    I = np.eye(T)
    print(f"\n{'alpha':>6}{'DoRothEA':>11}" + "".join(f"{k:>13}" for k in bulks))
    for a in alphas:
        Inf = np.linalg.solve(I - a * Att, A0) if a > 0 else A0.copy()
        if args.mode == "indirect":
            Inf = Inf - A0
        dd = score(Inf, dsets); res["dorothea"].append(dd)
        line = f"{a:>6.1f}{dd:>11.4f}"
        for k, (rs_, uc) in bulks.items():
            v = score(Inf, rs_, uc); res[k].append(v); line += f"{v:>13.4f}"
        print(line, flush=True)

    # degree control: identical row for every TF -> tests "is this just centrality?"
    deg = A0.sum(0)
    Sdeg = np.tile(deg, (T, 1))
    print(f"\nDEGREE CONTROL (same row for every TF — pure target centrality):")
    line = f"{'':>6}{score(Sdeg, dsets):>11.4f}"
    res["degree"] = {"dorothea": score(Sdeg, dsets)}
    for k, (rs_, uc) in bulks.items():
        v = score(Sdeg, rs_, uc); res["degree"][k] = v; line += f"{v:>13.4f}"
    print(line)

    best = int(np.argmax(res["dorothea"]))
    print(f"\nalpha chosen ON DOROTHEA = {alphas[best]} (DoRothEA {res['dorothea'][best]:.4f})")
    for k in bulks:
        print(f"  {k} at that alpha: {res[k][best]:.4f}   (alpha=0 baseline {res[k][0]:.4f}, "
              f"Δ {res[k][best]-res[k][0]:+.4f})")
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"[gp] wrote {args.out}")


if __name__ == "__main__":
    main()
