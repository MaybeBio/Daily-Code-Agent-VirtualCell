"""Does the directed hierarchy replicate across tissues?

The orientation result (ours314M, aging: per-pair 0.5193, hierarchy 0.5510) is the one finding that
survives the degree/popularity retraction, because comparing D(g->h) against D(h->g) uses the same two
genes both ways and cancels every per-gene property. But it is one tissue, and this project has had
two single-tissue results fail replication already.

Per tissue: its own prep, its own DoRothEA one-way TF->TF edges, its own directed matrix at the SAME
fixed layer L9 (chosen once on aging for EDGE recovery, never re-chosen per tissue and never chosen
for orientation). Then a random-effects test across tissues, which is the standard this project set
for "generalises".

Also reported per tissue: the abundance-ordering control (must be at or below chance) and the overlap
of the inferred top-of-hierarchy TFs across tissues — if the hierarchy is real, the same regulators
should come out on top in different tissues.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


def one(root, layer, rng, B=4000):
    d = np.load(os.path.join(root, "prep.npz"), allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]; ABUND = d["abund"]
    tf2t = json.loads(str(d["tf2t"]))
    ci = {g: j for j, g in enumerate(pool)}; ti = {t: i for i, t in enumerate(tfs)}
    both = [t for t in tfs if t in ci]; idx = {t: i for i, t in enumerate(both)}
    tset = {t: set(tf2t.get(t, [])) for t in tfs}
    pairs = [(a, b) for a in both for b in both
             if a != b and ci[b] in tset[a] and ci[a] not in tset.get(b, set())]
    if len(pairs) < 200:
        return None
    X = np.nan_to_num(np.load(os.path.join(root, "asym314M_L9.npz"))["ffn"][layer]).astype(np.float64)
    F = np.array([[X[ti[a], ci[b]] for b in both] for a in both])
    up = (F - F.T).mean(1)
    ab = np.array([ABUND[ci[t]] for t in both])
    def boot(v):
        bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
        return float(v.mean()), *np.percentile(bs, [2.5, 97.5])
    vp = np.array([1.0 if F[idx[a], idx[b]] > F[idx[b], idx[a]]
                   else (0.5 if F[idx[a], idx[b]] == F[idx[b], idx[a]] else 0.0) for a, b in pairs])
    vh = np.array([1.0 if up[idx[a]] > up[idx[b]]
                   else (0.5 if up[idx[a]] == up[idx[b]] else 0.0) for a, b in pairs])
    va = np.array([1.0 if ab[idx[a]] > ab[idx[b]]
                   else (0.5 if ab[idx[a]] == ab[idx[b]] else 0.0) for a, b in pairs])
    top = [both[i] for i in np.argsort(-up)[:25]]
    return dict(n_pairs=len(pairs), n_tf=len(both), pair=boot(vp), hier=boot(vh), abund=boot(va),
                top=top, asym=float(np.abs(F - F.T).mean() / (np.abs(F).mean() + 1e-12)))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--roots", nargs="+", required=True); ap.add_argument("--layer", type=int, default=9)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    res = {}
    print(f"{'tissue':<11}{'TFs':>5}{'edges':>7}{'asym':>8}{'per-pair':>10}{'hierarchy':>11}"
          f"{'95% CI':>20}{'abund ctrl':>12}")
    for spec in args.roots:
        nm, root = spec.split("=", 1)
        if not os.path.exists(os.path.join(root, "asym314M_L9.npz")):
            print(f"{nm:<11} (pending)"); continue
        r = one(root, args.layer, rng)
        if r is None:
            print(f"{nm:<11} (too few one-way edges)"); continue
        res[nm] = r
        print(f"{nm:<11}{r['n_tf']:>5}{r['n_pairs']:>7}{r['asym']:>8.4f}{r['pair'][0]:>10.4f}"
              f"{r['hier'][0]:>11.4f}   [{r['hier'][1]:.4f}, {r['hier'][2]:.4f}]"
              f"{'*' if r['hier'][1] > 0.5 else ' '}{r['abund'][0]:>11.4f}", flush=True)
    if len(res) >= 2:
        m = np.array([v["hier"][0] for v in res.values()]); k = len(m)
        se = m.std(ddof=1) / np.sqrt(k)
        try:
            from scipy.stats import t as td
            tc = float(td.ppf(0.975, k - 1))
        except Exception:
            tc = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571}.get(k, 2.0)
        lo, hi = m.mean() - tc * se, m.mean() + tc * se
        print(f"\nRANDOM EFFECTS over {k} tissues (t_crit {tc:.3f}): {m.mean():.4f} "
              f"[{lo:.4f}, {hi:.4f}]  vs chance 0.5 -> {'SIG' if lo > 0.5 else 'n.s.'}")
        print(f"above chance in {int((m > 0.5).sum())}/{k} tissues")
        names = list(res)
        print("\nTop-25 hierarchy overlap between tissues (Jaccard):")
        for i in range(len(names)):
            for j in range(i + 1, len(names)):
                a, b = set(res[names[i]]["top"]), set(res[names[j]]["top"])
                print(f"  {names[i]:<10} vs {names[j]:<10} {len(a&b)/len(a|b):.2f}  shared: "
                      f"{', '.join(sorted(a & b)[:6])}")
        from collections import Counter
        c = Counter(t for v in res.values() for t in v["top"])
        print("\nTFs in the top-25 of the most tissues:")
        for t, n in c.most_common(12):
            print(f"  {t:<10} {n}/{len(res)}")
        res["_meta"] = dict(random_effects=[float(m.mean()), float(lo), float(hi)], n=k)
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
