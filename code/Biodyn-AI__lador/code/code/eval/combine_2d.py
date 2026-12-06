"""Probe COMBINATION under the strict 2-D null (co-expression + abundance matched).

`combine_probes.py` only ever built 1-D (co-expression-only) matched sets, so its combination numbers
inherit the abundance confound — a trivial occurrence-count baseline scores ~0.55 on 1-D matched sets.
This is the same analysis on 2-D matched sets.

Design choices kept from combine_probes.py, because they are what keep it honest:
  * UNSUPERVISED headline: per-TF z-score each probe, then average. No labels touched -> zero-shot.
  * Layered probes (attention, FFN) collapse to ONE component by averaging z-scores ACROSS layers,
    NOT by taking the best layer, which would smuggle in best-of-N selection.
  * SUPERVISED is an UPPER BOUND only, via leave-one-TF-out CV: weights fitted on the other TFs and
    applied to a held-out TF. Fitting on all TFs and reporting the fit would be circular.
"""
import os, sys, json, glob, argparse, itertools
from collections import defaultdict
import numpy as np, torch
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, SEED  # noqa: E402

N_PERM = 500


def zrow(S, valid):
    Z = np.full(S.shape, np.nan)
    for r in range(S.shape[0]):
        v = valid[r]
        x = S[r, v].astype(float)
        if x.size > 2 and x.std() > 1e-9:
            Z[r, v] = (x - x.mean()) / x.std()
    return Z


def score(Z, sets, rng, n_perm=N_PERM):
    per = []
    for r, pp, nn in sets:
        s = np.r_[Z[r, pp], Z[r, nn]]
        if np.any(~np.isfinite(s)):
            continue
        per.append((s, np.r_[np.ones(len(pp)), np.zeros(len(nn))]))
    if not per:
        return dict(auroc=float("nan"))
    obs = float(np.mean([roc_auc_score(y, s) for s, y in per]))
    null = np.array([np.mean([roc_auc_score(rng.permutation(y), s) for s, y in per])
                     for _ in range(n_perm)])
    return dict(auroc=obs, z=float((obs - null.mean()) / (null.std() + 1e-9)), n_tf=len(per))


def supervised_loto(comps, sets):
    aur = []
    for i, (r, pp, nn) in enumerate(sets):
        Xtr, ytr = [], []
        for j, (r2, p2, n2) in enumerate(sets):
            if j == i:
                continue
            Xtr.append(np.stack([np.r_[C[r2, p2], C[r2, n2]] for C in comps], 1))
            ytr.append(np.r_[np.ones(len(p2)), np.zeros(len(n2))])
        Xtr = np.vstack(Xtr); ytr = np.concatenate(ytr)
        ok = np.all(np.isfinite(Xtr), 1)
        Xte = np.stack([np.r_[C[r, pp], C[r, nn]] for C in comps], 1)
        yte = np.r_[np.ones(len(pp)), np.zeros(len(nn))]
        m = np.all(np.isfinite(Xte), 1)
        if ok.sum() < 20 or m.sum() < 6 or len(np.unique(yte[m])) < 2:
            continue
        lr = LogisticRegression(max_iter=1000).fit(Xtr[ok], ytr[ok])
        aur.append(roc_auc_score(yte[m], lr.decision_function(Xte[m])))
    return float(np.mean(aur)) if aur else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--setup", required=True); ap.add_argument("--npz-glob", required=True)
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--cells", type=int, default=600); ap.add_argument("--out", default="combined_2d.json")
    args = ap.parse_args()
    setup = json.load(open(args.setup))["setup"]
    pool_syms, tf_syms = setup["pool_syms"], setup["tf_syms"]
    tf2t = setup["tf2t_cols"]
    tf2t_by_row = {i: tf2t[s] for i, s in enumerate(tf_syms) if s in tf2t}
    vocab = json.load(open(args.vocab))

    data = torch.load(args.cache)
    Nc = min(args.cells, data["gid"].shape[0])
    idx = torch.randperm(data["gid"].shape[0], generator=torch.Generator().manual_seed(SEED))[:Nc]
    gidA = data["gid"][idx].numpy(); nA = data["n"][idx].numpy()
    occ = defaultdict(int)
    for i in range(Nc):
        for t in range(int(nA[i])):
            occ[int(gidA[i, t])] += 1
    ABUND = np.log1p(np.array([occ.get(vocab[g], 0) for g in pool_syms], float))

    out = {}
    for f in sorted(glob.glob(args.npz_glob)):
        label = os.path.basename(f).split("__")[1].replace(".npz", "")
        d = np.load(f)
        valid, COEX = d["valid"], d["coex"]
        T, P = valid.shape
        if P != len(pool_syms) or T != len(tf_syms):
            print(f"[c2d] SKIP {label}: {T}x{P} vs setup {len(tf_syms)}x{len(pool_syms)}", flush=True)
            continue
        sets = []
        for r in range(T):
            cols = set(tf2t_by_row.get(r, []))
            pos = [j for j in cols if valid[r, j]]
            neg = [j for j in range(P) if j not in cols and valid[r, j]]
            if len(pos) < 3 or len(neg) < 3:
                continue
            pr = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg, ABUND[pos], ABUND[neg])
            if len(pr) >= 3:
                sets.append((r, np.array([a for a, _ in pr]), np.array([b for _, b in pr])))
        comps = {"cosine": zrow(d["cosine"], valid),
                 "attention": np.nanmean(np.stack([zrow(d["attention"][i], valid)
                                                   for i in range(d["attention"].shape[0])]), 0)}
        if "ffn" in d:
            comps["ffn"] = np.nanmean(np.stack([zrow(d["ffn"][i], valid)
                                                for i in range(d["ffn"].shape[0])]), 0)
        rng = np.random.default_rng(SEED)
        rec = {"n_tf": len(sets), "singles": {}, "combos": {}, "corr": {}}
        for k, Z in comps.items():
            rec["singles"][k] = score(Z, sets, rng)
        keys = list(comps)
        for a, b in itertools.combinations(keys, 2):
            m = valid & np.isfinite(comps[a]) & np.isfinite(comps[b])
            rec["corr"][f"{a}~{b}"] = float(np.corrcoef(comps[a][m], comps[b][m])[0, 1])
        for k in range(2, len(keys) + 1):
            for cc in itertools.combinations(keys, k):
                rec["combos"]["+".join(cc)] = score(np.nanmean(np.stack([comps[c] for c in cc]), 0),
                                                    sets, rng)
        rec["supervised_loto"] = supervised_loto([comps[c] for c in keys], sets)
        bs = max((v["auroc"] for v in rec["singles"].values() if not np.isnan(v["auroc"])), default=np.nan)
        bc = max((v["auroc"] for v in rec["combos"].values() if not np.isnan(v["auroc"])), default=np.nan)
        rec["best_single"], rec["best_combo"], rec["combo_gain"] = bs, bc, bc - bs
        out[label] = rec
        print(f"\n=== {label}  ({len(sets)} TFs, 2-D matched) ===", flush=True)
        for k, v in rec["singles"].items():
            print(f"   {k:22s} {v['auroc']:.4f}  z={v.get('z', float('nan')):+5.2f}", flush=True)
        for k, v in rec["combos"].items():
            print(f" + {k:22s} {v['auroc']:.4f}  z={v.get('z', float('nan')):+5.2f}", flush=True)
        print(f"   corr {({k: round(x, 3) for k, x in rec['corr'].items()})}", flush=True)
        print(f"   best single {bs:.4f} -> best UNSUPERVISED combo {bc:.4f}  ({bc-bs:+.4f})", flush=True)
        print(f"   SUPERVISED leave-one-TF-out upper bound {rec['supervised_loto']:.4f}  "
              f"({rec['supervised_loto']-bs:+.4f} vs best single)", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\n[c2d] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
