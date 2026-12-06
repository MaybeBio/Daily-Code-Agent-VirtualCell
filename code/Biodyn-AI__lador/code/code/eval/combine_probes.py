"""Can the probes be COMBINED, and is the combination better than its parts?

Reads the per-pair score matrices dumped by unified_grn.py and asks, per model:
  * are the probes REDUNDANT or COMPLEMENTARY?  (inter-probe correlation on the same pairs)
  * does combining beat the best single probe?   (unsupervised, zero-shot)
  * what is the ceiling if you were allowed to fit weights?  (supervised, leave-one-TF-out CV)

Design choices that keep it honest:
  * UNSUPERVISED headline: per-TF z-score each probe, then average. No labels touched, so it stays
    zero-shot and cannot leak. This is the number to quote.
  * SUPERVISED is an UPPER BOUND only, and uses leave-one-TF-out CV — weights are fitted on other TFs
    and applied to a held-out TF. Fitting on all TFs and reporting the fit would be circular.
  * Each layered probe (attention, FFN) is collapsed to ONE component by averaging z-scores across
    layers — NOT by taking its best layer, which would smuggle in best-of-N selection.
  * Component count differs by model (ours 3, scGPT 2 — no bilinear FFN). Combining more components is
    more chances, so we also report ours restricted to the SAME 2 components as scGPT.
  * Same co-expression-matched null as everywhere else.

  python combine_probes.py --npz-glob "results_unified/unified_grn__*.npz" --out combined.json
"""
import os, sys, json, glob, argparse, itertools
import numpy as np
from sklearn.metrics import roc_auc_score
from sklearn.linear_model import LogisticRegression
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import matched_pairs, MATCH_WIN  # noqa: E402  single source of truth

N_PERM = 300


def zrow(S, valid):
    """per-TF standardisation so probes on different scales can be averaged."""
    Z = np.full(S.shape, np.nan)
    for r in range(S.shape[0]):
        v = valid[r]
        x = S[r, v].astype(float)
        if x.size > 2 and x.std() > 1e-9:
            Z[r, v] = (x - x.mean()) / x.std()
    return Z


def matched_sets(valid, tf2t_cols, COEX, T, P):
    """fixed co-expression-matched pos/neg column sets per TF — shared by every probe & combination.
    Uses the SAME matcher as unified_grn.py; this file used to carry a duplicate copy, which is how the
    leaky first-unused matching survived in both places. Import it instead of re-implementing."""
    sets = []
    for r in range(T):
        pos = [j for j in tf2t_cols.get(str(r), tf2t_cols.get(r, [])) if valid[r, j]]
        neg = [j for j in range(P) if j not in set(tf2t_cols.get(str(r), tf2t_cols.get(r, []))) and valid[r, j]]
        if len(pos) < 3 or len(neg) < 3:
            continue
        pairs = matched_pairs(COEX[r, pos], COEX[r, neg], pos, neg)
        if len(pairs) >= 3:
            sets.append((r, [a for a, _ in pairs], [b for _, b in pairs]))
    return sets


def score(Z, sets, rng, n_perm=N_PERM):
    per = []
    for r, pos, neg in sets:
        s = np.r_[Z[r, pos], Z[r, neg]]
        if np.any(~np.isfinite(s)):
            continue
        per.append((s, np.r_[np.ones(len(pos)), np.zeros(len(neg))]))
    if not per:
        return dict(auroc=float("nan"))
    obs = float(np.mean([roc_auc_score(y, s) for s, y in per]))
    null = np.array([np.mean([roc_auc_score(rng.permutation(y), s) for s, y in per]) for _ in range(n_perm)])
    return dict(auroc=obs, null=float(null.mean()), sd=float(null.std()),
                z=float((obs - null.mean()) / (null.std() + 1e-9)),
                p=float((np.sum(null >= obs) + 1) / (n_perm + 1)), n_tf=len(per))


def supervised_loto(comps, sets, rng):
    """UPPER BOUND: logistic regression on probe scores, leave-one-TF-out. Fitted on other TFs only."""
    aur = []
    for i, (r, pos, neg) in enumerate(sets):
        Xtr, ytr = [], []
        for j, (r2, p2, n2) in enumerate(sets):
            if j == i:
                continue
            Xtr.append(np.stack([np.r_[C[r2, p2], C[r2, n2]] for C in comps], 1))
            ytr.append(np.r_[np.ones(len(p2)), np.zeros(len(n2))])
        Xtr = np.vstack(Xtr); ytr = np.concatenate(ytr)
        ok = np.all(np.isfinite(Xtr), 1)
        if ok.sum() < 20 or len(np.unique(ytr[ok])) < 2:
            continue
        Xte = np.stack([np.r_[C[r, pos], C[r, neg]] for C in comps], 1)
        yte = np.r_[np.ones(len(pos)), np.zeros(len(neg))]
        m = np.all(np.isfinite(Xte), 1)
        if m.sum() < 6 or len(np.unique(yte[m])) < 2:
            continue
        lr = LogisticRegression(max_iter=1000).fit(Xtr[ok], ytr[ok])
        aur.append(roc_auc_score(yte[m], lr.decision_function(Xte[m])))
    return float(np.mean(aur)) if aur else float("nan")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--npz-glob", required=True); ap.add_argument("--setup", required=True)
    ap.add_argument("--out", default="combined.json")
    args = ap.parse_args()
    setup = json.load(open(args.setup))["setup"]
    tf2t_cols = setup["tf2t_cols"]; tf_syms = setup["tf_syms"]
    tf2t_by_row = {i: tf2t_cols[s] for i, s in enumerate(tf_syms) if s in tf2t_cols}
    out = {}
    for f in sorted(glob.glob(args.npz_glob)):
        label = os.path.basename(f).split("__")[1].replace(".npz", "")
        d = np.load(f)
        valid, COEX = d["valid"], d["coex"]
        T, P = valid.shape
        sets = matched_sets(valid, tf2t_by_row, COEX, T, P)
        rng = np.random.default_rng(0)
        comps = {"cosine": zrow(d["cosine"], valid),
                 "attention": np.nanmean(np.stack([zrow(d["attention"][i], valid)
                                                   for i in range(d["attention"].shape[0])]), 0)}
        if "ffn" in d:
            comps["ffn"] = np.nanmean(np.stack([zrow(d["ffn"][i], valid)
                                                for i in range(d["ffn"].shape[0])]), 0)
        rec = {"n_tf_scored": len(sets), "singles": {}, "combos": {}}
        for k, Z in comps.items():
            rec["singles"][k] = score(Z, sets, rng)
        # redundancy: correlation between probes on the scored pairs
        rec["corr"] = {}
        keys = list(comps)
        for a, b in itertools.combinations(keys, 2):
            m = valid & np.isfinite(comps[a]) & np.isfinite(comps[b])
            rec["corr"][f"{a}~{b}"] = float(np.corrcoef(comps[a][m], comps[b][m])[0, 1])
        # unsupervised combinations (zero-shot, no labels)
        for k in range(2, len(keys) + 1):
            for cc in itertools.combinations(keys, k):
                Z = np.nanmean(np.stack([comps[c] for c in cc]), 0)
                rec["combos"]["+".join(cc)] = score(Z, sets, rng)
        # supervised upper bound on the full component set
        rec["supervised_loto"] = supervised_loto([comps[c] for c in keys], sets, rng)
        best_single = max((v["auroc"] for v in rec["singles"].values() if not np.isnan(v["auroc"])), default=float("nan"))
        best_combo = max((v["auroc"] for v in rec["combos"].values() if not np.isnan(v["auroc"])), default=float("nan"))
        rec["best_single"] = best_single; rec["best_combo"] = best_combo
        rec["combo_gain"] = best_combo - best_single
        out[label] = rec
        print(f"\n=== {label} ({len(sets)} TFs) ===", flush=True)
        for k, v in rec["singles"].items():
            print(f"  {k:22s} {v['auroc']:.4f}  z={v.get('z',float('nan')):5.2f}", flush=True)
        for k, v in rec["combos"].items():
            print(f"  + {k:20s} {v['auroc']:.4f}  z={v.get('z',float('nan')):5.2f}", flush=True)
        print(f"  redundancy (corr): {rec['corr']}", flush=True)
        print(f"  best single {best_single:.4f} -> best combo {best_combo:.4f}  gain {rec['combo_gain']:+.4f}", flush=True)
        print(f"  supervised LOTO upper bound: {rec['supervised_loto']:.4f}", flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
