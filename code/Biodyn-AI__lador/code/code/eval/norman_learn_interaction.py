"""Can anything be TRAINED on Norman? Predict the interaction term from the two single responses.

THE FRAMING MATTERS. "Predict a perturbation's response from gene identity" has 105 training examples
and is hopeless. But the interaction question can be posed per GENE:

    for a double A_B and a gene h:  I_h = dAB_h - (dA_h + dB_h)
    predict I_h from (dA_h, dB_h) and simple functions of them

That is 115 pairs x ~4,000 genes = ~460,000 training examples. Whole PAIRS are held out, so no gene
from an evaluation pair is ever seen in training.

THE HYPOTHESIS THIS TESTS. Much of what looks like "gene-gene interaction" may simply be SATURATION:
if two knockouts push the same gene in the same direction, the combined effect is smaller than the
sum, because expression cannot fall below zero or rise without limit. That is predictable from
(dA_h, dB_h) ALONE — it needs no knowledge of any regulatory network. If a model using only those two
numbers captures most of I, then the interaction term is mostly a ceiling/floor effect, and the
earlier finding that no method predicts pair-specific interaction is explained rather than merely
observed.

BASELINES, in increasing order of what they are allowed to know:
  additive        predict I = 0 (the double is exactly the sum of the singles)
  sum-only        linear in (dA + dB) — captures simple shrinkage of large responses
  saturation      adds the product, min, max and sign agreement — no network knowledge at all
  +gene identity  adds a per-gene offset fitted on TRAINING pairs, to see if some genes are simply
                  always non-additive
Ceiling comes from the split-half reliability of the I profile, Spearman-Brown corrected to the
full-data estimate.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--h5ad", required=True); ap.add_argument("--top-genes", type=int, default=4000)
    ap.add_argument("--min-single", type=int, default=60); ap.add_argument("--min-double", type=int, default=120)
    ap.add_argument("--folds", type=int, default=5); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    import scanpy as sc
    from sklearn.linear_model import Ridge
    rng = np.random.default_rng(SEED)

    a = sc.read_h5ad(args.h5ad)
    if a.X.max() > 50:
        sc.pp.normalize_total(a, target_sum=1e4); sc.pp.log1p(a)
    X = a.X.tocsr()
    lab = a.obs["perturbation"].astype(str).values
    low = np.array([x.lower() for x in lab])
    ctrl = np.flatnonzero(np.isin(low, ["control", "ctrl"]))
    gm = np.asarray(X.mean(0)).ravel(); keep = np.argsort(-gm)[: args.top_genes]
    cmean = np.asarray(X[ctrl].mean(0)).ravel()[keep]

    def delta(idx):
        return np.asarray(X[idx].mean(0)).ravel()[keep] - cmean

    singles = {p: np.flatnonzero(lab == p) for p in np.unique(lab)
               if "_" not in p and p.lower() not in ("control", "ctrl")}
    singles = {p: i for p, i in singles.items() if len(i) >= args.min_single}
    DA = {p: delta(i) for p, i in singles.items()}
    P = []
    for p in np.unique(lab):
        if "_" not in p or (lab == p).sum() < args.min_double:
            continue
        x, y = p.split("_", 1)
        if x in singles and y in singles:
            P.append((p, x, y))
    print(f"[norman] {len(singles)} singles | {len(P)} doubles | {len(keep)} genes -> "
          f"{len(P)*len(keep):,} (pair,gene) training examples", flush=True)

    I, A_, B_, rel1, rel2 = [], [], [], [], []
    for p, x, y in P:
        idx = np.flatnonzero(lab == p); rng.shuffle(idx); h = len(idx) // 2
        ab1, ab2 = delta(idx[:h]), delta(idx[h:2 * h])
        add = DA[x] + DA[y]
        I.append(0.5 * (ab1 + ab2) - add); A_.append(DA[x]); B_.append(DA[y])
        rel1.append(ab1 - add); rel2.append(ab2 - add)
    I = np.stack(I); A_ = np.stack(A_); B_ = np.stack(B_)
    r_half = np.mean([np.corrcoef(rel1[i], rel2[i])[0, 1] for i in range(len(P))])
    r_full = 2 * r_half / (1 + r_half)          # Spearman-Brown: reliability of the full-data estimate
    print(f"[ceiling] I profile split-half {r_half:.4f} -> full-data reliability {r_full:.4f} "
          f"-> a perfect model reaches ~{np.sqrt(r_full):.3f}", flush=True)

    def feats(a_, b_, kind):
        s, d = a_ + b_, a_ - b_
        if kind == "sum-only":
            return np.column_stack([s])
        if kind == "saturation":
            return np.column_stack([s, a_ * b_, np.minimum(a_, b_), np.maximum(a_, b_),
                                    np.abs(a_) + np.abs(b_), np.sign(a_) * np.sign(b_), d ** 2])
        raise ValueError(kind)

    fold = rng.integers(0, args.folds, len(P))
    G = len(keep)
    res = {}
    for kind in ("additive", "sum-only", "saturation", "saturation+gene"):
        pred = np.zeros_like(I)
        for f in range(args.folds):
            tr, te = np.flatnonzero(fold != f), np.flatnonzero(fold == f)
            if len(te) == 0 or len(tr) < 5:
                continue
            if kind == "additive":
                continue                                   # prediction is exactly zero
            Ftr = feats(A_[tr].ravel(), B_[tr].ravel(), kind.replace("+gene", ""))
            Fte = feats(A_[te].ravel(), B_[te].ravel(), kind.replace("+gene", ""))
            if kind.endswith("+gene"):
                # per-gene mean interaction, estimated on TRAINING pairs only
                goff = I[tr].mean(0)
                Ftr = np.column_stack([Ftr, np.tile(goff, len(tr))])
                Fte = np.column_stack([Fte, np.tile(goff, len(te))])
            m = Ridge(alpha=1.0).fit(Ftr, I[tr].ravel())
            pred[te] = m.predict(Fte).reshape(len(te), G)
        per = [np.corrcoef(pred[i], I[i])[0, 1] for i in range(len(P))
               if pred[i].std() > 0 and I[i].std() > 0]
        # variance of I explained, pooled
        ss = 1 - ((I - pred) ** 2).sum() / (I ** 2).sum()
        bs = np.array([np.mean(np.array(per)[rng.integers(0, len(per), len(per))])
                       for _ in range(2000)]) if per else np.array([0.0])
        lo, hi = np.percentile(bs, [2.5, 97.5])
        res[kind] = dict(corr=float(np.mean(per)) if per else 0.0, lo=float(lo), hi=float(hi),
                         var_explained=float(ss), n=len(per))
        print(f"  {kind:<18} corr(pred I, true I) = {res[kind]['corr']:+.4f} "
              f"[{lo:+.4f},{hi:+.4f}]   variance of I explained = {ss:+.3f}", flush=True)
    res["_ceiling"] = dict(split_half=float(r_half), full=float(r_full),
                           ceiling=float(np.sqrt(r_full)), n_pairs=len(P), n_genes=int(G))
    json.dump(res, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
