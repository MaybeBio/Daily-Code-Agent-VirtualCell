"""FROZEN-TRANSFER replication of the task-level metrics across tissues.

aging is the FITTING tissue. Layer choice and combiner weights are fitted there ONCE, on all of its
TFs, and applied UNCHANGED to the held-out tissues. Refitting per tissue would only show the method
can be re-tuned; freezing tests whether it TRANSFERS, which is the claim worth making — and it is the
standard this project already uses for "generalises".

Transfer is well defined even though every tissue has its own pool and TF list (lung 757x14615,
cd34 495x8945): a combiner is n_layers scalars, and n_layers is a property of the MODEL, not of the
tissue. So the weights move; only the matrices they multiply change.

Runs on whichever machine holds the matrices and emits ONLY per-tissue metrics — the tensors are
~1 GB each and there are ~20 of them, so moving numbers instead of tensors is the whole point.
Merge the JSONs afterwards.

  python replicate_score.py --fit-prep aging_prep.npz --tissues gut=gut_prep.npz,... \
      --spec "ours1.13B FFN:ffn:/data/{t}_1p13B_ffn.npz" --out repl_1p13B.json
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402


# Optional GROUND-TRUTH OVERRIDE. The default tf2t baked into the preps is the DoRothEA+TRRUST union,
# which is 88% DoRothEA level-D and enriched only 1.05x for real perturbation (level A is 1.37x). Set
# this to (omnipath_tsv, {levels}) to rebuild the adjacency from a confidence-filtered edge set
# instead. Level A alone is too thin to score (19-45 TFs with >=20 targets vs 194-289 for the union);
# A+B+C keeps 134-210 while dropping the near-useless D bulk.
GT_OVERRIDE = None


def _gt_from_omnipath(path, levels, tfs, pool):
    import csv
    ps = {g: j for j, g in enumerate(pool)}; ts = {t: i for i, t in enumerate(tfs)}
    A = np.zeros((len(tfs), len(pool)), np.int8)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            lv = set((r.get("dorothea_level") or "").split(";"))
            if not (lv & levels):
                continue
            i = ts.get(r.get("source_genesymbol")); j = ps.get(r.get("target_genesymbol"))
            if i is not None and j is not None and r["source_genesymbol"] != r["target_genesymbol"]:
                A[i, j] = 1
    return A


def adjacency(prep):
    d = np.load(prep, allow_pickle=True)
    pool = [str(x) for x in d["pool"]]; tfs = [str(x) for x in d["tfs"]]
    tf2t = json.loads(str(d["tf2t"])); T, P = len(tfs), len(pool)
    A = np.zeros((T, P), np.int8)
    for i, t in enumerate(tfs):
        c = tf2t.get(t, [])
        if c:
            A[i, np.asarray(c, int)] = 1
    if GT_OVERRIDE is not None:
        A = _gt_from_omnipath(GT_OVERRIDE[0], GT_OVERRIDE[1], tfs, pool)
    return A, np.abs(np.asarray(d["coex"], float)), tfs, pool


def load_mat(path, key):
    if not os.path.exists(path):
        return None
    z = np.load(path)
    k = key if key in z else ("attention" if key == "attn" and "attention" in z else None)
    return None if k is None else z[k]


def zrows(M, rows):
    """per-TF z-score of each layer, restricted to `rows`."""
    Z = np.empty((M.shape[0], len(rows), M.shape[2]), np.float32)
    for L in range(M.shape[0]):
        S = np.nan_to_num(M[L][rows]).astype(np.float32)
        Z[L] = (S - S.mean(1, keepdims=True)) / (S.std(1, keepdims=True) + 1e-9)
    return Z


def hit10_of(S, A, rows, tgt):
    """Reverse metric: for each target gene, is a true regulator in the top 10 of all TFs?"""
    T = A.shape[0]
    full = np.zeros(A.shape, np.float32); full[rows] = S
    out = []
    for h in tgt:
        true_tf = np.flatnonzero(A[:, h])
        if len(true_tf) == 0 or len(true_tf) == T:
            continue
        order = np.argsort(-full[:, h]); rk = np.empty(T, int); rk[order] = np.arange(T)
        out.append(1.0 if int(rk[true_tf].min()) < 10 else 0.0)
    return float(np.mean(out)) if out else float("nan")


def fit_weights_reverse(M, A, rows, rng, n_genes=3000):
    """Fit layer weights against the REVERSE objective, and select the layer by hit@10.

    WHY THIS EXISTS. fit_weights() optimises a logistic loss over (TF, target) edge labels with
    negatives drawn *within a TF's row* — that is a FORWARD objective. It buys P@20 by concentrating
    predictions on few genes, and concentration is precisely what destroys the reverse task. Measured
    on ours314M FFN fitted on lung: forward-combined hit@10 0.282 vs its own single layer L9 at 0.501.
    The combiner was not "worse at reverse", it was optimising something else.

    The reverse objective flips the axis: for a GENE, the positives are the TFs that regulate it and
    the negatives are TFs that do not, so the logistic weights learn to rank COLUMNS. Row z-scoring is
    kept — for the reverse task it removes each TF's global offset, which is the out-degree analogue
    of the popularity confound and would otherwise let one loud TF win every gene.
    """
    from sklearn.linear_model import LogisticRegression
    Z = zrows(M, rows)                                    # (L, len(rows), P)
    rowsA = np.asarray(rows)
    sub = A[rowsA]                                        # (len(rows), P)
    cand = np.flatnonzero((sub.sum(0) >= 1) & (sub.sum(0) < len(rowsA)))
    if len(cand) > n_genes:
        cand = rng.choice(cand, size=n_genes, replace=False)
    Xs, ys = [], []
    for h in cand:
        pos = np.flatnonzero(sub[:, h] == 1)
        nneg = min(len(pos) * 3, int((sub[:, h] == 0).sum()))
        neg = rng.choice(np.flatnonzero(sub[:, h] == 0), size=nneg, replace=False)
        gi = np.r_[pos, neg]
        Xs.append(Z[:, gi, h].T); ys.append(np.r_[np.ones(len(pos)), np.zeros(len(neg))])
    lr = LogisticRegression(C=0.01, max_iter=1000, solver="lbfgs").fit(np.vstack(Xs),
                                                                      np.concatenate(ys))
    tgt = cand if len(cand) <= 3000 else rng.choice(cand, 3000, replace=False)
    h10 = [hit10_of(np.nan_to_num(M[L][rowsA]).astype(np.float32), A, rowsA, tgt)
           for L in range(M.shape[0])]
    del Z
    return lr.coef_.ravel().astype(np.float32), int(np.nanargmax(h10))


def fit_weights(M, A, rows, rng):
    """Fit ONE weight per layer on the fitting tissue. Returns (weights, best_single_layer)."""
    from sklearn.linear_model import LogisticRegression
    Z = zrows(M, rows)
    Xs, ys = [], []
    for i, t in enumerate(rows):
        pos = np.flatnonzero(A[t] == 1)
        nneg = min(len(pos) * 3, int((A[t] == 0).sum()))
        neg = rng.choice(np.flatnonzero(A[t] == 0), size=nneg, replace=False)
        cols = np.r_[pos, neg]
        Xs.append(Z[:, i, cols].T); ys.append(np.r_[np.ones(len(pos)), np.zeros(len(neg))])
    lr = LogisticRegression(C=0.01, max_iter=1000, solver="lbfgs").fit(np.vstack(Xs),
                                                                      np.concatenate(ys))
    p20 = [np.mean([A[t, np.argsort(-np.nan_to_num(M[L][t]))[:20]].mean() for t in rows])
           for L in range(M.shape[0])]
    return lr.coef_.ravel().astype(np.float32), int(np.argmax(p20))


def metrics(S, A, rows, rng, B=1000):
    """P@20 (bootstrap over TFs) and hit@10 (bootstrap over target genes), plus coverage."""
    T, P = A.shape
    p20, nominated = [], set()
    for t in rows:
        o = np.argsort(-S[t])[:20]
        p20.append(float(A[t, o].mean())); nominated.update(o.tolist())
    tgt = np.flatnonzero(A.sum(0) >= 1)
    hits = []
    for h in tgt:
        col = S[:, h]; true_tf = np.flatnonzero(A[:, h])
        if len(true_tf) == 0 or len(true_tf) == T:
            continue
        order = np.argsort(-col); rk = np.empty(T, int); rk[order] = np.arange(T)
        hits.append(1.0 if int(rk[true_tf].min()) < 10 else 0.0)
    def boot(v):
        v = np.asarray(v, float)
        bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
        return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))
    m1, l1, h1 = boot(p20); m2, l2, h2 = boot(hits)
    return dict(p20=m1, p20_ci=[l1, h1], base=float(A[rows].mean()), lift=m1 / (A[rows].mean() + 1e-9),
                hit10=m2, hit10_ci=[l2, h2], distinct=len(nominated), n_tf=len(rows),
                n_tgt=len(hits))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit-prep", required=True)
    ap.add_argument("--fit-name", default="aging", help="tissue name substituted into {t} for the FITTING matrices")
    ap.add_argument("--fit-mat", default="", help="label:key:path template for the FITTING tissue")
    ap.add_argument("--tissues", required=True, help="name=prep.npz,name=prep.npz")
    ap.add_argument("--spec", nargs="+", required=True,
                    help='"label:key:/path/with/{t}.npz"  key in {ffn,attn,attention,cosine}')
    ap.add_argument("--objective", default="both", choices=["forward", "reverse", "both"])
    ap.add_argument("--gt-omnipath", default=None, help="rebuild ground truth from this OmniPath TSV")
    ap.add_argument("--gt-levels", default="A,B,C", help="dorothea_level values to keep")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    if args.gt_omnipath:
        globals()["GT_OVERRIDE"] = (args.gt_omnipath, set(args.gt_levels.split(",")))
        print(f"[GT] ground truth = DoRothEA levels {args.gt_levels} from {args.gt_omnipath}",
              flush=True)

    Af, COEXf, _, _ = adjacency(args.fit_prep)
    fit_rows = [r for r in range(Af.shape[0]) if 20 <= Af[r].sum() <= Af.shape[1] - 20]
    print(f"[fit] {args.fit_name}: {len(fit_rows)} TFs with >=20 targets", flush=True)

    tissues = [x.split("=", 1) for x in args.tissues.split(",")]
    out = {}
    for spec in args.spec:
        label, key, tmpl = spec.split(":", 2)
        fpath = tmpl.format(t=args.fit_name)
        M = load_mat(fpath, key)
        if M is None:
            print(f"[skip] {label}: fitting matrix {fpath} absent", flush=True); continue
        layered = M.ndim == 3
        wr, blr = None, None
        if layered:
            w, bl = fit_weights(M, Af, fit_rows, rng)
            msg = f"[fit] {label}: FORWARD layer L{bl}"
            if args.objective in ("reverse", "both"):
                wr, blr = fit_weights_reverse(M, Af, fit_rows, rng)
                msg += f" | REVERSE layer L{blr}"
            print(msg + f", {M.shape[0]} layers", flush=True)
        else:
            w, bl = None, None
        del M
        out[label] = {"fit": {"layer": bl, "weights": None if w is None else w.tolist()},
                      "tissues": {}}
        for tname, tprep in tissues:
            path = tmpl.format(t=tname)
            Mt = load_mat(path, key)
            if Mt is None:
                print(f"  [skip] {label}/{tname}: {path} absent", flush=True); continue
            At, COEXt, _, _ = adjacency(tprep)
            if Mt.shape[-2:] != At.shape:
                print(f"  [skip] {label}/{tname}: shape {Mt.shape[-2:]} != {At.shape}", flush=True)
                del Mt; continue
            rows = [r for r in range(At.shape[0]) if 20 <= At[r].sum() <= At.shape[1] - 20]
            if len(rows) < 20:
                print(f"  [skip] {label}/{tname}: only {len(rows)} usable TFs", flush=True)
                del Mt; continue
            rev_c = rev_s = None      # MUST reset per tissue/spec: previously this was only
            # assigned inside the layered branch, so an unlayered spec either crashed (if it ran
            # first) or silently INHERITED the previous spec's array (if a layered one ran first).
            if layered:
                if Mt.shape[0] != len(w):
                    print(f"  [skip] {label}/{tname}: {Mt.shape[0]} layers != {len(w)}", flush=True)
                    del Mt; continue
                Z = zrows(Mt, rows)
                comb = np.tensordot(w, Z, axes=(0, 0))          # FROZEN weights
                single = np.nan_to_num(Mt[bl][rows]).astype(np.float32)   # FROZEN layer
                if wr is not None and Mt.shape[0] == len(wr):
                    rev_c = np.tensordot(wr, Z, axes=(0, 0))
                    rev_s = np.nan_to_num(Mt[blr][rows]).astype(np.float32)
                else:
                    rev_c = rev_s = None
                del Z
            else:
                comb = single = np.nan_to_num(Mt[rows]).astype(np.float32)
            del Mt
            full_c = np.zeros(At.shape, np.float32); full_c[rows] = comb
            full_s = np.zeros(At.shape, np.float32); full_s[rows] = single
            r = {"combined": metrics(full_c, At, rows, rng)}
            if layered:
                r["single"] = metrics(full_s, At, rows, rng)
            if rev_c is not None:
                fr = np.zeros(At.shape, np.float32); fr[rows] = rev_c
                fs = np.zeros(At.shape, np.float32); fs[rows] = rev_s
                r["rev_combined"] = metrics(fr, At, rows, rng)
                r["rev_single"] = metrics(fs, At, rows, rng)
            out[label]["tissues"][tname] = r
            c = r["combined"]
            print(f"  {label:<26} {tname:<10} P@20 {c['p20']:.3f} [{c['p20_ci'][0]:.3f},"
                  f"{c['p20_ci'][1]:.3f}] lift {c['lift']:.2f}x | hit@10 {c['hit10']:.3f} "
                  f"[{c['hit10_ci'][0]:.3f},{c['hit10_ci'][1]:.3f}] | {c['n_tf']} TFs", flush=True)
        # random effects over tissues (the project standard for "generalises")
        for var in ("combined", "single", "rev_combined", "rev_single"):
            v = [t[var] for t in out[label]["tissues"].values() if var in t]
            if len(v) >= 2:
                for mk in ("p20", "hit10", "lift"):
                    a = np.array([x[mk] for x in v]); k = len(a)
                    se = a.std(ddof=1) / np.sqrt(k)
                    tc = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571}.get(k, 2.0)
                    out[label].setdefault("random_effects", {}).setdefault(var, {})[mk] = \
                        [float(a.mean()), float(a.mean() - tc * se), float(a.mean() + tc * se), k]
                re = out[label]["random_effects"][var]
                print(f"  >> {label} [{var}] RANDOM-EFFECTS over {re['p20'][3]} tissues: "
                      f"P@20 {re['p20'][0]:.3f} [{re['p20'][1]:.3f},{re['p20'][2]:.3f}]  "
                      f"hit@10 {re['hit10'][0]:.3f} [{re['hit10'][1]:.3f},{re['hit10'][2]:.3f}]",
                      flush=True)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
