"""Can the REVERSE task ("what regulates gene h?") be improved by exploiting the scatter?

THE OBSERVATION THIS ATTACKS. Single layers of the same probe give wildly different reverse scores
(ours314M FFN: L3 0.238, L9 0.501, L23 0.451), no selection rule reliably finds the good one, and the
weighted-z-sum combiner (0.368) sits BELOW the best single layer. A weighted sum is a consensus
operator: it smooths exactly the disagreement that is carrying the signal.

hit@10 is a COVERAGE metric — it needs only ONE true regulator inside the top 10 of 654 TFs. So the
right operator is a UNION, not a consensus: a TF should be promoted if ANY layer ranks it highly,
even if the others do not. That is min-rank. Everything here follows from that one observation.

Schemes tested (all evaluated with frozen choices made on the FIT tissue only):
  single-fwd     best layer by P@20        — the accidental 0.501, as baseline
  rev-combined   weighted z-sum, reverse objective  — the current principled number, 0.368
  mean-rank      Borda over layers         — label-free consensus, scale-invariant
  min-rank       best-of-layers per gene   — label-free UNION; the one aligned with hit@10
  topk-min-rank  min-rank over the k layers that rank best ACROSS TISSUES, not on one
  xmodel-*       the same rank operators applied ACROSS MODELS rather than layers

Rank operators need no fitting at all, so they cannot overfit the fit tissue — which matters here
because layer selection demonstrably does not transfer.
"""
import os, sys, json, argparse
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency, load_mat, zrows, fit_weights, fit_weights_reverse  # noqa: E402


def percentile_scores(S):
    """Per-GENE percentile of each TF: 1.0 = best regulator for that gene, 0.0 = worst.

    Everything downstream must live on this scale. metrics() fills TFs outside `rows` with 0, so a
    score must stay >= 0 or those unscored TFs would silently outrank real predictions.
    """
    n = S.shape[0]
    order = np.argsort(-S, axis=0)
    rk = np.empty_like(order)
    np.put_along_axis(rk, order, np.arange(n)[:, None].repeat(S.shape[1], 1), axis=0)
    return 1.0 - rk / max(1, n - 1)


def layer_percentiles(M, rows):
    return np.stack([percentile_scores(np.nan_to_num(M[L][rows]).astype(np.float32))
                     for L in range(M.shape[0])])


def hit10(S_rows, A, rows, tgt):
    T = A.shape[0]
    full = np.zeros(A.shape, np.float32); full[rows] = S_rows
    out = []
    for h in tgt:
        tt = np.flatnonzero(A[:, h])
        if len(tt) == 0 or len(tt) == T:
            continue
        order = np.argsort(-full[:, h]); rk = np.empty(T, int); rk[order] = np.arange(T)
        out.append(1.0 if int(rk[tt].min()) < 10 else 0.0)
    return np.asarray(out, float)


def boot(v, rng, B=1000):
    v = np.asarray(v, float)
    if len(v) < 2:
        return float("nan"), float("nan"), float("nan")
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def p20(S_rows, A, rows):
    return float(np.mean([A[t, np.argsort(-S_rows[i])[:20]].mean() for i, t in enumerate(rows)]))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--fit-prep", required=True); ap.add_argument("--fit-name", required=True)
    ap.add_argument("--tissues", required=True)
    ap.add_argument("--spec", nargs="+", required=True)
    ap.add_argument("--topk", type=int, default=6)
    ap.add_argument("--gt-omnipath", default=None); ap.add_argument("--gt-levels", default="A,B,C")
    ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)
    if args.gt_omnipath:
        import replicate_score as _rs
        _rs.GT_OVERRIDE = (args.gt_omnipath, set(args.gt_levels.split(",")))
        print(f"[GT] DoRothEA levels {args.gt_levels}", flush=True)

    Af, _, _, _ = adjacency(args.fit_prep)
    fit_rows = np.array([r for r in range(Af.shape[0]) if 20 <= Af[r].sum() <= Af.shape[1] - 20])
    fit_tgt = np.flatnonzero((Af[fit_rows].sum(0) >= 1) & (Af[fit_rows].sum(0) < len(fit_rows)))
    if len(fit_tgt) > 3000:
        fit_tgt = rng.choice(fit_tgt, 3000, replace=False)
    print(f"[fit] {args.fit_name}: {len(fit_rows)} TFs, {len(fit_tgt)} target genes", flush=True)

    specs = [s.split(":", 2) for s in args.spec]
    tissues = [x.split("=", 1) for x in args.tissues.split(",")]
    frozen = {}
    for label, key, tmpl in specs:
        M = load_mat(tmpl.format(t=args.fit_name), key)
        if M is None or M.ndim != 3:
            print(f"[skip fit] {label}"); continue
        wf, bl = fit_weights(M, Af, fit_rows, rng)
        wr, _ = fit_weights_reverse(M, Af, fit_rows, rng)
        Pc = layer_percentiles(M, fit_rows)
        per_layer = [hit10(Pc[L], Af, fit_rows, fit_tgt).mean() for L in range(M.shape[0])]
        topk = list(np.argsort(-np.asarray(per_layer))[: args.topk])
        frozen[label] = dict(key=key, tmpl=tmpl, w_fwd=wf, layer_fwd=bl, w_rev=wr, topk=topk,
                             nlayer=M.shape[0])
        print(f"[fit] {label}: fwd L{bl} | top-{args.topk} reverse layers {topk}", flush=True)
        del M, Pc

    res = {}
    xmodel = {}
    for tname, tprep in tissues:
        At, _, _, _ = adjacency(tprep)
        rows = np.array([r for r in range(At.shape[0]) if 20 <= At[r].sum() <= At.shape[1] - 20])
        tgt = np.flatnonzero(At.sum(0) >= 1)
        for label, f in frozen.items():
            M = load_mat(f["tmpl"].format(t=tname), f["key"])
            if M is None or M.shape[-2:] != At.shape or M.shape[0] != f["nlayer"]:
                print(f"  [skip] {label}/{tname}"); continue
            Z = zrows(M, rows)
            Pc = layer_percentiles(M, rows)
            del M
            cand = {
                "single-fwd":     Pc[f["layer_fwd"]],
                "rev-combined":   np.tensordot(f["w_rev"], Z, axes=(0, 0)),
                "mean-rank":      Pc.mean(0),
                "min-rank":       Pc.max(0),                       # percentile: max == best rank
                "topk-min-rank":  Pc[f["topk"]].max(0),
                "topk-mean-rank": Pc[f["topk"]].mean(0),
            }
            del Z
            for cn, S in cand.items():
                res.setdefault(f"{label} | {cn}", {})[tname] = dict(
                    hit10=float(hit10(S, At, rows, tgt).mean()), p20=p20(S, At, rows))
            # keep the two label-free operators for the cross-MODEL ensemble
            xmodel.setdefault(tname, {})[label] = Pc.max(0)
            xmodel[tname][label + "_mean"] = Pc.mean(0)
            del Pc
        # cross-model ensembles, built only from label-free per-gene percentiles
        mm = xmodel.get(tname, {})
        base = [v for k, v in mm.items() if not k.endswith("_mean")]
        if len(base) >= 2:
            for cn, S in (("xmodel-min-rank", np.max(np.stack(base), 0)),
                          ("xmodel-mean-rank", np.mean(np.stack(base), 0))):
                res.setdefault(f"ENSEMBLE | {cn}", {})[tname] = dict(
                    hit10=float(hit10(S, At, rows, tgt).mean()), p20=p20(S, At, rows))
        xmodel.pop(tname, None)

    print(f"\n{'method':<44}{'hit@10 (random-effects)':>28}{'P@20':>16}")
    print("-" * 90)
    rows_out = []
    for k, per in res.items():
        h = np.array([v["hit10"] for v in per.values()]); p = np.array([v["p20"] for v in per.values()])
        n = len(h)
        if n < 2:
            continue
        tc = {2: 12.706, 3: 4.303, 4: 3.182, 5: 2.776, 6: 2.571}.get(n, 2.0)
        seh = h.std(ddof=1) / np.sqrt(n); sep = p.std(ddof=1) / np.sqrt(n)
        rows_out.append((h.mean(), k, h.mean() - tc * seh, h.mean() + tc * seh, p.mean(),
                         p.mean() - tc * sep, p.mean() + tc * sep, n))
    for m, k, lo, hi, pm, plo, phi, n in sorted(rows_out, reverse=True):
        print(f"{k:<44}{m:>8.3f} [{lo:.3f},{hi:.3f}]{'':>4}{pm:>8.3f} [{plo:.3f},{phi:.3f}]")
    json.dump({k: v for k, v in res.items()}, open(args.out, "w"), indent=1, default=float)
    print(f"\nwrote {args.out}")


if __name__ == "__main__":
    main()
