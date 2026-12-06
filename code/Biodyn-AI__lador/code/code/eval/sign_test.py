"""Does DATABASE SIGN (activates / inhibits) predict the SIGN of a measured knockdown response?

WHY THIS IS THE ONE TARGET LEFT THAT IS CLEAN. Every number in this campaign used |dE| — magnitude,
sign discarded — and magnitude turned out to be dominated by the rank-1 nuisance a(h)*b(g)
(direction label 62% predictable from a per-gene scalar; forward enrichment collapsing to ~1.0 on the
residual). **A rank-1 MAGNITUDE model says nothing about whether a gene goes up or down.** So sign is
immune by construction to the confound that invalidated the rest.

Prediction: knocking down an ACTIVATOR should DECREASE its target (dE < 0); knocking down a REPRESSOR
should INCREASE it (dE > 0).

CONTROLS, because this project has been bitten three times by a metric encoding a nuisance:
  * CLASS IMBALANCE. 16,766 activating vs 3,476 inhibiting edges — "always say activation" gets ~83%
    on the signed subset for free. Report BALANCED accuracy and the per-class breakdown, never the
    pooled number alone.
  * GLOBAL SIGN PRIOR. If knockdowns mostly push genes one way, "always predict that way" wins with
    no biology. Measured and reported as its own baseline.
  * co-expression sign is the competitor that matters (positive correlation -> activation), since it
    is the method that beat everything on magnitude.
  * our own FFN probe CANNOT compete here: it is a norm, so it discards sign by construction. That is
    itself worth stating.
  * effect-size strata: sign is only meaningful where the response is large enough to be real.
"""
import os, sys, csv, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from replicate_score import adjacency  # noqa: E402
from perturb_residual import load_replogle  # noqa: E402


def load_signed(path, levels=None):
    """-> {(tf, target): +1 activation / -1 inhibition}, unambiguous edges only."""
    out = {}
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if levels:
                lv = set((r.get("dorothea_level") or "").split(";"))
                if not (lv & levels):
                    continue
            s = r.get("is_stimulation") == "True"; i = r.get("is_inhibition") == "True"
            if s == i:                       # unsigned, or annotated both ways -> unusable
                continue
            tf, tg = r.get("source_genesymbol"), r.get("target_genesymbol")
            if tf and tg and tf != tg:
                out[(tf, tg)] = 1 if s else -1
    return out


def boot(v, rng, B=4000):
    v = np.asarray(v, float)
    if len(v) < 10:
        return float("nan"), float("nan"), float("nan")
    bs = np.array([v[rng.integers(0, len(v), len(v))].mean() for _ in range(B)])
    return float(v.mean()), float(np.percentile(bs, 2.5)), float(np.percentile(bs, 97.5))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--prep", required=True); ap.add_argument("--omnipath", required=True)
    ap.add_argument("--levels", default=""); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by); ridx = {p: i for i, p in enumerate(names)}
    R = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan
    print(f"[data] {args.line}: {R.shape[0]} perturbations x {R.shape[1]} genes", flush=True)
    frac_neg = float(np.nanmean(R < 0))
    print(f"[prior] fraction of all measured dE that are NEGATIVE: {frac_neg:.4f}  "
          f"-> 'always predict down' scores {max(frac_neg, 1-frac_neg):.4f} with no biology",
          flush=True)

    lv = set(args.levels.split(",")) if args.levels else None
    SGN = load_signed(args.omnipath, lv)
    r_lv = {}
    with open(args.omnipath) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            k = (r.get("source_genesymbol"), r.get("target_genesymbol"))
            if k in SGN:
                r_lv[k] = (r.get("dorothea_level") or "?").split(";")[0]
    # adjacency() returns np.abs(coex) — sign stripped. Load the SIGNED matrix from the prep.
    _d = np.load(args.prep, allow_pickle=True)
    COEX = np.asarray(_d["coex"], float)
    tfs = [str(x) for x in _d["tfs"]]; pool = [str(x) for x in _d["pool"]]
    ti = {t: i for i, t in enumerate(tfs)}; ci = {g: j for j, g in enumerate(pool)}

    rows = []
    for (tf, tg), s in SGN.items():
        if tf not in ridx or tg not in gpos:
            continue
        d = R[ridx[tf], gpos[tg]]
        if not np.isfinite(d) or d == 0:
            continue
        cx = COEX[ti[tf], ci[tg]] if (tf in ti and tg in ci) else np.nan
        rows.append((s, d, cx, r_lv.get((tf, tg), "?")))
    if len(rows) < 50:
        print(f"[abort] only {len(rows)} usable signed edges"); return
    S = np.array([r[0] for r in rows]); D = np.array([r[1] for r in rows])
    CX = np.array([r[2] for r in rows]); LV = np.array([r[3] for r in rows])
    ok_cx = np.isfinite(CX)
    print(f"[map] signed co-expression available for {int(ok_cx.sum()):,} of them", flush=True)
    print(f"[map] {len(rows):,} signed edges with a measured response "
          f"({int((S>0).sum()):,} activating, {int((S<0).sum()):,} inhibiting)", flush=True)

    # knocking down an ACTIVATOR (s=+1) should DECREASE the target -> dE<0 ; repressor -> dE>0
    pred_db = -S                                       # predicted sign of dE
    obs = np.sign(D)
    out = {"n": len(rows), "frac_neg_global": frac_neg}
    QS = [("all", np.ones(len(D), bool)),
          ("|dE| top 50%", np.abs(D) >= np.quantile(np.abs(D), 0.50)),
          ("|dE| top 10%", np.abs(D) >= np.quantile(np.abs(D), 0.90))]
    print(f"\n{'stratum':<16}{'predictor':<26}{'balanced acc':>14}{'95% CI':>18}"
          f"{'act':>7}{'inh':>7}{'n':>8}")
    print("-" * 98)
    for sname, sel in QS:
        for pname, pr in (("DATABASE sign", pred_db),
                          ("co-expression sign (where avail)", np.where(ok_cx, np.sign(CX), np.nan)),
                          ("always-down (prior)", -np.ones(len(D))),
                          ("random", rng.choice([-1.0, 1.0], len(D)))):
            m_ok = np.isfinite(pr) & sel if pr.dtype.kind == "f" else sel
            hit = (pr[m_ok] == obs[m_ok]).astype(float)
            a = S[m_ok] > 0
            acc_a = hit[a].mean() if a.sum() else np.nan
            acc_i = hit[~a].mean() if (~a).sum() else np.nan
            bal = np.nanmean([acc_a, acc_i])
            # bootstrap the BALANCED accuracy by resampling within each class
            bs = []
            ha, hi_ = hit[a], hit[~a]
            for _ in range(2000):
                x = ha[rng.integers(0, len(ha), len(ha))].mean() if len(ha) else np.nan
                y = hi_[rng.integers(0, len(hi_), len(hi_))].mean() if len(hi_) else np.nan
                bs.append(np.nanmean([x, y]))
            lo, hi2 = np.percentile(bs, [2.5, 97.5])
            star = "*" if lo > 0.5 else " "
            print(f"{sname:<16}{pname:<26}{bal:>14.4f}{f' [{lo:.4f},{hi2:.4f}]':>18}{star}"
                  f"{acc_a:>6.3f}{acc_i:>7.3f}{int(m_ok.sum()):>8,}")
            out.setdefault(sname, {})[pname] = dict(balanced=bal, ci=[lo, hi2],
                                                    acc_activating=acc_a, acc_inhibiting=acc_i,
                                                    n=int(m_ok.sum()))
        print()
    print("\nDB sign by DoRothEA confidence level (|dE| top 10%):")
    top = np.abs(D) >= np.quantile(np.abs(D), 0.90)
    for L in ("A", "B", "C", "D", "E"):
        m = top & (LV == L)
        if m.sum() < 30:
            continue
        h = (pred_db[m] == obs[m]).astype(float); aa = S[m] > 0
        ba = np.nanmean([h[aa].mean() if aa.sum() else np.nan,
                         h[~aa].mean() if (~aa).sum() else np.nan])
        print(f"   level {L}: balanced {ba:.4f}  act {h[aa].mean() if aa.sum() else float('nan'):.3f}"
              f"  inh {h[~aa].mean() if (~aa).sum() else float('nan'):.3f}  n={int(m.sum())}")
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print("balanced accuracy = mean of (accuracy on activating, accuracy on inhibiting); "
          "chance = 0.5\nNOTE our FFN probe is a NORM and cannot predict sign at all.")
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
