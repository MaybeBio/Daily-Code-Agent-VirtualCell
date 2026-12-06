"""Do ANY curated TF-target databases predict measured perturbation, or is it just DoRothEA?

DoRothEA scores 0.5010 at predicting real CRISPRi knockdown response (470 TFs) — chance. The obvious
objection is that DoRothEA is simply a bad database, and that a higher-confidence or differently-built
resource would do better. This tests that directly across every source OmniPath exposes, including
DoRothEA's own A/B/C/D confidence tiers.

If the high-confidence tiers (A = multiple independent lines of evidence incl. manual curation) also
land at ~0.50, then the finding is not about DoRothEA — it is about curated TF-target annotation as a
class, and the field's entire benchmarking substrate.

Reported per database: AUROC on the RESIDUAL (a(h),b(g) removed) and on the RAW response, plus the
enrichment p-q, since for a BINARY predictor AUROC = 0.5 + (p-q)/2 and the raw enrichment is the
more interpretable quantity.
"""
import os, sys, csv, json, argparse
from collections import defaultdict
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from unified_grn import SEED  # noqa: E402
from perturb_residual import load_replogle, auroc, cboot  # noqa: E402


def load_omnipath(path, level_filter=None, source_filter=None):
    """OmniPath TSV -> {tf: set(targets)}. level_filter matches dorothea_level, source_filter is a
    substring test on the ';'-joined sources column."""
    d = defaultdict(set)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if level_filter and level_filter not in (r.get("dorothea_level") or "").split(";"):
                continue
            if source_filter and source_filter not in (r.get("sources") or ""):
                continue
            tf, tg = r.get("source_genesymbol"), r.get("target_genesymbol")
            if tf and tg and tf != tg:
                d[tf].add(tg)
    return d


def load_tsv2(path):
    d = defaultdict(set)
    with open(path) as fh:
        for r in csv.DictReader(fh, delimiter="\t"):
            if r["tf"] != r["target"]:
                d[r["tf"]].add(r["target"])
    return d


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--replogle", required=True); ap.add_argument("--line", default="k562")
    ap.add_argument("--dorothea-lv", required=True); ap.add_argument("--collectri", required=True)
    ap.add_argument("--union-tsv", required=True); ap.add_argument("--out", required=True)
    args = ap.parse_args()
    rng = np.random.default_rng(SEED)

    f = os.path.join(args.replogle, "rpe1_normalized_bulk_01.h5ad" if args.line == "rpe1"
                     else "K562_gwps_normalized_bulk_01.h5ad")
    X, genes, pert = load_replogle(f)
    by = defaultdict(list)
    for i, p in enumerate(pert):
        by[p].append(i)
    names = sorted(by)
    R = np.array([X[np.array(by[p])].mean(0) for p in names], np.float64); del X
    gpos = {g: j for j, g in enumerate(genes)}
    for i, p in enumerate(names):
        if p in gpos:
            R[i, gpos[p]] = np.nan
    A_ = np.abs(R)
    cmu = np.nanmean(A_, 0, keepdims=True); csd = np.nanstd(A_, 0, keepdims=True) + 1e-9
    Z = (A_ - cmu) / csd
    rmu = np.nanmean(Z, 1, keepdims=True); rsd = np.nanstd(Z, 1, keepdims=True) + 1e-9
    RESID = (Z - rmu) / rsd
    print(f"[data] {args.line}: {R.shape[0]} perturbations x {R.shape[1]} genes", flush=True)

    DBS = {}
    for lv in ("A", "B", "C", "D"):
        DBS[f"DoRothEA level {lv}"] = load_omnipath(args.dorothea_lv, level_filter=lv)
    DBS["DoRothEA A+B"] = load_omnipath(args.dorothea_lv, level_filter="A")
    for tf, s in load_omnipath(args.dorothea_lv, level_filter="B").items():
        DBS["DoRothEA A+B"][tf] |= s
    DBS["CollecTRI (all)"] = load_omnipath(args.collectri)
    for nm, src in (("TRRUST", "TRRUST"), ("ExTRI", "ExTRI"), ("TFactS", "TFactS"),
                    ("RegNetwork", "RegNetwork"), ("NTNU curated", "NTNU")):
        DBS[nm] = load_omnipath(args.collectri, source_filter=src)
    DBS["our union (DoRothEA+TRRUST)"] = load_tsv2(args.union_tsv)

    out = {}
    print(f"\n{'database':<30}{'TFs':>5}{'edges':>9}{'RESIDUAL':>11}{'95% CI':>19}"
          f"{'RAW':>9}{'95% CI':>19}{'raw p-q':>9}")
    print("-" * 112)
    rows = []
    for nm, db in DBS.items():
        tfs_here = [p for p in names if p in db and len(db[p]) >= 5]
        if len(tfs_here) < 15:
            print(f"{nm:<30}{len(tfs_here):>5}  (too few perturbed TFs)"); continue
        res_v, raw_v, pq = [], [], []
        for p in tfs_here:
            tg = db[p]
            v = RESID[names.index(p)]; w = np.abs(R[names.index(p)])
            ok = np.isfinite(v)
            idx = np.flatnonzero(ok); vv = v[ok]; ww = w[ok]
            memb = np.array([1.0 if genes[j] in tg else 0.0 for j in idx])
            if memb.sum() < 5:
                continue
            for arr, acc in ((vv, res_v), (ww, raw_v)):
                pos = memb[arr >= np.quantile(arr, 0.90)]
                neg = memb[arr <= np.quantile(arr, 0.50)]
                acc.append(auroc(pos, neg))
            hi = ww >= np.quantile(ww, 0.90); lo = ww <= np.quantile(ww, 0.50)
            pq.append(memb[hi].mean() - memb[lo].mean())
        m1, l1, h1, n = cboot(res_v, rng); m2, l2, h2, _ = cboot(raw_v, rng)
        s1 = "*" if np.isfinite(l1) and l1 > 0.5 else " "
        s2 = "*" if np.isfinite(l2) and l2 > 0.5 else " "
        ne = sum(len(v) for v in db.values())
        print(f"{nm:<30}{n:>5}{ne:>9,}{m1:>11.4f}{f' [{l1:.4f},{h1:.4f}]':>19}{s1}"
              f"{m2:>8.4f}{f' [{l2:.4f},{h2:.4f}]':>19}{s2}{np.mean(pq):>8.4f}")
        out[nm] = dict(n_tf=n, n_edges=ne, residual=[m1, l1, h1], raw=[m2, l2, h2],
                       enrichment_pq=float(np.mean(pq)))
        rows.append((m2, nm))
    print("\n(AUROC = 0.5 + (p-q)/2 for a binary predictor; p-q is the enrichment of annotated "
          "targets\n among the top-decile responders vs the bottom half. 0.02 = 2 percentage points.)")
    json.dump(out, open(args.out, "w"), indent=1, default=float)
    print(f"wrote {args.out}")


if __name__ == "__main__":
    main()
