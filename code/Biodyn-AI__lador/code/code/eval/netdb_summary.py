"""Pool the per-dataset database-vs-perturbation runs into one comparison table.

Two things are combined ACROSS datasets, and they are combined differently on purpose:

  membership excess   (real AUROC - permuted-source AUROC), inverse-variance weighted
  DIRECTION excess    (real sign accuracy - sign-shuffled accuracy), inverse-variance weighted

Both are already differences against a control run inside the same dataset, so pooling them does not
mix rulers the way pooling raw AUROCs would. Datasets differ enormously in how reliable their
responses are (split-half 0.23 to 0.74), so each dataset's contribution is weighted by 1/se^2, with
se taken from that dataset's own bootstrap interval.

A pooled number is only reported when at least three datasets contribute, and the per-dataset values
are always printed underneath so a single dataset driving the pool is visible.
"""
import os, sys, json, glob
import numpy as np

R = "/Volumes/Crucial X6/MacBook/Code/biomi_automation/projects/biotensor/runs/grn_benchmark"
ORDER = ["papalexi", "norman", "dixit7", "dixit13", "shifrut"]
METHODS = ["SIGNOR", "OmniPath signed causal", "OmniPath transcriptional", "DoRothEA level A",
           "UNION 1-step", "UNION 2-step signed", "UNION 3-step signed"]


def se_from_ci(lo, hi):
    if not (np.isfinite(lo) and np.isfinite(hi)):
        return np.nan
    return max((hi - lo) / 3.92, 1e-6)


def pool(vals, ses):
    ok = [(v, s) for v, s in zip(vals, ses) if np.isfinite(v) and np.isfinite(s)]
    if len(ok) < 3:
        return np.nan, np.nan, np.nan, len(ok)
    v = np.array([x[0] for x in ok]); w = 1.0 / np.array([x[1] for x in ok]) ** 2
    m = float((v * w).sum() / w.sum()); s = float(np.sqrt(1.0 / w.sum()))
    return m, m - 1.96 * s, m + 1.96 * s, len(ok)


def main():
    D = {}
    for ds in ORDER:
        p = os.path.join(R, f"netdb_{ds}.json")
        if os.path.exists(p):
            D[ds] = json.load(open(p))
    if not D:
        raise SystemExit("no result files yet")

    print("DATASETS\n" + "-" * 96)
    print(f"{'dataset':<11}{'perts':>7}{'genes':>8}{'split-half':>12}{'ceiling':>9}"
          f"{'responsiveness':>16}{'in-degree':>11}")
    for ds, d in D.items():
        m = d["_meta"]; b = d.get("_baselines", {})
        rp = b.get("gene responsiveness prior", {}).get("auroc", [np.nan])[0]
        dg = b.get("database in-degree", {}).get("auroc", [np.nan])[0]
        print(f"{ds:<11}{m['n_pert']:>7}{m['n_genes']:>8,}{m['cell_split_half']:>12.4f}"
              f"{m['ceiling']:>9.3f}{rp:>16.4f}{dg:>11.4f}")
    print("\n(responsiveness = one number per gene, leave-one-out, ignores WHICH gene was perturbed.\n"
          " in-degree = how many curated edges point at a gene. Both use no pairing at all.)")

    for tag, key, ctrl_name in (("MEMBERSHIP — are the annotated targets the big responders?",
                                 "excess_vs_permuted", "permuted source"),
                                ("DIRECTION — does the edge SIGN predict which way the target moves?",
                                 "direction_excess", "sign-shuffled")):
        print(f"\n\n{tag}\nexcess over the {ctrl_name} control; positive means the database knows "
              f"something beyond its own marginals\n" + "=" * 96)
        hdr = f"{'database':<26}" + "".join(f"{ds:>11}" for ds in D) + f"{'POOLED':>10}{'95% CI':>20}"
        print(hdr); print("-" * len(hdr))
        for meth in METHODS:
            vals, ses, cells = [], [], []
            for ds, d in D.items():
                e = d.get(meth, {})
                if key == "excess_vs_permuted":
                    v = e.get(key, np.nan)
                    mm = e.get("membership", [np.nan, np.nan, np.nan])
                    s = se_from_ci(mm[1], mm[2])
                else:
                    de = e.get("direction_excess", [np.nan] * 3)
                    v, s = de[0], se_from_ci(de[1], de[2])
                vals.append(v); ses.append(s)
                cells.append("     .    " if not np.isfinite(v) else f"{v:>+11.4f}")
            m, lo, hi, k = pool(vals, ses)
            star = "*" if np.isfinite(lo) and lo > 0 else " "
            pooled = "     .    " if not np.isfinite(m) else f"{m:>+10.4f}"
            ci = "        .         " if not np.isfinite(m) else f"[{lo:+.4f},{hi:+.4f}]"
            print(f"{meth:<26}" + "".join(cells) + pooled + f"{ci:>20}{star}")
        print(f"* pooled interval excludes 0 (>=3 datasets required to pool)")


if __name__ == "__main__":
    main()
