"""Board-way seed mean of scored cell-eval2 runs: from_baseline members, mse clamped >= 0, mean of six.

    python scripts/harness/avgb.py LINE BASE_TAG TAG ...
"""
import sys, glob, pandas as pd
line = sys.argv[1]
K = {"pds_cosine": "pds", "expr_mse_unbiased_capped_norm": "mse", "de_wilcoxon_lfc_nmae": "nmae",
     "de_wilcoxon_direction_fidelity_yield_raw": "fid", "de_wilcoxon_direction_reach_raw": "reach",
     "de_wilcoxon_sig_jaccard": "jac"}
base = None
for t in sys.argv[2:]:
    rows = []
    for d in sorted(glob.glob(f"data/proc/ce2/{line}_run_{t}_e1?")):
        try:
            s = pd.read_csv(f"{d}/scored.csv").set_index("metric").from_baseline
        except FileNotFoundError:
            continue
        r = {K[k]: s[k] for k in K}
        r["mse"] = max(r["mse"], 0)
        rows.append(r)
    if not rows:
        print(t, "none"); continue
    m = pd.DataFrame(rows).mean()
    m["overall"] = m[list(K.values())].mean()
    if base is None: base = m
    print(f"{t:22s} n={len(rows)} " + " ".join(f"{k} {m[k]:+.4f}" for k in m.index) + "   Δoverall " + f"{m['overall']-base['overall']:+.4f}")
