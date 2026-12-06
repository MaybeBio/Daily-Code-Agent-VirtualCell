"""Convert a local score into a leaderboard-scale projection.

Every metric is reported as (u - b) / (r - b), and the local bundle's b and r
are NOT the challenge's. They are wildly different: the local `jac` baseline is
0.183 against the challenge's 0.029, and the local `fid` span is 0.64 against
the challenge's 0.30. So a local scaled delta cannot be read as a leaderboard
delta -- it has to go back to the raw metric and forward through the other
scale.

    raw = b_local + scaled_local * (r_local - b_local)
    projected = (raw - b_challenge) / (r_challenge - b_challenge)
"""
import json
import sys
from pathlib import Path

import pandas as pd

BUNDLE = Path("data/proc/ce2/jurkat_bundle_le30")
# from docs/vcc2026_metrics/vcc2026-metrics.md, midpoints of the three contexts
CHALLENGE = {
    "pds_cosine": (0.500, 0.955),
    "expr_mse_unbiased_capped_norm": (0.989, 0.036),
    "de_wilcoxon_lfc_nmae": (1.0013, 0.400),
    "de_wilcoxon_direction_fidelity_yield_raw": (0.513, 0.813),
    "de_wilcoxon_direction_reach_raw": (0.072, 0.968),
    "de_wilcoxon_sig_jaccard": (0.029, 0.399),
}


def local_anchors():
    b = pd.read_csv(BUNDLE / "baseline_agg.csv").set_index("statistic").loc["mean"]
    r = pd.read_parquet(BUNDLE / "anchor_agg.parquet").set_index("metric")["replicate"]
    return {m: (float(b[m]), float(r[m])) for m in CHALLENGE if m in b.index and m in r.index}


def main() -> None:
    loc = local_anchors()
    files = sys.argv[1:] or ["data/proc/ce2/jurkat_run_le30_s1.0/scored.csv"]
    print(f"{'member':14s}{'local b':>9}{'local r':>9}{'chal b':>9}{'chal r':>9}   "
          + "".join(f"{Path(f).parent.name.replace('jurkat_run_le30_',''):>22}" for f in files))
    short = {"pds_cosine": "pds", "expr_mse_unbiased_capped_norm": "mse",
             "de_wilcoxon_lfc_nmae": "nmae", "de_wilcoxon_direction_fidelity_yield_raw": "fid",
             "de_wilcoxon_direction_reach_raw": "reach", "de_wilcoxon_sig_jaccard": "jac"}
    tot = {f: 0.0 for f in files}
    for m, (cb, cr) in CHALLENGE.items():
        if m not in loc:
            continue
        lb, lr = loc[m]
        line = f"{short[m]:14s}{lb:9.4f}{lr:9.4f}{cb:9.4f}{cr:9.4f}   "
        for f in files:
            s = pd.read_csv(f).set_index("metric")["from_replicate"]
            raw = lb + float(s[m]) * (lr - lb)
            proj = (raw - cb) / (cr - cb)
            tot[f] += proj
            line += f"{float(s[m]):>10.3f}->{proj:>10.3f}"
        print(line)
    print(f"\n{'projected overall (mse counted as 0, it is clamped):':55s}")
    for f in files:
        print(f"  {Path(f).parent.name:40s} {tot[f] / 6:.4f}")


if __name__ == "__main__":
    main()
