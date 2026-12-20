"""Compare the network-based knockout of the candidate transcription factors with the direction
expected from the planned in vivo experiment. Writes oracle_summary.txt"""
import os, pandas as pd, numpy as np
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__))
EXP = {k.upper(): int(v) for k, v in CFG["network_expected_direction"].items()}      # +1 = knockout expected to move cells toward the resilient state
L = []
for g in ["promoter", "collectri"]:
    R = pd.read_csv(os.path.join(HERE, f"oracle_ko_{g}_null.csv"))
    L.append(f"=== {g} base GRN, {len(R)} transcription factors tested")
    for c in [g.upper() for g in CFG["network_reported"]]:
        r = R[R.gene == c]
        if r.empty: L.append(f"  {c}: absent from this network"); continue
        r = r.iloc[0]
        agree = "" if c not in EXP else ("  agrees with the expected direction" if np.sign(r["shift"]) == EXP[c]
                                         else "  opposite to the expected direction")
        L.append(f"  {c}: shift {r['shift']:+.4f}, z {r['z']:+.2f}, percentile {r['pct']:.3f}, "
                 f"{int(r['seeds_pos'])}/5 models positive, {int(r['n_targets'])} targets{agree}")
    L.append(f"  strongest toward resilient: {', '.join(R.nlargest(5, 'shift').gene)}")
    L.append(f"  strongest toward susceptible: {', '.join(R.nsmallest(5, 'shift').gene)}")
A = pd.read_csv(os.path.join(HERE, "oracle_ko_promoter_null.csv")).set_index("gene")["shift"]
B = pd.read_csv(os.path.join(HERE, "oracle_ko_collectri_null.csv")).set_index("gene")["shift"]
both = A.index.intersection(B.index)
from scipy.stats import spearmanr
L.append(f"=== agreement between the two networks over {len(both)} shared factors: "
         f"Spearman rho = {spearmanr(A[both], B[both])[0]:.3f}")
open(os.path.join(HERE, "oracle_summary.txt"), "w").write("\n".join(L)); print("\n".join(L))
