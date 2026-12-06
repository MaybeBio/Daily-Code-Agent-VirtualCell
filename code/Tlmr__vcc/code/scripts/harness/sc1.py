"""One-seed board-way table: python scripts/harness/sc1.py LINE TAG ..."""
import sys, pandas as pd
K={"pds_cosine":"pds","expr_mse_unbiased_capped_norm":"mse","de_wilcoxon_lfc_nmae":"nmae","de_wilcoxon_direction_fidelity_yield_raw":"fid","de_wilcoxon_direction_reach_raw":"reach","de_wilcoxon_sig_jaccard":"jac"}
base=None
for t in sys.argv[2:]:
    try: s=pd.read_csv(f"data/proc/ce2/{sys.argv[1]}_run_{t}/scored.csv").set_index("metric").from_baseline
    except Exception: print(t,"missing"); continue
    r={K[k]:s[k] for k in K}; r["mse"]=max(r["mse"],0); r["overall"]=sum(r.values())/6
    if base is None: base=r
    print(f"{t:26s}"+" ".join(f"{k} {v:+.4f}" for k,v in r.items())+f"  Δ {r['overall']-base['overall']:+.4f}")
