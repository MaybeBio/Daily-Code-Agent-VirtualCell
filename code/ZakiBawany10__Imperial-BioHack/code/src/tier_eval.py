"""Z13: sweep confidence-tier orderings of the S2 top 100, scored by AP@100 on the proxy lists in
src/drugability_eval.py (imported, not modified). Membership is fixed, so only ordering moves AP.

    python3 src/merge.py --variant S2 && python3 src/tier_eval.py   # prints the best 15 + baselines
    python3 src/tier_eval.py out/variants/submission_<name>_annotated.csv   # another build

The winning thresholds are the TIER_* constants in src/merge.py. Re-run after Finn's channels land.
"""
import sys; sys.path.insert(0, "src")
import pandas as pd, numpy as np
import drugability_eval as E
P = E.proxies()
import argparse
ap = argparse.ArgumentParser()
ap.add_argument("annotated", nargs="?", default="out/variants/submission_S2_annotated.csv")
ap.add_argument("--out", default="/dev/null", help="write the full sweep table here")
args = ap.parse_args()
s1 = pd.read_csv("out/submission_annotated.csv"); s2 = pd.read_csv(args.annotated)
s2 = s2.sort_values(["final_score", "symbol"], ascending=[False, True])  # plain score order
rna = lambda d: (d[["score_specificity", "score_disease", "score_trend"]].sum(axis=1) > 0)

def table(rows):
    df = pd.DataFrame(rows).set_index("order")
    ap = [c for c in df if c.endswith("_ap")]
    df["mean_ap"] = df[ap].mean(axis=1).round(4)
    return df

def ev(name, top):
    return {"order": name, **{f"{k}_hits": sum(g in t for g in top.symbol) for k, t in P.items() if k in ("pursued","ot100","genetic","clinical")},
            **{f"{k}_ap": round(E.ap100(top.symbol.tolist(), t), 4) for k, t in P.items()}}

def tiered(d, tiers):
    d = d.copy(); d["tier"] = tiers(d)
    return d.sort_values(["tier", "final_score", "symbol"], ascending=[True, False, True])

# tier order: which tier is placed 1st, 2nd, 3rd, 4th. Default = the Z13 spec.
ORDERS = {"": (1, 2, 3, 4), " 3<->2": (1, 3, 2, 4), " 2<->1": (2, 1, 3, 4)}


def spec(clin=0.75, gen_sup=0.5, gen_strong=0.8, atlas="rna", order=(1, 2, 3, 4)):
    def f(d):
        c = d.score_clinical >= clin
        a = rna(d) if atlas == "rna" else (d.score_disease >= atlas)
        g = d.score_genetic >= gen_sup
        t = np.select([c & (a | g), (d.score_genetic >= gen_strong) & a, c & ~rna(d)], [1, 2, 3], 4)
        pos = {tier: i for i, tier in enumerate(order, 1)}
        return np.vectorize(pos.get)(t)
    return f

rows = [ev("Sub 1 (as submitted)", s1), ev("S2 by score", s2)]
for clin in (0.75, 0.5):
    for gs in (0.3, 0.5):
        for gst in (0.7, 0.8, 0.9):
            for atlas in ("rna", 0.5):
                for lab, order in ORDERS.items():
                    rows.append(ev(f"tiers clin>={clin} gen>={gs} strong>={gst} atlas={atlas}{lab}",
                                   tiered(s2, spec(clin, gs, gst, atlas, order))))
rows.append(ev("anchors first, then score", tiered(s2, lambda d: np.where(d.anchor == 1, 1, 2))))
rows.append(ev("genetic+clinical sum", s2.assign(x=s2.score_genetic + s2.score_clinical).sort_values("x", ascending=False)))
t = table(rows)
pd.set_option("display.width", 250); pd.set_option("display.max_colwidth", 70)
print(t.sort_values("mean_ap", ascending=False).head(15).to_string())
print(t.loc[["Sub 1 (as submitted)", "S2 by score"]].to_string())
# the five OT slices (ot100/200/300, genetic, clinical) are nested: read pursued and exper on their own
used = "tiers clin>=0.75 gen>=0.3 strong>=0.9 atlas=rna"
key = ["ot300_ap", "pursued_ap", "exper_ap", "mean_ap"]
written = s2_written = pd.read_csv(args.annotated).symbol.tolist()
print("\nAP on the order AS WRITTEN in the file (the sweep below re-derives tiers and ignores it):")
print("  " + "  ".join(f"{k}_ap {E.ap100(written, v):.4f}" for k, v in P.items()))
print("\ntier-order comparison at the thresholds in use:")
print(t.loc[[used + lab for lab in ORDERS], key].rename(index=lambda i: i.replace(used, "spec") or "spec").to_string())
t.to_csv(args.out)
