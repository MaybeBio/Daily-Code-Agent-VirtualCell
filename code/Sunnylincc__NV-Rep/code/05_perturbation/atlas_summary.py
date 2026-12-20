"""Summarize the perturbation atlas. Expression-adjusted scores, direction classes, subtype concordance,
regulon ranking and literature concordance. Writes atlas_genes.csv, atlas_stats.txt."""
import os, sys, numpy as np, pandas as pd
from scipy.stats import spearmanr, mannwhitneyu
HERE = os.path.dirname(os.path.abspath(__file__))
sys.argv = [sys.argv[0]]; sys.path.insert(0, HERE)
exec(open(os.path.join(HERE, "perturb.py")).read().split("# models")[0])
SUSC = np.where(is_sus)[0]; RESC = np.where(~is_sus)[0]
mu_s = pd.Series(Ld[SUSC].mean(0), index=genes); mu_r = pd.Series(Ld[RESC].mean(0), index=genes)

def load(m):
    a = pd.read_csv(os.path.join(HERE, f"atlas_{m}_0.csv")) if os.path.exists(os.path.join(HERE, f"atlas_{m}_0.csv")) else None
    parts = [pd.read_csv(os.path.join(HERE, f)) for f in sorted(os.listdir(HERE)) if f.startswith(f"atlas_{m}_") and f.endswith(".csv")]
    return pd.concat(parts).drop_duplicates("gene").set_index("gene")

def adj(shift, mu):
    """robust z within 20 bins of mean expression in the perturbed cells"""
    b = pd.qcut(mu.rank(method="first"), 20, labels=False)
    out = pd.Series(index=shift.index, dtype=float)
    for k in np.unique(b):
        idx = b.index[b == k]; v = shift.loc[idx]; med = v.median(); mad = (v - med).abs().median() * 1.4826 + 1e-9
        out.loc[idx] = (v - med) / mad
    return out

KS, OS, KR = load("ko_sus"), load("oe_sus"), load("ko_res")
D = pd.DataFrame(index=KS.index)
D["ko_sus"] = KS["shift"]; D["oe_sus"] = OS["shift"].reindex(D.index); D["ko_res"] = KR["shift"].reindex(D.index)
for c in ["28", "35", "36"]: D["ko_sus_" + c] = KS["shift_" + c]
for c in ["22", "33", "43"]: D["ko_res_" + c] = KR["shift_" + c].reindex(D.index)
D["mu_sus"] = mu_s.reindex(D.index); D["mu_res"] = mu_r.reindex(D.index)
D["seeds_ko_sus"] = KS.seeds_pos; D["seeds_oe_sus"] = OS.seeds_pos.reindex(D.index)
D["z_ko_sus"] = adj(D.ko_sus, D.mu_sus); D["z_ko_res"] = adj(D.ko_res, D.mu_res)
OE_CHANGED = OS.n_changed.reindex(D.index) > 0
D["z_oe_sus"] = np.nan; D.loc[OE_CHANGED, "z_oe_sus"] = adj(D.oe_sus[OE_CHANGED], D.mu_res[OE_CHANGED])
for c in ["28", "35", "36"]: D["z_ko_sus_" + c] = adj(D["ko_sus_" + c], D.mu_sus)
D["lfc_sus_res"] = D.mu_sus - D.mu_res

# direction classes: vulnerability driver = loss in susceptible cells moves toward resilient AND gain moves toward susceptible
T = 3
D["class"] = "other"
D.loc[(D.z_ko_sus >= T) & (D.z_oe_sus <= -T), "class"] = "vulnerability driver"
D.loc[(D.z_ko_sus <= -T) & (D.z_oe_sus >= T), "class"] = "resilience driver"
D.to_csv(os.path.join(HERE, "atlas_genes.csv"))

L = []
p = lambda *a: L.append(" ".join(str(x) for x in a))
p("genes", len(D), "oe changed", int(OE_CHANGED.sum()))
p("seeds 5/5 ko_sus", int((D.seeds_ko_sus == 5).sum()), "0/5", int((D.seeds_ko_sus == 0).sum()))
p("spearman z_ko_sus vs z_oe_sus", spearmanr(D.z_ko_sus[OE_CHANGED], D.z_oe_sus[OE_CHANGED]))
p("spearman z_ko_sus vs z_ko_res", spearmanr(D.z_ko_sus, D.z_ko_res))
for a_, b_ in [("28", "35"), ("28", "36"), ("35", "36")]:
    p(f"spearman subtype {a_} vs {b_}", spearmanr(D["z_ko_sus_" + a_], D["z_ko_sus_" + b_]))
p(D["class"].value_counts().to_string())
for k in ["vulnerability driver", "resilience driver"]:
    s = D[D["class"] == k]
    p(k, "median lfc_sus_res", round(s.lfc_sus_res.median(), 3), "vs all", round(D.lfc_sus_res.median(), 3))
    p(s.sort_values("z_ko_sus", ascending=(k != "vulnerability driver")).head(25)[["ko_sus", "oe_sus", "ko_res", "z_ko_sus", "z_oe_sus", "lfc_sus_res"]].round(3).to_string())
# subtype-shared hits
top = {c: set(D.index[D["z_ko_sus_" + c] >= T]) for c in ["28", "35", "36"]}
p("hits per subtype", {c: len(v) for c, v in top.items()}, "shared all 3", len(top["28"] & top["35"] & top["36"]))

# regulons
if os.path.exists(os.path.join(HERE, "atlas_regulon.csv")):
    R = pd.read_csv(os.path.join(HERE, "atlas_regulon.csv"))
    p("regulons", len(R), "z>=3", int((R.z >= 3).sum()), "z<=-3", int((R.z <= -3).sum()))
    p(R.head(20)[["tf", "n_targets", "shift", "z", "null_pct", "seeds_pos"]].round(3).to_string())
    p(R.tail(10)[["tf", "n_targets", "shift", "z", "null_pct", "seeds_pos"]].round(3).to_string())
    # literature concordance
    LIT = pd.read_csv(os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/tf_literature_direction.csv"))
    LIT = LIT[LIT.direction.isin(["pro_death", "protective"])]
    LIT["gene_z"] = LIT.TF.str.upper().map(D.z_ko_sus); LIT["regulon_z"] = LIT.TF.map(R.set_index("tf").z)
    p(LIT[["TF", "direction", "confidence", "gene_z", "regulon_z"]].round(2).to_string())
    for col in ["gene_z", "regulon_z"]:
        a_ = LIT[LIT.direction == "pro_death"][col].dropna(); b_ = LIT[LIT.direction == "protective"][col].dropna()
        if len(a_) and len(b_): p(col, "pro_death median", round(a_.median(), 2), "protective median", round(b_.median(), 2),
                                  "one-sided MWU", mannwhitneyu(a_, b_, alternative="greater").pvalue)
    LIT.to_csv(os.path.join(HERE, "atlas_literature.csv"), index=False)
open(os.path.join(HERE, "atlas_stats.txt"), "w").write("\n".join(L)); print("\n".join(L))
