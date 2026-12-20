"""ChIP-seq reference, step A2 summaries (light): reads results/chipseq/annot_L<layer>/<dict>.parquet.

(i)   top activation features (selection.json `top`, 10 per dictionary): per TF, fraction with a significant (BH q < 0.05)
      enrichment among the genes on the activated side (`up`) and on the resting side (`dn`) of the feature
(ii)  per dictionary: fraction of alive features with >= 1 significant ChIP TF, number of TFs per linked feature,
      fraction linked to an activation / resting / control TF -- random-direction dictionaries are the null
(iii) Spearman between best ChIP enrichment (-log10 p, `up`) and steering effectiveness E over the 20 tier-2 features
      per dictionary and layer (results/report/tcell_scgpt_tier2_features.csv); the Hallmark-enrichment correlation
      of REPORT 5.2 is recomputed on the same rows for comparison.
Writes results/chipseq/{annot_top_features.csv, annot_top_by_tf.csv, annot_method_summary.csv, annot_vs_steering.csv}
(results/chipseq/<run>/ for any --run other than tcell_scgpt).
    python scripts/13_chipseq_annot_summary.py 3,7 --run tcell_transcriptformer --tag _native
"""
import argparse
import json
import os

import numpy as np
import pandas as pd
from scipy import stats

from scsteer import data as D

p = argparse.ArgumentParser()
p.add_argument("layers", nargs="?", default="5,7,9")
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--tag", default="", help="suffix of the tier-2 table: results/report/<run><tag>_tier2_features.csv (e.g. _native)")
p.add_argument("--out_tag", default=None, help="in/out dir = results/chipseq/<out_tag>/; default: results/chipseq/ for "
               "--run tcell_scgpt (original paths), <run> for any other run")
p.add_argument("--root", default="results")
a = p.parse_args()
ROOT, RUN = a.root, a.run
otag = a.out_tag if a.out_tag is not None else ("" if RUN == "tcell_scgpt" else RUN)
CH = f"{ROOT}/chipseq" + (f"/{otag}" if otag else "")
os.makedirs(CH, exist_ok=True)
layers = [int(x) for x in a.layers.split(",")]
sets, cmeta = D.load_chipseq_targets(with_meta=True)
tfs = list(sets)
grp = {k: cmeta["tfs"][k]["group"] for k in tfs}
G = {g: [t for t in tfs if grp[t] == g] for g in ("activation", "resting", "control")}
DICTS = ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["random", "random_cov", "random256", "random_cov256"]
fam = lambda d: "sae" if d.startswith("sae") else d
pd.set_option("display.width", 300)

top_rows, meth, steer = [], [], []
t2 = pd.read_csv(f"{ROOT}/report/{RUN}{a.tag}_tier2_features.csv")
for L in layers:
    sel = json.load(open(f"{ROOT}/dicts/{RUN}/L{L}_token/selection.json"))
    for d in DICTS:
        df = pd.read_parquet(f"{CH}/annot_L{L}/{d}.parquet")
        al = df[df.alive]
        row = dict(layer=L, dict=d, family=fam(d), n_alive=len(al))
        for side in ("up", "dn"):
            Q = al[[f"q_{side}_{t}" for t in tfs]].values < 0.05
            n = Q.sum(1)
            row.update({f"frac_linked_{side}": float((n > 0).mean()), f"n_tf_median_linked_{side}": float(np.median(n[n > 0])) if (n > 0).any() else np.nan,
                        f"n_tf_mean_all_{side}": float(n.mean()), f"frac_specific_1tf_{side}": float((n == 1).mean()),
                        f"mlog10p_best_median_{side}": float(al[f"mlog10p_best_{side}"].median())})
            for g, ts in G.items():
                row[f"frac_{g}_tf_{side}"] = float((al[[f"q_{side}_{t}" for t in ts]].values < 0.05).any(1).mean())
                row[f"frac_tests_sig_{g}_{side}"] = float((al[[f"q_{side}_{t}" for t in ts]].values < 0.05).mean())
        meth.append(row)
        # (i) top activation features: the fitted selection for real dictionaries; for the generated nulls the 10 directions
        # with the highest train AUROC_eff (same rule)
        if d in sel:
            tops = [(r, t["feature"]) for r, t in enumerate(sel[d]["top"])]
        else:
            tops = list(enumerate(al.sort_values("auroc_eff", ascending=False).feature.values[:10]))
        dfi = df.set_index("feature")
        for r, f in tops:
            x = dfi.loc[f]
            for t in tfs:
                top_rows.append(dict(layer=L, dict=d, family=fam(d), rank=r, feature=int(f), auroc_eff=float(x.auroc_eff), tf=t, group=grp[t],
                                     k_up=int(x[f"k_up_{t}"]), p_up=float(x[f"p_up_{t}"]), q_up=float(x[f"q_up_{t}"]),
                                     k_dn=int(x[f"k_dn_{t}"]), p_dn=float(x[f"p_dn_{t}"]), q_dn=float(x[f"q_dn_{t}"])))
        # (iii)
        s = t2[(t2.layer == L) & (t2["dict"] == d)]
        if len(s):
            m = s.merge(df[["feature", "mlog10p_best_up", "n_tf_sig_up", "mlog10p_best_dn"] + [f"p_up_{t}" for t in tfs]], on="feature")
            m["mlog10p_best_act_up"] = -np.log10(m[[f"p_up_{t}" for t in G["activation"]]].min(1).clip(lower=1e-300))
            rec = dict(layer=L, dict=d, n=len(m))
            for c, nm in (("mlog10p_best_up", "chip_best"), ("mlog10p_best_act_up", "chip_best_activationTF"), ("n_tf_sig_up", "chip_n_tf"),
                          ("mlog10p_enrich", "hallmark_best"), ("auroc_eff", "auroc")):
                r, pv = stats.spearmanr(m[c], m["E"])
                rec[f"rho_{nm}"], rec[f"p_{nm}"] = float(r), float(pv)
            steer.append(rec)

top = pd.DataFrame(top_rows)
top.to_csv(f"{CH}/annot_top_features.csv", index=False)
bt = top.groupby(["layer", "family", "group", "tf"], sort=False).agg(n_features=("q_up", "size"), frac_sig_up=("q_up", lambda x: (x < 0.05).mean()),
                                                                     frac_sig_dn=("q_dn", lambda x: (x < 0.05).mean()),
                                                                     median_k_up=("k_up", "median"), median_k_dn=("k_dn", "median")).reset_index()
bt.to_csv(f"{CH}/annot_top_by_tf.csv", index=False)
ms = pd.DataFrame(meth)
ms.to_csv(f"{CH}/annot_method_summary.csv", index=False)
st = pd.DataFrame(steer)
st.to_csv(f"{CH}/annot_vs_steering.csv", index=False)

for L in layers:
    print(f"\n===== layer {L}: (i) top-10 activation features, fraction with q<0.05, UP side (activated-side genes)")
    b = bt[bt.layer == L]
    print(b.pivot(index="family", columns="tf", values="frac_sig_up")[tfs].round(2).to_string())
    print("  DN side (resting-side genes)")
    print(b.pivot(index="family", columns="tf", values="frac_sig_dn")[tfs].round(2).to_string())
print("\n(i) summary by TF group: mean over TFs of the fraction of top features enriched")
print(bt.groupby(["layer", "family", "group"])[["frac_sig_up", "frac_sig_dn"]].mean().round(2).unstack("group").to_string())
print("\n(ii) per dictionary")
print(ms[["layer", "dict", "n_alive", "frac_linked_up", "n_tf_median_linked_up", "n_tf_mean_all_up", "frac_specific_1tf_up", "frac_activation_tf_up",
          "frac_resting_tf_up", "frac_control_tf_up", "frac_tests_sig_activation_up", "frac_tests_sig_control_up", "frac_linked_dn",
          "frac_control_tf_dn", "mlog10p_best_median_up"]].round(3).to_string(index=False))
print("\n(iii) Spearman with steering effectiveness E (tier 2, n = 20 per row)")
print(st.round(3).to_string(index=False))
