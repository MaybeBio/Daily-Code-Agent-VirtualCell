"""Per-cell-type effectiveness of each steering direction, for any tier / tag (scripts/14_subtype_breakdown.py
covers tier 1, untagged runs only; its logic is reused here).

For each direction at its two-fold selected alpha (alpha chosen by the pooled composite on the other held-out split,
as in tier1_table.py), for each cell type c with >= --min_n source and target cells in the reporting split:
    E_c = 1 - ED(steered control cells of type c, real stimulated cells of type c)
              / ED(control cells of type c, real stimulated cells of type c)
(E_raw unclipped, E clipped to [0, 1]); energy distance in the unwhitened PCA-50 space of the final embedding.
    PYTHONPATH=src python scripts/dg_celltype_breakdown.py --run pbmc_geneformer --tier 3 --out results/report/x.csv
"""
import argparse
import glob
import json
import pickle
import re

import numpy as np
import pandas as pd

from scsteer.metrics import energy_distance

p = argparse.ArgumentParser()
p.add_argument("--run", required=True)
p.add_argument("--col", default="cell_type")
p.add_argument("--tier", type=int, default=1)
p.add_argument("--tag", default="")
p.add_argument("--min_n", type=int, default=30)
p.add_argument("--out", required=True)
p.add_argument("--root", default="results")
a = p.parse_args()


def label(name):
    if ":" not in name:
        return name
    d, k = name.split(":", 1)
    return "random" if d.startswith("random") else f"{d.split('_s')[0]}:{k}"


meta = pd.read_parquet(f"{a.root}/acts/{a.run}/meta.parquet")
ct = meta[a.col].astype(str).values
rows = []
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_token{a.tag}_tier{a.tier}_all.parquet")):
    L = int(re.search(r"/L(\d+)_", f).group(1))
    df = pd.read_parquet(f).reset_index(drop=True)
    sdir = f"{a.root}/steer/{a.run}/L{L}_token{a.tag}"
    R = np.load(f"{sdir}/steer_tier{a.tier}.npz", allow_pickle=True)
    names = [d["name"] for d in json.load(open(f"{sdir}/directions_tier{a.tier}.json"))]
    sd = np.sqrt(pickle.load(open(f"{sdir}/pca.pkl", "rb")).explained_variance_).astype(np.float32)
    alphas = list(R["alphas"])
    for sel, rep in (("val", "test"), ("test", "val")):
        s = df[df["split"] == sel]
        best = s.loc[s.groupby("name")["composite"].idxmax()].set_index("name")["alpha"]
        cs, cg = ct[R[f"rows_{rep}_src"]], ct[R[f"rows_{rep}_tgt"]]
        Zb, Zt = R[f"Z_{rep}_src"] * sd, R[f"Z_{rep}_tgt"] * sd
        for u in np.unique(cs):
            ms, mt = cs == u, cg == u
            if ms.sum() < a.min_n or mt.sum() < a.min_n:
                print(f"L{L} fold {rep}: skip {u} (n_src {ms.sum()}, n_tgt {mt.sum()})", flush=True)
                continue
            e0 = energy_distance(Zb[ms], Zt[mt])
            for i, name in enumerate(names):
                Zs = R[f"Zs_{rep}_src"][i, alphas.index(float(best[name]))].astype(np.float32) * sd
                er = float(1 - energy_distance(Zs[ms], Zt[mt]) / e0)
                rows.append(dict(layer=L, tier=a.tier, fold=rep, name=name, method=label(name), cell_type=u,
                                 alpha=float(best[name]), E_raw=er, E=float(np.clip(er, 0, 1)),
                                 n_src=int(ms.sum()), n_tgt=int(mt.sum())))
d = pd.DataFrame(rows)
d.to_csv(a.out, index=False)
pd.set_option("display.width", 250)
m = d.groupby(["layer", "method", "cell_type"])["E_raw"].mean().reset_index()
for L in sorted(m["layer"].unique()):
    print(f"\n== layer {L}, tier {a.tier}: per-cell-type E (unclipped; mean over folds and seeds / draws)")
    print(m[m.layer == L].pivot(index="method", columns="cell_type", values="E_raw").round(2).to_string())
print(d.groupby(["layer", "fold", "cell_type"])[["n_src", "n_tgt"]].first().to_string())
