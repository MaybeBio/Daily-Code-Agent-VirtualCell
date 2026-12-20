"""Steering effectiveness broken down by source-cell subtype (the proposal's stated test: steer NAIVE T cells
toward the activated state).

For each tier-1 direction at its two-fold selected alpha (as in 08_report.py), recompute
    E_sub = clip(1 - ED(steered sub cells, real activated sub cells) / ED(resting sub cells, real activated sub cells), 0, 1)
separately for naive and memory CD4 cells, plus the cross-matched control
    E_cross = same, but against real activated cells of the OTHER subtype
(a subtype-faithful direction should give E_sub > E_cross).
    PYTHONPATH=src python scripts/14_subtype_breakdown.py --run tcell_scgpt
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
p.add_argument("--run", default="tcell_scgpt")
p.add_argument("--col", default="cell_type")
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
for f in sorted(glob.glob(f"{a.root}/eval/{a.run}/L*_token_tier1_all.parquet")):
    L = int(re.search(r"/L(\d+)_", f).group(1))
    df = pd.read_parquet(f).reset_index(drop=True)
    sdir = f"{a.root}/steer/{a.run}/L{L}_token"
    R = np.load(f"{sdir}/steer_tier1.npz", allow_pickle=True)
    names = [d["name"] for d in json.load(open(f"{sdir}/directions_tier1.json"))]
    sd = np.sqrt(pickle.load(open(f"{sdir}/pca.pkl", "rb")).explained_variance_).astype(np.float32)
    alphas = list(R["alphas"])
    for sel, rep in (("val", "test"), ("test", "val")):
        s = df[df["split"] == sel]
        best = s.loc[s.groupby("name")["composite"].idxmax()].set_index("name")["alpha"]
        cs, cg = ct[R[f"rows_{rep}_src"]], ct[R[f"rows_{rep}_tgt"]]
        Zb, Zt = R[f"Z_{rep}_src"] * sd, R[f"Z_{rep}_tgt"] * sd
        subs = [u for u in np.unique(cs) if (cs == u).sum() >= 30 and (cg == u).sum() >= 30]
        for i, name in enumerate(names):
            Zs = R[f"Zs_{rep}_src"][i, alphas.index(float(best[name]))].astype(np.float32) * sd
            for u in subs:
                ms = cs == u
                for v in subs:
                    mt = cg == v
                    e0 = energy_distance(Zb[ms], Zt[mt])
                    E = float(np.clip(1 - energy_distance(Zs[ms], Zt[mt]) / e0, 0, 1))
                    rows.append(dict(layer=L, fold=rep, name=name, method=label(name), source=u, target=v, E=E,
                                     n_src=int(ms.sum()), n_tgt=int(mt.sum())))
d = pd.DataFrame(rows)
d.to_csv(f"{a.root}/report/{a.run}_subtype_breakdown.csv", index=False)
m = d.groupby(["layer", "method", "source", "target"])["E"].mean().reset_index()
pd.set_option("display.width", 250)
for src in sorted(m["source"].unique()):
    own = m[(m.source == src) & (m.target == src)].pivot(index="method", columns="layer", values="E")
    cross = m[(m.source == src) & (m.target != src)].groupby(["method", "layer"])["E"].mean().unstack()
    print(f"\n== source = {src}: E vs activated cells of the SAME subtype")
    print(own.round(2).to_string())
    print(f"== source = {src}: E vs activated cells of the OTHER subtype (control)")
    print(cross.round(2).to_string())
print(d.groupby(["fold", "source"])["n_src"].first())
