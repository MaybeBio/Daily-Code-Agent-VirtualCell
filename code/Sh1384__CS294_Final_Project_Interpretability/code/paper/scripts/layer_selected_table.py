"""Composite with layer AND strength selected on one held-out donor and scored on the other (both ways, averaged).
Removes the hand-picked 'representative layer': every method gets its own best layer, chosen without the scoring donor."""
import glob, os, re, sys
import numpy as np, pandas as pd

RUNS = {"scGPT": ("tcell_scgpt", "L{L}_token_{t}_all.parquet", [1, 3, 5, 7, 9, 11]),
        "scGPT (106 d.)": ("soskic5d_scgpt", "L{L}_token_{t}_all.parquet", [5, 7, 9]),
        "TranscriptFormer": ("tcell_transcriptformer", "L{L}_token_native_{t}_all.parquet", [3, 5, 7, 9]),
        "UCE": ("tcell_uce", "L{L}_token_{t}_all.parquet", [4, 10, 16, 22, 28]),
        "Geneformer": ("tcell_geneformer", "L{L}_token_{t}_all.parquet", [5, 8, 11, 14])}


def label(n):
    if ":" not in n:
        return n
    a, k = n.split(":", 1)
    return "random" if a.startswith("random") else f"{a.split('_s')[0]}:{k}"


def load(run, pat, layers, tiers=("tier1", "tier3")):
    fr = []
    for L in layers:
        for t in tiers:
            f = f"results/eval/{run}/" + pat.format(L=L, t=t)
            if os.path.exists(f):
                d = pd.read_parquet(f).reset_index(drop=True)
                fr.append(d[["name", "alpha", "split", "composite", "E", "S", "V"]].assign(layer=L))
    return pd.concat(fr, ignore_index=True)


def selected(d, fixed_layer=None):
    if fixed_layer is not None:
        d = d[d["layer"] == fixed_layer]
    out = []
    for sel, rep in (("val", "test"), ("test", "val")):
        s = d[d["split"] == sel].reset_index(drop=True)
        b = s.loc[s.groupby("name")["composite"].idxmax(), ["name", "layer", "alpha"]]
        out.append(d[d["split"] == rep].merge(b, on=["name", "layer", "alpha"]).assign(fold=rep))
    o = pd.concat(out)
    o["method"] = o["name"].map(label)
    per_dir = o.groupby(["method", "name"])[["composite", "E", "S", "V", "layer"]].mean().reset_index()
    g = per_dir.groupby("method")
    res = g[["composite", "E", "S", "V"]].mean()
    res["composite_sd"] = g["composite"].std()
    res["layers"] = o.groupby("method")["layer"].agg(lambda x: "/".join(str(v) for v in sorted(set(x))))
    return res


if __name__ == "__main__":
    rows = []
    for mdl, (run, pat, layers) in RUNS.items():
        d = load(run, pat, layers)
        r = selected(d).assign(model=mdl).reset_index()
        m = pd.concat([selected(d, L)["composite"].rename(L) for L in layers], axis=1)
        r["mean_over_layers"] = r["method"].map(m.mean(axis=1))
        rows.append(r)
    out = pd.concat(rows)
    out.to_csv("results/report/layer_selected_composite.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.pivot(index="method", columns="model", values="composite").round(2).to_string())
    print(out.pivot(index="method", columns="model", values="mean_over_layers").round(2).to_string())
    print(out.pivot(index="method", columns="model", values="layers").to_string())
