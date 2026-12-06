#!/usr/bin/env python3
"""Controlled non-neural baselines; truth is evaluation-only.

Run: python scripts/run_controls.py --config configs/synthetic.yaml
The 'shuffled_graph' control permutes graph node identities within each slide;
it keeps expression, degree distribution, cell labels and clustering fixed.
"""
from __future__ import annotations
import argparse, hashlib, json, os, sys, time, platform
from dataclasses import replace
from pathlib import Path
ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
import numpy as np
import pandas as pd
import yaml
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from threadpoolctl import threadpool_limits
from novae_lab.synthetic import SyntheticConfig, generate
from novae_lab.graph import mean_operator
from novae_lab.metrics import clustering_metrics


def standardize(x, slide=None):
    out=np.asarray(x, dtype=np.float64).copy()
    groups=[np.arange(len(x))] if slide is None else [np.flatnonzero(slide==s) for s in np.unique(slide)]
    for ids in groups:
        sd=out[ids].std(axis=0)
        sd[sd<1e-8]=1
        out[ids]=(out[ids]-out[ids].mean(axis=0))/sd
    return np.clip(out,-10,10)


def shuffled_edges(edges, slide, seed):
    rng=np.random.default_rng(seed+783)
    perm=np.arange(len(slide))
    for s in np.unique(slide):
        ids=np.flatnonzero(slide==s)
        perm[ids]=rng.permutation(ids)
    return perm[edges]


def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--config", default="configs/synthetic.yaml")
    ap.add_argument("--output", default="results/controls")
    ap.add_argument("--threads",type=int,default=2)
    args=ap.parse_args()
    cfg=yaml.safe_load(Path(args.config).read_text())
    out=Path(args.output); out.mkdir(parents=True, exist_ok=True)
    (out/"config.json").write_text(json.dumps(cfg,indent=2))
    rows=[]; start=time.perf_counter()
    with threadpool_limits(limits=args.threads):
        for seed in cfg["seeds"]:
            for rare in cfg["rare_fractions"]:
                for batch in cfg["batch_strengths"]:
                    conf=SyntheticConfig(seed=seed,side=cfg["side"],n_slides=cfg["n_slides"],n_genes=cfg["n_genes"],rare_fraction=rare,batch_strength=batch)
                    data=generate(conf); x=data["X"]; y=data["y"]; slide=data["slide"]; edge=data["edge_index"]
                    op=mean_operator(len(x),edge)
                    z_slide=standardize(x,slide)
                    candidates=[("PCA_global_scale",0,standardize(x))]
                    z=z_slide.copy()
                    for h in range(max(cfg["spatial_hops"])+1):
                        if h in cfg["spatial_hops"]:
                            candidates.append(("PCA_slide_scale" if h==0 else f"spatial_mean_{h}hop",h,z.copy()))
                        z=op@z
                    random_op=mean_operator(len(x),shuffled_edges(edge,slide,seed))
                    candidates.append(("shuffled_graph_2hop",2,random_op@(random_op@z_slide)))
                    sample={}
                    for method,h,z in candidates:
                        t=time.perf_counter()
                        emb=PCA(n_components=min(cfg["pca_dim"],z.shape[1],z.shape[0]-1),svd_solver="full").fit_transform(z)
                        pred=KMeans(n_clusters=cfg["n_clusters"],n_init=20,random_state=seed).fit_predict(emb)
                        vals=clustering_metrics(y,pred,slide,edge,boundary=data["boundary"])
                        row={"seed":seed,"rare_fraction":rare,"batch_strength":batch,"method":method,"hops":h,"n_cells":len(x),"runtime_s":time.perf_counter()-t,**vals}
                        rows.append(row)
                        sample[method]=pred
                    # Prespecified illustrative dataset, not selected by scores.
                    if seed==0 and rare==.05 and batch==.6:
                        np.savez_compressed(out/"example.npz",**data,**{f"pred_{m}":p for m,p in sample.items()})
                    pd.DataFrame(rows).to_csv(out/"metrics.csv",index=False)
                    print(json.dumps({"seed":seed,"rare_fraction":rare,"batch_strength":batch,"completed":len(rows),"elapsed_s":round(time.perf_counter()-start,2)}),flush=True)
    df=pd.DataFrame(rows)
    keys=["method","rare_fraction","batch_strength","hops"]
    numeric=[c for c in df.columns if c not in keys+["seed"] and pd.api.types.is_numeric_dtype(df[c])]
    summary=df.groupby(keys,dropna=False)[numeric].agg(["mean","std","count"])
    summary.columns=["_".join(c) for c in summary.columns]
    summary.reset_index().to_csv(out/"summary.csv",index=False)
    (out/"manifest.json").write_text(json.dumps({"status":"completed","n_runs":len(rows),"elapsed_s":time.perf_counter()-start,"cpu_threads":args.threads,"python":platform.python_version(),"config_sha256":hashlib.sha256(Path(args.config).read_bytes()).hexdigest(),"truth_usage":"scoring only; K=4 is fixed from simulator design for every method","split":"unsupervised transductive clustering on simulated slides; no held-out generalization claim","primary_comparison":"mean pooling versus expression PCA and shuffled graph","warning":"edge_agreement is NOT FIDE and can be increased by over-smoothing"},indent=2))


if __name__=="__main__":main()
