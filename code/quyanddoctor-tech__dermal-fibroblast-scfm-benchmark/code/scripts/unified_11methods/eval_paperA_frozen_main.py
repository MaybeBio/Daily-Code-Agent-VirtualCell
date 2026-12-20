#!/usr/bin/env python3
# Frozen-FM main-table probe for Paper A (no training, no selection).
# GSE163973: sealed 8-class, 6-donor LODO (only 6 donors exist; do NOT recode to 5 folds).
# GSE195452: all 141 donors, sealed 5-fold donor-level CV.
import argparse, json, numpy as np, pandas as pd, anndata as ad
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score, balanced_accuracy_score
from pathlib import Path

def load_emb(path):
    E=np.load(path, mmap_mode="r"); return np.asarray(E)

def main():
    ap=argparse.ArgumentParser()
    ap.add_argument("--dataset", choices=["gse163973","gse195452"], required=True)
    ap.add_argument("--embedding-npy", required=True)
    ap.add_argument("--method-name", required=True)
    ap.add_argument("--out", required=True)
    ap.add_argument("--C", type=float, default=1.0)
    args=ap.parse_args()
    out=Path(args.out); out.mkdir(parents=True, exist_ok=True)
    if args.dataset=="gse163973":
        h=ad.read_h5ad("bioinfo/geo/fib_h5ad/fib.h5ad")
        obs=h.obs.copy(); obs["cluster"]=obs["cluster"].astype(str)
        classes=["c0","c1","c2","c3","c4","c5","c6","c8"]
        mask=obs["cluster"].isin(classes).to_numpy()
        idx=np.where(mask)[0]; labels=obs.loc[mask,"cluster"].astype(str).to_numpy()
        folds=obs.loc[mask,"src"].astype(str).to_numpy(); fold_keys=["KF1","KF2","KF3","NF1","NF2","NF3"]
        protocol="8-class 6-fold donor-level LODO (sealed original GSE163973 protocol)"
    else:
        h=ad.read_h5ad("bioinfo/geo/gse195452/gse195452_fib_raw.h5ad")
        obs=h.obs.copy(); idx=np.arange(h.n_obs); labels=obs["cell_type"].astype(str).to_numpy()
        folds=obs["fold_5_name"].astype(str).to_numpy()
        sk=sorted(pd.unique(folds)); fold_keys=sk
        protocol="all cells, 5-fold donor-level CV (sealed splits)"
    E=load_emb(args.embedding_npy); assert E.shape[0]==h.n_obs, (E.shape[0],h.n_obs)
    y_names=sorted(set(labels)); c2i={c:i for i,c in enumerate(y_names)}
    y=np.array([c2i[v] for v in labels]); K=len(y_names)
    E=E[idx]; pred=np.zeros(len(y),dtype=int)
    for fk in fold_keys:
        te=folds==fk; tr=~te
        clf=LogisticRegression(C=args.C, max_iter=2000, solver="lbfgs", class_weight="balanced", random_state=0)
        sc=StandardScaler().fit(E[tr]); Ztr=sc.transform(E[tr]); Zte=sc.transform(E[te])
        clf.fit(Ztr, y[tr]); pred[te]=clf.predict(Zte)
    f1=float(f1_score(y,pred,average="macro",labels=np.arange(K),zero_division=0))
    ba=float(balanced_accuracy_score(y,pred))
    rows=[]
    for fk in fold_keys:
        te=folds==fk
        rows.append({"dataset":args.dataset,"method":args.method_name,"fold":fk,"n_test":int(te.sum()),
                     "f1_macro":float(f1_score(y[te],pred[te],average="macro",labels=np.arange(K),zero_division=0)),
                     "ba":float(balanced_accuracy_score(y[te],pred[te]))})
    pd.DataFrame(rows).to_csv(out/"fold_metrics.csv",index=False)
    pd.DataFrame([{"dataset":args.dataset,"method":args.method_name,"protocol":protocol,
                   "n_cells":int(len(y)),"n_classes":K,"f1_macro":f1,"ba":ba,
                   "fold_f1_mean":float(np.mean([r["f1_macro"] for r in rows])),
                   "fold_f1_sd":float(np.std([r["f1_macro"] for r in rows],ddof=1)),
                   "embedding":args.embedding_npy,"C":args.C}]).to_csv(out/"metrics_pooled.csv",index=False)
    print(f"[done] {args.dataset} {args.method_name}: F1={f1:.4f} BA={ba:.4f} ({protocol})",flush=True)

if __name__=="__main__": main()
