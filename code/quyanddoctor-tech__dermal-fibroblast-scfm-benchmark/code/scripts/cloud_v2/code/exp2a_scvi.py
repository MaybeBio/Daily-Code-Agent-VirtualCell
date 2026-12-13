"""P1-2a: leak-free 5-fold scVI+LR on GSE195452 (141 donors)."""
import argparse, json, os, time, sys
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
from sklearn.linear_model import LogisticRegression
from sklearn.preprocessing import StandardScaler
from sklearn.metrics import f1_score

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_gf import set_seed, macro_f1


def hvg_mask(X, n_top=2000):
    Xs = sp.csr_matrix(X)
    mu = np.asarray(Xs.mean(0)).ravel()
    sq = np.asarray(Xs.multiply(Xs).mean(0)).ravel()
    var = sq - mu * mu
    return np.argsort(var)[-n_top:]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/gse195452_fib_raw.h5ad")
    ap.add_argument("--splits", default="data/splits_gse195452_5fold.json")
    ap.add_argument("--out", default="outputs")
    ap.add_argument("--n_latent", type=int, default=30)
    ap.add_argument("--n_hvg", type=int, default=2000)
    ap.add_argument("--train_epochs", type=int, default=200)
    ap.add_argument("--query_epochs", type=int, default=100)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    set_seed(args.seed)
    import scvi
    print(f"[exp2a] scvi-tools={scvi.__version__} device={'cuda' if torch.cuda.is_available() else 'cpu'}", flush=True)

    a = sc.read_h5ad(args.data)
    label_key = "cell_type" if "cell_type" in a.obs else "annotation"
    fold_key = "fold_5_name" if "fold_5_name" in a.obs else "fold_5"
    labels = a.obs[label_key].astype(str).values
    folds = a.obs[fold_key].astype(str).values
    classes = sorted(set(labels))
    c2i = {c: i for i, c in enumerate(classes)}
    y = np.array([c2i[v] for v in labels], dtype=np.int64)
    print(f"[exp2a] cells={a.n_obs} donors={a.obs['donor_id'].nunique()} folds={len(set(folds))} classes={len(classes)}", flush=True)

    rows, folds_info = [], []
    for f in sorted(set(folds)):
        tr = np.where(folds != f)[0]
        te = np.where(folds == f)[0]
        t0 = time.time()
        torch.cuda.reset_peak_memory_stats() if torch.cuda.is_available() else None
        hv = hvg_mask(a.X[tr], args.n_hvg)
        Xtr = sp.csr_matrix(a.X[tr][:, hv]); Xte = sp.csr_matrix(a.X[te][:, hv])
        ad_tr = sc.AnnData(Xtr.astype(np.float32)); ad_tr.var_names = [a.var_names[i] for i in hv]
        ad_te = sc.AnnData(Xte.astype(np.float32)); ad_te.var_names = ad_tr.var_names
        scvi.model.SCVI.setup_anndata(ad_tr)
        model = scvi.model.SCVI(ad_tr, n_latent=args.n_latent, n_layers=2, gene_likelihood="nb")
        model.train(max_epochs=args.train_epochs, early_stopping=False, enable_progress_bar=False)
        Ztr = model.get_latent_representation()
        q = model.load_query_data(ad_te, model)
        q.train(max_epochs=args.query_epochs, early_stopping=False, enable_progress_bar=False)
        Zte = q.get_latent_representation()
        scaler = StandardScaler().fit(Ztr)
        clf = LogisticRegression(max_iter=2000, class_weight="balanced").fit(scaler.transform(Ztr), y[tr])
        pred = clf.predict(scaler.transform(Zte))
        f1 = macro_f1(y[te], pred)
        dt = time.time() - t0
        vram = round(torch.cuda.max_memory_allocated() / 1024 ** 2, 1) if torch.cuda.is_available() else 0.0
        print(f"[exp2a] fold {f}: n_train={len(tr)} n_test={len(te)} macroF1={f1:.4f} time={dt:.1f}s vram={vram}MB", flush=True)
        for j, cell in enumerate(te):
            rows.append({"cell": int(cell), "fold": f, "y_true": classes[y[cell]], "y_pred": classes[pred[j]]})
        folds_info.append({"fold": f, "n_train": int(len(tr)), "n_test": int(len(te)),
                           "macro_f1": round(f1, 4), "time_s": round(dt, 1), "peak_vram_mb": vram})
        del model, q
        torch.cuda.empty_cache() if torch.cuda.is_available() else None

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "oof_gse195452_scvi.csv"), index=False)
    pooled = macro_f1(df["y_true"].map(c2i).values, df["y_pred"].map(c2i).values)
    json.dump({"experiment": "scvi_lr_gse195452", "n_cells": int(len(df)), "n_classes": len(classes),
               "pooled_oof_macro_f1": round(pooled, 4), "folds": folds_info,
               "n_hvg": args.n_hvg, "n_latent": args.n_latent, "seed": args.seed},
              open(os.path.join(args.out, "summary_exp2a_scvi.json"), "w"), indent=1)
    print(f"[exp2a] POOLED OOF macroF1={pooled:.4f}", flush=True)


if __name__ == "__main__":
    main()
