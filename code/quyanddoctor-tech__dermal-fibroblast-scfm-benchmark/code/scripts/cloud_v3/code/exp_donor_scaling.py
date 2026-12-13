"""M1: donor-count scaling ablation on GSE195452 (fixed disease/platform/test folds).

For n_train_donors in {6, 20, 50}, per fold: sample n training donors stratified by disease,
train PCA50+LR, HVG2000+MLP and Geneformer V2-FT (bf16, max_len=1024, top-4 layers),
evaluate the fixed held-out fold, and report OOF macro-F1/BA plus cost.
"""
import argparse, json, os, sys, time
import numpy as np
import pandas as pd
import scanpy as sc
import scipy.sparse as sp
import torch
import torch.nn as nn
from sklearn.decomposition import PCA
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import f1_score, recall_score
from sklearn.neural_network import MLPClassifier
from sklearn.preprocessing import StandardScaler

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_gf import (set_seed, load_token_dict, tokenize_matrix, GFEncoder,
                       class_weights, macro_f1, run_epoch, peak_vram_mb)


def sample_donors(donors, disease_of, n, rng):
    by = {}
    for d in donors:
        by.setdefault(disease_of[d], []).append(d)
    total = len(donors); n = min(n, total)
    alloc, picked = {}, []
    for dis, ds in by.items():
        k = max(1, int(round(n * len(ds) / total)))
        k = min(k, len(ds)); alloc[dis] = k
    while sum(alloc.values()) > n:
        dis = max(alloc, key=lambda x: alloc[x] - 1)
        if alloc[dis] > 1: alloc[dis] -= 1
        else: break
    while sum(alloc.values()) < n:
        for dis in sorted(by):
            if sum(alloc.values()) >= n: break
            if alloc[dis] < len(by[dis]): alloc[dis] += 1
    for dis in sorted(by):
        picked += list(rng.choice(np.array(sorted(by[dis])), size=alloc[dis], replace=False))
    return sorted(set(picked))


def classical_fold(Xtr, ytr, Xte, n_hvg=2000):
    Xtr = sp.csr_matrix(Xtr); Xte = sp.csr_matrix(Xte)
    mu = np.asarray(Xtr.mean(0)).ravel(); sq = np.asarray(Xtr.multiply(Xtr).mean(0)).ravel()
    hv = np.argsort(sq - mu * mu)[-n_hvg:]
    Dtr = Xtr[:, hv].toarray(); Dte = Xte[:, hv].toarray()
    Dtr = np.log1p(Dtr / np.clip(Dtr.sum(1, keepdims=True), 1, None) * 1e4)
    Dte = np.log1p(Dte / np.clip(Dte.sum(1, keepdims=True), 1, None) * 1e4)
    sca = StandardScaler().fit(Dtr)
    pca = PCA(50, random_state=0).fit(sca.transform(Dtr))
    lr = LogisticRegression(max_iter=2000, class_weight="balanced").fit(pca.transform(sca.transform(Dtr)), ytr)
    mp = MLPClassifier(hidden_layer_sizes=(256,), max_iter=400, early_stopping=True, random_state=0).fit(sca.transform(Dtr), ytr)
    return lr.predict(pca.transform(sca.transform(Dte))), mp.predict(sca.transform(Dte))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/gse195452_fib_raw.h5ad")
    ap.add_argument("--splits", default="data/splits_gse195452_5fold.json")
    ap.add_argument("--model_dir", default=os.environ.get("MODEL_DIR", "models/Geneformer-V2-104M"))
    ap.add_argument("--token_dict", default="data/token_dictionary_gc104M.pkl")
    ap.add_argument("--out", default="outputs")
    ap.add_argument("--max_len", type=int, default=1024)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--epochs", type=int, default=12)
    ap.add_argument("--patience", type=int, default=3)
    ap.add_argument("--n_list", default="6,20,50")
    ap.add_argument("--seed", type=int, default=42)
    ap.add_argument("--skip_gf", action="store_true")
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    set_seed(args.seed)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    ns = [int(x) for x in args.n_list.split(",")]

    a = sc.read_h5ad(args.data)
    lab_key = "cell_type" if "cell_type" in a.obs else "annotation"
    fold_key = "fold_5_name" if "fold_5_name" in a.obs else "fold_5"
    ystr = a.obs[lab_key].astype(str).values
    folds = a.obs[fold_key].astype(str).values
    donor = a.obs["donor_id"].astype(str).values
    disease = a.obs["disease"].astype(str).values if "disease" in a.obs else np.array(["NA"] * a.n_obs)
    classes = sorted(set(ystr)); c2i = {c: i for i, c in enumerate(classes)}
    y = np.array([c2i[v] for v in ystr], dtype=np.int64)
    X = sp.csr_matrix(a.X)
    print(f"[M1] cells={a.n_obs} donors={len(set(donor))} classes={len(classes)} n_list={ns}", flush=True)

    ids = mask = None
    if not args.skip_gf:
        td = load_token_dict(args.token_dict)
        t0 = time.time()
        ids, mask = tokenize_matrix(X, a.var["ensembl_id"].values if "ensembl_id" in a.var else a.var_names,
                                    td, args.max_len)
        print(f"[M1] tokenized in {time.time()-t0:.1f}s", flush=True)

    summary = {"experiment": "donor_scaling_gse195452", "n_classes": len(classes), "gradients": {}}
    rng_global = np.random.default_rng(args.seed)
    for n in ns:
        rows, fold_info = [], []
        for fi, f in enumerate(sorted(set(folds))):
            te = np.where(folds == f)[0]
            pool = np.where(folds != f)[0]
            pool_donors = sorted(set(donor[pool]))
            rng = np.random.default_rng(args.seed + 1000 * n + fi)
            train_donors = sample_donors(pool_donors, dict(zip(donor, disease)), n, rng)
            tr = pool[np.isin(donor[pool], train_donors)]
            t0 = time.time()
            plr, pmlp = classical_fold(X[tr], y[tr], X[te])
            t_cls = time.time() - t0
            f1_lr = macro_f1(y[te], plr); f1_mlp = macro_f1(y[te], pmlp)

            if args.skip_gf:
                f1_gf, ba_gf, t_gf, vram = float("nan"), float("nan"), 0.0, 0.0
            else:
                val_frac = 1.0 / max(n, 2) if n <= 6 else 0.10
                by = {}
                for d in train_donors: by.setdefault(dict(zip(donor, disease))[d], []).append(d)
                val_don = []
                for dis, ds in sorted(by.items()):
                    k = max(1, int(round(len(ds) * val_frac))); k = min(k, max(1, len(ds) - 1))
                    val_don += list(rng.choice(np.array(sorted(ds)), size=k, replace=False))
                tr_gf = tr[~np.isin(donor[tr], val_don)]
                va_gf = tr[np.isin(donor[tr], val_don)]
                torch.cuda.reset_peak_memory_stats() if device == "cuda" else None
                t0 = time.time()
                model = GFEncoder(args.model_dir, len(classes), n_train_layers=4).to(device)
                crit = nn.CrossEntropyLoss(weight=class_weights(y[tr_gf], len(classes)).to(device))
                opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=1e-4, weight_decay=0.01)
                best_f1, best_ep, best_state, bad = -1.0, 0, None, 0
                for ep in range(args.epochs):
                    _, loss = run_epoch(model, ids, mask, y, tr_gf, opt, crit, args.batch, device, True)
                    pv, _ = run_epoch(model, ids, mask, y, va_gf, None, crit, args.batch, device, False)
                    f1v = macro_f1(y[va_gf], pv)
                    print(f"  [n={n} {f}] ep {ep+1} loss={loss:.4f} valF1={f1v:.4f}", flush=True)
                    if f1v > best_f1:
                        best_f1, best_ep, bad = f1v, ep + 1, 0
                        best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
                    else:
                        bad += 1
                        if bad >= args.patience: break
                model.load_state_dict(best_state)
                ppt, _ = run_epoch(model, ids, mask, y, te, None, crit, args.batch, device, False)
                f1_gf = macro_f1(y[te], ppt); ba_gf = float(recall_score(y[te], ppt, average="macro", labels=sorted(set(y[te]))))
                t_gf = time.time() - t0
                vram = peak_vram_mb()
                del model, best_state
                torch.cuda.empty_cache() if device == "cuda" else None

            print(f"[M1] n={n} fold {f}: donors={len(train_donors)} F1 LR={f1_lr:.4f} MLP={f1_mlp:.4f} GF={f1_gf:.4f} t_cls={t_cls:.1f}s t_gf={t_gf:.1f}s", flush=True)
            for j, cell in enumerate(te):
                rows.append({"cell": int(cell), "fold": f, "n_train_donors": n,
                             "y_true": classes[y[cell]], "pca_lr": classes[plr[j]],
                             "mlp": classes[pmlp[j]], "gf_ft": classes[ppt[j]] if not args.skip_gf else ""})
            fold_info.append({"fold": f, "n_train_donors": len(train_donors), "n_train_cells": int(len(tr)),
                              "n_test": int(len(te)), "pca_lr_f1": round(f1_lr, 4), "mlp_f1": round(f1_mlp, 4),
                              "gf_ft_f1": round(f1_gf, 4) if not args.skip_gf else None,
                              "gf_ft_ba": round(ba_gf, 4) if not args.skip_gf else None,
                              "classical_time_s": round(t_cls, 1), "gf_time_s": round(t_gf, 1),
                              "peak_vram_mb": vram})
        df = pd.DataFrame(rows)
        df.to_csv(os.path.join(args.out, f"oof_donor_scaling_n{n}.csv"), index=False)
        pooled = {}
        for m in ["pca_lr", "mlp"] + ([] if args.skip_gf else ["gf_ft"]):
            pooled[m] = round(float(f1_score(df.y_true, df[m], average="macro", labels=classes)), 4)
        summary["gradients"][f"n{n}"] = {"pooled_oof_macro_f1": pooled, "folds": fold_info}
        json.dump(summary, open(os.path.join(args.out, "donor_scaling_summary.json"), "w"), indent=1)
        print(f"[M1] n={n} pooled:", pooled, flush=True)

    print("done:", json.dumps({k: v["pooled_oof_macro_f1"] for k, v in summary["gradients"].items()}, indent=1), flush=True)


if __name__ == "__main__":
    main()
