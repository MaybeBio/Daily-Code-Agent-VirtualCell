#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
Lightweight fine-tuning at four corners of the GSE195452 2D grid:
  (n_donor, k) in {(6,2), (6,all), (100,2), (100,all)}, 3 seeds, 5 folds.
Method: Geneformer V2-104M, last 2 transformer layers + head trainable (lightweight FT).
Sampling of donors and cells matches the sealed per-donor grid exactly (same rng keys).

Outputs (new dir only): metrics_folds.csv, metrics_pooled.csv, oof predictions, run_meta.json.
"""
import argparse, json, os, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
import anndata as ad
import scipy.sparse as sp
import torch
import torch.nn as nn
from sklearn.metrics import f1_score

sys.path.insert(0, os.path.join("bioinfo", "cloud_finetune_bundle_v3", "code"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_gf import set_seed, load_token_dict, tokenize_matrix, GFEncoder, class_weights, run_epoch, peak_vram_mb
from exp_2d_scarcity import stratified_donor_sample, aligned_balanced_accuracy, donor_median_f1

FULL_K_ORDER = [1, 2, 4, 8, 32, 128, "all"]


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="bioinfo/geo/gse195452/gse195452_fib_raw.h5ad")
    ap.add_argument("--splits", default="bioinfo/geo/gse195452/splits_gse195452_5fold.json")
    ap.add_argument("--model_dir", default="bioinfo/models/geneformer/Geneformer-V2-104M")
    ap.add_argument("--token_dict", default="bioinfo/cloud_finetune_bundle_v3/data/token_dictionary_gc104M.pkl")
    ap.add_argument("--out", default="new_plan/out_ft_corners")
    ap.add_argument("--n-list", default="6,100")
    ap.add_argument("--k-list", default="2,all")
    ap.add_argument("--seeds", default="42,2026,2027")
    ap.add_argument("--folds", default="all")
    ap.add_argument("--max_len", type=int, default=1024)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--epochs", type=int, default=8)
    ap.add_argument("--patience", type=int, default=2)
    ap.add_argument("--n_train_layers", type=int, default=2)
    ap.add_argument("--label-col", default="cell_type")
    ap.add_argument("--max-runs", type=int, default=0)
    ap.add_argument("--conditions", default="", help="comma list n:k, e.g. 6:2,6:all,100:2")
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()

    out = Path(args.out); out.mkdir(parents=True, exist_ok=True)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print("[device]", device, "| gpu:", torch.cuda.get_device_name(0) if device == "cuda" else "none", flush=True)

    a = ad.read_h5ad(args.data)
    ystr = a.obs[args.label_col].astype(str).values
    classes = sorted(set(ystr)); c2i = {c: i for i, c in enumerate(classes)}
    classes_arr = np.array(classes)
    K = len(classes)
    y = np.array([c2i[v] for v in ystr], dtype=np.int64)
    folds = a.obs["fold_5_name"].astype(str).values
    donor = a.obs["donor_id"].astype(str).values
    disease = a.obs["disease"].astype(str).values
    disease_map = {d: str(disease[donor == d][0]) for d in np.unique(donor)}
    X = sp.csr_matrix(a.X)
    with open(args.splits) as f:
        splits = json.load(f)
    fold_keys = sorted(splits["folds"].keys())
    if args.folds.strip().lower() not in ("all", "*"):
        keep = set(int(x) for x in args.folds.split(","))
        fold_keys = [k for k in fold_keys if int(k.split("_")[-1]) in keep]
    n_list = [int(x) for x in args.n_list.split(",")]
    k_list = ["all" if x.strip() == "all" else int(x.strip()) for x in args.k_list.split(",")]
    seeds = [int(x) for x in args.seeds.split(",")]

    print("[tokenize] {} cells ...".format(a.n_obs), flush=True)
    t0 = time.time()
    td = load_token_dict(args.token_dict)
    ens = a.var["ensembl_id"].values if "ensembl_id" in a.var else a.var_names.values
    ids, mask = tokenize_matrix(X, ens, td, args.max_len, log_every=10000)
    print("[tokenize] done in {:.1f}s".format(time.time() - t0), flush=True)
    (out / "run_meta.json").write_text(json.dumps({
        "data": args.data, "splits": args.splits, "model_dir": args.model_dir,
        "n_train_layers": args.n_train_layers, "epochs": args.epochs, "patience": args.patience,
        "batch": args.batch, "max_len": args.max_len, "n_list": n_list,
        "k_list": [str(x) for x in k_list], "seeds": seeds, "folds": fold_keys,
        "classes": classes, "tokenize_seconds": round(time.time() - t0, 1)}, indent=2), encoding="utf-8")
    if args.dry_run:
        print("dry-run"); return

    fold_rows, pooled_rows, oof_frames = [], [], []
    done = set()
    if args.resume and (out / "metrics_folds.csv").exists():
        old = pd.read_csv(out / "metrics_folds.csv")
        fold_rows = old.to_dict("records")
        done = set(zip(old["n_donor"].astype(int), old["k"].astype(str), old["seed"].astype(int), old["fold"].astype(str)))
        print("[resume] existing runs:", len(done), flush=True)
    if args.resume and (out / "metrics_pooled.csv").exists():
        pooled_rows = pd.read_csv(out / "metrics_pooled.csv").to_dict("records")
    cond_filter = None
    if args.conditions:
        cond_filter = set()
        for tok in args.conditions.split(","):
            aa, bb = tok.split(":")
            cond_filter.add((int(aa), bb.strip()))
    run_count = 0
    for seed in seeds:
        set_seed(seed)
        for n in n_list:
            for k in k_list:
                if cond_filter is not None and (n, str(k)) not in cond_filter:
                    continue
                ci = FULL_K_ORDER.index(k)
                ran_any = False
                for fk in fold_keys:
                    fi = fold_keys.index(fk)
                    if (n, str(k), seed, fk) in done:
                        continue
                    if args.max_runs and run_count >= args.max_runs:
                        break
                    # ---- identical sampling to sealed grid ----
                    pool_donors = sorted(set(splits["folds"][fk]["train_donors"]))
                    chosen = stratified_donor_sample(pool_donors, disease_map, n,
                                                      np.random.default_rng([seed, n, fi, 11]))
                    test_mask = folds == fk
                    train_mask = (folds != fk) & np.isin(donor, chosen)
                    tr_all = np.where(train_mask)[0]
                    if k == "all":
                        tr_idx = tr_all
                    else:
                        rng = np.random.default_rng([seed, n, ci, fi, 7])
                        parts = []
                        per = {}
                        for idx in tr_all:
                            per.setdefault((donor[idx], y[idx]), []).append(idx)
                        for key, arr in per.items():
                            m = min(int(k), len(arr))
                            if m > 0:
                                parts.append(rng.choice(np.array(arr), size=m, replace=False))
                        tr_idx = np.sort(np.concatenate(parts))
                    te_idx = np.where(test_mask)[0]
                    assert len(set(tr_idx) & set(te_idx)) == 0

                    # ---- validation donors for early stopping ----
                    val_frac = 1.0 / max(n, 2) if n <= 6 else 0.10
                    by_dis = {}
                    for d in chosen:
                        by_dis.setdefault(disease_map[d], []).append(d)
                    rng_val = np.random.default_rng([seed, n, fi, 13])
                    val_donors = []
                    for dis, ds in sorted(by_dis.items()):
                        kk = max(1, int(round(len(ds) * val_frac)))
                        kk = min(kk, max(1, len(ds) - 1))
                        val_donors += list(rng_val.choice(np.array(sorted(ds)), size=kk, replace=False))
                    val_set = set(val_donors)
                    tr_gf = tr_idx[~np.isin(donor[tr_idx], list(val_set))]
                    va_gf = tr_idx[np.isin(donor[tr_idx], list(val_set))]
                    if len(va_gf) == 0:
                        va_gf = tr_idx[:max(1, len(tr_idx) // 10)]

                    # ---- train ----
                    torch.cuda.reset_peak_memory_stats() if device == "cuda" else None
                    t1 = time.time()
                    model = GFEncoder(args.model_dir, K, n_train_layers=args.n_train_layers).to(device)
                    crit = nn.CrossEntropyLoss(weight=class_weights(y[tr_gf], K).to(device))
                    opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=1e-4, weight_decay=0.01)
                    best_f1, best_state, bad = -1.0, None, 0
                    for ep in range(args.epochs):
                        _, loss = run_epoch(model, ids, mask, y, tr_gf, opt, crit, args.batch, device, True)
                        pv, _ = run_epoch(model, ids, mask, y, va_gf, None, crit, args.batch, device, False)
                        f1v = f1_score(y[va_gf], pv, average="macro", labels=np.arange(K), zero_division=0)
                        print("  [n={} k={} seed={} {}] ep{} loss={:.4f} valF1={:.4f}".format(
                            n, k, seed, fk, ep + 1, loss, f1v), flush=True)
                        if f1v > best_f1:
                            best_f1 = f1v; best_state = {kk: v.detach().cpu().clone() for kk, v in model.state_dict().items()}; bad = 0
                        else:
                            bad += 1
                            if bad >= args.patience:
                                break
                    model.load_state_dict(best_state)
                    pred, _ = run_epoch(model, ids, mask, y, te_idx, None, crit, args.batch, device, False)
                    secs = time.time() - t1
                    f1 = f1_score(y[te_idx], pred, average="macro", labels=np.arange(K), zero_division=0)
                    ba = aligned_balanced_accuracy(y[te_idx], pred, K)
                    dmed = donor_median_f1(y[te_idx], pred, donor[te_idx])
                    vram = peak_vram_mb()
                    del model, best_state
                    if device == "cuda":
                        torch.cuda.empty_cache()
                    fold_rows.append({
                        "method": "gf_ft", "n_donor": n, "k": str(k), "seed": seed, "fold": fk,
                        "f1_macro": round(float(f1), 5), "ba": round(float(ba), 5),
                        "donor_median_f1": round(float(dmed), 5),
                        "n_train_cells": int(len(tr_gf)), "n_val_cells": int(len(va_gf)),
                        "n_val_donors": int(len(val_set)), "seconds": round(secs, 1),
                        "peak_vram_mb": vram,
                    })
                    pd.DataFrame(fold_rows).to_csv(out / "metrics_folds.csv", index=False)
                    oof_frames.append(pd.DataFrame({"cell": te_idx, "fold": fk, "n_donor": n, "k": str(k),
                                                    "seed": seed, "y_true": classes_arr[y[te_idx]], "pred": classes_arr[pred]}))
                    run_count += 1
                    ran_any = True
                    print("[n={} k={} seed={} {}] F1={:.4f} BA={:.4f} time={:.1f}s".format(
                        n, k, seed, fk, f1, ba, secs), flush=True)
                # pooled over folds for this condition/seed
                if ran_any:
                    sub = pd.concat(oof_frames, ignore_index=True)
                    sub = sub[(sub["n_donor"] == n) & (sub["k"] == str(k)) & (sub["seed"] == seed)]
                    f1p = f1_score(sub["y_true"], sub["pred"], average="macro", labels=classes, zero_division=0)
                    # BA on pooled: use aligned helper with encoded
                    yv = np.array([c2i[x] for x in sub["y_true"]]); pv = np.array([c2i[x] for x in sub["pred"]])
                    bap = aligned_balanced_accuracy(yv, pv, K)
                    pooled_rows.append({"method": "gf_ft", "n_donor": n, "k": str(k), "seed": seed,
                                        "f1_macro": round(float(f1p), 5), "ba": round(float(bap), 5)})
                    pd.DataFrame(pooled_rows).to_csv(out / "metrics_pooled.csv", index=False)
                    print("[pooled n={} k={} seed={}] F1={:.4f} BA={:.4f}".format(n, k, seed, f1p, bap), flush=True)
    if oof_frames:
        pd.concat(oof_frames, ignore_index=True).to_csv(out / "oof_ft_corners.csv", index=False)
    print("[done] runs={} -> {}".format(run_count, out), flush=True)


if __name__ == "__main__":
    main()
