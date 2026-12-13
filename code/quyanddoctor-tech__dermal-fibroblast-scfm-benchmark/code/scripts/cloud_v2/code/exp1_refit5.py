"""P1-1: GSE163973 5-donor full refit of Geneformer V2-FT.

Uses the best epochs selected in round 1, but trains on ALL five training donors
(no held-out validation donor), then evaluates the held-out donor.
"""
import argparse, json, os, time, sys
import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_gf import (set_seed, load_token_dict, tokenize_matrix, GFEncoder,
                       class_weights, macro_f1, run_epoch, peak_vram_mb)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/fib8.h5ad")
    ap.add_argument("--model_dir", required=True)
    ap.add_argument("--token_dict", default="data/token_dictionary_gc104M.pkl")
    ap.add_argument("--best_epochs", default="data/best_epochs.json")
    ap.add_argument("--out", default="outputs")
    ap.add_argument("--max_len", type=int, default=2048)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    set_seed(args.seed)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"[exp1] device={device} max_len={args.max_len}", flush=True)

    a = sc.read_h5ad(args.data)
    a.obs["cluster"] = a.obs["cluster"].astype(str)
    labels = a.obs["cluster"].values
    folds = a.obs["src"].astype(str).values
    classes = sorted(set(labels))
    c2i = {c: i for i, c in enumerate(classes)}
    y = np.array([c2i[v] for v in labels], dtype=np.int64)
    print(f"[exp1] cells={a.n_obs} classes={len(classes)}", flush=True)

    token_dict = load_token_dict(args.token_dict)
    t0 = time.time()
    ids, mask = tokenize_matrix(a.X, a.var["ensembl_id"].values, token_dict, args.max_len)
    print(f"[exp1] tokenized in {time.time() - t0:.1f}s", flush=True)

    best_epochs = json.load(open(args.best_epochs))
    rows, folds_info = [], []
    for f in sorted(set(folds)):
        tr = np.where(folds != f)[0]
        te = np.where(folds == f)[0]
        n_ep = int(best_epochs[f])
        model = GFEncoder(args.model_dir, len(classes), n_train_layers=4).to(device)
        crit = nn.CrossEntropyLoss(weight=class_weights(y[tr], len(classes)).to(device))
        opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad],
                                lr=args.lr, weight_decay=0.01)
        t_fold = time.time()
        torch.cuda.reset_peak_memory_stats() if device == "cuda" else None
        for ep in range(n_ep):
            pred, loss = run_epoch(model, ids, mask, y, tr, opt, crit, args.batch, device, True)
            if (ep + 1) % 3 == 0 or ep == n_ep - 1:
                print(f"  [{f}] epoch {ep + 1}/{n_ep} loss={loss:.4f}", flush=True)
        pred, _ = run_epoch(model, ids, mask, y, te, None, crit, args.batch, device, False)
        f1 = macro_f1(y[te], pred)
        dt = time.time() - t_fold
        vram = peak_vram_mb()
        print(f"[exp1] fold {f}: n_train={len(tr)} n_test={len(te)} epochs={n_ep} macroF1={f1:.4f} time={dt:.1f}s vram={vram}MB", flush=True)
        for j, cell in enumerate(te):
            rows.append({"cell": int(cell), "fold": f, "y_true": classes[y[cell]], "y_pred": classes[pred[j]]})
        folds_info.append({"fold": f, "n_train": int(len(tr)), "n_test": int(len(te)),
                           "epochs": n_ep, "macro_f1": round(f1, 4), "time_s": round(dt, 1), "peak_vram_mb": vram})
        del model
        torch.cuda.empty_cache() if device == "cuda" else None

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "oof_gf_v2_ft_refit5.csv"), index=False)
    pooled = macro_f1(df["y_true"].map(c2i).values, df["y_pred"].map(c2i).values)
    summary = {"experiment": "refit5_gf_v2_ft", "n_cells": int(len(df)), "n_classes": len(classes),
               "pooled_oof_macro_f1": round(pooled, 4), "folds": folds_info,
               "seed": args.seed, "max_len": args.max_len, "batch": args.batch, "lr": args.lr}
    json.dump(summary, open(os.path.join(args.out, "summary_exp1_refit5.json"), "w"), indent=1)
    print(f"[exp1] POOLED OOF macroF1={pooled:.4f} -> {args.out}/oof_gf_v2_ft_refit5.csv", flush=True)


if __name__ == "__main__":
    main()
