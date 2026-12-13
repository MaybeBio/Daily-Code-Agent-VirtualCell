"""P1-2b: leak-free 5-fold Geneformer V2-FT on GSE195452 (141 donors).

Per fold: 10% of training donors are held out for early stopping (stratified by
disease), the remaining ~90% train. Dynamic per-batch padding, max_len=1024, bf16.
"""
import argparse, copy, json, os, time, sys
import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from common_gf import (set_seed, load_token_dict, GFEncoder, class_weights,
                       macro_f1, peak_vram_mb, CLS, EOS)


def tokenize_variable(counts_csr, ensembl_ids, token_dict, max_len, log_every=5000):
    ens = [str(e) for e in ensembl_ids]
    tok = np.array([token_dict.get(e, -1) for e in ens], dtype=np.int64)
    keep = max_len - 2
    X = counts_csr.tocsr()
    seqs = []
    for i in range(X.shape[0]):
        s, e = X.indptr[i], X.indptr[i + 1]
        idx = X.indices[s:e]; val = X.data[s:e]
        if len(idx) == 0:
            seq = np.array([CLS, EOS], dtype=np.int64)
        else:
            order = np.argsort(-val)[:keep]
            t = tok[idx[order]]
            t = t[t >= 0]
            seq = np.concatenate([[CLS], t[:keep], [EOS]]).astype(np.int64)
        seqs.append(seq)
        if log_every and (i + 1) % log_every == 0:
            print(f"  tokenized {i + 1}/{X.shape[0]}", flush=True)
    return seqs


def make_batch(seqs, idx, device):
    maxlen = max(len(seqs[i]) for i in idx)
    ids = np.zeros((len(idx), maxlen), dtype=np.int64)
    mask = np.zeros((len(idx), maxlen), dtype=np.int64)
    for j, i in enumerate(idx):
        L = len(seqs[i]); ids[j, :L] = seqs[i]; mask[j, :L] = 1
    return torch.from_numpy(ids).to(device), torch.from_numpy(mask).to(device)


def run(model, seqs, y, idx, device, batch=8, train=False, opt=None, crit=None):
    model.train(train)
    preds, losses = [], []
    order = np.array(idx)
    if train:
        np.random.shuffle(order)
    for s in range(0, len(order), batch):
        b = order[s:s + batch]
        xb, mb = make_batch(seqs, b, device)
        yb = torch.from_numpy(y[b].astype(np.int64)).to(device)
        with torch.autocast("cuda", dtype=torch.bfloat16, enabled=(device == "cuda")):
            logits = model(xb, mb)
        if train:
            loss = crit(logits.float(), yb)
            opt.zero_grad(set_to_none=True); loss.backward()
            torch.nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 1.0)
            opt.step(); losses.append(float(loss.detach()))
        preds.append(torch.argmax(logits.float(), 1).detach().cpu().numpy())
    return (np.concatenate(preds) if preds else np.array([], dtype=np.int64),
            float(np.mean(losses)) if losses else 0.0)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/gse195452_fib_raw.h5ad")
    ap.add_argument("--model_dir", required=True)
    ap.add_argument("--token_dict", default="data/token_dictionary_gc104M.pkl")
    ap.add_argument("--out", default="outputs")
    ap.add_argument("--max_len", type=int, default=1024)
    ap.add_argument("--batch", type=int, default=8)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--max_epochs", type=int, default=12)
    ap.add_argument("--patience", type=int, default=3)
    ap.add_argument("--val_frac", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    set_seed(args.seed)
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"[exp2b] device={device} max_len={args.max_len}", flush=True)

    a = sc.read_h5ad(args.data)
    label_key = "cell_type" if "cell_type" in a.obs else "annotation"
    fold_key = "fold_5_name" if "fold_5_name" in a.obs else "fold_5"
    labels = a.obs[label_key].astype(str).values
    folds = a.obs[fold_key].astype(str).values
    donor = a.obs["donor_id"].astype(str).values if "donor_id" in a.obs else np.arange(a.n_obs).astype(str)
    disease = a.obs["disease"].astype(str).values if "disease" in a.obs else np.array(["NA"] * a.n_obs)
    classes = sorted(set(labels)); c2i = {c: i for i, c in enumerate(classes)}
    y = np.array([c2i[v] for v in labels], dtype=np.int64)
    print(f"[exp2b] cells={a.n_obs} donors={len(set(donor))} folds={len(set(folds))} classes={len(classes)}", flush=True)

    token_dict = load_token_dict(args.token_dict)
    t0 = time.time()
    seqs = tokenize_variable(a.X, a.var["ensembl_id"].values, token_dict, args.max_len)
    print(f"[exp2b] tokenized in {time.time() - t0:.1f}s median_len={np.median([len(s) for s in seqs]):.0f}", flush=True)

    rows, folds_info = [], []
    rng = np.random.default_rng(args.seed)
    for f in sorted(set(folds)):
        te = np.where(folds == f)[0]
        tr_all = np.where(folds != f)[0]
        train_donors = np.array(sorted(set(donor[tr_all])))
        # stratified 10% donor holdout by disease
        val_don = []
        for dis in sorted(set(disease[tr_all])):
            ds = [d for d in train_donors if disease[donor == d][0] == dis]
            if len(ds) == 0:
                continue
            k = max(1, int(round(len(ds) * args.val_frac)))
            val_don += list(rng.choice(ds, size=min(k, len(ds) - 1), replace=False))
        val_don = np.array(sorted(set(val_don)))
        tr = tr_all[~np.isin(donor[tr_all], val_don)]
        va = tr_all[np.isin(donor[tr_all], val_don)]

        torch.cuda.reset_peak_memory_stats() if device == "cuda" else None
        t_fold = time.time()
        model = GFEncoder(args.model_dir, len(classes), n_train_layers=4).to(device)
        crit = nn.CrossEntropyLoss(weight=class_weights(y[tr], len(classes)).to(device))
        opt = torch.optim.AdamW([p for p in model.parameters() if p.requires_grad], lr=args.lr, weight_decay=0.01)
        best_f1, best_ep, best_state, bad = -1.0, 0, None, 0
        for ep in range(args.max_epochs):
            _, loss = run(model, seqs, y, tr, device, args.batch, True, opt, crit)
            pred_va, _ = run(model, seqs, y, va, device, args.batch, False)
            f1_va = macro_f1(y[va], pred_va)
            print(f"  [{f}] ep {ep + 1}/{args.max_epochs} loss={loss:.4f} valF1={f1_va:.4f}", flush=True)
            if f1_va > best_f1:
                best_f1, best_ep, bad = f1_va, ep + 1, 0
                best_state = copy.deepcopy({k: v.detach().cpu() for k, v in model.state_dict().items()})
            else:
                bad += 1
                if bad >= args.patience:
                    print(f"  [{f}] early stop at ep {ep + 1}", flush=True)
                    break
        model.load_state_dict(best_state)
        pred, _ = run(model, seqs, y, te, device, args.batch, False)
        f1 = macro_f1(y[te], pred)
        dt = time.time() - t_fold
        vram = peak_vram_mb()
        print(f"[exp2b] fold {f}: n_train={len(tr)} n_val={len(va)} donors_train={len(set(donor[tr]))} n_test={len(te)} best_ep={best_ep} macroF1={f1:.4f} time={dt:.1f}s vram={vram}MB", flush=True)
        for j, cell in enumerate(te):
            rows.append({"cell": int(cell), "fold": f, "y_true": classes[y[cell]], "y_pred": classes[pred[j]]})
        folds_info.append({"fold": f, "n_train": int(len(tr)), "n_val": int(len(va)), "n_test": int(len(te)),
                           "train_donors": int(len(set(donor[tr]))), "best_epoch": int(best_ep),
                           "val_macro_f1": round(float(best_f1), 4), "macro_f1": round(f1, 4),
                           "time_s": round(dt, 1), "peak_vram_mb": vram})
        del model, best_state
        torch.cuda.empty_cache() if device == "cuda" else None

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "oof_gse195452_gf_ft.csv"), index=False)
    pooled = macro_f1(df["y_true"].map(c2i).values, df["y_pred"].map(c2i).values)
    json.dump({"experiment": "gf_v2_ft_gse195452", "n_cells": int(len(df)), "n_classes": len(classes),
               "pooled_oof_macro_f1": round(pooled, 4), "folds": folds_info,
               "max_len": args.max_len, "batch": args.batch, "lr": args.lr, "seed": args.seed,
               "val_frac": args.val_frac}, open(os.path.join(args.out, "summary_exp2b_gf_ft.json"), "w"), indent=1)
    print(f"[exp2b] POOLED OOF macroF1={pooled:.4f}", flush=True)


if __name__ == "__main__":
    main()
