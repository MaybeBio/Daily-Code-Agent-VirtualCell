"""M2: external 5-fold scGPT_human fine-tuning on GSE195452 (141 donors, 10 subtypes).

Reuses the validated pure-PyTorch SDPA scGPT backbone (153/153 tensors, no scgpt/torchtext/flash-attn).
Protocol: per fold, 10% of training donors (stratified by disease) held out for early stopping,
top-4 Transformer layers + 3-layer head, bf16, max_seq_len=1024, inverse-frequency class weights.
"""
import argparse, json, os, sys, time
import numpy as np
import pandas as pd
import scanpy as sc
import torch
import torch.nn as nn
from sklearn.metrics import f1_score, recall_score
from torch.utils.data import DataLoader

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scgpt_sdpa import (ScGPTClassifier, ScGPTDataset, make_collate_fn,
                        prepare_scgpt_sequences, configure_trainable_params)


def set_seed(seed=42):
    import random
    random.seed(seed); np.random.seed(seed)
    torch.manual_seed(seed); torch.cuda.manual_seed_all(seed)


def sample_val_donors(train_donors, disease_of, frac, rng):
    by = {}
    for d in train_donors:
        by.setdefault(disease_of[d], []).append(d)
    val = []
    for dis, ds in sorted(by.items()):
        k = max(1, int(round(len(ds) * frac)))
        k = min(k, max(1, len(ds) - 1))
        val += list(rng.choice(np.array(ds), size=k, replace=False))
    return sorted(set(val))


@torch.no_grad()
def evaluate(model, loader, device, use_bf16=True):
    model.eval()
    ys, ps = [], []
    for gids, vals, mask, labels in loader:
        gids = gids.to(device); vals = vals.to(device); mask = mask.to(device)
        with torch.amp.autocast("cuda", enabled=(device.type == "cuda" and use_bf16), dtype=torch.bfloat16):
            logits = model(gids, vals, mask)
        ps.append(logits.float().argmax(1).cpu().numpy()); ys.append(labels.numpy())
    return np.concatenate(ys), np.concatenate(ps)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", default="data/gse195452_fib_raw.h5ad")
    ap.add_argument("--splits", default="data/splits_gse195452_5fold.json")
    ap.add_argument("--model_dir", default="scgpt_weights")
    ap.add_argument("--out", default="outputs")
    ap.add_argument("--max_len", type=int, default=1024)
    ap.add_argument("--batch", type=int, default=32)
    ap.add_argument("--eval_batch", type=int, default=64)
    ap.add_argument("--epochs", type=int, default=15)
    ap.add_argument("--patience", type=int, default=3)
    ap.add_argument("--lr", type=float, default=1e-4)
    ap.add_argument("--head_lr", type=float, default=5e-4)
    ap.add_argument("--val_frac", type=float, default=0.10)
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    os.makedirs(args.out, exist_ok=True)
    set_seed(args.seed)
    device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

    a = sc.read_h5ad(args.data)
    lab_key = "cell_type" if "cell_type" in a.obs else "annotation"
    fold_key = "fold_5_name" if "fold_5_name" in a.obs else "fold_5"
    ystr = a.obs[lab_key].astype(str).values
    folds = a.obs[fold_key].astype(str).values
    donor = a.obs["donor_id"].astype(str).values
    disease = a.obs["disease"].astype(str).values if "disease" in a.obs else np.array(["NA"] * a.n_obs)
    classes = sorted(set(ystr)); c2i = {c: i for i, c in enumerate(classes)}
    y = np.array([c2i[v] for v in ystr], dtype=np.int64)
    print(f"[M2] cells={a.n_obs} donors={len(set(donor))} classes={len(classes)}", flush=True)

    vocab = json.load(open(os.path.join(args.model_dir, "vocab.json"), encoding="utf-8"))
    seqs, prep = prepare_scgpt_sequences(a, os.path.join(args.model_dir, "vocab.json"),
                                         os.path.join(args.model_dir, "gene_info.csv"),
                                         n_bins=51, max_seq_len=args.max_len)
    print("[M2] prep:", prep, flush=True)

    ag = json.load(open(os.path.join(args.model_dir, "args.json")))
    d_model = int(ag.get("embsize", 512)); nhead = int(ag.get("nheads", 8))
    d_hid = int(ag.get("d_hid", 512)); nlayers = int(ag.get("nlayers", 12))

    rng = np.random.default_rng(args.seed)
    rows, fold_info = [], []
    for f in sorted(set(folds)):

        model = ScGPTClassifier(ntokens=len(vocab), d_model=d_model, nhead=nhead, d_hid=d_hid,
                                nlayers=nlayers, num_classes=len(classes), pad_id=int(vocab["<pad>"]),
                                dropout=0.2, n_layers_cls=3)
        stats = model.load_pretrained_backbone(os.path.join(args.model_dir, "best_model.pt"))
        print("[M2] backbone load:", stats, flush=True)
        model, n_train, n_total = configure_trainable_params(model, "top_layers", 4, 16, 32, 0.1)
        print(f"[M2] trainable {n_train}/{n_total} = {n_train/n_total:.2%}", flush=True)
        model = model.to(device)
        te = np.where(folds == f)[0]
        tr_pool = np.where(folds != f)[0]
        train_donors = sorted(set(donor[tr_pool]))
        val_donors = sample_val_donors(train_donors, dict(zip(donor, disease)), args.val_frac, rng)
        tr = tr_pool[~np.isin(donor[tr_pool], val_donors)]
        va = tr_pool[np.isin(donor[tr_pool], val_donors)]
        print(f"[M2] fold {f}: train={len(tr)} ({len(set(donor[tr]))} donors) val={len(va)} test={len(te)}", flush=True)

        cw = None
        if True:
            cnt = np.bincount(y[tr], minlength=len(classes)).astype(np.float64)
            cnt[cnt == 0] = 1.0
            cw = torch.tensor(cnt.sum() / (cnt * len(classes)), dtype=torch.float32).to(device)
        crit = nn.CrossEntropyLoss(weight=cw)
        opt = torch.optim.AdamW([
            {"params": [p for n_, p in model.named_parameters() if p.requires_grad and "cls_decoder" not in n_], "lr": args.lr},
            {"params": [p for n_, p in model.named_parameters() if p.requires_grad and "cls_decoder" in n_], "lr": args.head_lr},
        ], weight_decay=0.01)
        scheduler = torch.optim.lr_scheduler.CosineAnnealingLR(opt, T_max=max(1, args.epochs))

        tr_loader = DataLoader(ScGPTDataset(seqs, tr, y), batch_size=args.batch, shuffle=True,
                               collate_fn=make_collate_fn(int(vocab["<pad>"])), num_workers=0)
        va_loader = DataLoader(ScGPTDataset(seqs, va, y), batch_size=args.eval_batch, shuffle=False,
                               collate_fn=make_collate_fn(int(vocab["<pad>"])), num_workers=0)
        te_loader = DataLoader(ScGPTDataset(seqs, te, y), batch_size=args.eval_batch, shuffle=False,
                               collate_fn=make_collate_fn(int(vocab["<pad>"])), num_workers=0)

        best_f1, best_ep, best_state, bad = -1.0, 0, None, 0
        t0 = time.time()
        if device.type == "cuda":
            torch.cuda.reset_peak_memory_stats()
        for ep in range(args.epochs):
            model.train()
            tot, n = 0.0, 0
            for gids, vals, mask, labels in tr_loader:
                gids = gids.to(device); vals = vals.to(device); mask = mask.to(device); labels = labels.to(device)
                with torch.amp.autocast("cuda", enabled=(device.type == "cuda"), dtype=torch.bfloat16):
                    logits = model(gids, vals, mask)
                loss = crit(logits.float(), labels)
                opt.zero_grad(set_to_none=True); loss.backward()
                torch.nn.utils.clip_grad_norm_([p for p in model.parameters() if p.requires_grad], 1.0)
                opt.step(); tot += float(loss); n += 1
            scheduler.step()
            yv, pv = evaluate(model, va_loader, device)
            f1v = f1_score(yv, pv, average="macro", labels=sorted(set(yv)))
            print(f"  ep {ep+1}/{args.epochs} loss={tot/max(n,1):.4f} valF1={f1v:.4f}", flush=True)
            if f1v > best_f1:
                best_f1, best_ep, bad = f1v, ep + 1, 0
                best_state = {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}
            else:
                bad += 1
                if bad >= args.patience:
                    print(f"  early stop at ep {ep+1}", flush=True); break
        model.load_state_dict(best_state)
        yt, pt = evaluate(model, te_loader, device)
        f1 = f1_score(yt, pt, average="macro", labels=sorted(set(yt)))
        ba = recall_score(yt, pt, average="macro", labels=sorted(set(yt)))
        dt = time.time() - t0
        vram = round(torch.cuda.max_memory_allocated() / 1024**2, 1) if device.type == "cuda" else 0.0
        print(f"[M2] fold {f}: test F1={f1:.4f} BA={ba:.4f} best_ep={best_ep} time={dt:.1f}s vram={vram}MB", flush=True)
        for j, cell in enumerate(te):
            rows.append({"cell": int(cell), "fold": f, "y_true": classes[y[cell]], "y_pred": classes[pt[j]]})
        fold_info.append({"fold": f, "n_train": int(len(tr)), "n_val": int(len(va)), "n_test": int(len(te)),
                          "train_donors": int(len(set(donor[tr]))), "best_epoch": int(best_ep),
                          "val_macro_f1": round(float(best_f1), 4), "macro_f1": round(float(f1), 4),
                          "ba": round(float(ba), 4), "time_s": round(dt, 1), "peak_vram_mb": vram})
        del best_state
        if device.type == "cuda":
            torch.cuda.empty_cache()

    df = pd.DataFrame(rows)
    df.to_csv(os.path.join(args.out, "oof_gse195452_scgpt_ft.csv"), index=False)
    pooled = f1_score(df.y_true, df.y_pred, average="macro", labels=classes)
    pooled_ba = recall_score(df.y_true, df.y_pred, average="macro", labels=classes)
    json.dump({"experiment": "scgpt_human_ft_gse195452", "n_cells": int(len(df)), "n_classes": len(classes),
               "pooled_oof_macro_f1": round(float(pooled), 4), "pooled_oof_ba": round(float(pooled_ba), 4),
               "folds": fold_info, "prep": prep, "backbone_load": stats,
               "max_len": args.max_len, "batch": args.batch, "epochs": args.epochs,
               "patience": args.patience, "seed": args.seed, "val_frac": args.val_frac},
              open(os.path.join(args.out, "summary_scgpt_ext_ft.json"), "w"), indent=1)
    print(f"[M2] POOLED F1={pooled:.4f} BA={pooled_ba:.4f}", flush=True)


if __name__ == "__main__":
    main()
