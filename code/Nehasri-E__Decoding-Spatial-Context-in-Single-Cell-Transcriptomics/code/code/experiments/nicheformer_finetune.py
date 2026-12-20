"""Fine-tune Nicheformer to predict each cell's neighbourhood mix (the paper's 'niche_regression' task).

What it does, in order:
  1. Labels: for every cell, the cell-type mix of its k nearest cells on the tissue (same slice,
     itself excluded). Same cells (types with >= 50 cells) and same labels as reader_probe.py.
  2. Split: the SAME train / val cells as reader_probe.py (read from its split.json): train and val
     come from one slice; the other two slices are the test set and are never trained on.
  3. Tokenize every cell exactly as nicheformer_embed.py did (orthologs -> /10,000 -> / MERFISH mean
     -> rank -> tokens, plus the 3 label words mouse / MERFISH / spatial).
  4. Model = pretrained Nicheformer + one linear layer (512 -> number of cell types) + softmax,
     on the average of the gene words of the last layer (as in the authors' NicheformerFineTune).
     Loss = mean squared error between predicted and real mix (the authors' choice).
     --mode full   : the whole model learns (backbone small lr, head larger lr)
     --mode frozen : only the linear layer learns (the authors' notebook default = linear probe)
  5. Keep the epoch with the best validation JS; predict every cell; score JS on the test slices;
     save the fine-tuned 512-number embeddings for the KNN rerun (core_benchmark.py).

Speed trick (same answer, much faster): the authors pad every cell to 1,500 words; padding is
masked out of attention, so we cut each batch to its longest real sentence (median ~90 words)
and average only real gene words.

Usage (Colab GPU):
  python nicheformer_finetune.py --h5ad data/merfish_Zhuang-ABCA-4.h5ad --ckpt nicheformer.ckpt \
     --repo nicheformer --orthologs data/orthologs_mouse_human.csv --split split.json --out finetune_full
  --test-random-model : tiny random model on a few hundred cells (CPU pipeline check only).
"""
import argparse, json, math, sys, time
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch
import torch.nn as nn

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn
from spatialbench.metrics import js_divergence

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", required=True)
ap.add_argument("--ckpt")
ap.add_argument("--repo", default="nicheformer")
ap.add_argument("--orthologs", required=True)
ap.add_argument("--split", required=True, help="split.json written by reader_probe.py")
ap.add_argument("--out", default="finetune_out")
ap.add_argument("--mode", choices=["full", "frozen"], default="full")
ap.add_argument("--k", type=int, default=30)
ap.add_argument("--epochs", type=int, default=4)
ap.add_argument("--batch-size", type=int, default=32)
ap.add_argument("--lr-backbone", type=float, default=1e-5)
ap.add_argument("--lr-head", type=float, default=1e-3)
ap.add_argument("--warmup-frac", type=float, default=0.05)
ap.add_argument("--max-seq-len", type=int, default=1500)
ap.add_argument("--modality", type=int, default=4)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--test-random-model", action="store_true")
args = ap.parse_args()
torch.manual_seed(args.seed); np.random.seed(args.seed)
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
REPO = Path(args.repo)
SPECIES_MOUSE, ASSAY_MERFISH = 6, 7
dev = "cuda" if torch.cuda.is_available() else "cpu"
t0 = time.time()
log = lambda *m: print(f"[{time.time()-t0:6.0f}s]", *m, flush=True)

# ---------- 1. cells and labels (identical to reader_probe.py) ----------
a = ad.read_h5ad(args.h5ad)
vc = a.obs["class"].value_counts(); a = a[a.obs["class"].isin(vc[vc >= 50].index)].copy()
split = json.load(open(args.split))
cats = np.array(split["classes"]); C = len(cats)
lab = pd.Categorical(a.obs["class"].astype(str), categories=cats).codes
assert (lab >= 0).all()
sec = a.obs["section"].astype(str).to_numpy()
nbr = spatial_knn(np.asarray(a.obsm["spatial"]), np.arange(a.n_obs), args.k, sec)
Y = np.eye(C, dtype=np.float32)[lab][nbr].mean(1)
pos = pd.Series(np.arange(a.n_obs), index=a.obs_names.astype(str))
tr = pos[split["train"]].to_numpy(); va = pos[split["val"]].to_numpy()
te = np.flatnonzero(sec != split["train_section"])
if args.test_random_model:            # small pipeline check
    rng = np.random.default_rng(0)
    tr, va, te = tr[:256], va[:64], rng.choice(te, 256, replace=False)
    keep_cells = np.concatenate([tr, va, te])
else:
    keep_cells = np.arange(a.n_obs)
log(f"{a.n_obs} cells, {C} classes; train {len(tr)}, val {len(va)}, test {len(te)}")

# ---------- 2. tokenize (identical to nicheformer_embed.py) ----------
ens = a.var["gene_identifier"].astype(str).to_numpy()
orth = pd.read_csv(args.orthologs).dropna(subset=["human_id"])
if "type" in orth:
    orth = orth[orth["type"] == "ortholog_one2one"]
m2h = orth.drop_duplicates("mouse_id").set_index("mouse_id")["human_id"]
new_ids = np.array([m2h.get(g, g) for g in ens])
vocab = pd.Index(ad.read_h5ad(REPO / "data/model_means/model.h5ad").var_names)
keep = ~pd.Series(new_ids).duplicated().to_numpy() & np.isin(new_ids, vocab)
log(f"genes in vocabulary: {keep.sum()} of {len(ens)}")
Xs = sp.csr_matrix(a.X)[keep_cells][:, np.flatnonzero(keep)].tocoo()
col = vocab.get_indexer(new_ids[keep])[Xs.col]
Xv = sp.csr_matrix((Xs.data, (Xs.row, col)), shape=(len(keep_cells), len(vocab)), dtype=np.float32)
tm = np.nan_to_num(np.load(REPO / "data/model_means/merfish_mean_script.npy"))
tm = np.where((tm % 1) >= 0.5, np.ceil(tm), np.floor(tm))
tm = np.where(tm == 0, 1, tm).astype(np.float64)
obs = pd.DataFrame({"modality": args.modality, "specie": SPECIES_MOUSE, "assay": ASSAY_MERFISH,
                    "nicheformer_split": "train"}, index=a.obs_names[keep_cells].astype(str))
from nicheformer.data import NicheformerDataset
from nicheformer.models import Nicheformer
ds = NicheformerDataset(ad.AnnData(Xv, obs=obs, var=pd.DataFrame(index=vocab)), tm, split="train",
                        max_seq_len=args.max_seq_len, aux_tokens=30, chunk_size=2000,
                        metadata_fields={"obs": ["modality", "specie", "assay"]})
ctx = np.tile(np.array([SPECIES_MOUSE, ASSAY_MERFISH, args.modality], np.int32), (len(keep_cells), 1))
TOK = np.concatenate([ctx, ds.tokens.astype(np.int32)], 1)[:, :args.max_seq_len]   # [mouse, MERFISH, spatial, genes...]
TOK[TOK == 0] = 1                                   # 0 -> padding id 1, as complete_masking does
LEN = (TOK != 1).sum(1)                             # real words per cell (3 label words + genes)
row = pd.Series(np.arange(len(keep_cells)), index=keep_cells)   # cell index -> token row
log(f"tokens per cell: median {np.median(LEN-3):.0f}, max {LEN.max()-3}")
del Xv, Xs, ds

# ---------- 3. model + head ----------
if args.test_random_model:
    backbone = Nicheformer(dim_model=64, nheads=4, dim_feedforward=128, nlayers=2, dropout=0.0,
                           batch_first=True, masking_p=0.15, n_tokens=len(vocab) + 30,
                           context_length=args.max_seq_len, lr=1e-4, warmup=1, batch_size=8,
                           max_epochs=1, specie=True, assay=True, modality=True)
else:
    try:
        backbone = Nicheformer.load_from_checkpoint(args.ckpt, strict=False, map_location="cpu")
    except Exception:
        backbone = Nicheformer.load_from_checkpoint(args.ckpt, strict=False, map_location="cpu",
                                                    weights_only=False)
D = backbone.hparams.dim_model


class NicheModel(nn.Module):
    def __init__(self, bb):
        super().__init__()
        self.bb, self.head = bb, nn.Linear(D, C)

    def embed(self, x):
        """x: (B, L) token ids, padding = 1. Returns the mean of real gene words, last layer."""
        pad = x == 1
        h = self.bb.embeddings(x)
        if self.bb.hparams.learnable_pe:
            h = self.bb.dropout(h + self.bb.positional_embedding(torch.arange(x.shape[1], device=x.device)))
        else:
            h = self.bb.positional_embedding(h)
        for layer in self.bb.encoder.layers:
            h = layer(h, src_key_padding_mask=pad, is_causal=False)
        h, real = h[:, 3:], (~pad[:, 3:]).unsqueeze(-1).float()
        return (h * real).sum(1) / real.sum(1).clamp(min=1)

    def forward(self, x):
        return torch.softmax(self.head(self.embed(x)).float(), -1)


model = NicheModel(backbone).to(dev)
if args.mode == "frozen":
    for p in model.bb.parameters():
        p.requires_grad = False
groups = [{"params": model.head.parameters(), "lr": args.lr_head}]
if args.mode == "full":
    groups.append({"params": model.bb.parameters(), "lr": args.lr_backbone})
opt = torch.optim.AdamW(groups, weight_decay=1e-3)       # authors' fine-tune weight decay
steps = args.epochs * math.ceil(len(tr) / args.batch_size); warm = max(1, int(args.warmup_frac * steps))
sched = torch.optim.lr_scheduler.LambdaLR(
    opt, lambda s: min(1, (s + 1) / warm) * 0.5 * (1 + math.cos(math.pi * min(1, s / steps))))
use_amp = dev == "cuda"
scaler = torch.amp.GradScaler("cuda", enabled=use_amp)


def batch_tokens(idx):
    r = row[idx].to_numpy(); L = int(LEN[r].max())
    return torch.from_numpy(TOK[r, :L]).long().to(dev)


@torch.no_grad()
def run(idx, want_emb=False, bs=256):
    """Predicted mixes (and embeddings) for cells idx, in idx order. Batches by length for speed."""
    model.eval()
    order = np.argsort(LEN[row[idx].to_numpy()]); P = np.zeros((len(idx), C), np.float32)
    E = np.zeros((len(idx), D), np.float32) if want_emb else None
    for s in range(0, len(idx), bs):
        o = order[s:s + bs]; x = batch_tokens(idx[o])
        with torch.autocast(device_type=dev, dtype=torch.float16, enabled=use_amp):
            z = model.embed(x)
        P[o] = torch.softmax(model.head(z.float()), -1).cpu().numpy()
        if want_emb:
            E[o] = z.float().cpu().numpy()
    return P, E


# ---------- 4. train ----------
P0, _ = run(va)
best = {"epoch": 0, "val_js": float(js_divergence(Y[va], P0).mean()), "state": None}
log(f"before training: val JS {best['val_js']:.4f} (head is random)")
history = []
for ep in range(1, args.epochs + 1):
    model.train()
    if args.mode == "frozen":
        model.bb.eval()
    perm = np.random.permutation(tr); losses = []
    for s in range(0, len(perm), args.batch_size):
        b = perm[s:s + args.batch_size]
        x, y = batch_tokens(b), torch.from_numpy(Y[b]).to(dev)
        with torch.autocast(device_type=dev, dtype=torch.float16, enabled=use_amp):
            z = model.embed(x)
        loss = nn.functional.mse_loss(torch.softmax(model.head(z.float()), -1), y)
        opt.zero_grad(set_to_none=True)
        scaler.scale(loss).backward(); scaler.unscale_(opt)
        nn.utils.clip_grad_norm_(model.parameters(), 1.0)
        scaler.step(opt); scaler.update(); sched.step()
        losses.append(loss.item())
        if (s // args.batch_size) % 200 == 0:
            log(f"epoch {ep} step {s // args.batch_size}: loss {np.mean(losses[-200:]):.5f}")
    Pv, _ = run(va); vjs = float(js_divergence(Y[va], Pv).mean())
    history.append({"epoch": ep, "train_mse": float(np.mean(losses)), "val_js": vjs})
    log(f"epoch {ep}: train MSE {np.mean(losses):.5f}, val JS {vjs:.4f}")
    if vjs < best["val_js"]:
        best = {"epoch": ep, "val_js": vjs,
                "state": {k: v.detach().cpu().clone() for k, v in model.state_dict().items()}}
if best["state"] is not None:
    model.load_state_dict(best["state"])
log(f"best epoch {best['epoch']} (val JS {best['val_js']:.4f})")

# ---------- 5. predict, score, save ----------
P, E = run(keep_cells, want_emb=True)
Pall = np.full((a.n_obs, C), np.nan, np.float32); Pall[keep_cells] = P
rows = []
for name, idx in [(s, te[sec[te] == s]) for s in sorted(set(sec[te]))] + [("all test", te)]:
    js = js_divergence(Y[idx], Pall[idx])
    rows.append({"method": f"Nicheformer fine-tuned ({args.mode})", "test": name, "n_cells": len(idx),
                 "js_mean": float(js.mean()), "mse": float(((Y[idx] - Pall[idx]) ** 2).mean())})
summ = pd.DataFrame(rows); print(summ.to_string(index=False))
tag = ("TEST-" if args.test_random_model else "") + f"{args.mode}"
summ.to_csv(OUT / f"summary_finetune_{tag}_k{args.k}.csv", index=False)
np.save(OUT / f"pred_finetune_{tag}.npy", Pall)
name = f"Nicheformer-FT-{tag}"
np.save(OUT / f"{name}_Zhuang-ABCA-4.npy", E)
np.save(OUT / f"{name}_Zhuang-ABCA-4_obs.npy", a.obs_names[keep_cells].to_numpy().astype(str))
json.dump({"args": vars(args), "history": history, "best_epoch": best["epoch"],
           "best_val_js": best["val_js"], "minutes": (time.time() - t0) / 60},
          open(OUT / f"log_finetune_{tag}.json", "w"), indent=1)
log(f"saved to {OUT}")
