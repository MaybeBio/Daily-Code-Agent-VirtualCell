"""Cell-type representation benchmark: does the 1M model produce useful CELL embeddings?
Compares, on a labeled cell-type eval set, via kNN classification (accuracy + macro-F1) and KMeans ARI:
  - our 1M model (mean-pooled final-layer cell embedding)
  - the SAME architecture UNTRAINED (random weights) — how much training added
  - PCA-50 on the binned expression profile — the non-neural linear floor
  - [optional] real scGPT cell embedding (--scgpt-emb path.npy aligned to the cache rows)

  python celltype_bench.py --cache celltype.pt --vocab vocab.json --ckpt scratch_bilinear_1M.pt
"""
import argparse, json
import numpy as np, torch
from sklearn.neighbors import KNeighborsClassifier
from sklearn.cluster import KMeans
from sklearn.decomposition import PCA
from sklearn.metrics import f1_score, adjusted_rand_score, accuracy_score
from sklearn.model_selection import train_test_split
import sys, os
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from scale_lib import ScratchSCGPT, N_BINS  # noqa: E402

SEED = 0


@torch.no_grad()
def embed_cells(model, data, dev, batch=64, layer=None):
    """mean-pool gene reps over non-pad positions -> (N, d). layer=None -> final; else after that block."""
    model.eval()
    gidA, valA, nA = data["gid"], data["val"], data["n"]
    out = []
    for b in range(0, gidA.shape[0], batch):
        gid = gidA[b:b + batch].long().to(dev); val = valA[b:b + batch].to(dev); nn_ = nA[b:b + batch].to(dev)
        L = gid.shape[1]; pad = torch.arange(L, device=dev)[None, :] >= nn_[:, None]
        vbin = val.clamp(0, N_BINS - 1).long()
        vbin = torch.where(pad, torch.full_like(vbin, N_BINS + 1), vbin)
        x = model.gene_emb(gid) + model.val_emb(vbin)
        for li, blk in enumerate(model.blocks):
            x = blk(x, pad)
            if layer is not None and li == layer:
                break
        m = (~pad).float().unsqueeze(-1)
        out.append(((x * m).sum(1) / m.sum(1).clamp(min=1)).float().cpu())
    return torch.cat(out).numpy()


def pca_baseline(data, top_k=2000, n_pc=50):
    """PCA on a cell x top-K-gene binned-value matrix (linear readout of the same tokenized input)."""
    gid = data["gid"].numpy(); val = data["val"].numpy(); n = data["n"].numpy()
    freq = {}
    for i in range(gid.shape[0]):
        for t in range(n[i]):
            g = int(gid[i, t]); freq[g] = freq.get(g, 0) + 1
    top = [g for g, _ in sorted(freq.items(), key=lambda kv: -kv[1])[:top_k]]
    col = {g: j for j, g in enumerate(top)}
    M = np.zeros((gid.shape[0], len(top)), np.float32)
    for i in range(gid.shape[0]):
        for t in range(n[i]):
            j = col.get(int(gid[i, t]))
            if j is not None:
                M[i, j] = val[i, t]
    return PCA(n_components=min(n_pc, M.shape[1]), random_state=SEED).fit_transform(M)


def evaluate(name, E, y, out):
    Xtr, Xte, ytr, yte = train_test_split(E, y, test_size=0.3, random_state=SEED, stratify=y)
    knn = KNeighborsClassifier(n_neighbors=15).fit(Xtr, ytr)
    pred = knn.predict(Xte)
    acc = accuracy_score(yte, pred); f1 = f1_score(yte, pred, average="macro")
    km = KMeans(n_clusters=len(np.unique(y)), random_state=SEED, n_init=10).fit_predict(E)
    ari = adjusted_rand_score(y, km)
    out[name] = dict(knn_acc=float(acc), knn_macro_f1=float(f1), kmeans_ari=float(ari), dim=int(E.shape[1]))
    print(f"[bench] {name:22s} kNN acc={acc:.3f}  macroF1={f1:.3f}  ARI={ari:.3f}  (dim {E.shape[1]})", flush=True)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cache", required=True); ap.add_argument("--vocab", required=True)
    ap.add_argument("--ckpt", required=True); ap.add_argument("--out", default="celltype_bench.json")
    args = ap.parse_args()
    dev = "cuda" if torch.cuda.is_available() else "cpu"
    vocab = json.load(open(args.vocab)); V = len(vocab)
    data = torch.load(args.cache)
    y = data["y"].numpy(); names = data["label_names"]
    print(f"[bench] {len(y)} cells, {len(names)} cell types, dev={dev}", flush=True)

    ck = torch.load(args.ckpt, map_location="cpu"); c = ck["config"]
    trained = ScratchSCGPT(V, c.get("kind", "bilinear"), c["d"], c["layers"], c["heads"], c["dff"], N_BINS)
    trained.load_state_dict(ck["model"]); trained.to(dev)
    torch.manual_seed(SEED)
    untrained = ScratchSCGPT(V, c.get("kind", "bilinear"), c["d"], c["layers"], c["heads"], c["dff"], N_BINS).to(dev)

    # drop rare cell types (<20 cells) so stratified split / kNN are well-posed
    counts = np.bincount(y, minlength=len(names))
    keep_types = set(np.where(counts >= 20)[0])
    keep = np.array([yi in keep_types for yi in y])
    yk = y[keep]
    print(f"[bench] evaluating {keep.sum()} cells across {len(keep_types)} cell types (>=20 cells each)", flush=True)

    out = {"n_cells": int(keep.sum()), "n_types": int(len(keep_types)), "val_corr": ck.get("best_val_corr")}
    # layer sweep for the trained model: which layer's mean-pool is the best cell embedding?
    nl = len(trained.blocks)
    for L in range(nl):
        evaluate(f"ours-1M L{L}", embed_cells(trained, data, dev, layer=L)[keep], yk, out)
    evaluate("ours (untrained,final)", embed_cells(untrained, data, dev)[keep], yk, out)
    evaluate("PCA-50 (expr)", pca_baseline(data)[keep], yk, out)
    if getattr(args, "scgpt_emb", None):
        evaluate("scGPT", np.load(args.scgpt_emb), y, out)
    json.dump(out, open(args.out, "w"), indent=1)
    print(f"[bench] wrote {args.out}", flush=True)


if __name__ == "__main__":
    main()
