"""Neighbourhood-composition prediction (the paper's 'niche_regression' task), CPU part.

Task: for every cell, predict the cell-type mix of its k nearest cells on the tissue
(same slice, itself excluded) from an embedding of its genes only.
Train on one slice, test on the other two (positions of test slices are used only to score).

Predictors, all with the SAME linear head (linear layer -> softmax, MSE loss, as in the authors'
NicheformerFineTune with freeze=True, i.e. a linear probe):
    PCA (fitted on the training slice), scVI (saved), Nicheformer zero-shot (saved)
plus two references without training a head:
    type-average oracle  = mean training-slice mix of the cell's own type (best from type alone)
    global average       = mean training-slice mix (no information)
Score: JS(real mix, predicted mix) per test cell, averaged; also MSE.
"""
import torch  # import first: loading it after sklearn/scanpy crashes this torch build (oneMKL error)
import argparse, json, time
from pathlib import Path
import numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from spatialbench.neighbors import spatial_knn
from spatialbench.metrics import js_divergence

ap = argparse.ArgumentParser()
ap.add_argument("--h5ad", default="data/merfish_Zhuang-ABCA-4.h5ad")
ap.add_argument("--train-section", default="Zhuang-ABCA-4.003")
ap.add_argument("--k", type=int, default=30)
ap.add_argument("--n-train", type=int, default=30000)
ap.add_argument("--n-val", type=int, default=3000)
ap.add_argument("--emb", nargs="*", default=[], help="name=path.npy (obs names in path_obs.npy)")
ap.add_argument("--out", default="results/niche_probe")
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--shuffle-positions", action="store_true", help="check: shuffle x/y within each slice before making labels (labels then carry no neighbourhood)")
ap.add_argument("--hidden", type=int, default=0, help=">0: 2-hidden-layer MLP head instead of linear (fairness check vs full fine-tuning)")
args = ap.parse_args()
OUT = Path(args.out); OUT.mkdir(parents=True, exist_ok=True)
rng = np.random.default_rng(args.seed)

a = ad.read_h5ad(args.h5ad)
if "counts" in a.layers:                      # Xenium/CosMx files keep log-normalised values in X; the reader needs raw counts
    a.X = a.layers["counts"]
for spec in args.emb:                            # keep only cells that every embedding has (scVI misses 44)
    o_ = np.load(spec.split("=")[1].replace(".npy", "_obs.npy"), allow_pickle=True).astype(str)
    a = a[a.obs_names.astype(str).isin(o_)].copy()
vc = a.obs["class"].value_counts(); a = a[a.obs["class"].isin(vc[vc >= 50].index)].copy()
cats = np.array(sorted(a.obs["class"].astype(str).unique())); C = len(cats)
lab = pd.Categorical(a.obs["class"].astype(str), categories=cats).codes
L = np.eye(C)[lab]
sec = a.obs["section"].astype(str).to_numpy(); xy = np.asarray(a.obsm["spatial"]).copy()
if args.shuffle_positions:                      # positions moved between cells of the same slice
    for s_ in np.unique(sec):
        i_ = np.flatnonzero(sec == s_); xy[i_] = xy[rng.permutation(i_)]
print(f"{a.n_obs} cells, {C} classes")

# labels: class mix of the k nearest tissue cells (same slice, self excluded)
t = time.time()
nbr = spatial_knn(xy, np.arange(a.n_obs), args.k, sec)
Y = L[nbr].mean(1).astype(np.float32)
print(f"labels done ({time.time()-t:.0f}s)")
np.save(OUT / f"labels_k{args.k}.npy", Y)

tr_pool = np.flatnonzero(sec == args.train_section)
perm = rng.permutation(tr_pool)
tr, va = np.sort(perm[:args.n_train]), np.sort(perm[args.n_train:args.n_train + args.n_val])
te = np.flatnonzero(sec != args.train_section)
json.dump({"train_section": args.train_section, "train": a.obs_names[tr].tolist(), "val": a.obs_names[va].tolist(),
           "classes": cats.tolist(), "k": args.k}, open(OUT / "split.json", "w"))
print(f"train {len(tr)}, val {len(va)} (slice {args.train_section}); test {len(te)} (other slices)")

# features
feats = {}
X = sp.csr_matrix(a.X).astype(np.float32)
X = sp.diags(1e4 / np.maximum(np.asarray(X.sum(1)).ravel(), 1)) @ X; X.data = np.log1p(X.data)
Xd = X.toarray(); mu, sd = Xd[tr_pool].mean(0), Xd[tr_pool].std(0) + 1e-6
Xd = np.clip((Xd - mu) / sd, -10, 10)
from sklearn.decomposition import PCA
feats["PCA"] = PCA(50, random_state=0).fit(Xd[tr_pool]).transform(Xd).astype(np.float32)
del Xd
for spec in args.emb:
    name, path = spec.split("=")
    Z = np.load(path); o = np.load(path.replace(".npy", "_obs.npy"), allow_pickle=True).astype(str)
    pos = pd.Series(np.arange(len(o)), index=o)
    feats[name] = Z[pos[a.obs_names.astype(str)].to_numpy()].astype(np.float32)

import torch
def linear_probe(F, epochs=30, lr=1e-2, bs=512):
    torch.manual_seed(args.seed)
    m, s = F[tr].mean(0), F[tr].std(0) + 1e-6
    Ft = torch.tensor((F - m) / s)
    if args.hidden > 0:
        H = args.hidden
        head = torch.nn.Sequential(torch.nn.Linear(F.shape[1], H), torch.nn.ReLU(), torch.nn.Dropout(0.1),
                                   torch.nn.Linear(H, H), torch.nn.ReLU(), torch.nn.Dropout(0.1), torch.nn.Linear(H, C))
        lr, epochs = 1e-3, 60
    else:
        head = torch.nn.Linear(F.shape[1], C)
    opt = torch.optim.Adam(head.parameters(), lr=lr)
    Yt = torch.tensor(Y); best, state = 1e9, None
    for ep in range(epochs):
        head.train()
        for b in torch.randperm(len(tr)).split(bs):
            i = torch.tensor(tr)[b]
            loss = torch.nn.functional.mse_loss(torch.softmax(head(Ft[i]), 1), Yt[i])
            opt.zero_grad(); loss.backward(); opt.step()
        head.eval()
        with torch.no_grad():
            v = torch.nn.functional.mse_loss(torch.softmax(head(Ft[va]), 1), Yt[va]).item()
        if v < best: best, state = v, {k: x.clone() for k, x in head.state_dict().items()}
    head.load_state_dict(state)
    head.eval()
    with torch.no_grad(): return torch.softmax(head(Ft), 1).numpy()

pred = {}
pred["Global average (no info)"] = np.tile(Y[tr].mean(0), (a.n_obs, 1))
ta = np.stack([Y[tr][lab[tr] == c].mean(0) if (lab[tr] == c).any() else Y[tr].mean(0) for c in range(C)])
pred["Type-average oracle"] = ta[lab]
for n, F in feats.items():
    t = time.time(); pred[f"{n} + {'MLP' if args.hidden else 'linear'} head"] = linear_probe(F); print(f"{n} probe ({time.time()-t:.0f}s)")

rows = []
for n, P in pred.items():
    js = js_divergence(Y[te].astype(float), P[te].astype(float))
    for s in np.unique(sec[te]):
        mk = sec[te] == s
        rows.append({"method": n, "section": s, "n": int(mk.sum()), "js_mean": js[mk].mean(),
                     "mse": float(((Y[te][mk] - P[te][mk]) ** 2).mean())})
    rows.append({"method": n, "section": "all test", "n": len(te), "js_mean": js.mean(),
                 "mse": float(((Y[te] - P[te]) ** 2).mean())})
    np.save(OUT / f"pred_{n.split(' ')[0]}.npy", P[te].astype(np.float32))
res = pd.DataFrame(rows); res.to_csv(OUT / f"summary_k{args.k}.csv", index=False)
print(res.pivot(index="method", columns="section", values="js_mean").round(3).sort_values("all test").to_string())
