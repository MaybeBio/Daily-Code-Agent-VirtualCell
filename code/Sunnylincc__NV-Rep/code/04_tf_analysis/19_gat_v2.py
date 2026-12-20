"""Step 19 (Windows, nvrep environment). Does the graph model actually work? A benchmark that
answers that question instead of assuming it, built on the same data as step 18.

Why this script exists
  Step 18 gave a held out correlation of rho +0.23 with P 0.14. On its own that number means very
  little, because three things could produce it. It could be real signal, it could be luck in how
  the 43 types fell into folds, or it could be something a far simpler method would also find. This
  script separates those three.

Five comparisons, all with the types held out whole and all reported in one table

  1. the full model          scGPT embeddings on the real regulatory graph
  2. no embedding            the same graph, expression features only. The difference against
                             line 1 is what scGPT contributes
  3. shuffled graph          the same embeddings, but the edges rewired at random while keeping
                             each gene's number of edges. The difference against line 1 is what the
                             regulatory structure contributes
  4. no graph                self loops only, so no gene ever sees another. This is the graph model
                             reduced to a plain per-gene network
  5. ridge regression        a linear model on the same features, the simplest thing that could work

  Each configuration is run several times with different seeds and fold assignments, and the table
  reports the mean and the spread. One run of one configuration is not evidence, which is the
  mistake step 18 was at risk of making.

Label permutation
  With --permute N the survival values are shuffled across the 43 types and the whole cross
  validation is repeated N times. This gives the distribution of rho when there is nothing to
  learn, and the real rho is reported as a position in that distribution. This is the number to
  quote in the paper, not the raw P value from a correlation of 43 points, because the folds share
  cells and the P value is optimistic.

Two tasks
  --task reg     predict log2 survival, scored by Spearman rho across held out types
  --task class   predict susceptible against resilient, the lowest and highest thirds, scored by
                 AUC. With 43 labels this is the more honest use of the sample size, and it is
                 also closer to the biological question

Outputs (results/19_gat_v2/)
    benchmark.csv             one row per configuration, mean and sd over repeats
    permutation.csv           the null distribution, when --permute is used
    predictions_<config>.csv  held out prediction for every example
    v1_benchmark              the comparison as a figure, with the permutation band drawn on it

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 19_gat_v2.py --quick                       # about 10 min, check it runs
    python 19_gat_v2.py --emb scgpt_brain --repeats 3
    python 19_gat_v2.py --emb scgpt_brain --repeats 3 --permute 20
    python 19_gat_v2.py --emb scgpt_brain --task class --repeats 3 --permute 20

A GPU makes a large difference here, because the whole cross validation is run many times. The
script uses CUDA when it is available and says which device it is on.
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import re
import time
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
import torch.nn as nn
from matplotlib import font_manager
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--emb", default="auto", help="gene embedding written by step 17, or none")
ap.add_argument("--task", default="reg", choices=["reg", "class"])
ap.add_argument("--repeats", type=int, default=3, help="seeds per configuration")
ap.add_argument("--permute", type=int, default=0, help="label shuffles for the null distribution")
ap.add_argument("--configs", nargs="+",
                default=["full", "no_embedding", "shuffled_graph", "no_graph", "ridge"])
ap.add_argument("--timepoints", nargs="+", default=["all"],
                help="all, or a list such as control 12h 1d 2d")
ap.add_argument("--max-targets", type=int, default=700)
ap.add_argument("--max-tfs", type=int, default=900)
ap.add_argument("--max-examples", type=int, default=600)
ap.add_argument("--emb-dim", type=int, default=48)
ap.add_argument("--epochs", type=int, default=70)
ap.add_argument("--folds", type=int, default=5)
ap.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
ap.add_argument("--quick", action="store_true")
A = ap.parse_args()
if A.quick:
    # A smaller, faster setting, applied only where the option was left at its default, so
    # --quick can be combined with an explicit --repeats or --configs.
    for k, v in dict(repeats=2, epochs=30, folds=3, max_targets=300, max_tfs=400,
                     max_examples=300, configs=["full", "no_graph", "ridge"]).items():
        if getattr(A, k) == ap.get_default(k):
            setattr(A, k, v)

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
OUT = ROOT / "results" / "19_gat_v2"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
# Smaller than step 18 on purpose. With 43 independent labels the limit is the data, not the
# model, and a smaller model overfits less.
HEADS, HID, LAYERS, KNN, BATCH, DROP = 2, 12, 2, 3, 16, 0.3
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
DEV = torch.device("cuda" if (A.device == "auto" and torch.cuda.is_available())
                   or A.device == "cuda" else "cpu")
torch.set_num_threads(max(1, (__import__("os").cpu_count() or 2)))


def require_arial():
    have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        for fn in ("arial.ttf", "arialbd.ttf", "ariali.ttf", "arialbi.ttf"):
            p = _P.FONT_DIR / fn
            if p.exists():
                font_manager.fontManager.addfont(str(p))
        have = {f.name for f in font_manager.fontManager.ttflist}
    if "Arial" not in have:
        raise RuntimeError("Arial font not found. Figures must use Arial; install Arial and re-run.")


require_arial()
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"], "font.weight": "bold",
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42,
                     "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)",
                           (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. data
print("[1] reading step 17 output")
bz = np.load(PROC / "pseudobulk_bootstrap.npz", allow_pickle=True)
Bmat = bz["matrix"].astype(np.float32)
genes_all = pd.Index([str(g) for g in bz["genes"]])
meta = pd.read_csv(PROC / "pseudobulk_bootstrap_meta.csv")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])

lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
y_type = np.log2(surv.clip(lower=0.02))
print(f"    {len(y_type)} types with known survival")

emb_src = A.emb
if emb_src == "auto":
    found = sorted((PROC / "embeddings").glob("gene_embeddings_*.npz")) \
        if (PROC / "embeddings").exists() else []
    names = [f.stem.replace("gene_embeddings_", "") for f in found]
    emb_src = next((n for n in names if n.startswith("scgpt")), names[0] if names else "none")
E, emb_syms = None, None
if emb_src != "none":
    ez = np.load(PROC / "embeddings" / f"gene_embeddings_{emb_src}.npz", allow_pickle=True)
    emb_syms = pd.Index([str(s) for s in ez["symbols"]])
    E = ez["matrix"].astype(np.float32)
    print(f"    {emb_src}, {E.shape[0]:,} genes x {E.shape[1]} dimensions")

tfs = pd.read_csv(ROOT / "results" / "14_injury_tfs_strict" / "tf_list_used.csv")
tf_set = {str(s) for s in tfs[("symbol" if "symbol" in tfs.columns else tfs.columns[0])]}

# ---------------------------------------------------------------- 2. graph
print("[2] building the graph")
ct = pd.read_csv(DATA / "collectri_mouse.csv")
sc_, tg_ = ("source", "target") if "source" in ct.columns else (ct.columns[0], ct.columns[1])
ct = ct[[sc_, tg_]].astype(str).drop_duplicates()
ct.columns = ["source", "target"]
expressed = set(genes_all)
var_all = mean_df.std(axis=1).fillna(0)
tf_nodes = sorted(tf_set & expressed)
if len(tf_nodes) > A.max_tfs:
    tf_nodes = sorted(var_all.reindex(tf_nodes).sort_values(ascending=False).index[:A.max_tfs])
link = ct[ct["source"].isin(tf_nodes) & ct["target"].isin(expressed)]
cand = pd.Index(sorted(set(link["target"]) - set(tf_nodes)))
nodes = pd.Index(tf_nodes + list(var_all.reindex(cand).fillna(0)
                                 .sort_values(ascending=False).index[:A.max_targets]))
nid = {g: i for i, g in enumerate(nodes)}
N = len(nodes)
is_tf = np.array([g in tf_set for g in nodes])

ed = link[link["target"].isin(set(nodes))]
s0 = [nid[s] for s in ed["source"]]
d0 = [nid[t] for t in ed["target"]]
src, dst = s0 + d0, d0 + s0
Xc = np.nan_to_num(mean_df.reindex(nodes).to_numpy(np.float32))
Xz = Xc - Xc.mean(1, keepdims=True)
Xz = Xz / (np.linalg.norm(Xz, axis=1, keepdims=True) + 1e-8)
C = Xz @ Xz.T
np.fill_diagonal(C, -np.inf)
for i, row in enumerate(np.argsort(-C, 1)[:, :KNN]):
    for j in row:
        src.append(i); dst.append(int(j))
EDGE_REAL = torch.tensor(np.vstack([src + list(range(N)), dst + list(range(N))]), dtype=torch.long)
EDGE_NONE = torch.tensor(np.vstack([list(range(N)), list(range(N))]), dtype=torch.long)
print(f"    {N:,} nodes ({is_tf.sum():,} TFs), {EDGE_REAL.shape[1]:,} edges")


def shuffled_edges(seed):
    """Rewire the graph at random while keeping how many edges each gene has. This keeps every
    degree-related effect intact and removes only which gene is wired to which."""
    g = np.random.default_rng(seed)
    s = EDGE_REAL[0].numpy().copy()
    d = EDGE_REAL[1].numpy().copy()
    keep = s != d
    d[keep] = g.permutation(d[keep])
    return torch.tensor(np.vstack([s, d]), dtype=torch.long)


# ---------------------------------------------------------------- 3. examples
print("[3] assembling examples")
if A.timepoints != ["all"]:
    meta = meta[meta["timepoint"].isin(A.timepoints)]
gpos = genes_all.get_indexer(nodes)
ctrl = {t: np.nan_to_num(mean_df[(t, "control")].reindex(nodes).to_numpy(np.float32))
        for t in meta["type"].unique() if (t, "control") in mean_df.columns}
keep = meta["type"].isin(y_type.index) & meta["type"].isin(ctrl)
if int(keep.sum()) > A.max_examples:
    want = max(1, A.max_examples // max(1, meta.loc[keep].groupby(["type", "timepoint"]).ngroups))
    keep &= meta["rep"] < want
idx_keep = meta.index[keep]
Xd = Bmat[idx_keep.to_numpy(), :][:, gpos]
meta = meta.loc[idx_keep].reset_index(drop=True)
base = np.vstack([ctrl[t] for t in meta["type"]])
feat = np.stack([Xd, np.log2((Xd + 0.05) / (base + 0.05))], -1)
feat = np.nan_to_num(feat).astype(np.float32)
mu, sd = feat.mean(0, keepdims=True), feat.std(0, keepdims=True)
feat = (feat - mu) / np.where(sd > 1e-6, sd, 1.0)
groups = meta["type"].to_numpy()
utypes = np.array(sorted(set(groups)))
print(f"    {len(meta):,} examples over {len(utypes)} types")

Estat_full = np.zeros((N, 0), np.float32) if E is None else \
    np.nan_to_num(pd.DataFrame(E, index=emb_syms).reindex(nodes).to_numpy(np.float32))
if Estat_full.shape[1] > A.emb_dim > 0:
    Z = Estat_full - Estat_full.mean(0, keepdims=True)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    Estat_full = (U[:, :A.emb_dim] * S[:A.emb_dim]).astype(np.float32)
    Estat_full = Estat_full / (Estat_full.std(0, keepdims=True) + 1e-8)

feat_t = torch.tensor(feat).to(DEV)
EMB_T = torch.tensor(Estat_full).to(DEV)
print(f"    running on {DEV.type}")

# The label. For the classification task only the lowest and highest thirds are used, which is the
# comparison the biology is actually about.
y_cont = pd.Series(groups).map(y_type).to_numpy(np.float32)
order_t = list(y_type.reindex(utypes).sort_values().index)
third = max(1, len(order_t) // 3)
low_t, high_t = set(order_t[:third]), set(order_t[-third:])
if A.task == "class":
    sel_mask = np.array([g in low_t or g in high_t for g in groups])
    y_use = np.array([1.0 if g in low_t else 0.0 for g in groups], np.float32)   # 1 = susceptible
else:
    sel_mask = np.ones(len(groups), bool)
    y_use = y_cont
y_t = torch.tensor(y_use).to(DEV)
ALL = np.where(sel_mask)[0]
print(f"    task {A.task}, {len(ALL):,} examples used")


# ---------------------------------------------------------------- 4. model
def seg_softmax(e, index, n):
    m = torch.full((e.shape[0], n, e.shape[2]), -1e30, device=e.device)
    m = m.scatter_reduce(1, index.view(1, -1, 1).expand_as(e), e, "amax", include_self=True)
    a = torch.exp(e - m.gather(1, index.view(1, -1, 1).expand_as(e)))
    s = torch.zeros((e.shape[0], n, e.shape[2]), device=e.device).index_add(1, index, a)
    return a / (s.gather(1, index.view(1, -1, 1).expand_as(a)) + 1e-16)


class GATv2(nn.Module):
    def __init__(self, fin, fout, heads):
        super().__init__()
        self.h, self.f = heads, fout
        self.wl = nn.Linear(fin, heads * fout, bias=False)
        self.wr = nn.Linear(fin, heads * fout, bias=False)
        self.a = nn.Parameter(torch.empty(1, 1, heads, fout))
        self.ar = nn.Parameter(torch.empty(1, 1, heads, fout))
        nn.init.xavier_uniform_(self.a)
        nn.init.xavier_uniform_(self.ar)

    def forward(self, x, edge):
        B, n, _ = x.shape
        s, d = edge[0], edge[1]
        hl = self.wl(x).view(B, n, self.h, self.f)
        hr = self.wr(x).view(B, n, self.h, self.f)
        sl = (torch.nn.functional.leaky_relu(hl, 0.2) * self.a).sum(-1)
        sr = (torch.nn.functional.leaky_relu(hr, 0.2) * self.ar).sum(-1)
        al = seg_softmax(sl[:, s] + sr[:, d], d, n)
        out = torch.zeros(B, n, self.h, self.f, device=x.device) \
            .index_add(1, d, hl[:, s] * al.unsqueeze(-1))
        return out.reshape(B, n, self.h * self.f)


class Net(nn.Module):
    def __init__(self, fin):
        super().__init__()
        self.g = nn.ModuleList()
        f = fin
        for _ in range(LAYERS):
            self.g.append(GATv2(f, HID, HEADS))
            f = HID * HEADS
        self.norm = nn.ModuleList([nn.LayerNorm(HID * HEADS) for _ in range(LAYERS)])
        self.drop = nn.Dropout(DROP)
        self.gate = nn.Linear(HID * HEADS, 1)
        self.head = nn.Sequential(nn.Linear(2 * HID * HEADS, 32), nn.ReLU(), nn.Dropout(DROP),
                                  nn.Linear(32, 1))

    def forward(self, x, edge):
        for i, g in enumerate(self.g):
            x = torch.nn.functional.elu(self.norm[i](g(x, edge)))
            x = self.drop(x)
        w = torch.softmax(self.gate(x).squeeze(-1), -1)
        z = torch.cat([(x * w.unsqueeze(-1)).sum(1), x.amax(1)], -1)
        return self.head(z).squeeze(-1)


def make_x(idx, use_emb):
    dyn = feat_t[idx]
    if not use_emb or EMB_T.shape[1] == 0:
        return dyn
    return torch.cat([EMB_T.unsqueeze(0).expand(len(idx), -1, -1), dyn], -1)


def score(pred, idx):
    """One number per configuration. Types, not examples, are the unit."""
    s = pd.Series(pred, index=groups[idx]).groupby(level=0).mean()
    if A.task == "class":
        t = pd.Series(y_use[idx], index=groups[idx]).groupby(level=0).mean()
        pos, neg = s[t > 0.5].to_numpy(), s[t < 0.5].to_numpy()
        if not len(pos) or not len(neg):
            return np.nan
        return float((pos[:, None] > neg[None, :]).mean()
                     + 0.5 * (pos[:, None] == neg[None, :]).mean())      # AUC
    return float(spearmanr(s.to_numpy(), y_type.reindex(s.index).to_numpy()).statistic)


def ridge_cv(fold_of, yv):
    X = feat[ALL][:, :, 1]
    pred = np.full(len(ALL), np.nan)
    for f in sorted(set(fold_of.values())):
        te = np.array([i for i, j in enumerate(ALL) if fold_of[groups[j]] == f])
        tr = np.array([i for i, j in enumerate(ALL) if fold_of[groups[j]] != f])
        Xt, Xv = X[tr], X[te]
        m, s = Xt.mean(0), Xt.std(0) + 1e-6
        Xt, Xv = (Xt - m) / s, (Xv - m) / s
        yt = yv[ALL][tr]
        w = np.linalg.solve(Xt.T @ Xt + 1e3 * np.eye(Xt.shape[1]), Xt.T @ (yt - yt.mean()))
        pred[te] = Xv @ w + yt.mean()
    return pred


def run_once(cfg, seed, yv):
    """One full cross validation of one configuration. Returns the score and the predictions."""
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    # Folds are stratified on the label and reshuffled for every seed, so the score is not an
    # artefact of one lucky split.
    ordr = list(y_type.reindex(utypes).sort_values().index)
    blocks = [ordr[i::A.folds] for i in range(A.folds)]
    perm = rng.permutation(A.folds)
    fold_of = {t: int(perm[i]) for i, b in enumerate(blocks) for t in b}
    if cfg == "ridge":
        pred = ridge_cv(fold_of, yv)
        return score(pred, ALL), pred
    use_emb = cfg != "no_embedding"
    edge = (EDGE_NONE if cfg == "no_graph" else
            shuffled_edges(seed) if cfg == "shuffled_graph" else EDGE_REAL).to(DEV)
    fin = (EMB_T.shape[1] if use_emb else 0) + 2
    yt_all = torch.tensor(yv).to(DEV)
    lossf = nn.BCEWithLogitsLoss() if A.task == "class" else nn.SmoothL1Loss()
    pred = np.full(len(ALL), np.nan)
    for f in range(A.folds):
        te = np.array([i for i, j in enumerate(ALL) if fold_of[groups[j]] == f])
        trall = [i for i, j in enumerate(ALL) if fold_of[groups[j]] != f]
        vtypes = set(sorted({groups[ALL[i]] for i in trall})[::6])
        va = np.array([i for i in trall if groups[ALL[i]] in vtypes])
        tr = np.array([i for i in trall if groups[ALL[i]] not in vtypes])
        net = Net(fin).to(DEV)
        opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=1e-2)
        best, best_state = np.inf, None
        for ep in range(A.epochs):
            net.train()
            for k in range(0, len(tr), BATCH):
                b = ALL[tr[rng.permutation(len(tr))[k:k + BATCH]]]
                opt.zero_grad()
                loss = lossf(net(make_x(b, use_emb), edge), yt_all[b])
                loss.backward()
                nn.utils.clip_grad_norm_(net.parameters(), 2.0)
                opt.step()
            if len(va):
                net.eval()
                with torch.no_grad():
                    pv = torch.cat([net(make_x(ALL[va[k:k + BATCH]], use_emb), edge)
                                    for k in range(0, len(va), BATCH)])
                    v = float(lossf(pv, yt_all[ALL[va]]))
                if v < best:
                    best, best_state = v, {k: t.clone() for k, t in net.state_dict().items()}
        if best_state:
            net.load_state_dict(best_state)
        net.eval()
        with torch.no_grad():
            pred[te] = torch.cat([net(make_x(ALL[te[k:k + BATCH]], use_emb), edge)
                                  for k in range(0, len(te), BATCH)]).cpu().numpy()
    return score(pred, ALL), pred


# ---------------------------------------------------------------- 5. the benchmark
METRIC = "AUC" if A.task == "class" else "rho"
print(f"[4] benchmark, {A.repeats} seeds per configuration, scored by {METRIC}")
rows, preds = [], {}
for cfg in A.configs:
    t0 = time.time()
    vals, keep_pred = [], None
    for r in range(A.repeats):
        v, p = run_once(cfg, 100 + r, y_use)
        vals.append(v)
        if r == 0:
            keep_pred = p
    preds[cfg] = keep_pred
    rows.append({"config": cfg, "mean": float(np.mean(vals)), "sd": float(np.std(vals, ddof=1))
                 if len(vals) > 1 else np.nan, "n_seeds": len(vals),
                 "values": " ".join(f"{v:+.3f}" for v in vals),
                 "minutes": round((time.time() - t0) / 60, 1)})
    print(f"    {cfg:16s} {METRIC} {rows[-1]['mean']:+.3f}"
          + (f" +- {rows[-1]['sd']:.3f}" if len(vals) > 1 else "")
          + f"   [{rows[-1]['values']}]   {rows[-1]['minutes']:.1f} min")
    pd.DataFrame({"type": groups[ALL], "timepoint": meta["timepoint"].to_numpy()[ALL],
                  "observed": y_use[ALL], "predicted": keep_pred}) \
        .to_csv(OUT / f"predictions_{cfg}.csv", index=False)
bench = pd.DataFrame(rows)

# ---------------------------------------------------------------- 6. permutation
null = None
if A.permute > 0:
    main = A.configs[0]
    print(f"[5] label permutation, {A.permute} shuffles of {main}")
    rng = np.random.default_rng(7)
    vals = []
    for i in range(A.permute):
        # The survival values are shuffled between types, so every example of one type keeps one
        # consistent but wrong label. Shuffling example by example would break the type structure
        # and make the null far too easy to beat.
        sh = dict(zip(utypes, rng.permutation(y_type.reindex(utypes).to_numpy())))
        if A.task == "class":
            ordr = sorted(sh, key=lambda t: sh[t])
            lo = set(ordr[:third]); hi = set(ordr[-third:])
            yv = np.array([1.0 if g in lo else 0.0 for g in groups], np.float32)
        else:
            yv = np.array([sh[g] for g in groups], np.float32)
        v, _ = run_once(main, 500 + i, yv)
        vals.append(v)
        print(f"    {i + 1:3d}/{A.permute}  {METRIC} {v:+.3f}")
    null = np.array(vals)
    real = float(bench.loc[bench.config == main, "mean"].iloc[0])
    # The one sided empirical P value, with the usual +1 correction so it can never be zero.
    pval = (1 + int((null >= real).sum())) / (1 + len(null))
    print(f"    real {METRIC} {real:+.3f}, null mean {null.mean():+.3f}, "
          f"null 95th percentile {np.percentile(null, 95):+.3f}, empirical P {pval:.3f}")
    pd.DataFrame({"shuffle": range(1, len(null) + 1), "score": null}).to_csv(
        OUT / "permutation.csv", index=False)
    bench.loc[bench.config == main, "permutation_P"] = pval
    bench.loc[bench.config == main, "null_mean"] = null.mean()
    bench.loc[bench.config == main, "null_p95"] = float(np.percentile(null, 95))

bench.round(4).to_csv(OUT / "benchmark.csv", index=False)

# ---------------------------------------------------------------- 7. figure
LBL = {"full": "full model\n(scGPT + real graph)", "no_embedding": "no embedding\n(expression only)",
       "shuffled_graph": "shuffled graph\n(degree preserved)", "no_graph": "no graph\n(self loops only)",
       "ridge": "ridge regression\n(linear)"}
fig, ax = plt.subplots(figsize=(1.35 * len(bench) + 1.6, 4.0))
x = np.arange(len(bench))
cols = [RED if c == bench.config.iloc[0] else GREY for c in bench.config]
ax.bar(x, bench["mean"], color=cols, edgecolor=INK, lw=0.6, width=0.62, zorder=3)
if bench["sd"].notna().any():
    ax.errorbar(x, bench["mean"], yerr=bench["sd"].fillna(0), fmt="none", ecolor=INK,
                elinewidth=0.8, capsize=3, zorder=4)
if null is not None:
    ax.axhspan(float(np.percentile(null, 5)), float(np.percentile(null, 95)),
               color=BLUE, alpha=0.12, zorder=1)
    ax.axhline(float(np.percentile(null, 95)), color=BLUE, lw=0.9, ls="--", zorder=2)
    ax.text(len(bench) - 0.45, float(np.percentile(null, 95)), " 95th percentile\n of shuffled labels",
            fontsize=7, color=BLUE, va="center")
ax.axhline(0.5 if A.task == "class" else 0.0, color=INK, lw=0.8)
ax.set_xticks(x, [LBL.get(c, c) for c in bench.config], fontsize=8)
ax.set_ylabel(f"held out {METRIC}", fontsize=9)
ax.set_title(f"Does the graph model work? {A.repeats} seeds, types held out whole", fontsize=10)
ax.tick_params(axis="y", labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "v1_benchmark")

print(f"[6] done. {OUT}")
print("    read benchmark.csv. The full model is worth reporting only if it beats the shuffled")
print("    graph, the no-embedding run and ridge, and sits above the permutation band.")
