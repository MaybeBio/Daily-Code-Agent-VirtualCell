"""Step 18 (Windows, nvrep environment). Graph attention network over the gene regulatory graph,
with scGPT gene embeddings as node features. This is the scgpt + gat analysis.

What the model is asked to do
  Every example given to the model is one RGC type at one timepoint, described as a graph. The
  nodes are genes, the edges are the regulatory links of CollecTRI plus co-expression links, each
  node carries its scGPT embedding together with how much that gene is expressed in this type at
  this timepoint and how far it has moved from that type's own uninjured level, and the number the
  model must predict is how well that type survives at 2 wk.

  So the model is trained on a question with a known answer, namely how vulnerable is this type,
  and it has to find the answer in the state of the regulatory network. Graph attention is what
  makes this useful here: the network learns how much weight to put on each neighbouring gene, so
  after training it can be asked which genes it is relying on.

Why this is not the same as the earlier steps
  Step 14 ranked a factor by its own induction, one gene at a time. Step 9 perturbed a factor in a
  linear model of the network. This model sees the whole network state at once and is scored on
  whether it actually predicts survival, which the earlier rankings were never tested on. If the
  held out correlation is poor, the ranking is not trustworthy, and that is stated in the output
  rather than hidden.

Three outputs, in order of importance
  1. Honest performance. Types are split into folds, so a type the model is tested on was never
     seen in training, and the predicted against observed survival is reported with Spearman rho.
  2. Virtual knockdown. For the target type after injury, each transcription factor in turn has
     its injury induction removed, meaning its expression features are reset to that type's
     uninjured level, and the change in predicted survival is recorded. A factor whose removal
     raises predicted survival is a candidate death driver, which is the same logic as step 9 but
     inside a model that was scored on real survival.
  3. Attention. How much attention the trained network sends to each transcription factor node in
     the graphs of the target type, which says which genes the prediction is built on.

Inputs
    data/processed/embeddings/gene_embeddings_scgpt.npz    step 17 (or _coexpr)
    data/processed/pseudobulk_bootstrap.npz                step 17
    data/processed/pseudobulk_mean.csv.gz                  step 17
    data/collectri_mouse.csv                               step 4
    results/14_injury_tfs_strict/tf_list_used.csv          step 14

Outputs (results/18_gat/)
    gat_cv_performance.csv        per fold and overall, predicted against observed survival
    gat_predictions.csv           prediction for every held out example
    gat_tf_ranking_<type>.csv     virtual knockdown and attention for every transcription factor
    g1_cv_fit                     predicted against observed survival, held out types only
    g2_knockdown_<type>           the factors whose removal most raises predicted survival
    g3_attention_<type>           the factors the model attends to most

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    pip install torch --index-url https://download.pytorch.org/whl/cpu
    python 17_gene_embeddings.py coexpr
    python 18_gat_tf_ranking.py
    python 18_gat_tf_ranking.py --emb scgpt --targets 28_FmidiOFF 36_Novel

No GPU is needed. The graph holds about 1,500 genes and the model is small, so a full run with
cross validation takes a few minutes on a laptop.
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
from matplotlib.ticker import FuncFormatter, MaxNLocator
from scipy.stats import spearmanr

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--emb", default="auto",
                help="which gene embedding to use. auto takes the best one present, none uses "
                     "expression only, otherwise the name step 17 wrote, for example scgpt, "
                     "coexpr or scgpt_brain")
ap.add_argument("--targets", nargs="*", default=["28_FmidiOFF", "36_Novel"])
ap.add_argument("--max-targets", type=int, default=700,
                help="target genes added to the graph on top of every expressed transcription "
                     "factor. Targets are what carries the evidence that a factor is active")
ap.add_argument("--max-tfs", type=int, default=900,
                help="cap on transcription factor nodes, the least variable ones dropped first")
ap.add_argument("--emb-dim", type=int, default=48,
                help="the gene embedding is compressed to this many dimensions before it reaches "
                     "the model. 512 dimensions against 43 independent labels only adds noise")
ap.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
ap.add_argument("--max-examples", type=int, default=600,
                help="graphs used for training; the bootstrap replicates are thinned to this")
ap.add_argument("--epochs", type=int, default=120)
ap.add_argument("--folds", type=int, default=5)
ap.add_argument("--seed", type=int, default=0)
ap.add_argument("--quick", action="store_true",
                help="a smaller, faster run for checking that everything works end to end")
A = ap.parse_args()
if A.quick:
    A.epochs, A.folds, A.max_examples = 40, 3, 300
    A.max_targets, A.max_tfs = 400, 500

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
OUT = ROOT / "results" / "18_gat"
OUT.mkdir(parents=True, exist_ok=True)
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
HEADS, HID, LAYERS, KNN, BATCH, KD_MAX = 4, 16, 2, 3, 16, 9
torch.set_num_threads(max(1, (__import__('os').cpu_count() or 2)))
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#9E9E9E", "#222222"
DEV = torch.device("cuda" if (A.device == "auto" and torch.cuda.is_available())
                   or A.device == "cuda" else "cpu")
torch.manual_seed(A.seed)
rng = np.random.default_rng(A.seed)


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
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


# ---------------------------------------------------------------- 1. inputs
print("[1] reading step 17 output")
bz = np.load(PROC / "pseudobulk_bootstrap.npz", allow_pickle=True)
Bmat = bz["matrix"].astype(np.float32)                  # replicates x genes
genes_all = pd.Index([str(g) for g in bz["genes"]])
meta = pd.read_csv(PROC / "pseudobulk_bootstrap_meta.csv")
if len(meta) != Bmat.shape[0]:
    raise SystemExit("bootstrap matrix and metadata disagree; re-run step 17")
mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
print(f"    {Bmat.shape[0]:,} examples, {len(genes_all):,} genes in the universe")

lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = (share["2w"] / share["control"])[cnt["control"] >= 20]
# log2 survival is the number the model predicts. A ratio spanning 0.075 to 7.6 is very skewed,
# and on the log scale a type that loses half its cells and one that doubles are equally far from
# no change, which is what the model should treat as symmetric.
y_type = np.log2(surv.clip(lower=0.02))
print(f"    survival known for {len(y_type)} types, log2 range "
      f"{y_type.min():.2f} to {y_type.max():.2f}")

emb_src, E, emb_syms = A.emb, None, None
if emb_src == "auto":
    found = sorted((PROC / "embeddings").glob("gene_embeddings_*.npz")) \
        if (PROC / "embeddings").exists() else []
    names = [f.stem.replace("gene_embeddings_", "") for f in found]
    # an scGPT embedding is preferred over the fallback one, whichever checkpoint it came from
    emb_src = next((n for n in names if n.startswith("scgpt")), names[0] if names else "none")
if emb_src != "none":
    ef = PROC / "embeddings" / f"gene_embeddings_{emb_src}.npz"
    if not ef.exists():
        have = ", ".join(sorted(f.stem.replace("gene_embeddings_", "")
                                for f in (PROC / "embeddings").glob("gene_embeddings_*.npz"))) or "none"
        raise SystemExit(f"{ef.name} not found. Available: {have}. Run 17_gene_embeddings.py first.")
    ez = np.load(ef, allow_pickle=True)
    emb_syms = pd.Index([str(s) for s in ez["symbols"]])
    E = ez["matrix"].astype(np.float32)
    print(f"    {emb_src} embeddings, {E.shape[0]:,} genes x {E.shape[1]} dimensions")
else:
    print("    no gene embeddings found; nodes carry expression features only")

tfl = ROOT / "results" / "14_injury_tfs_strict" / "tf_list_used.csv"
if not tfl.exists():
    raise SystemExit(f"{tfl} not found; run 14_injury_tfs_strict.py first")
tfs = pd.read_csv(tfl)
tfcol = "symbol" if "symbol" in tfs.columns else tfs.columns[0]
tf_set = {str(s) for s in tfs[tfcol]}
print(f"    {len(tf_set):,} transcription factors from step 14")

# ---------------------------------------------------------------- 2. the graph
print("[2] building the gene graph")
ct = pd.read_csv(DATA / "collectri_mouse.csv")
sc_, tg_ = ("source", "target") if "source" in ct.columns else (ct.columns[0], ct.columns[1])
ct = ct[[sc_, tg_]].astype(str).drop_duplicates()
ct.columns = ["source", "target"]

expressed = set(genes_all)
tf_nodes = sorted(tf_set & expressed)
# Nodes are the expressed transcription factors plus the expressed CollecTRI targets of those
# factors, the targets taken in order of how variable they are across types and timepoints, which
# is where the information about vulnerability sits.
# A factor on its own tells the model very little. The evidence that a factor is active is in
# its targets, so targets are added on top of the factors rather than competing with them for a
# single budget of nodes. Both lists are cut by how much the gene varies across types and
# timepoints, since a gene that never moves cannot carry information about vulnerability.
var_all = mean_df.std(axis=1).fillna(0)
if len(tf_nodes) > A.max_tfs:
    tf_nodes = sorted(var_all.reindex(tf_nodes).sort_values(ascending=False).index[:A.max_tfs])
link = ct[ct["source"].isin(tf_nodes) & ct["target"].isin(expressed)]
cand = pd.Index(sorted(set(link["target"]) - set(tf_nodes)))
var = var_all.reindex(cand).fillna(0).sort_values(ascending=False)
nodes = pd.Index(tf_nodes + list(var.index[:A.max_targets]))
nid = {g: i for i, g in enumerate(nodes)}
N = len(nodes)
is_tf = np.array([g in tf_set for g in nodes])
print(f"    {N:,} nodes, {is_tf.sum():,} transcription factors and {N - int(is_tf.sum()):,} targets")

ed = link[link["target"].isin(set(nodes))]
src = [nid[s] for s in ed["source"]]
dst = [nid[t] for t in ed["target"]]
n_reg = len(src)
# Regulatory edges are directed, factor to target, and the reverse edge is added as well, because
# message passing has to be able to carry the state of a target back to the factor above it.
src, dst = src + dst, dst + src
# Co-expression edges keep genes with no CollecTRI link from sitting alone with no neighbours.
Xc = mean_df.reindex(nodes).to_numpy(np.float32)
Xc = np.nan_to_num(Xc)
Xz = (Xc - Xc.mean(1, keepdims=True))
Xz = Xz / (np.linalg.norm(Xz, axis=1, keepdims=True) + 1e-8)
C = Xz @ Xz.T
np.fill_diagonal(C, -np.inf)
nb = np.argsort(-C, 1)[:, :KNN]
n_co = 0
for i in range(N):
    for j in nb[i]:
        src.append(i); dst.append(int(j)); n_co += 1
src += list(range(N)); dst += list(range(N))            # self loops
edge = torch.tensor(np.vstack([src, dst]), dtype=torch.long).to(DEV)
print(f"    {n_reg:,} regulatory links (both directions), {n_co:,} co-expression links, "
      f"{edge.shape[1]:,} edges in total")

# ---------------------------------------------------------------- 3. features and examples
print("[3] assembling the examples")
gpos = genes_all.get_indexer(nodes)
if (gpos < 0).any():
    raise SystemExit("some graph nodes are missing from the bootstrap matrix")
Xd = Bmat[:, gpos]                                      # replicates x nodes, expression
ctrl = {t: np.nan_to_num(mean_df[(t, "control")].reindex(nodes).to_numpy(np.float32))
        for t in meta["type"].unique() if (t, "control") in mean_df.columns}
keep = meta["type"].isin(y_type.index) & meta["type"].isin(ctrl)
# The replicates are thinned evenly, keeping the same number from every type and timepoint, so
# that the run finishes in minutes rather than hours. Replicates of one type at one timepoint are
# near copies of each other, so dropping some of them costs very little.
if int(keep.sum()) > A.max_examples:
    want = max(1, A.max_examples // max(1, meta.loc[keep].groupby(["type", "timepoint"]).ngroups))
    keep &= meta["rep"] < want
    print(f"    thinned to {want} replicate(s) per type and timepoint, {int(keep.sum()):,} examples")
meta = meta[keep].reset_index(drop=True)
Xd = Xd[keep.to_numpy()]
base = np.vstack([ctrl[t] for t in meta["type"]])
# Two dynamic features per node. The level itself, and how far the level has moved from this
# type's own uninjured level, which is the quantity the earlier steps called induction.
feat = np.stack([Xd, np.log2((Xd + 0.05) / (base + 0.05))], -1)      # examples x nodes x 2
feat = np.nan_to_num(feat).astype(np.float32)
# Each node is centred and scaled over the examples. Without this a highly expressed gene would
# dominate simply because its numbers are large, and the model would spend its capacity on the
# overall level of expression rather than on which genes move where.
mu = feat.mean(0, keepdims=True)
sd = feat.std(0, keepdims=True)
feat = (feat - mu) / np.where(sd > 1e-6, sd, 1.0)
y = meta["type"].map(y_type).to_numpy(np.float32)
groups = meta["type"].to_numpy()
print(f"    {len(meta):,} examples over {meta['type'].nunique()} types "
      f"and {meta['timepoint'].nunique()} timepoints")

Estat = np.zeros((N, 0), np.float32) if E is None else \
    np.nan_to_num(pd.DataFrame(E, index=emb_syms).reindex(nodes).to_numpy(np.float32))
# The scGPT vector is 512 numbers per gene, while the whole dataset holds 43 independent labels.
# Feeding all 512 in lets the model fit noise, so the vectors are compressed to their leading
# components, which keeps what separates gene families and drops the rest.
if Estat.shape[1] > A.emb_dim > 0:
    Z = Estat - Estat.mean(0, keepdims=True)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    Estat = (U[:, :A.emb_dim] * S[:A.emb_dim]).astype(np.float32)
    Estat = Estat / (Estat.std(0, keepdims=True) + 1e-8)
    print(f"    embedding compressed to {Estat.shape[1]} dimensions")
Estat_t = torch.tensor(Estat).to(DEV)
feat_t = torch.tensor(feat).to(DEV)
y_t = torch.tensor(y).to(DEV)
print(f"    running on {DEV.type}"
      + ("" if DEV.type == "cuda" else ", which is several times slower than a GPU"))
F_IN = Estat.shape[1] + feat.shape[2]


# ---------------------------------------------------------------- 4. the model
def seg_softmax(e, index, n):
    """softmax of the edge scores over the edges arriving at each node."""
    m = torch.full((e.shape[0], n, e.shape[2]), -1e30, device=e.device)
    m = m.scatter_reduce(1, index.view(1, -1, 1).expand_as(e), e, "amax", include_self=True)
    a = torch.exp(e - m.gather(1, index.view(1, -1, 1).expand_as(e)))
    s = torch.zeros((e.shape[0], n, e.shape[2]), device=e.device)
    s = s.index_add(1, index, a)
    return a / (s.gather(1, index.view(1, -1, 1).expand_as(a)) + 1e-16)


class GATv2(nn.Module):
    """One graph attention layer, written out rather than imported, so the only dependency is
    torch. The attention weight of an edge is learned from the pair of genes it joins, which is
    the GATv2 form; the earlier GAT form cannot rank neighbours differently for different nodes."""

    def __init__(self, fin, fout, heads):
        super().__init__()
        self.h, self.f = heads, fout
        self.wl = nn.Linear(fin, heads * fout, bias=False)
        self.wr = nn.Linear(fin, heads * fout, bias=False)
        self.a = nn.Parameter(torch.empty(1, 1, heads, fout))
        self.ar = nn.Parameter(torch.empty(1, 1, heads, fout))
        nn.init.xavier_uniform_(self.a)
        nn.init.xavier_uniform_(self.ar)

    def forward(self, x, edge, want_att=False):
        B, n, _ = x.shape
        s, d = edge[0], edge[1]
        hl = self.wl(x).view(B, n, self.h, self.f)       # the gene sending the message
        hr = self.wr(x).view(B, n, self.h, self.f)       # the gene receiving it
        # The score of an edge is formed per node and then gathered per edge. Doing it the other
        # way round, by first building one vector per edge, would need a tensor of size
        # examples x edges x heads x width, which is what makes a plain implementation run out of
        # memory on a graph of this size.
        sl = (torch.nn.functional.leaky_relu(hl, 0.2) * self.a).sum(-1)
        sr = (torch.nn.functional.leaky_relu(hr, 0.2) * self.ar).sum(-1)
        e = sl[:, s] + sr[:, d]
        al = seg_softmax(e, d, n)
        msg = hl[:, s] * al.unsqueeze(-1)
        out = torch.zeros(B, n, self.h, self.f, device=x.device).index_add(1, d, msg)
        out = out.reshape(B, n, self.h * self.f)
        return (out, al) if want_att else (out, None)


class Net(nn.Module):
    def __init__(self, fin):
        super().__init__()
        self.g = nn.ModuleList()
        f = fin
        for _ in range(LAYERS):
            self.g.append(GATv2(f, HID, HEADS))
            f = HID * HEADS
        self.norm = nn.ModuleList([nn.LayerNorm(HID * HEADS) for _ in range(LAYERS)])
        # The readout is a learned weighted average over the nodes rather than a plain mean.
        # Averaging 1,600 genes would drown the few that matter; here the model decides how much
        # each gene contributes to the prediction, and those weights are readable afterwards.
        self.gate = nn.Linear(HID * HEADS, 1)
        self.head = nn.Sequential(nn.Linear(2 * HID * HEADS, 64), nn.ReLU(), nn.Dropout(0.2),
                                  nn.Linear(64, 1))

    def forward(self, x, edge, want_att=False):
        att = None
        for i, g in enumerate(self.g):
            x, a = g(x, edge, want_att and i == LAYERS - 1)
            x = torch.nn.functional.elu(self.norm[i](x))
            att = a if a is not None else att
        w = torch.softmax(self.gate(x).squeeze(-1), -1)          # one weight per gene
        z = torch.cat([(x * w.unsqueeze(-1)).sum(1), x.amax(1)], -1)
        self.last_pool = w.detach()
        return self.head(z).squeeze(-1), att


def make_x(idx):
    dyn = feat_t[idx]
    st = Estat_t.unsqueeze(0).expand(len(idx), -1, -1)
    return torch.cat([st, dyn], -1) if F_IN > dyn.shape[-1] else dyn


def train(tr, va, epochs=A.epochs, quiet=False):
    net = Net(F_IN).to(DEV)
    opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=1e-4)
    lossf = nn.SmoothL1Loss()
    best, best_state = np.inf, None
    for ep in range(epochs):
        net.train()
        perm = rng.permutation(len(tr))
        for k in range(0, len(perm), BATCH):
            b = tr[perm[k:k + BATCH]]
            opt.zero_grad()
            p, _ = net(make_x(b), edge)
            loss = lossf(p, y_t[b])
            loss.backward()
            nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()
        if len(va):
            net.eval()
            with torch.no_grad():
                pv = torch.cat([net(make_x(va[k:k + BATCH]), edge)[0] for k in range(0, len(va), BATCH)])
                mse = float(((pv - y_t[va]) ** 2).mean())
            if mse < best:
                best, best_state = mse, {k: v.clone() for k, v in net.state_dict().items()}
        if not quiet and (ep + 1) % 30 == 0:
            extra = f"  held out mse {mse:.3f}" if len(va) else ""
            print(f"      epoch {ep + 1:3d}  train loss {float(loss.detach()):.3f}{extra}")
    if best_state is not None:
        net.load_state_dict(best_state)
    return net


# ---------------------------------------------------------------- 5. cross validation by type
print("[4] cross validation, types held out whole")
utypes = np.array(sorted(set(groups)))
# Folds are stratified on survival, so every fold contains both types that die and types that
# survive. Splitting 43 types at random would otherwise leave a fold with no vulnerable type in it
# and the correlation in that fold would be meaningless.
ordr = utypes[np.argsort(y_type.reindex(utypes).to_numpy())]
fold_of = {t: i % A.folds for i, t in enumerate(ordr)}
pred = np.full(len(meta), np.nan)
rows = []
t_fold = time.time()
for f in range(A.folds):
    te = np.array([i for i, t in enumerate(groups) if fold_of[t] == f])
    trall = np.array([i for i, t in enumerate(groups) if fold_of[t] != f])
    # An inner split, again by type, gives the early stopping signal without touching the fold
    # that is being tested.
    inner = sorted({groups[i] for i in trall})
    va_types = set(inner[::6])
    va = np.array([i for i in trall if groups[i] in va_types])
    tr = np.array([i for i in trall if groups[i] not in va_types])
    net = train(tr, va, quiet=True)
    net.eval()
    with torch.no_grad():
        pv = torch.cat([net(make_x(te[k:k + BATCH]), edge)[0]
                        for k in range(0, len(te), BATCH)]).cpu().numpy()
    pred[te] = pv
    tt = sorted({groups[i] for i in te})
    pt = pd.Series(pv, index=groups[te]).groupby(level=0).mean()
    r = spearmanr(pt.to_numpy(), y_type.reindex(pt.index).to_numpy())
    rows.append({"fold": f, "n_types": len(tt), "n_examples": len(te),
                 "rho_types": r.statistic, "p": r.pvalue,
                 "mae": float(np.abs(pv - y[te]).mean())})
    print(f"    fold {f}: {len(tt)} types, type level rho {r.statistic:+.2f}, "
          f"mean absolute error {rows[-1]['mae']:.2f} log2 units"
          + (f"   [about {(A.folds - f) * (time.time() - t_fold) / 60:.0f} min left]"
             if f == 0 else ""))
    t_fold = time.time()

# A plain linear model on the same features, with the same folds. If it also fails, the problem
# is that this network state does not carry the answer, not that the graph model is wrong; if it
# succeeds where the graph model fails, the graph model is the part to fix.
print("[4b] baseline, ridge regression on the same features and the same folds")
Xb = feat[:, :, 1]                                        # the induction of every node gene
pred_b = np.full(len(meta), np.nan)
for f in range(A.folds):
    te = np.array([i for i, t in enumerate(groups) if fold_of[t] == f])
    tr = np.array([i for i, t in enumerate(groups) if fold_of[t] != f])
    Xt, Xv = Xb[tr], Xb[te]
    m, sdv = Xt.mean(0), Xt.std(0) + 1e-6
    Xt, Xv = (Xt - m) / sdv, (Xv - m) / sdv
    lam = 1e3
    w = np.linalg.solve(Xt.T @ Xt + lam * np.eye(Xt.shape[1]), Xt.T @ (y[tr] - y[tr].mean()))
    pred_b[te] = Xv @ w + y[tr].mean()
bb = pd.Series(pred_b).groupby(groups).mean()
RB = spearmanr(bb.to_numpy(), y_type.reindex(bb.index).to_numpy())
print(f"    ridge baseline, held out types: rho {RB.statistic:+.3f}, P {RB.pvalue:.2g}")

pr = pd.DataFrame({"type": groups, "timepoint": meta["timepoint"], "rep": meta["rep"],
                   "observed_log2_survival": y, "predicted": pred, "predicted_ridge": pred_b})
pr.to_csv(OUT / "gat_predictions.csv", index=False)
byt = pr.groupby("type").agg(observed=("observed_log2_survival", "first"),
                             predicted=("predicted", "mean"))
RHO = spearmanr(byt["predicted"], byt["observed"])
perf = pd.DataFrame(rows)
perf.loc[len(perf)] = {"fold": "overall", "n_types": len(byt), "n_examples": len(pr),
                       "rho_types": RHO.statistic, "p": RHO.pvalue,
                       "mae": float(np.abs(pr["predicted"] - pr["observed_log2_survival"]).mean())}
perf.loc[len(perf)] = {"fold": "ridge baseline", "n_types": len(bb), "n_examples": len(pr),
                       "rho_types": RB.statistic, "p": RB.pvalue,
                       "mae": float(np.abs(pr["predicted_ridge"] - pr["observed_log2_survival"]).mean())}
perf.to_csv(OUT / "gat_cv_performance.csv", index=False)
print(f"    overall, held out types only: rho {RHO.statistic:+.3f}, P {RHO.pvalue:.2g}, "
      f"{len(byt)} types")
if RHO.pvalue > 0.05 or RHO.statistic < 0.3:
    print("    the model does not predict survival well on held out types, so the rankings below")
    print("    are not yet trustworthy. Say so in the text rather than ranking from a model that")
    print("    has not been shown to work.")

fig, ax = plt.subplots(figsize=(4.2, 4.0))
ax.scatter(byt["observed"], byt["predicted"], s=34, color=GREY, edgecolor=INK, lw=0.6, zorder=3)
for t in A.targets:
    if t in byt.index:
        ax.scatter([byt.loc[t, "observed"]], [byt.loc[t, "predicted"]], s=58, color=RED,
                   edgecolor=INK, lw=0.7, zorder=4)
        ax.annotate(t.split("_", 1)[-1], (byt.loc[t, "observed"], byt.loc[t, "predicted"]),
                    textcoords="offset points", xytext=(6, 4), fontsize=8, color=RED)
lo = float(byt.to_numpy().min()) - 0.3
hi = float(byt.to_numpy().max()) + 0.3
ax.plot([lo, hi], [lo, hi], color=BLUE, lw=1.0, ls="--", zorder=1)
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
ax.set_xlabel("observed survival (log2, 2 wk / control)", fontsize=9)
ax.set_ylabel("predicted by the graph model", fontsize=9)
ax.set_title(f"held out types, rho {RHO.statistic:+.2f}, P {RHO.pvalue:.2g}", fontsize=10)
ax.tick_params(labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "g1_cv_fit")

# ---------------------------------------------------------------- 6. the final model
print("[5] training the final model on every type, for the perturbations")
allidx = np.arange(len(meta))
va_types = set(sorted(set(groups))[::6])
va = np.array([i for i in allidx if groups[i] in va_types])
tr = np.array([i for i in allidx if groups[i] not in va_types])
net = train(tr, va)
net.eval()
torch.save(net.state_dict(), OUT / "gat_model.pt")

tf_idx = np.where(is_tf)[0]
for tname in A.targets:
    sel = np.array([i for i, (t, tp) in enumerate(zip(groups, meta["timepoint"]))
                    if t == tname and tp in EARLY])
    # Every factor is perturbed in turn, so the number of examples held in one batch is capped;
    # the replicates of one type at one timepoint are near copies of each other and more of them
    # would only slow the loop down.
    if len(sel) > KD_MAX:
        sel = sel[np.linspace(0, len(sel) - 1, KD_MAX).astype(int)]
    if not len(sel):
        print(f"    {tname}: no early post-crush examples, skipped")
        continue
    print(f"[6] {tname}: virtual knockdown of {len(tf_idx):,} factors over {len(sel)} examples")
    X0 = make_x(sel)
    with torch.no_grad():
        p0, att = net(X0, edge, want_att=True)
    base_pred = float(p0.mean())
    pool = net.last_pool.mean(0).cpu().numpy()      # how much each gene feeds the prediction

    # Virtual knockdown. The factor's expression and its induction are reset to this type's own
    # uninjured level, which asks what the model predicts if that factor had never responded to
    # the injury. Everything else in the graph is left as it is.
    ctrl_lv = torch.tensor(ctrl[tname], dtype=torch.float32).to(DEV)
    deltas = np.zeros(len(tf_idx), np.float32)
    with torch.no_grad():
        for k in range(0, len(tf_idx), 64):
            blk = tf_idx[k:k + 64]
            for j, node in enumerate(blk):
                Xp = X0.clone()
                Xp[:, node, -2] = ctrl_lv[node]
                Xp[:, node, -1] = 0.0
                deltas[k + j] = float(net(Xp, edge)[0].mean()) - base_pred
            if (k // 64) % 5 == 0:
                print(f"      {min(k + 64, len(tf_idx)):4d} / {len(tf_idx)}")

    # Attention received by each node in the last layer, averaged over heads and examples.
    aw = att.mean(0).mean(-1).cpu().numpy()                 # one weight per edge
    # The weights arriving at a node are a softmax, so they always add to one and say nothing.
    # What is informative is the weight a node is given by the genes it sends messages to, which
    # is how much of their state the model lets this factor explain.
    sent = np.zeros(N); np.add.at(sent, edge[0].numpy(), aw)
    outdeg = np.zeros(N); np.add.at(outdeg, edge[0].numpy(), 1.0)

    ind = feat[sel][:, :, 1].mean(0)
    lvl = feat[sel][:, :, 0].mean(0)
    out = pd.DataFrame({
        "symbol": nodes[tf_idx],
        "delta_pred_log2_survival": deltas,
        "induction_log2_early": ind[tf_idx],
        "mean_expression_early": lvl[tf_idx],
        "readout_weight": pool[tf_idx],
        "attention_sent": sent[tf_idx],
        "attention_per_target": (sent / np.maximum(outdeg, 1))[tf_idx],
        "n_targets_in_graph": [int((edge[0].numpy()[:n_reg] == i).sum()) for i in tf_idx],
    })
    d = out["delta_pred_log2_survival"]
    # Every factor moves the prediction a little, so the useful quantity is how far a factor
    # stands out from the others. The spread is measured with the median absolute deviation,
    # which a handful of large effects cannot inflate.
    mad = float(np.median(np.abs(d - d.median()))) * 1.4826
    out["delta_z"] = (d - d.median()) / (mad if mad > 0 else 1.0)
    out["rank"] = d.rank(ascending=False).astype(int)
    out = out.sort_values("delta_pred_log2_survival", ascending=False)
    out.to_csv(OUT / f"gat_tf_ranking_{tname}.csv", index=False)
    print(f"    predicted log2 survival as it is: {base_pred:+.2f}")
    print(f"    top by virtual knockdown: " +
          ", ".join(f"{r.symbol} {r.delta_pred_log2_survival:+.3f}"
                    for r in out.head(8).itertuples()))

    def bars(df, col, stem, title, xlab):
        d = df.sort_values(col, ascending=False).head(20).iloc[::-1]
        fig, ax = plt.subplots(figsize=(4.6, 0.26 * len(d) + 1.1))
        cols = [RED if v > 0 else BLUE for v in d[col]]
        ax.barh(range(len(d)), d[col], color=cols, edgecolor=INK, lw=0.5, height=0.72)
        ax.set_yticks(range(len(d)))
        ax.set_yticklabels(d["symbol"], fontsize=8, style="italic")
        ax.axvline(0, color=INK, lw=0.8)
        ax.set_xlabel(xlab, fontsize=9)
        ax.set_title(title, fontsize=10)
        # The effects are small numbers, so the default ticks would print ten digits and run into
        # each other. Four ticks with three significant figures is readable at any scale.
        ax.xaxis.set_major_locator(MaxNLocator(4))
        ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f"{v:.3g}"))
        ax.tick_params(axis="x", labelsize=8)
        for s in ("top", "right", "left"):
            ax.spines[s].set_visible(False)
        save(fig, stem)

    bars(out, "delta_pred_log2_survival", f"g2_knockdown_{tname}",
         f"{tname}, removing the injury response of one factor",
         "change in predicted log2 survival")
    bars(out, "attention_sent", f"g3_attention_{tname}",
         f"{tname}, influence the model gives each factor",
         "attention the targets place on this factor")

print(f"[7] done. {OUT}")
print("    read gat_cv_performance.csv first. The ranking is only worth using if the held out")
print("    correlation is clearly positive.")
