"""Step 21 (Windows, nvrep environment). The predicted effect of knocking down every transcription
factor in every RGC type, as one matrix. This is the graph model's answer to the question the
CellOracle heatmap of step 9 asked.

What it computes
  For every one of the 43 RGC types, and for every transcription factor in the graph, the factor's
  expression and its injury response are reset to that type's uninjured level, and the change in
  predicted 2-week survival is recorded. A positive number means the model expects that type to
  survive better once the factor stops responding to the injury, which is what a knockdown
  experiment would be testing.

The one design choice that matters
  A type is never scored by a model that was trained on it. The types are split into folds, a model
  is trained on the other folds, and the knockdowns for the held out types are computed with that
  model. Without this the matrix would mostly reflect what the model memorised about each type,
  which is a real risk here because there are only 43 labels.

The direction check
  Deleting Jun, Ddit3 or Atf4 is published to raise RGC survival after optic nerve crush, so their
  rows should be positive, most clearly in the types that die. The script reports how the three
  come out before anything else, because if they come out negative the sign of the whole matrix is
  wrong and nothing in it should be taken to the bench. That check is the reason to run this, not
  an afterthought.

Outputs (results/21_gat_knockout_matrix/)
    knockout_matrix.csv        factors by types, change in predicted log2 survival
    factor_summary.csv         per factor, the mean effect in the types that die, in the types
                               that survive, the difference, and a z score against all factors
    direction_check.csv        the three validated factors, per type
    k1_heatmap                 the matrix, types ordered by survival, as in step 9
    k2_top_factors             the factors with the largest effect in the susceptible types

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 21_gat_knockout_matrix.py --quick
    python 21_gat_knockout_matrix.py --emb scgpt_brain --folds 5 --epochs 70

The perturbations are batched, so the slow part is training the folds, not the 1,600 knockdowns.
A GPU is a large help. The script says which device it is using.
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
from matplotlib.colors import LogNorm

try:                                    # labels are repositioned so they do not overlap
    from adjustText import adjust_text
except ImportError:                     # pip install adjustText
    adjust_text = None

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--emb", default="auto")
ap.add_argument("--types", nargs="+", default=["28_FmidiOFF", "36_Novel"],
                help="the types to perturb. The model is trained without them")
ap.add_argument("--all-types", action="store_true",
                help="perturb every type instead, using fold by fold cross validation")
ap.add_argument("--folds", type=int, default=5, help="only used with --all-types")
ap.add_argument("--epochs", type=int, default=70)
ap.add_argument("--max-targets", type=int, default=700)
ap.add_argument("--max-tfs", type=int, default=900)
ap.add_argument("--max-examples", type=int, default=600)
ap.add_argument("--emb-dim", type=int, default=48)
ap.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
ap.add_argument("--perturb-batch", type=int, default=64)
ap.add_argument("--top", type=int, default=25, help="factors drawn on the heatmap")
ap.add_argument("--quick", action="store_true")
A = ap.parse_args()
if A.quick:
    for k, v in dict(folds=3, epochs=30, max_targets=300, max_tfs=400, max_examples=300).items():
        if getattr(A, k) == ap.get_default(k):
            setattr(A, k, v)

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
OUT = ROOT / "results" / "21_gat_knockout_matrix"
OUT.mkdir(parents=True, exist_ok=True)
EARLY = ["12h", "1d", "2d"]
HEADS, HID, LAYERS, KNN, BATCH, DROP = 2, 12, 2, 3, 16, 0.3
CHECK_TF = ["Jun", "Ddit3", "Atf4"]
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
print(f"    embedding {emb_src}, {len(y_type)} types with survival")

tfl = pd.read_csv(ROOT / "results" / "14_injury_tfs_strict" / "tf_list_used.csv")
tf_set = {str(s) for s in tfl[("symbol" if "symbol" in tfl.columns else tfl.columns[0])]}

# ---------------------------------------------------------------- 2. graph
ct = pd.read_csv(DATA / "collectri_mouse.csv")
sc_, tg_ = ("source", "target") if "source" in ct.columns else (ct.columns[0], ct.columns[1])
ct = ct[[sc_, tg_]].astype(str).drop_duplicates()
ct.columns = ["source", "target"]
expressed = set(genes_all)
var_all = mean_df.std(axis=1).fillna(0)
tf_nodes = sorted(tf_set & expressed)
if len(tf_nodes) > A.max_tfs:
    tf_nodes = sorted(var_all.reindex(tf_nodes).sort_values(ascending=False).index[:A.max_tfs])
# The validated controls must be in the graph, otherwise the direction check cannot run.
for g in CHECK_TF:
    if g in expressed and g not in tf_nodes:
        tf_nodes.append(g)
tf_nodes = sorted(set(tf_nodes))
link = ct[ct["source"].isin(tf_nodes) & ct["target"].isin(expressed)]
cand = pd.Index(sorted(set(link["target"]) - set(tf_nodes)))
nodes = pd.Index(tf_nodes + list(var_all.reindex(cand).fillna(0)
                                 .sort_values(ascending=False).index[:A.max_targets]))
nid = {g: i for i, g in enumerate(nodes)}
N = len(nodes)
is_tf = np.array([g in tf_set or g in CHECK_TF for g in nodes])
ed = link[link["target"].isin(set(nodes))]
s0 = [nid[s] for s in ed["source"]]
d0 = [nid[t] for t in ed["target"]]
src, dst = s0 + d0, d0 + s0
Xc = np.nan_to_num(mean_df.reindex(nodes).to_numpy(np.float32))
Xz = Xc - Xc.mean(1, keepdims=True)
Xz = Xz / (np.linalg.norm(Xz, axis=1, keepdims=True) + 1e-8)
Cm = Xz @ Xz.T
np.fill_diagonal(Cm, -np.inf)
for i, row in enumerate(np.argsort(-Cm, 1)[:, :KNN]):
    for j in row:
        src.append(i); dst.append(int(j))
edge = torch.tensor(np.vstack([src + list(range(N)), dst + list(range(N))]),
                    dtype=torch.long).to(DEV)
print(f"[2] {N:,} nodes ({int(is_tf.sum()):,} factors), {edge.shape[1]:,} edges")

# ---------------------------------------------------------------- 3. examples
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
feat = np.nan_to_num(np.stack([Xd, np.log2((Xd + 0.05) / (base + 0.05))], -1)).astype(np.float32)
MU, SD = feat.mean(0, keepdims=True), feat.std(0, keepdims=True)
SD = np.where(SD > 1e-6, SD, 1.0)
feat = (feat - MU) / SD
groups = meta["type"].to_numpy()
utypes = np.array(sorted(set(groups)))

Estat = np.zeros((N, 0), np.float32) if E is None else \
    np.nan_to_num(pd.DataFrame(E, index=emb_syms).reindex(nodes).to_numpy(np.float32))
if Estat.shape[1] > A.emb_dim > 0:
    Z = Estat - Estat.mean(0, keepdims=True)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    Estat = (U[:, :A.emb_dim] * S[:A.emb_dim]).astype(np.float32)
    Estat = Estat / (Estat.std(0, keepdims=True) + 1e-8)
EMB_T = torch.tensor(Estat).to(DEV)
feat_t = torch.tensor(feat).to(DEV)
y_all = pd.Series(groups).map(y_type).to_numpy(np.float32)
y_t = torch.tensor(y_all).to(DEV)
F_IN = Estat.shape[1] + 2
print(f"[3] {len(meta):,} examples, {len(utypes)} types, running on {DEV.type}")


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
        return self.head(torch.cat([(x * w.unsqueeze(-1)).sum(1), x.amax(1)], -1)).squeeze(-1)


def make_x(idx):
    dyn = feat_t[idx]
    if EMB_T.shape[1] == 0:
        return dyn
    return torch.cat([EMB_T.unsqueeze(0).expand(len(idx), -1, -1), dyn], -1)


# ---------------------------------------------------------------- 5. training and knockdowns
tf_idx = np.where(is_tf)[0]
tf_names = list(nodes[tf_idx])
targets = [t for t in (list(utypes) if A.all_types else A.types) if t in set(utypes)]
missing = [t for t in A.types if t not in set(utypes)] if not A.all_types else []
if missing:
    print(f"[!] not found and skipped: {', '.join(missing)}")
print(f"[4] {len(tf_idx):,} factors to perturb in {len(targets)} type(s)")
ordr = list(y_type.reindex(utypes).sort_values().index)
rng = np.random.default_rng(0)
mat = pd.DataFrame(np.nan, index=tf_names, columns=targets)
base_pred = {}


def train_model(tr, va, seed):
    torch.manual_seed(seed)
    net = Net(F_IN).to(DEV)
    opt = torch.optim.AdamW(net.parameters(), lr=3e-3, weight_decay=1e-2)
    lossf = nn.SmoothL1Loss()
    best, best_state = np.inf, None
    for ep in range(A.epochs):
        net.train()
        p = rng.permutation(len(tr))
        for k in range(0, len(p), BATCH):
            b = tr[p[k:k + BATCH]]
            opt.zero_grad()
            loss = lossf(net(make_x(b), edge), y_t[b])
            loss.backward()
            nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()
        if len(va):
            net.eval()
            with torch.no_grad():
                pv = torch.cat([net(make_x(va[k:k + BATCH]), edge)
                                for k in range(0, len(va), BATCH)])
                v = float(((pv - y_t[va]) ** 2).mean())
            if v < best:
                best, best_state = v, {k: t.clone() for k, t in net.state_dict().items()}
    if best_state:
        net.load_state_dict(best_state)
    net.eval()
    return net


def knockdown(net, t):
    """Reset each factor to this type's uninjured level, one factor at a time, and record how the
    predicted survival of the type changes."""
    sel = np.array([i for i, (g, tp) in enumerate(zip(groups, meta["timepoint"]))
                    if g == t and tp in EARLY])
    if not len(sel):
        return None
    x0 = make_x(sel).mean(0, keepdim=True)
    with torch.no_grad():
        p0 = float(net(x0, edge))
    base_pred[t] = p0
    cl = torch.tensor((ctrl[t] - MU[0, :, 0]) / SD[0, :, 0], dtype=torch.float32, device=DEV)
    zi = torch.tensor((0.0 - MU[0, :, 1]) / SD[0, :, 1], dtype=torch.float32, device=DEV)
    out = np.zeros(len(tf_idx), np.float32)
    with torch.no_grad():
        for k in range(0, len(tf_idx), A.perturb_batch):
            blk = tf_idx[k:k + A.perturb_batch]
            xb = x0.expand(len(blk), -1, -1).clone()
            for j, node in enumerate(blk):
                xb[j, node, -2] = cl[node]
                xb[j, node, -1] = zi[node]
            out[k:k + len(blk)] = net(xb, edge).cpu().numpy() - p0
    return out


if A.all_types:
    fold_of = {t: i % A.folds for i, t in enumerate(ordr)}
    for f in range(A.folds):
        t0 = time.time()
        te_types = [t for t in targets if fold_of[t] == f]
        tr_idx = np.array([i for i, t in enumerate(groups) if fold_of[t] != f])
        vt = set(sorted({groups[i] for i in tr_idx})[::6])
        va = np.array([i for i in tr_idx if groups[i] in vt])
        tr = np.array([i for i in tr_idx if groups[i] not in vt])
        net = train_model(tr, va, f)
        for t in te_types:
            o = knockdown(net, t)
            if o is not None:
                mat.loc[:, t] = o
        print(f"    fold {f}: {len(te_types)} types, {(time.time() - t0) / 60:.1f} min")
else:
    # One model, trained on every type except the two being perturbed, so neither of them was
    # ever seen during training.
    t0 = time.time()
    held = set(targets)
    tr_idx = np.array([i for i, t in enumerate(groups) if t not in held])
    vt = set(sorted({groups[i] for i in tr_idx})[::6])
    va = np.array([i for i in tr_idx if groups[i] in vt])
    tr = np.array([i for i in tr_idx if groups[i] not in vt])
    print(f"    training on {len(set(groups[tr_idx]))} types, holding out {', '.join(targets)}")
    net = train_model(tr, va, 0)
    for t in targets:
        o = knockdown(net, t)
        if o is not None:
            mat.loc[:, t] = o
        print(f"    {t}: predicted log2 survival as it is {base_pred.get(t, float('nan')):+.2f}")
    print(f"    {(time.time() - t0) / 60:.1f} min")

mat.index.name = "TF"
mat.round(5).to_csv(OUT / "knockout_matrix.csv")

# ---------------------------------------------------------------- 6. the direction check
chk = mat.reindex([g for g in CHECK_TF if g in mat.index]).dropna(how="all")
print("[5] direction check. Deleting these three is published to raise RGC survival, so their")
print("    knockdown effect should come out positive in a susceptible type")
ok = 0
if len(chk):
    for g, row in chk.iterrows():
        print("    " + f"{g:8s}" + "  ".join(f"{t} {row[t]:+.4f}" for t in targets))
    ok = int((chk[targets].mean(axis=1) > 0).sum())
    print(f"    {ok} of {len(chk)} come out the right way")
    if ok <= len(chk) / 2:
        print("    the sign disagrees with the published knockouts, so this matrix is a negative")
        print("    control result and should not be used to pick a knockdown target.")
    chk.round(5).to_csv(OUT / "direction_check.csv")
else:
    print("    none of Jun, Ddit3 or Atf4 is in the graph, so the check could not run")

summ = mat.copy()
summ.insert(0, "mean_effect", mat[targets].mean(axis=1))
if len(targets) > 1:
    summ.insert(1, "shared", mat[targets].min(axis=1))      # helps in both types, the safest bet
m = summ["mean_effect"].median()
mad = float(np.median(np.abs(summ["mean_effect"] - m))) * 1.4826
summ["z"] = (summ["mean_effect"] - m) / (mad if mad > 0 else 1.0)
summ = summ.sort_values("mean_effect", ascending=False)
summ.index.name = "TF"
summ.round(5).to_csv(OUT / "factor_summary.csv")
print("[6] factors whose knockdown the model expects to help most")
print(summ.head(10).round(4).to_string())

# ---------------------------------------------------------------- 7. figures
def bars(t, stem):
    d = mat[t].dropna().sort_values(ascending=False)
    d = pd.concat([d.head(A.top), d.tail(5)])
    for g in CHECK_TF:
        if g in mat.index and g not in d.index and pd.notna(mat.loc[g, t]):
            d.loc[g] = mat.loc[g, t]
    d = d.sort_values()
    fig, ax = plt.subplots(figsize=(5.0, 0.26 * len(d) + 1.3))
    cols = [BLUE if g in CHECK_TF else (RED if v > 0 else GREY) for g, v in d.items()]
    ax.barh(range(len(d)), d.to_numpy(), color=cols, edgecolor=INK, lw=0.5, height=0.72)
    ax.set_yticks(range(len(d)), d.index, fontsize=8, style="italic")
    for lb, g in zip(ax.get_yticklabels(), d.index):
        if g in CHECK_TF:
            lb.set_color(BLUE)
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_xlabel("change in predicted log2 survival\n(positive: knockdown helps)", fontsize=8)
    ax.set_title(f"{t}, virtual knockdown", fontsize=10)
    ax.tick_params(axis="x", labelsize=7.5)
    for sp in ("top", "right", "left"):
        ax.spines[sp].set_visible(False)
    save(fig, stem)


for t in targets[:4]:
    bars(t, f"k1_effects_{t}")

if len(targets) >= 2:
    a, b = targets[0], targets[1]
    d = mat[[a, b]].dropna()
    fig, ax = plt.subplots(figsize=(4.6, 4.4))
    ax.scatter(d[a], d[b], s=12, color=GREY, edgecolor="none", alpha=0.6, zorder=2)
    top = set(d[a].nlargest(8).index) | set(d[b].nlargest(8).index)
    texts = []
    for g in list(top) + [x for x in CHECK_TF if x in d.index]:
        col = BLUE if g in CHECK_TF else RED
        ax.scatter([d.loc[g, a]], [d.loc[g, b]], s=26, color=col, edgecolor=INK, lw=0.5, zorder=3)
        texts.append(ax.text(d.loc[g, a], d.loc[g, b], g, fontsize=7, color=col))
    if adjust_text is not None and texts:
        adjust_text(texts, ax=ax, expand=(1.15, 1.3),
                    arrowprops=dict(arrowstyle="-", color=GREY, lw=0.5))
    ax.axhline(0, color=INK, lw=0.7)
    ax.axvline(0, color=INK, lw=0.7)
    ax.set_xlabel(f"effect in {a}", fontsize=9)
    ax.set_ylabel(f"effect in {b}", fontsize=9)
    ax.set_title("A factor in the upper right helps both types", fontsize=10)
    ax.tick_params(labelsize=8)
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    save(fig, "k2_compare")

print(f"[7] done. {OUT}")
print("    read direction_check.csv first. If Jun, Ddit3 and Atf4 come out negative, the matrix")
print("    is a negative control result, not a candidate list.")
