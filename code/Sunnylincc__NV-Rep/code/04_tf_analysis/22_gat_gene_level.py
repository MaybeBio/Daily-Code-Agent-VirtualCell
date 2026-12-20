"""Step 22 (Windows, nvrep environment). scGPT embeddings and a graph attention network, with the
prediction moved from types to genes, which is where this dataset has enough labels to learn.

What changed and why
  Steps 18 to 21 asked the model to predict the survival of an RGC type. There are 43 types, so
  there are 43 labels, and no amount of tuning makes that enough. This step asks a different
  question with the same data and the same two tools.

      For each transcription factor, how strongly is it associated with vulnerability?

  That association is already measured in step 16 as rho, the Spearman correlation between how much
  a factor is induced in a type and how well that type survives. A negative rho means the factor is
  induced hardest in the types that die. Every factor has its own rho, so there are now well over a
  thousand labels instead of 43.

  The model has to predict a factor's rho from what it is and where it sits in the regulatory
  network, never from the per-type profile that defines rho. If it succeeds on factors it has never
  seen, then gene identity and network position really do carry information about vulnerability,
  and that is a result worth reporting.

What is deliberately kept out of the features
  rho is the correlation between a factor's per-type induction vector and a fixed survival vector.
  Hand the model that per-type vector and a linear layer reproduces rho exactly, which would be
  leakage dressed up as prediction. So every feature here is averaged over types, namely how far
  the factor moves after injury overall, the shape of its time course, how widely it is expressed,
  and how it sits in the network. The per-type profile never enters.

Held out genes, by family
  Klf2 and Klf13 share a DNA binding domain and a scGPT neighbourhood, so putting one in training
  and the other in test would let the model recognise the family rather than learn anything. Whole
  families are held out together, by symbol prefix.

Four configurations, the same comparison logic as step 19
    full            scGPT embedding, on the real network
    no_embedding    the same network, without scGPT
    shuffled_graph  scGPT embedding, edges rewired at random with degrees preserved
    ridge           linear model on the same features, no network at all

Outputs (results/22_gat_gene_level/)
    benchmark.csv              held out correlation for each configuration
    predictions.csv            observed and predicted rho for every factor, with the fold it was
                               held out in
    nominated_factors.csv      factors whose own data is too sparse to measure rho directly, with
                               the value the model predicts for them
    g1_scatter                 predicted against observed rho on held out genes
    g2_nominated               the factors the model nominates that the data could not score

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 22_gat_gene_level.py --quick
    python 22_gat_gene_level.py --emb scgpt_brain --repeats 3 --permute 20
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
ap.add_argument("--emb", default="auto")
ap.add_argument("--configs", nargs="+", default=["full", "no_embedding", "shuffled_graph", "ridge"])
ap.add_argument("--repeats", type=int, default=3)
ap.add_argument("--permute", type=int, default=0)
ap.add_argument("--folds", type=int, default=5)
ap.add_argument("--epochs", type=int, default=300)
ap.add_argument("--max-targets", type=int, default=1200)
ap.add_argument("--emb-dim", type=int, default=64)
ap.add_argument("--min-types", type=int, default=20,
                help="a factor needs rho from at least this many types to be used as a label")
ap.add_argument("--device", default="auto", choices=["auto", "cpu", "cuda"])
ap.add_argument("--quick", action="store_true")
A = ap.parse_args()
if A.quick:
    for k, v in dict(repeats=1, epochs=120, folds=3, max_targets=600,
                     configs=["full", "no_embedding", "ridge"]).items():
        if getattr(A, k) == ap.get_default(k):
            setattr(A, k, v)

ROOT = Path(A.root)
DATA, PROC = ROOT / "data", ROOT / "data" / "processed"
S14 = ROOT / "results" / "14_injury_tfs_strict"
S16 = ROOT / "results" / "16_candidate_figures"
S23 = ROOT / "results" / "23_association_scan"
OUT = ROOT / "results" / "22_gat_gene_level"
OUT.mkdir(parents=True, exist_ok=True)
HEADS, HID, LAYERS, KNN, DROP = 4, 24, 2, 3, 0.2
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


# ---------------------------------------------------------------- 1. the label
print("[1] reading the label")
# Step 23 measures rho for every transcription factor, step 16 only for the handful it plotted,
# so step 23 is used whenever it has been run. With only a few dozen labels there is nothing here
# for a model to learn.
iv = S23 / "association_all_TFs.csv"
col = "rho_induction"
if not iv.exists():
    iv, col = S16 / "induction_vs_survival.csv", "rho_induction_vs_survival"
    if not iv.exists():
        raise SystemExit("run 23_association_scan.py first (or 16_candidate_figures.py)")
    print(f"    [!] using {iv.name}, which covers only the plotted candidates. Run step 23 for the "
          f"full set of factors")
lab = pd.read_csv(iv).set_index("TF")
lab = lab.rename(columns={col: "rho_induction_vs_survival"})
lab = lab[lab["rho_induction_vs_survival"].notna()]
if "n_types" in lab.columns:
    lab = lab[lab["n_types"] >= A.min_types]
print(f"    {len(lab):,} factors have a measured rho, from {iv.name}")

mean_df = pd.read_csv(PROC / "pseudobulk_mean.csv.gz", index_col=0, header=[0, 1])
mean_df.columns = pd.MultiIndex.from_tuples([(str(a), str(b)) for a, b in mean_df.columns])
TPS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
have_tp = [t for t in TPS if t in set(mean_df.columns.get_level_values(1))]
genes_all = mean_df.index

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
print(f"    embedding {emb_src}")

tfl = pd.read_csv(S14 / "tf_list_used.csv")
tf_set = {str(s) for s in tfl[("symbol" if "symbol" in tfl.columns else tfl.columns[0])]}

# ---------------------------------------------------------------- 2. the graph
print("[2] building the graph")
ct = pd.read_csv(DATA / "collectri_mouse.csv")
sc_, tg_ = ("source", "target") if "source" in ct.columns else (ct.columns[0], ct.columns[1])
ct = ct[[sc_, tg_]].astype(str).drop_duplicates()
ct.columns = ["source", "target"]
expressed = set(genes_all)
# Every factor with a label is a node. Targets are added so a factor can be described by what it
# regulates, which is the whole point of putting a network here.
# Every expressed transcription factor is a node, not only the ones with a usable rho. The ones
# without a label are what the model is asked to place at the end.
tf_nodes = sorted(((set(lab.index) | tf_set) & expressed))
var_all = mean_df.std(axis=1).fillna(0)
link = ct[ct["source"].isin(tf_nodes) & ct["target"].isin(expressed)]
cand = pd.Index(sorted(set(link["target"]) - set(tf_nodes)))
nodes = pd.Index(tf_nodes + list(var_all.reindex(cand).fillna(0)
                                 .sort_values(ascending=False).index[:A.max_targets]))
nid = {g: i for i, g in enumerate(nodes)}
N = len(nodes)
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
EDGE = torch.tensor(np.vstack([src + list(range(N)), dst + list(range(N))]),
                    dtype=torch.long).to(DEV)
outdeg = np.zeros(N); np.add.at(outdeg, np.array(s0), 1.0)
indeg = np.zeros(N); np.add.at(indeg, np.array(d0), 1.0)
print(f"    {N:,} nodes, {len(tf_nodes):,} of them labelled factors, {EDGE.shape[1]:,} edges")

# ---------------------------------------------------------------- 3. features, with no leakage
# rho is built from the per-type induction vector, so that vector is never a feature. Everything
# below is averaged over types or describes the gene itself.
print("[3] building features")
ctrl_cols = [c for c in mean_df.columns if c[1] == "control"]
tp_mean = pd.DataFrame({t: mean_df.xs(t, axis=1, level=1).mean(axis=1) for t in have_tp})
tp_mean = tp_mean.reindex(nodes).fillna(0.0)
lvl = tp_mean.to_numpy(np.float32)
ctrl_lvl = lvl[:, have_tp.index("control")] if "control" in have_tp else lvl[:, 0]
with np.errstate(divide="ignore", invalid="ignore"):
    traj = np.log2((lvl + 0.05) / (ctrl_lvl[:, None] + 0.05))        # time course shape, all types
feats = {
    "control_level": ctrl_lvl,
    "max_induction": np.nan_to_num(traj).max(1),
    "min_induction": np.nan_to_num(traj).min(1),
    "late_vs_early": np.nan_to_num(traj)[:, -1] - np.nan_to_num(traj)[:, 1 if traj.shape[1] > 1 else 0],
    "spread_across_types": np.nan_to_num(mean_df.reindex(nodes).std(axis=1).to_numpy(np.float32)),
    "breadth": np.nan_to_num((mean_df.reindex(nodes) > 0.05).mean(axis=1).to_numpy(np.float32)),
    "log_out_degree": np.log1p(outdeg),
    "log_in_degree": np.log1p(indeg),
}
for i, t in enumerate(have_tp):
    feats[f"traj_{t}"] = np.nan_to_num(traj)[:, i]
Xf = np.vstack([feats[k] for k in feats]).T.astype(np.float32)
Xf = (Xf - Xf.mean(0)) / (Xf.std(0) + 1e-8)
Estat = np.zeros((N, 0), np.float32) if E is None else \
    np.nan_to_num(pd.DataFrame(E, index=emb_syms).reindex(nodes).to_numpy(np.float32))
if Estat.shape[1] > A.emb_dim > 0:
    Z = Estat - Estat.mean(0, keepdims=True)
    U, S, _ = np.linalg.svd(Z, full_matrices=False)
    Estat = (U[:, :A.emb_dim] * S[:A.emb_dim]).astype(np.float32)
    Estat = Estat / (Estat.std(0, keepdims=True) + 1e-8)
print(f"    {Xf.shape[1]} expression and network features, {Estat.shape[1]} embedding dimensions")

y = np.full(N, np.nan, np.float32)
for g, v in lab["rho_induction_vs_survival"].items():
    if g in nid:
        y[nid[g]] = v
labelled = np.where(~np.isnan(y))[0]
print(f"    {len(labelled):,} labelled nodes, rho from {np.nanmin(y):+.2f} to {np.nanmax(y):+.2f}")

XF = torch.tensor(Xf).to(DEV)
XE = torch.tensor(Estat).to(DEV)
YT = torch.tensor(np.nan_to_num(y)).to(DEV)


def family(sym):
    """Klf2 and Klf13 belong to one family, so they are held out together."""
    m = re.match(r"^([A-Za-z]+?)\d*[a-z]?$", sym)
    return (m.group(1) if m else sym).lower()


fam = np.array([family(g) for g in nodes])


def shuffled_edges(seed):
    g = np.random.default_rng(seed)
    s = EDGE[0].cpu().numpy().copy()
    d = EDGE[1].cpu().numpy().copy()
    keep = s != d
    d[keep] = g.permutation(d[keep])
    return torch.tensor(np.vstack([s, d]), dtype=torch.long).to(DEV)


# ---------------------------------------------------------------- 4. model
def seg_softmax(e, index, n):
    m = torch.full((n, e.shape[1]), -1e30, device=e.device)
    m = m.scatter_reduce(0, index.view(-1, 1).expand_as(e), e, "amax", include_self=True)
    a = torch.exp(e - m[index])
    s = torch.zeros((n, e.shape[1]), device=e.device).index_add(0, index, a)
    return a / (s[index] + 1e-16)


class GATv2(nn.Module):
    def __init__(self, fin, fout, heads):
        super().__init__()
        self.h, self.f = heads, fout
        self.wl = nn.Linear(fin, heads * fout, bias=False)
        self.wr = nn.Linear(fin, heads * fout, bias=False)
        self.a = nn.Parameter(torch.empty(1, heads, fout))
        self.ar = nn.Parameter(torch.empty(1, heads, fout))
        nn.init.xavier_uniform_(self.a)
        nn.init.xavier_uniform_(self.ar)

    def forward(self, x, edge):
        n = x.shape[0]
        s, d = edge[0], edge[1]
        hl = self.wl(x).view(n, self.h, self.f)
        hr = self.wr(x).view(n, self.h, self.f)
        sl = (torch.nn.functional.leaky_relu(hl, 0.2) * self.a).sum(-1)
        sr = (torch.nn.functional.leaky_relu(hr, 0.2) * self.ar).sum(-1)
        al = seg_softmax(sl[s] + sr[d], d, n)
        out = torch.zeros(n, self.h, self.f, device=x.device) \
            .index_add(0, d, hl[s] * al.unsqueeze(-1))
        return out.reshape(n, self.h * self.f)


class Net(nn.Module):
    """One node per gene, one number out per gene. The skip connection keeps a gene's own features
    reachable, so the network adds context rather than replacing what the gene itself says."""

    def __init__(self, fin):
        super().__init__()
        self.inp = nn.Linear(fin, HID * HEADS)
        self.g = nn.ModuleList([GATv2(HID * HEADS, HID, HEADS) for _ in range(LAYERS)])
        self.norm = nn.ModuleList([nn.LayerNorm(HID * HEADS) for _ in range(LAYERS)])
        self.drop = nn.Dropout(DROP)
        self.head = nn.Sequential(nn.Linear(2 * HID * HEADS, 64), nn.ReLU(), nn.Dropout(DROP),
                                  nn.Linear(64, 1))

    def forward(self, x, edge):
        h0 = torch.nn.functional.elu(self.inp(x))
        h = h0
        for i, g in enumerate(self.g):
            h = torch.nn.functional.elu(self.norm[i](g(h, edge)))
            h = self.drop(h)
        return self.head(torch.cat([h, h0], -1)).squeeze(-1)


def make_x(use_emb):
    return torch.cat([XE, XF], -1) if (use_emb and XE.shape[1]) else XF


def run_once(cfg, seed, yv):
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    fams = sorted(set(fam[labelled]))
    rng.shuffle(fams)
    fold_of = {f: i % A.folds for i, f in enumerate(fams)}
    use_emb = cfg != "no_embedding"
    edge = shuffled_edges(seed) if cfg == "shuffled_graph" else EDGE
    X = make_x(use_emb)
    pred = np.full(N, np.nan)
    for f in range(A.folds):
        te = np.array([i for i in labelled if fold_of[fam[i]] == f])
        trall = [i for i in labelled if fold_of[fam[i]] != f]
        va = np.array(trall[::6])
        tr = np.array([i for i in trall if i not in set(va.tolist())])
        if cfg == "ridge":
            Xt = X[tr].cpu().numpy(); Xv = X[te].cpu().numpy()
            w = np.linalg.solve(Xt.T @ Xt + 10.0 * np.eye(Xt.shape[1]),
                                Xt.T @ (yv[tr] - yv[tr].mean()))
            pred[te] = Xv @ w + yv[tr].mean()
            continue
        net = Net(X.shape[1]).to(DEV)
        opt = torch.optim.AdamW(net.parameters(), lr=5e-3, weight_decay=1e-3)
        yt = torch.tensor(yv).to(DEV)
        best, best_state = np.inf, None
        tr_t = torch.tensor(tr).to(DEV)
        va_t = torch.tensor(va).to(DEV)
        for ep in range(A.epochs):
            net.train()
            opt.zero_grad()
            out = net(X, edge)
            loss = torch.nn.functional.smooth_l1_loss(out[tr_t], yt[tr_t])
            loss.backward()
            nn.utils.clip_grad_norm_(net.parameters(), 2.0)
            opt.step()
            if ep % 5 == 0:
                net.eval()
                with torch.no_grad():
                    v = float(((net(X, edge)[va_t] - yt[va_t]) ** 2).mean())
                if v < best:
                    best, best_state = v, {k: t.clone() for k, t in net.state_dict().items()}
        if best_state:
            net.load_state_dict(best_state)
        net.eval()
        with torch.no_grad():
            pred[te] = net(X, edge).cpu().numpy()[te]
    r = spearmanr(pred[labelled], yv[labelled])
    return float(r.statistic), pred


# ---------------------------------------------------------------- 5. benchmark
print(f"[4] benchmark on held out gene families, {A.repeats} seed(s), running on {DEV.type}")
rows, preds = [], {}
for cfg in A.configs:
    t0 = time.time()
    vals, keep = [], None
    for r in range(A.repeats):
        v, p = run_once(cfg, 100 + r, y)
        vals.append(v)
        if r == 0:
            keep = p
    preds[cfg] = keep
    rows.append({"config": cfg, "mean_rho": float(np.mean(vals)),
                 "sd": float(np.std(vals, ddof=1)) if len(vals) > 1 else np.nan,
                 "n_seeds": len(vals), "values": " ".join(f"{v:+.3f}" for v in vals),
                 "minutes": round((time.time() - t0) / 60, 1)})
    print(f"    {cfg:16s} rho {rows[-1]['mean_rho']:+.3f}"
          + (f" +- {rows[-1]['sd']:.3f}" if len(vals) > 1 else "")
          + f"   {rows[-1]['minutes']:.1f} min")
bench = pd.DataFrame(rows)

null = None
if A.permute > 0:
    main = A.configs[0]
    print(f"[5] label permutation, {A.permute} shuffles of {main}")
    rng = np.random.default_rng(7)
    vals = []
    for i in range(A.permute):
        yv = y.copy()
        yv[labelled] = rng.permutation(yv[labelled])
        v, _ = run_once(main, 500 + i, yv)
        vals.append(v)
        print(f"    {i + 1:3d}/{A.permute}  rho {v:+.3f}")
    null = np.array(vals)
    real = float(bench.loc[bench.config == main, "mean_rho"].iloc[0])
    pval = (1 + int((null >= real).sum())) / (1 + len(null))
    print(f"    real {real:+.3f}, null mean {null.mean():+.3f}, "
          f"null 95th percentile {np.percentile(null, 95):+.3f}, empirical P {pval:.3f}")
    bench.loc[bench.config == main, "permutation_P"] = pval
    pd.DataFrame({"shuffle": range(1, len(null) + 1), "rho": null}).to_csv(
        OUT / "permutation.csv", index=False)
bench.round(4).to_csv(OUT / "benchmark.csv", index=False)

main = A.configs[0]
pr = pd.DataFrame({"TF": nodes[labelled], "observed_rho": y[labelled],
                   "predicted_rho": preds[main][labelled]})
pr["abs_error"] = (pr.observed_rho - pr.predicted_rho).abs()
pr.round(4).sort_values("predicted_rho").to_csv(OUT / "predictions.csv", index=False)

# ---------------------------------------------------------------- 6. what the data could not score
# Factors whose own measurement is too sparse for a reliable rho. The model can still place them,
# which is the practical reason to put a network and a pretrained embedding on this problem.
def fit_all(cfg, seed):
    """Train on every labelled factor and predict for all nodes, including the unlabelled ones."""
    rng = np.random.default_rng(seed)
    torch.manual_seed(seed)
    use_emb = cfg != "no_embedding"
    edge = shuffled_edges(seed) if cfg == "shuffled_graph" else EDGE
    X = make_x(use_emb)
    idx = list(labelled)
    rng.shuffle(idx)
    va = torch.tensor(np.array(idx[::6])).to(DEV)
    tr = torch.tensor(np.array([i for i in idx if i not in set(idx[::6])])).to(DEV)
    yt = torch.tensor(np.nan_to_num(y)).to(DEV)
    net = Net(X.shape[1]).to(DEV)
    opt = torch.optim.AdamW(net.parameters(), lr=5e-3, weight_decay=1e-3)
    best, best_state = np.inf, None
    for ep in range(A.epochs):
        net.train()
        opt.zero_grad()
        torch.nn.functional.smooth_l1_loss(net(X, edge)[tr], yt[tr]).backward()
        nn.utils.clip_grad_norm_(net.parameters(), 2.0)
        opt.step()
        if ep % 5 == 0:
            net.eval()
            with torch.no_grad():
                v = float(((net(X, edge)[va] - yt[va]) ** 2).mean())
            if v < best:
                best, best_state = v, {k: t.clone() for k, t in net.state_dict().items()}
    if best_state:
        net.load_state_dict(best_state)
    net.eval()
    with torch.no_grad():
        return net(X, edge).cpu().numpy()


unlab = [i for i in range(N) if np.isnan(y[i]) and nodes[i] in tf_set]
nominated = pd.DataFrame()
if unlab and main != "ridge":
    net_pred = fit_all(main, 999)
    nominated = pd.DataFrame({"TF": nodes[unlab], "predicted_rho": net_pred[unlab]}) \
        .dropna().sort_values("predicted_rho")
    nominated.round(4).to_csv(OUT / "nominated_factors.csv", index=False)
    print(f"[6] {len(nominated):,} factors had no reliable rho; the model places them, "
          f"most vulnerability associated first")
    print(nominated.head(10).round(3).to_string(index=False))

# ---------------------------------------------------------------- 7. figures
fig, ax = plt.subplots(figsize=(4.4, 4.2))
ax.scatter(pr.observed_rho, pr.predicted_rho, s=10, color=GREY, edgecolor="none", alpha=0.6)
lo = float(min(pr.observed_rho.min(), pr.predicted_rho.min())) - 0.05
hi = float(max(pr.observed_rho.max(), pr.predicted_rho.max())) + 0.05
ax.plot([lo, hi], [lo, hi], color=BLUE, lw=1.0, ls="--")
ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
r = spearmanr(pr.observed_rho, pr.predicted_rho)
ax.set_xlabel("observed rho, induction against survival", fontsize=9)
ax.set_ylabel("predicted from identity and network", fontsize=9)
ax.set_title(f"held out gene families, rho {r.statistic:+.2f}, P {r.pvalue:.1e}", fontsize=10)
ax.tick_params(labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "g1_scatter")

fig, ax = plt.subplots(figsize=(1.5 * len(bench) + 1.4, 3.8))
x = np.arange(len(bench))
ax.bar(x, bench["mean_rho"], color=[RED if c == main else GREY for c in bench.config],
       edgecolor=INK, lw=0.6, width=0.6, zorder=3)
if bench["sd"].notna().any():
    ax.errorbar(x, bench["mean_rho"], yerr=bench["sd"].fillna(0), fmt="none", ecolor=INK,
                elinewidth=0.8, capsize=3, zorder=4)
if null is not None:
    ax.axhline(float(np.percentile(null, 95)), color=BLUE, lw=0.9, ls="--")
    ax.text(len(bench) - 0.4, float(np.percentile(null, 95)), " shuffled labels,\n 95th percentile",
            fontsize=7, color=BLUE, va="center")
ax.axhline(0, color=INK, lw=0.8)
ax.set_xticks(x, bench.config, fontsize=8)
ax.set_ylabel("held out rho across gene families", fontsize=9)
ax.set_title("Can a factor's vulnerability association be predicted\nfrom what it is and where it sits?",
             fontsize=10)
ax.tick_params(axis="y", labelsize=8)
for s in ("top", "right"):
    ax.spines[s].set_visible(False)
save(fig, "g2_benchmark")

if len(nominated):
    d = nominated.head(20).iloc[::-1]
    fig, ax = plt.subplots(figsize=(4.4, 0.26 * len(d) + 1.2))
    ax.barh(range(len(d)), d.predicted_rho, color=RED, edgecolor=INK, lw=0.5, height=0.72)
    ax.set_yticks(range(len(d)), d.TF, fontsize=8, style="italic")
    ax.axvline(0, color=INK, lw=0.8)
    ax.set_xlabel("predicted rho (negative: associated with vulnerability)", fontsize=8)
    ax.set_title("Factors the data could not score, placed by the model", fontsize=10)
    ax.tick_params(axis="x", labelsize=7.5)
    for s in ("top", "right", "left"):
        ax.spines[s].set_visible(False)
    save(fig, "g3_nominated")

print(f"[7] done. {OUT}")
print("    the result is the gap between full and the other configurations. scGPT earns its place")
print("    only if full beats no_embedding, and the network only if full beats shuffled_graph.")
