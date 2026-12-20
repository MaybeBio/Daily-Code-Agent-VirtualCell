"""Step 15 (Windows, nvrep environment). Transcription factor network figure, in the layout
used for ATF3/CHOP and ATF4/C/EBPgamma regulatory maps.

Chosen transcription factors sit in a band across the middle. Their target genes are drawn above
when they go UP after optic nerve crush in the target RGC type and below when they go DOWN, with
edges from each factor to its targets. Columns separate targets that belong to only one factor
import _paths as _P  # shared folders, see _paths.py
from those shared between factors, and targets are gathered into dashed outlines by functional
group.

Functional groups come from a gene set file if you supply one, otherwise from the shape of the
response over time, which needs no external annotation. To use pathway names instead, download a
mouse gene set collection from MSigDB (for example mh.all.v2024.1.Mm.symbols.gmt for hallmark
sets, or m2.cp.reactome for Reactome) and save it in data/. Any .gmt file in data/ is picked up.

Targets are taken from CollecTRI, kept only when expressed in the target type and significantly
changed after crush, and at most MAX_PER_GROUP of them are drawn per group so the figure stays
readable. Every gene drawn is listed in the accompanying csv.

Outputs (results/15_tf_network/)
    network_<type>.csv          every gene drawn, with its factor, column, direction and statistics
    p1_network_<type>           the figure

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 15_tf_network_figure.py                                  # C36, default factors
    python 15_tf_network_figure.py --type 28_FmidiOFF
    python 15_tf_network_figure.py --type 36_Novel --tfs Ddit3 Jun   # choose the factors yourself
"""
import argparse
import re
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from matplotlib.patches import Ellipse, FancyBboxPatch
from scipy import sparse
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
OUT = ROOT / "results" / "15_tf_network"
OUT.mkdir(parents=True, exist_ok=True)

TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
EARLY = ["12h", "1d", "2d"]
DEFAULT_TYPE = "36_Novel"
DEFAULT_TFS = ["Ddit3", "Jun"]
FDR_MAX = 0.10
MIN_PCT = 0.10              # a target must be detected in this fraction of the type's cells
MAX_PER_GROUP = 6           # genes drawn inside one dashed outline
MIN_PER_GROUP = 3           # smaller clusters are merged, a dashed outline around one gene is noise
MAX_GROUPS_PER_HALF = 3     # dashed outlines above, and the same below, per column
N_TRAJ_CLUSTERS = 3

# factor colours, in the order the factors are given
TF_COLORS = ["#D42A2A", "#7B3FA0", "#1F9E55", "#1F6FB8", "#E08214", "#8C564B"]
UP_FILL, DN_FILL = "#E8554E", "#2E6DB4"
INK, MUTED = "#1A1A1A", "#808080"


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
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem}")


ap = argparse.ArgumentParser()
ap.add_argument("--type", default=DEFAULT_TYPE)
ap.add_argument("--tfs", nargs="+", default=DEFAULT_TFS)
ap.add_argument("--fdr", type=float, default=FDR_MAX)
args = ap.parse_args()
TARGET, TFS = args.type, args.tfs

# ---------------------------------------------------------------- regulons
net_f = DATA / "collectri_mouse.csv"
if not net_f.exists():
    raise SystemExit(f"Missing {net_f}. Run 04_tf_activity.py once to download the CollecTRI network.")
net = pd.read_csv(net_f)
net.columns = [c.lower() for c in net.columns]
wcol = next((c for c in ("weight", "mor", "sign") if c in net.columns), None)
missing = [t for t in TFS if t not in set(net["source"])]
if missing:
    have = sorted(set(net["source"]))
    raise SystemExit(f"No CollecTRI regulon for: {', '.join(missing)}.\n"
                     f"Pick factors that have one, for example "
                     f"{', '.join([x for x in ['Ddit3', 'Jun', 'Jund', 'Atf4', 'Stat3', 'Sox11', 'Creb5'] if x in have])}")
reg = {t: set(net.loc[net["source"] == t, "target"]) for t in TFS}
print(f"[1] factors {', '.join(TFS)}; CollecTRI targets: " + ", ".join(f"{t} {len(reg[t])}" for t in TFS))

# ---------------------------------------------------------------- expression of those targets
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cell2type = lab.set_index("cell")["type"]
want = sorted(set().union(*reg.values()))
by_tp, means = {}, {}
print(f"[2] reading the time course for {len(want)} target genes in {TARGET}")
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = cell2type.reindex(x.obs_names).values
    x = x[x.obs["type"] == TARGET].copy()
    if x.n_obs == 0:
        continue
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    cols = [g for g in want if g in x.var_names]
    M = x[:, cols].X
    M = M.toarray() if sparse.issparse(M) else np.asarray(M)
    by_tp[tp] = pd.DataFrame(M, columns=cols)
    means[tp] = by_tp[tp].mean(0)
    print(f"    {tp:8s} {x.n_obs:5,d} cells")
    del x, M

have_early = [t for t in EARLY if t in by_tp]
if "control" not in by_tp or not have_early:
    raise SystemExit("Need control and at least one early timepoint for this type.")
ctrl = by_tp["control"]
early = pd.concat([by_tp[t] for t in have_early])
genes = list(ctrl.columns)
EPS = 0.05
lfc = np.log2((early.mean(0) + EPS) / (ctrl.mean(0) + EPS))
pct = pd.concat([ctrl, early]).gt(0).mean(0)
pv = []
cv, ev = ctrl.to_numpy(), early.to_numpy()
for i in range(cv.shape[1]):
    a, b = cv[:, i], ev[:, i]
    pv.append(1.0 if (a.max() == a.min() and b.max() == b.min() and a.max() == b.max())
              else mannwhitneyu(b, a, alternative="two-sided").pvalue)
stat = pd.DataFrame({"gene": genes, "lfc": lfc.reindex(genes).to_numpy(),
                     "pct": pct.reindex(genes).to_numpy(), "p": pv})
stat["fdr"] = multipletests(stat.p, method="fdr_bh")[1]
sel = stat[(stat.fdr < args.fdr) & (stat.pct >= MIN_PCT) & (stat.lfc.abs() > 0.15)].copy()
print(f"[3] {len(sel)} of {len(stat)} targets change significantly after crush in {TARGET}")

# ---------------------------------------------------------------- columns and groups
def column_of(g):
    owners = [t for t in TFS if g in reg[t]]
    return "common" if len(owners) > 1 else owners[0]


sel["column"] = [column_of(g) for g in sel.gene]
sel["direction"] = np.where(sel.lfc > 0, "up", "down")

gmt = sorted(DATA.glob("*.gmt"))
gset = {}
if gmt:
    for line in gmt[0].read_text().splitlines():
        parts = line.rstrip("\n").split("\t")
        if len(parts) > 2:
            gset[parts[0]] = set(parts[2:])
    print(f"[4] gene sets from {gmt[0].name}: {len(gset)}")
else:
    print("[4] no .gmt in data/, grouping targets by the shape of their response over time instead.\n"
          "    For pathway names, save an MSigDB mouse .gmt in data/ and re-run.")

tps = [t for t in TIMEPOINTS if t in means]
prof = pd.DataFrame({t: means[t] for t in tps}).reindex(sel.gene)
prof = prof.sub(prof.mean(1), axis=0).div(prof.std(1).replace(0, np.nan), axis=0).fillna(0)


def pretty(name):
    s = name.replace("HALLMARK_", "").replace("REACTOME_", "").replace("KEGG_", "").replace("_", " ")
    return s.title() if s.isupper() else s


def traj_label(sub, direction):
    """Describe a cluster by when its response is strongest, in the direction it moves."""
    m = prof.loc[sub].mean(0)
    post = m.drop("control", errors="ignore")
    if direction == "up":
        return f"peak at {post.idxmax()}" if len(post) else "induced"
    return f"lowest at {post.idxmin()}" if len(post) else "reduced"


def group_genes(sub, direction):
    """Return [(label, [genes])] for one column and direction."""
    sub = sub.sort_values("lfc", key=np.abs, ascending=False)
    if gset:
        used, out = set(), []
        scored = sorted(gset.items(), key=lambda kv: -len(set(sub.gene) & kv[1]))
        for name, members in scored:
            hit = [g for g in sub.gene if g in members and g not in used]
            if len(hit) >= 3:
                out.append((pretty(name), hit[:MAX_PER_GROUP]))
                used.update(hit[:MAX_PER_GROUP])
            if len(out) >= MAX_GROUPS_PER_HALF:
                break
        rest = [g for g in sub.gene if g not in used]
        if rest and len(out) < MAX_GROUPS_PER_HALF:
            out.append(("other targets", rest[:MAX_PER_GROUP]))
        return out
    if len(sub) <= MAX_PER_GROUP:
        return [(traj_label(list(sub.gene), direction), list(sub.gene))] if len(sub) else []
    from scipy.cluster.hierarchy import fcluster, linkage
    k = min(MAX_GROUPS_PER_HALF, max(2, len(sub) // MAX_PER_GROUP + 1), len(sub) - 1)
    Z = linkage(prof.loc[sub.gene].to_numpy(), method="ward")
    cl = pd.Series(fcluster(Z, t=k, criterion="maxclust"), index=list(sub.gene))
    groups = [list(cl.index[cl == c])[:MAX_PER_GROUP] for c in cl.value_counts().index]
    # a dashed outline around one or two genes reads as noise, so fold the small clusters into
    # the largest one that still has room, and only keep a leftover group if it is big enough
    big = [g for g in groups if len(g) >= MIN_PER_GROUP]
    small = [x for g in groups if len(g) < MIN_PER_GROUP for x in g]
    for g in big:
        while small and len(g) < MAX_PER_GROUP:
            g.append(small.pop(0))
    if len(small) >= MIN_PER_GROUP:
        big.append(small[:MAX_PER_GROUP])
    if not big:
        big = [sub.gene.tolist()[:MAX_PER_GROUP]]
    big = big[:MAX_GROUPS_PER_HALF]
    out, seen = [], {}
    for gl in big:
        lbl = traj_label(gl, direction)
        seen[lbl] = seen.get(lbl, 0) + 1
        if seen[lbl] > 1:                       # keep labels distinct within a column
            m = prof.loc[gl].mean(0).drop("control", errors="ignore")
            lbl = f"{lbl}, {'slower' if m.idxmax() in m.index[-3:] else 'sharper'}"
        out.append((lbl, gl))
    return out


layout = {}
for col in TFS + ["common"]:
    for d in ("up", "down"):
        sub = sel[(sel.column == col) & (sel.direction == d)]
        layout[(col, d)] = group_genes(sub, d) if len(sub) else []

rows = []
for (col, d), groups in layout.items():
    for gname, gl in groups:
        for g in gl:
            r = sel[sel.gene == g].iloc[0]
            rows.append({"gene": g, "factor": col, "direction": d, "group": gname,
                         "lfc": round(r.lfc, 3), "fdr": float(f"{r.fdr:.3g}"), "pct": round(r.pct, 3)})
pd.DataFrame(rows).to_csv(OUT / f"network_{TARGET}.csv", index=False)
print(f"[5] {len(rows)} genes drawn; full list in network_{TARGET}.csv")

# ---------------------------------------------------------------- draw
order = [TFS[0], "common", TFS[1]] if len(TFS) == 2 else TFS + ["common"]
ncol = len(order)
COLW = 10.0
GAP = 1.1            # vertical gap between one group outline and the next
LABEL_H = 1.0        # room reserved for a group label
BAND = 2.0           # clearance between the factor band and the first group


def ring_positions(cx, cy, n, rx, ry):
    if n == 1:
        return [(cx, cy)]
    if n == 2:
        return [(cx - rx * 0.42, cy), (cx + rx * 0.42, cy)]
    inner = 1 if n >= 6 else 0
    k = n - inner
    return ([(cx, cy)] if inner else []) + [
        (cx + rx * 0.60 * np.cos(2 * np.pi * i / k + 0.5),
         cy + ry * 0.60 * np.sin(2 * np.pi * i / k + 0.5)) for i in range(k)]


def group_size(n):
    """half-width and half-height of the dashed outline for n genes"""
    if n <= 2:
        return 1.9, 1.15
    r = 1.25 + 0.17 * n
    return r * 1.08, r * 0.92


# pass 1, measure how far each column reaches above and below the factor band
extent = {}
for col in order:
    for d in ("up", "down"):
        y = BAND
        for _, gl in layout.get((col, d), []):
            _, ry = group_size(len(gl))
            y += ry * 2 + LABEL_H + GAP
        extent[(col, d)] = y
TOP = max([extent[(c, "up")] for c in order] + [BAND]) + 0.6
BOT = max([extent[(c, "down")] for c in order] + [BAND]) + 0.6

fig_h = max(6.5, min(13.5, (TOP + BOT) * 0.44))
fig, ax = plt.subplots(figsize=(2.55 * ncol + 1.2, fig_h))
ax.set_xlim(0, COLW * ncol)
ax.set_ylim(-BOT - 1.0, TOP + 2.2)
ax.axis("off")

tf_xy, tf_col = {}, {}
for i, t in enumerate(TFS):
    tf_xy[t] = ((order.index(t) + 0.5) * COLW, 0.0)
    tf_col[t] = TF_COLORS[i % len(TF_COLORS)]

# pass 2, place the genes
placed, outlines = [], []
for ci, col in enumerate(order):
    cx = ci * COLW + COLW / 2
    for d, sgn in (("up", 1), ("down", -1)):
        y = BAND
        for gname, gl in layout.get((col, d), []):
            rx, ry = group_size(len(gl))
            cy = sgn * (y + ry)
            outlines.append((cx, cy, rx, ry, gname, sgn))
            for (px, py), g in zip(ring_positions(cx, cy, len(gl), rx, ry), gl):
                placed.append((px, py, g, d))
            y += ry * 2 + LABEL_H + GAP

for px, py, g, d in placed:                       # edges first, so nodes sit on top
    for t in [t for t in TFS if g in reg[t]]:
        tx, ty = tf_xy[t]
        ax.plot([tx, px], [ty, py], color=tf_col[t], lw=0.45, alpha=0.38, zorder=0)

for cx, cy, rx, ry, gname, sgn in outlines:
    ax.add_patch(Ellipse((cx, cy), rx * 2, ry * 2, fill=False, ls=(0, (4, 3)), ec="#555555", lw=0.9, zorder=1))
    ax.text(cx, cy + sgn * (ry + 0.30), gname, fontsize=7.2, ha="center",
            va="bottom" if sgn > 0 else "top", color=INK, zorder=5)

for px, py, g, d in placed:
    ax.scatter([px], [py], s=225, c=UP_FILL if d == "up" else DN_FILL,
               edgecolors="white", linewidths=1.0, zorder=3)
    ax.text(px, py, g, fontsize=5.8, ha="center", va="center", color="white", zorder=4)

for t in TFS:
    tx, ty = tf_xy[t]
    ax.add_patch(FancyBboxPatch((tx - 1.25, ty - 0.45), 2.5, 0.9, boxstyle="round,pad=0.06",
                                fc=tf_col[t], ec="white", lw=1.2, zorder=6))
    ax.text(tx, ty, t, fontsize=10.5, ha="center", va="center", color="white", zorder=7)

ax.plot([0.3, COLW * ncol - 0.3], [0, 0], color="#CCCCCC", lw=0.8, ls=(0, (6, 4)), zorder=0)
hdr = TOP + 1.0
for ci, col in enumerate(order):
    x0 = ci * COLW
    ax.add_patch(plt.Rectangle((x0 + 0.3, hdr), COLW - 0.6, 0.85, fc="#DCDCDC", ec="none", zorder=2))
    ax.text(x0 + COLW / 2, hdr + 0.42, "Common" if col == "common" else col,
            fontsize=10, ha="center", va="center", color=INK, zorder=3)
ax.text(COLW * ncol - 0.5, TOP + 0.45, "Up after crush", fontsize=9, ha="right", va="top", color=UP_FILL)
ax.text(COLW * ncol - 0.5, -BOT - 0.45, "Down after crush", fontsize=9, ha="right", va="bottom", color=DN_FILL)
ax.add_patch(plt.Rectangle((0.15, -BOT - 0.75), COLW * ncol - 0.3, TOP + BOT + 1.5, fill=False,
                           ec="#BBBBBB", lw=0.9, zorder=1))
ax.set_title(f"Targets of {' and '.join(TFS)} changing after optic nerve crush in {TARGET}",
             fontsize=11, pad=10)
save(fig, f"p1_network_{TARGET}")
print(f"\n[6] figure in {OUT}")
