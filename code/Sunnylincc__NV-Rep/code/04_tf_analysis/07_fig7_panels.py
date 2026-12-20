"""Step 7. Figure 7 panels (all text Arial, PNG + PDF).

Panels
  b  heatmap        TF activity across all RGC types, types ordered by survival, survival bar on top
  b2 bubble         same layout; colour = TF activity, size = % of cells expressing the TF mRNA
  d  evidence       candidate TFs x lines of evidence (all methods that have been run)
  e  network        candidate TFs -> their targets among the top NV-Rep genes of Fig. 6,
                    with a hypergeometric test for over-representation
  f  time course    TF activity over the 7 timepoints after optic nerve crush, low- vs
                    high-survival thirds of RGC types (mean +/- s.e.m. across types)

TF activity uses the step 4 network (CollecTRI) so the panels match the step 4 figures.
TF list: candidates from step 4 plus step 5 (edit EXTRA_TFS / TF_LIST below).

Inputs (made by earlier steps; missing optional inputs are skipped)
  data/processed/*, data/h5ad/*, data/collectri_mouse.csv
  results/04_tf_activity, 04t_trrust_mouse, 05_rgc_regulons, 05b_sensitivity,
  05c_all_timepoints, 06_pyscenic
  Fig. 6 gene ranking (FIG6_RANKING below)
  optional: data/lab_screen.csv with columns  gene, direction  (direction = pro_death or pro_survival)
Outputs  results/07_fig7/

Usage (PowerShell):
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 07_fig7_panels.py
"""
import _paths as _P  # shared folders, see _paths.py
import os
import re
import warnings
from pathlib import Path

os.environ.setdefault("LOKY_MAX_CPU_COUNT", "4")

import anndata as ad
import decoupler as dc
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scanpy as sc
from matplotlib import font_manager
from matplotlib.colors import LinearSegmentedColormap, TwoSlopeNorm
from matplotlib.lines import Line2D
from scipy import sparse
from scipy.stats import hypergeom

warnings.filterwarnings("ignore")

ROOT = _P.ROOT
DATA = ROOT / "data"
PROC = DATA / "processed"
RESULTS = ROOT / "results"
OUT = RESULTS / "07_fig7"
OUT.mkdir(parents=True, exist_ok=True)
FIG6_RANKING = _P.RANKING_CSV

TF_LIST = None            # e.g. ["Hdac1", "Meis2", "Klf6", "Atf2"]; None = automatic (step 4 + step 5 candidates)
EXTRA_TFS = []            # TFs to add to the automatic list
N_NVREP = 50              # top NV-Rep genes per direction used for the enrichment test
N_DRAW = 25               # at most this many connected genes per direction are drawn
SUS, RES = ["28_FmidiOFF", "36_Novel"], ["33_M1", "43_AlphaONS"]
FIG6 = SUS + RES
TIMEPOINTS = ["control", "12h", "1d", "2d", "4d", "1w", "2w"]
TP_LABEL = ["Ctrl", "12 h", "1 d", "2 d", "4 d", "1 wk", "2 wk"]
MIN_CELLS = 20
RED, BLUE, GREY, INK = "#C62828", "#1F5FA8", "#BDBDBD", "#222222"


# ---------------------------------------------------------------- Arial only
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
plt.rcParams.update({"font.family": "sans-serif", "font.sans-serif": ["Arial"],
                     "font.weight": "bold", "axes.labelweight": "bold", "axes.titleweight": "bold",
                     "pdf.fonttype": 42, "ps.fonttype": 42})


def save(fig, stem):
    for ext in ("png", "pdf"):
        fig.savefig(OUT / f"{stem}.{ext}", dpi=300, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    fonts = set(re.findall(rb"/BaseFont\s*/(?:[A-Z]{6}\+)?([A-Za-z0-9\-,]+)", (OUT / f"{stem}.pdf").read_bytes()))
    bad = [f.decode() for f in fonts if not f.startswith(b"Arial")]
    if bad:
        raise RuntimeError(f"{stem}.pdf contains non-Arial fonts: {bad}")
    print(f"    saved {stem} (fonts: {', '.join(sorted(f.decode() for f in fonts))})")


def short(t):
    return "C" + t.split("_")[0]


def depth_adjust(act, log_umi):
    X = np.c_[np.ones(len(act)), log_umi]
    beta = np.linalg.lstsq(X, act.to_numpy(), rcond=None)[0]
    return pd.DataFrame(act.to_numpy() - X @ beta + act.to_numpy().mean(0), index=act.index, columns=act.columns)


# ---------------------------------------------------------------- inputs
lab = pd.read_csv(PROC / "cell_labels_all_timepoints.csv")
lab = lab[lab["type"].notna() & (lab["type"] != "Unassigned")]
cnt = pd.crosstab(lab["type"], lab["timepoint"])
share = cnt / cnt.sum(0)
surv = pd.DataFrame({"n_control": cnt["control"], "rel_surv_2w": share["2w"] / share["control"]})
surv = surv[surv.n_control >= MIN_CELLS]
surv["log2_surv"] = np.log2(surv.rel_surv_2w + 0.02)
surv = surv.sort_values("log2_surv")
type_order = list(surv.index)

s4 = pd.read_csv(RESULTS / "04_tf_activity" / "tf_activity_vs_survival.csv", index_col=0)
if TF_LIST is None:
    tfs = list(s4.index[s4.candidate.astype(bool)])
    p5 = RESULTS / "05_rgc_regulons" / "tf_activity_vs_survival.csv"
    if p5.exists():
        s5 = pd.read_csv(p5, index_col=0)
        tfs += [t for t in s5.index[s5.candidate.astype(bool)] if t not in tfs]
    tfs += [t for t in EXTRA_TFS if t not in tfs]
else:
    tfs = list(TF_LIST)
rho4 = s4["rho_surv_depthadj"].reindex(tfs)
direction = pd.Series(np.where(rho4 < 0, "sus", "res"), index=tfs)
tfs = list(rho4.sort_values().index)            # susceptibility TFs first (most negative rho)
print(f"[1] {len(tfs)} TFs: {', '.join(tfs)}")

net = pd.read_csv(DATA / "collectri_mouse.csv")
net_sel = net[net["source"].isin(tfs)]

# ---------------------------------------------------------------- control activity (for b, b2)
a = ad.read_h5ad(PROC / "control_all_types_counts.h5ad")
a = a[a.obs["type"].isin(type_order)].copy()
if not sparse.issparse(a.X):
    a.X = sparse.csr_matrix(a.X)
raw_det = (a.X > 0)
sc.pp.normalize_total(a, target_sum=1e4)
sc.pp.log1p(a)
dc.mt.ulm(data=a, net=net_sel[net_sel["target"].isin(a.var_names)], tmin=5)
act = depth_adjust(a.obsm["score_ulm"], np.log10(a.obs["total_counts"].to_numpy()))
tfs = [t for t in tfs if t in act.columns]
types_c = a.obs["type"].astype(str).to_numpy()
tmean = act[tfs].groupby(types_c).mean().loc[type_order]              # types x TFs
z = ((tmean - tmean.mean()) / (tmean.std(ddof=0) + 1e-9)).T.clip(-2, 2)  # TFs x types
tf_in = [t for t in tfs if t in a.var_names]
pct = pd.DataFrame({t: np.asarray(raw_det[types_c == t][:, [a.var_names.get_loc(g) for g in tf_in]].mean(0)).ravel()
                    for t in type_order}, index=tf_in).reindex(tfs)
print(f"[2] activity for {len(tfs)} TFs in {a.n_obs:,} control cells, {len(type_order)} types")

surv_cmap = "Greys"   # white = most die, black = most survive (kept separate from the red/blue TF colours)
act_cmap = "RdBu_r"


def survival_bar(ax_bar, cax=None):
    v = surv["log2_surv"].to_numpy()[None, :]
    im = ax_bar.imshow(v, aspect="auto", cmap=surv_cmap, vmin=v.min(), vmax=v.max())
    ax_bar.set_yticks([0], ["2-wk survival"], fontsize=7)
    ax_bar.text(-0.5, -0.6, "white = most die", fontsize=6.5, ha="left", va="bottom", color="#555555")
    ax_bar.text(len(type_order) - 0.5, -0.6, "black = most survive", fontsize=6.5, ha="right", va="bottom", color="#111111")
    ax_bar.set_xticks([])
    ax_bar.tick_params(labelbottom=False, bottom=False)
    ax_bar.set_xlim(-0.5, len(type_order) - 0.5)
    for sp in ax_bar.spines.values():
        sp.set_visible(False)
    if cax is not None:
        cb = plt.colorbar(im, cax=cax, orientation="horizontal")
        cb.set_label("log2 relative survival, 2 wk", fontsize=6.5)
        cb.ax.tick_params(labelsize=6)


def type_ticks(ax):
    ax.set_xticks(range(len(type_order)))
    ax.set_xticklabels([short(t) for t in type_order], rotation=90, fontsize=5.5)
    for lbl, t in zip(ax.get_xticklabels(), type_order):
        if t in SUS:
            lbl.set_color(RED); lbl.set_fontsize(7)
        elif t in RES:
            lbl.set_color(BLUE); lbl.set_fontsize(7)


def tf_ticks(ax, rows):
    ax.set_yticks(range(len(rows)))
    ax.set_yticklabels(rows, fontsize=7)
    for lbl, t in zip(ax.get_yticklabels(), rows):
        lbl.set_color(RED if direction[t] == "sus" else BLUE)


# ---------------------------------------------------------------- b: heatmap
h = 0.2 * len(tfs) + 1.6
fig = plt.figure(figsize=(7.4, h))
gs = fig.add_gridspec(3, 2, height_ratios=[0.35, 0.25 * len(tfs), 0.2], width_ratios=[40, 1], hspace=0.08, wspace=0.03)
axb = fig.add_subplot(gs[0, 0])
survival_bar(axb)
ax = fig.add_subplot(gs[1, 0])
im = ax.imshow(z.to_numpy(), aspect="auto", cmap=act_cmap, vmin=-2, vmax=2)
n_sus = int((direction[tfs] == "sus").sum())
ax.axhline(n_sus - 0.5, color="white", lw=1.5)
type_ticks(ax)
tf_ticks(ax, tfs)
cax = fig.add_subplot(gs[1, 1])
cb = fig.colorbar(im, cax=cax)
cb.set_label("TF activity (z)\nred: high  blue: low", fontsize=7)
cb.ax.tick_params(labelsize=6)
ax.set_xlabel("RGC types, ordered by survival after crush (low to high)", fontsize=8)
axb.set_title("TF activity across RGC types ordered by survival", fontsize=10, pad=16)
save(fig, "b_heatmap_activity_by_survival")

# ---------------------------------------------------------------- b2: bubble
fig = plt.figure(figsize=(7.6, h + 0.4))
gs = fig.add_gridspec(2, 2, height_ratios=[0.35, 0.25 * len(tfs)], width_ratios=[40, 1.2], hspace=0.08, wspace=0.03)
axb = fig.add_subplot(gs[0, 0])
survival_bar(axb)
ax = fig.add_subplot(gs[1, 0])
yy, xx = np.meshgrid(range(len(tfs)), range(len(type_order)), indexing="ij")
sizes = (pct.fillna(0).to_numpy() * 60).clip(0.5, None)
sc_ = ax.scatter(xx.ravel(), yy.ravel(), s=sizes.ravel(), c=z.to_numpy().ravel(), cmap=act_cmap, vmin=-2, vmax=2,
                 edgecolors="#666666", linewidths=0.2)
ax.set_ylim(len(tfs) - 0.5, -0.5)
ax.set_xlim(-0.5, len(type_order) - 0.5)
type_ticks(ax)
tf_ticks(ax, tfs)
ax.axhline(n_sus - 0.5, color="#999999", lw=0.6)
cax = fig.add_subplot(gs[1, 1])
cb = fig.colorbar(sc_, cax=cax)
cb.set_label("TF activity (z)\nred: high  blue: low", fontsize=7)
cb.ax.tick_params(labelsize=6)
for p in (0.1, 0.4, 0.8):
    ax.scatter([], [], s=p * 60, c="white", edgecolors="#666666", linewidths=0.4, label=f"{p:.0%}")
ax.legend(title="TF mRNA detected", loc="upper left", bbox_to_anchor=(1.06, -0.02), frameon=False,
          fontsize=6, title_fontsize=6.5)
ax.set_xlabel("RGC types, ordered by survival after crush (low to high)", fontsize=8)
axb.set_title("TF activity and TF expression across RGC types", fontsize=10, pad=16)
save(fig, "b2_bubble_activity_expression")

# ---------------------------------------------------------------- d: evidence matrix
sources = [("CollecTRI\n(43 types)", RESULTS / "04_tf_activity"),
           ("TRRUST mouse\n(43 types)", RESULTS / "04t_trrust_mouse"),
           ("RGC-filtered\n(39 types)", RESULTS / "05_rgc_regulons"),
           ("All timepoints A\n(39 types)", RESULTS / "05c_all_timepoints" / "within_type_timepoint"),
           ("All timepoints B\n(39 types)", RESULTS / "05c_all_timepoints" / "within_type"),
           ("pySCENIC\n(39 types)", RESULTS / "06_pyscenic")]
cols, state = [], {}
for name, d in sources:
    f = d / "tf_activity_vs_survival.csv"
    if not f.exists():
        continue
    r = pd.read_csv(f, index_col=0)
    cols.append(name)
    for t in tfs:
        if t not in r.index:
            state[(t, name)] = "untested"
        elif bool(r.loc[t, "candidate"]):
            state[(t, name)] = "sus" if r.loc[t, "rho_surv_depthadj"] < 0 else "res"
        else:
            state[(t, name)] = "tested"
rob = None
fs = RESULTS / "05b_sensitivity" / "sensitivity_summary.csv"
if fs.exists():
    rob = pd.read_csv(fs, index_col=0)["robustness"].reindex(tfs)
    cols.append("Robustness\n(32 settings)")
lab_f = DATA / "lab_screen.csv"
screen = None
if lab_f.exists():
    screen = pd.read_csv(lab_f).set_index("gene")["direction"]
    cols.append("In vivo\nscreen")
fig, ax = plt.subplots(figsize=(0.62 * len(cols) + 1.6, 0.24 * len(tfs) + 1.4))
for j, c in enumerate(cols):
    for i, t in enumerate(tfs):
        if c.startswith("Robustness"):
            v = rob.get(t, np.nan) if rob is not None else np.nan
            if np.isnan(v):
                ax.scatter(j, i, marker="x", s=10, c=GREY, linewidths=0.6)
            else:
                ax.scatter(j, i, s=12 + 70 * v, c=RED if direction[t] == "sus" else BLUE, alpha=0.25 + 0.75 * v,
                           edgecolors="white", linewidths=0.3)
        elif c.startswith("In vivo"):
            d_ = screen.get(t, None)
            if d_ is None:
                ax.scatter(j, i, marker="x", s=10, c=GREY, linewidths=0.6)
            else:
                ax.scatter(j, i, marker="s", s=40, c=RED if str(d_).startswith("pro_death") else BLUE)
        else:
            s_ = state.get((t, c), "untested")
            if s_ == "untested":
                ax.scatter(j, i, marker="x", s=10, c=GREY, linewidths=0.6)
            elif s_ == "tested":
                ax.scatter(j, i, s=40, facecolors="white", edgecolors="#888888", linewidths=0.7)
            else:
                ax.scatter(j, i, s=48, c=RED if s_ == "sus" else BLUE, edgecolors="white", linewidths=0.3)
ax.set_xticks(range(len(cols)), cols, fontsize=6.5, rotation=45, ha="right")
tf_ticks(ax, tfs)
ax.set_ylim(len(tfs) - 0.5, -0.5)
ax.set_xlim(-0.6, len(cols) - 0.4)
ax.set_title("Lines of evidence per candidate TF", fontsize=10)
ax.spines[["top", "right"]].set_visible(False)
h_ = [Line2D([], [], marker="o", ls="", ms=6, mfc=RED, mec="white", label="Candidate, susceptibility"),
      Line2D([], [], marker="o", ls="", ms=6, mfc=BLUE, mec="white", label="Candidate, resilience"),
      Line2D([], [], marker="o", ls="", ms=6, mfc="white", mec="#888888", label="Tested, not candidate"),
      Line2D([], [], marker="x", ls="", ms=4, mec=GREY, label="Not tested (no regulon)")]
ax.legend(handles=h_, loc="upper left", bbox_to_anchor=(1.02, 1), frameon=False, fontsize=6.5)
save(fig, "d_evidence_matrix")

# ---------------------------------------------------------------- e: network to Fig. 6 genes
if FIG6_RANKING.exists():
    rk = pd.read_csv(FIG6_RANKING)
    vul = rk[rk.combined_direction == "vulnerability_driving"].nlargest(N_NVREP, "combined_primary_score").gene
    resg = rk[rk.combined_direction == "resilience_associated"].nsmallest(N_NVREP, "combined_primary_score").gene
    universe = set(rk.gene)                           # the 2,000 HVGs ranked in Fig. 6
    top = set(vul) | set(resg)
    edges = net_sel[net_sel["target"].isin(top)]
    stats = []
    for t in tfs:
        tg = set(net_sel.loc[net_sel.source == t, "target"]) & universe
        k = len(tg & top)
        p = hypergeom.sf(k - 1, len(universe), len(top), len(tg)) if len(tg) else np.nan
        stats.append((t, len(tg), k, p))
    st = pd.DataFrame(stats, columns=["TF", "targets_in_2000_HVG", "targets_in_top_NVRep", "p_enrichment"]).set_index("TF")
    k_all = len(set(edges.target))
    t_all = set(net_sel.target) & universe
    p_all = hypergeom.sf(len(t_all & top) - 1, len(universe), len(top), len(t_all))
    st.to_csv(OUT / "e_network_enrichment.csv")
    edges.to_csv(OUT / "e_network_edges.csv", index=False)
    print(f"[e] {len(edges)} edges from {edges.source.nunique()} TFs to {k_all} of the top {2 * N_NVREP} NV-Rep genes;"
          f" over-representation of all candidate-TF targets among top NV-Rep genes: p = {p_all:.2e}")

    etf = [t for t in tfs if t in set(edges.source)]
    egn = [g for g in vul if g in set(edges.target)][:N_DRAW] + [g for g in resg if g in set(edges.target)][:N_DRAW]
    if etf and egn:
        fig, ax = plt.subplots(figsize=(4.6, max(3.0, 0.2 * max(len(etf), len(egn)) + 1.2)))
        ytf = dict(zip(etf, np.linspace(1, 0, len(etf)) if len(etf) > 1 else [0.5]))
        ygn = dict(zip(egn, np.linspace(1, 0, len(egn)) if len(egn) > 1 else [0.5]))
        for _, e in edges[edges.source.isin(etf) & edges.target.isin(egn)].iterrows():
            ax.plot([0, 1], [ytf[e.source], ygn[e.target]], color=("#D98C8C" if e.weight > 0 else "#8FA8C8"),
                    lw=0.6 if e.weight > 0 else 0.6, ls="-" if e.weight > 0 else "--", alpha=0.8, zorder=1)
        for t, yv in ytf.items():
            c = RED if direction[t] == "sus" else BLUE
            ax.scatter(0, yv, s=70, c=c, edgecolors="white", zorder=3)
            ax.text(-0.04, yv, t, ha="right", va="center", fontsize=7, color=c)
        for g, yv in ygn.items():
            c = RED if g in set(vul) else BLUE
            ax.scatter(1, yv, s=30, marker="s", c=c, edgecolors="white", zorder=3)
            ax.text(1.04, yv, g, ha="left", va="center", fontsize=6.3, color=c)
        ax.set_xlim(-0.55, 1.55)
        ax.set_ylim(-0.03, 1.03)
        ax.axis("off")
        ax.text(0, 1.04, "Candidate TFs", ha="center", va="bottom", fontsize=8)
        ax.text(1, 1.04, "Top NV-Rep genes (Fig. 6)", ha="center", va="bottom", fontsize=8)
        ax.set_title(f"TF regulation of NV-Rep genes\n(enrichment p = {p_all:.1e})", fontsize=9, pad=22)
        h_ = [Line2D([], [], color="#D98C8C", lw=1, label="activation"),
              Line2D([], [], color="#8FA8C8", lw=1, ls="--", label="repression"),
              Line2D([], [], marker="s", ls="", ms=5, mfc=RED, mec="white", label="susceptibility gene"),
              Line2D([], [], marker="s", ls="", ms=5, mfc=BLUE, mec="white", label="resilience gene")]
        ax.legend(handles=h_, loc="upper center", bbox_to_anchor=(0.5, 0.0), ncol=2, frameon=False, fontsize=6.5)
        save(fig, "e_network_TF_to_NVRep_genes")
    else:
        print("[e] no candidate TF targets among the top NV-Rep genes; network not drawn")
else:
    print(f"[e] Fig. 6 ranking not found at {FIG6_RANKING}; network skipped")

# ---------------------------------------------------------------- f: time course
third = len(type_order) // 3
low_t, high_t = type_order[:third], type_order[-third:]
rows = []
for f in sorted((DATA / "h5ad").glob("GSE137398_ONCRGCs_*.h5ad")):
    x = ad.read_h5ad(f)
    tp = str(x.obs["timepoint"].iloc[0])
    x.obs["type"] = lab.set_index("cell")["type"].reindex(x.obs_names).values
    x = x[x.obs["type"].isin(type_order)].copy()
    if not sparse.issparse(x.X):
        x.X = sparse.csr_matrix(x.X)
    sc.pp.normalize_total(x, target_sum=1e4)
    sc.pp.log1p(x)
    dc.mt.ulm(data=x, net=net_sel[net_sel["target"].isin(x.var_names)], tmin=5)
    s = x.obsm["score_ulm"].reindex(columns=tfs)
    s["log_umi"] = np.log10(x.obs["total_counts"].to_numpy())
    s["type"] = x.obs["type"].astype(str).to_numpy()
    s["timepoint"] = tp
    rows.append(s)
    print(f"    {tp:8s} {x.n_obs:6,d} cells scored")
allc = pd.concat(rows)
allc[tfs] = depth_adjust(allc[tfs].fillna(0), allc["log_umi"].to_numpy())
tt = allc.groupby(["timepoint", "type"])[tfs].mean()
ncell = allc.groupby(["timepoint", "type"]).size()
tt = tt[ncell >= 5]                                   # a type needs >= 5 cells at that timepoint
tt.to_csv(OUT / "f_timecourse_type_means.csv")

show = tfs if len(tfs) <= 12 else [t for t in tfs if direction[t] == "sus"][:6] + [t for t in tfs if direction[t] == "res"][-6:]
ncol = 3
nrow = int(np.ceil(len(show) / ncol))
fig, axs = plt.subplots(nrow, ncol, figsize=(2.4 * ncol, 2.3 * nrow), sharex=True)
axs = np.atleast_1d(axs).ravel()
for ax, t in zip(axs, show):
    for grp, col, lbl in [(low_t, RED, "Low-survival types"), (high_t, BLUE, "High-survival types")]:
        m, e = [], []
        for tp in TIMEPOINTS:
            v = tt.loc[tp][t].reindex(grp).dropna() if tp in tt.index.get_level_values(0) else pd.Series(dtype=float)
            m.append(v.mean() if len(v) else np.nan)
            e.append(v.std(ddof=1) / np.sqrt(len(v)) if len(v) > 1 else np.nan)
        m, e = np.array(m), np.array(e)
        ax.plot(range(len(TIMEPOINTS)), m, color=col, lw=1.4, marker="o", ms=2.5, label=lbl)
        ax.fill_between(range(len(TIMEPOINTS)), m - e, m + e, color=col, alpha=0.18, lw=0)
    ax.set_title(t, fontsize=8, color=RED if direction[t] == "sus" else BLUE)
    ax.tick_params(labelsize=6)
    ax.spines[["top", "right"]].set_visible(False)
    ax.set_xticks(range(len(TIMEPOINTS)), TP_LABEL, rotation=90, fontsize=6)
for ax in axs[len(show):]:
    ax.axis("off")
for ax_ in axs[:len(show)]:                         # time labels on every panel
    ax_.tick_params(axis="x", labelbottom=True)
axs[0].legend(loc="upper left", bbox_to_anchor=(0, 1.55), ncol=2, frameon=False, fontsize=7)
fig.supylabel("TF activity (depth-adjusted)", fontsize=8)
fig.suptitle(f"TF activity after optic nerve crush (lowest vs highest third of {len(type_order)} types by survival)",
             fontsize=9, y=1.04)
fig.tight_layout()
save(fig, "f_timecourse_low_vs_high_survival")

print(f"\nPanels in {OUT}")
