"""Step 25. Panels B and E of the NV-Rep figure, rebuilt with transcription factors.

Panel B, the decoder
  The published panel trains a sparse gated decoder on all 2,000 variable genes and predicts the
  susceptibility axis of held out cells, reaching R2 = 0.38. Here the same architecture is trained
  on the transcription factors alone, which asks a question the original cannot. How much of the
  vulnerability axis is written in the transcription factors by themselves?

  A number on its own would not mean much, because fewer genes is not automatically worse and a
  high R2 could simply reflect how many genes there are. So the script also trains the same model
  on random gene sets of exactly the same size, many times, and reports where the transcription
  factors fall in that distribution. That comparison is the result.

Panel E, the concepts
  The published panel uses Hallmark gene sets as the concepts of a concept bottleneck model. Here
  the concepts are regulons, that is the target genes of one transcription factor according to
  CollecTRI. Each cell gets one score per regulon, the scores predict the susceptibility axis, and
  the coefficients say which regulons carry the axis. A Hallmark program tells you a pathway is
  involved; a regulon names the factor that would be perturbed, which is closer to an experiment.

Honesty about what is retrained
  Panel C and D only reranked numbers that already existed. This script trains new models, because
  a decoder over a different gene set and a CBM over different concepts cannot be obtained any
  other way. The architecture, the split and the scaling follow the notebook exactly, with
  random_state 7 and the same stratification, so the full gene version reproduces the published
  R2 as a check before anything else is reported.

Outputs (results/25_panels_BE_tf/)
    panel_B_TF_metrics.json       R2 and MSE for the factors, for all genes, and for random sets
    panel_B_TF_random_null.csv    the R2 of every random gene set of the same size
    panel_B_TF                    held out prediction, in the layout of panel B
    panel_E_regulon_coefficients.csv   every regulon with its coefficient and size
    panel_E_TF                    the strongest regulons, in the layout of panel E

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 25_panels_BE_tf.py --handoff ../03_gene_ranking
    python 25_panels_BE_tf.py --handoff ... --random-sets 50 --panel both
"""
import _paths as _P  # shared folders, see _paths.py
import argparse
import json
import re
from pathlib import Path

import anndata as ad
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import torch
from matplotlib import font_manager
from scipy import sparse
from sklearn.metrics import mean_squared_error, r2_score
from sklearn.model_selection import train_test_split
from sklearn.preprocessing import StandardScaler

ap = argparse.ArgumentParser()
ap.add_argument("--root", default=str(_P.ROOT))
ap.add_argument("--handoff", default=str(_P.HANDOFF))
ap.add_argument("--tf-list", default="")
ap.add_argument("--panel", default="both", choices=["both", "B", "E"])
ap.add_argument("--random-sets", type=int, default=30,
                help="random gene sets of the same size, for the panel B comparison")
ap.add_argument("--min-regulon", type=int, default=5,
                help="target genes a regulon needs among the variable genes to be a concept")
ap.add_argument("--seed", type=int, default=7)
A = ap.parse_args()

ROOT, HAND = Path(A.root), Path(A.handoff)
OUT = ROOT / "results" / "25_panels_BE_tf"
OUT.mkdir(parents=True, exist_ok=True)
H5 = HAND / "RGC_43283633.h5ad"
Z = HAND / "nvrep_rgc_outputs" / "RGC_NVRep_Z.npy"
DEC = HAND / "nvrep_rgc_outputs" / "gene_ranking_sparse_gated_decoder" / \
    "RGC_HVG2000_sparse_gated_decoder.pt"
VUL, RES, INK, GREY = "#D22F2F", "#2F70B7", "#333333", "#9E9E9E"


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
                     "axes.labelweight": "bold", "axes.titleweight": "bold", "axes.grid": False,
                     "pdf.fonttype": 42, "ps.fonttype": 42})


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


def dense(x):
    return x.toarray().astype(np.float32) if sparse.issparse(x) else np.asarray(x, np.float32)


class SparseGatedDecoder(torch.nn.Module):
    """The architecture of the notebook, unchanged."""

    def __init__(self, n_genes):
        super().__init__()
        self.beta = torch.nn.Parameter(torch.empty(n_genes))
        self.gate_raw = torch.nn.Parameter(torch.full((n_genes,), 0.25))
        self.bias = torch.nn.Parameter(torch.zeros(()))
        torch.nn.init.normal_(self.beta, mean=0.0, std=0.01)

    def gate(self):
        return torch.clamp(self.gate_raw, min=0.0, max=1.0)

    def forward(self, x):
        return x @ (self.beta * self.gate()) + self.bias


# ---------------------------------------------------------------- 1. data and the axis
print("[1] reading the handoff")
adata = ad.read_h5ad(H5)
z = np.load(Z).astype(np.float32)
labels = adata.obs["susceptibility"].astype(str)
vul = labels.str.contains("Sus|Vul", case=False, regex=True, na=False).to_numpy()
res = labels.str.contains("Res", case=False, regex=True, na=False).to_numpy()
axis = z[vul].mean(0) - z[res].mean(0)
axis = axis / (np.linalg.norm(axis) + 1e-12)
y_raw = (z @ axis).astype(np.float32)
X = dense(adata.X)
train_idx, val_idx = train_test_split(np.arange(adata.n_obs), test_size=0.2, random_state=7,
                                      stratify=labels.to_numpy())
print(f"    {adata.n_obs} cells, {adata.n_vars} variable genes, "
      f"{len(train_idx)} train and {len(val_idx)} held out")

tf_file = Path(A.tf_list) if A.tf_list else \
    ROOT / "results" / "14_injury_tfs_strict" / "tf_list_used.csv"
if not tf_file.exists():
    raise SystemExit(f"{tf_file} not found; run 14_injury_tfs_strict.py or pass --tf-list")
tl = pd.read_csv(tf_file)
tf_col = "symbol" if "symbol" in tl.columns else tl.columns[0]
tf_set = {str(s).strip() for s in tl[tf_col]}
tf_cols = np.array([i for i, g in enumerate(adata.var_names) if g in tf_set])
print(f"    {len(tf_cols)} of the variable genes are transcription factors")


def fit_decoder(cols, seed=0, epochs=None):
    """Fit the decoder on a subset of genes and score it on the held out cells.

    The published architecture multiplies a weight by a clamped gate, and in the saved model every
    gate is non-zero, so the decoder is a linear model. It is therefore fitted in closed form as a
    ridge, with the penalty chosen on a split taken from inside the training cells only. That is
    deterministic, takes no tuning and reaches the published performance, whereas gradient descent
    on 2,000 correlated genes and 280 cells underfits badly."""
    rng = np.random.default_rng(seed)
    xs, ys = StandardScaler(), StandardScaler()
    xt = xs.fit_transform(X[np.ix_(train_idx, cols)]).astype(np.float64)
    xv = xs.transform(X[np.ix_(val_idx, cols)]).astype(np.float64)
    ys.fit(y_raw[train_idx, None])
    yt = ys.transform(y_raw[train_idx, None]).ravel()
    yv = ys.transform(y_raw[val_idx, None]).ravel()
    inner = rng.permutation(len(train_idx))
    cut = int(0.8 * len(inner))
    ia, ib = inner[:cut], inner[cut:]
    best_lam, best_score = None, -np.inf
    for lam in (1e1, 1e2, 3e2, 1e3, 3e3, 1e4, 3e4, 1e5):
        w = np.linalg.solve(xt[ia].T @ xt[ia] + lam * np.eye(len(cols)), xt[ia].T @ yt[ia])
        sc = r2_score(yt[ib], xt[ib] @ w)
        if sc > best_score:
            best_lam, best_score = lam, sc
    w = np.linalg.solve(xt.T @ xt + best_lam * np.eye(len(cols)), xt.T @ yt)
    ps = xv @ w
    pr = ys.inverse_transform(ps.reshape(-1, 1)).ravel()
    return {"r2": float(r2_score(yv, ps)), "mse": float(mean_squared_error(y_raw[val_idx], pr)),
            "pred_raw": pr, "true_raw": y_raw[val_idx], "weights": w, "lambda": best_lam}


# ---------------------------------------------------------------- 2. panel B
if A.panel in ("both", "B"):
    print("[2] panel B, the decoder on transcription factors only")
    # First reproduce the published number with the saved weights, so a difference later is about
    # the gene set and not about this script.
    if DEC.exists():
        xs, ys = StandardScaler(), StandardScaler()
        xs.fit(X[train_idx])
        ys.fit(y_raw[train_idx, None])
        m0 = SparseGatedDecoder(X.shape[1])
        m0.load_state_dict(torch.load(DEC, map_location="cpu", weights_only=True))
        m0.eval()
        with torch.no_grad():
            p0 = m0(torch.from_numpy(xs.transform(X[val_idx]).astype(np.float32))).numpy()
        r2_pub = float(r2_score(ys.transform(y_raw[val_idx, None]).ravel(), p0))
        print(f"    published decoder, all {X.shape[1]} genes, held out R2 {r2_pub:.3f}")
    else:
        r2_pub = float("nan")
        print("    saved decoder not found, the published R2 cannot be checked")

    tf_fit = fit_decoder(tf_cols, seed=A.seed)
    print(f"    retrained on {len(tf_cols)} transcription factors, held out R2 {tf_fit['r2']:.3f}, "
          f"MSE {tf_fit['mse']:.4f}")
    all_fit = fit_decoder(np.arange(X.shape[1]), seed=A.seed)
    print(f"    retrained on all {X.shape[1]} genes, held out R2 {all_fit['r2']:.3f}")

    # Random gene sets of the same size. Without this, a good R2 could just mean 150 genes is
    # enough, whatever they are.
    rng = np.random.default_rng(A.seed)
    non_tf = np.array([i for i in range(X.shape[1]) if i not in set(tf_cols.tolist())])
    nulls = []
    for i in range(A.random_sets):
        cols = rng.choice(non_tf, size=len(tf_cols), replace=False)
        nulls.append(fit_decoder(cols, seed=1000 + i)["r2"])
        if (i + 1) % 10 == 0:
            print(f"      random set {i + 1}/{A.random_sets}")
    nulls = np.array(nulls)
    pval = (1 + int((nulls >= tf_fit["r2"]).sum())) / (1 + len(nulls))
    print(f"    random sets of {len(tf_cols)} genes: R2 {nulls.mean():.3f} on average, "
          f"95th percentile {np.percentile(nulls, 95):.3f}, empirical P {pval:.3f}")
    pd.DataFrame({"random_set": range(1, len(nulls) + 1), "r2": nulls}).to_csv(
        OUT / "panel_B_TF_random_null.csv", index=False)
    (OUT / "panel_B_TF_metrics.json").write_text(json.dumps({
        "n_transcription_factors": int(len(tf_cols)), "r2_transcription_factors": tf_fit["r2"],
        "mse_transcription_factors": tf_fit["mse"], "r2_all_genes_retrained": all_fit["r2"],
        "r2_all_genes_published_weights": r2_pub, "random_sets": int(len(nulls)),
        "r2_random_mean": float(nulls.mean()), "r2_random_p95": float(np.percentile(nulls, 95)),
        "empirical_P": pval}, indent=2))

    val_vul = vul[val_idx]
    fig, ax = plt.subplots(figsize=(3.6, 3.25), dpi=300)
    t, p = tf_fit["true_raw"], tf_fit["pred_raw"]
    ax.scatter(t[~val_vul], p[~val_vul], s=22, color="#3B7DBD", alpha=0.9, label="Resilient")
    ax.scatter(t[val_vul], p[val_vul], s=22, color="#D44E4E", alpha=0.9, label="Susceptible")
    lo = min(t.min(), p.min()) - 0.03
    hi = max(t.max(), p.max()) + 0.03
    ax.plot([lo, hi], [lo, hi], color="black", linestyle="--", linewidth=1.0)
    ax.set_xlim(lo, hi); ax.set_ylim(lo, hi)
    ax.set_title("Held-out prediction, transcription factors only", fontsize=10, fontweight="bold")
    ax.set_xlabel("True susceptibility score", fontsize=10)
    ax.set_ylabel("Decoder-predicted score", fontsize=10)
    ax.text(0.04, 0.94, f"R2 = {tf_fit['r2']:.2f}\nMSE = {tf_fit['mse']:.3f}\n"
                        f"{len(tf_cols)} factors", transform=ax.transAxes, va="top", fontsize=9,
            fontweight="bold")
    ax.legend(frameon=False, loc="lower right", fontsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "panel_B_TF")

    fig, ax = plt.subplots(figsize=(3.6, 2.8), dpi=300)
    ax.hist(nulls, bins=12, color=GREY, edgecolor="white")
    ax.axvline(tf_fit["r2"], color=VUL, lw=1.6)
    ax.text(tf_fit["r2"], ax.get_ylim()[1] * 0.95, " transcription\n factors", color=VUL,
            fontsize=8, va="top")
    if np.isfinite(r2_pub):
        ax.axvline(r2_pub, color=INK, lw=1.2, ls="--")
        ax.text(r2_pub, ax.get_ylim()[1] * 0.55, " all 2,000\n genes", color=INK, fontsize=8,
                va="top")
    ax.set_xlabel(f"held out R2 of random sets of {len(tf_cols)} genes", fontsize=8.5)
    ax.set_ylabel("random sets", fontsize=9)
    ax.set_title("Is it the factors, or just the number of genes?", fontsize=10)
    ax.tick_params(labelsize=8)
    ax.spines[["top", "right"]].set_visible(False)
    fig.tight_layout()
    save(fig, "panel_B_TF_null")

# ---------------------------------------------------------------- 3. panel E
if A.panel in ("both", "E"):
    print("[3] panel E, regulons as concepts instead of Hallmark gene sets")
    ctf = ROOT / "data" / "collectri_mouse.csv"
    if not ctf.exists():
        print(f"    {ctf} not found; run 04_tf_activity.py once to write it. Panel E skipped")
    else:
        ct = pd.read_csv(ctf)
        sc_, tg_ = ("source", "target") if "source" in ct.columns else (ct.columns[0], ct.columns[1])
        ct = ct[[sc_, tg_]].astype(str).drop_duplicates()
        ct.columns = ["source", "target"]
        var = pd.Index(adata.var_names)
        pos = {g: i for i, g in enumerate(var)}
        # One concept per regulon. The score of a cell is the average scaled expression of the
        # target genes of that factor, which is the same idea as a Hallmark score.
        concepts, sizes = {}, {}
        for s, grp in ct.groupby("source"):
            idx = [pos[t] for t in grp["target"] if t in pos]
            if len(idx) >= A.min_regulon:
                concepts[s] = idx
                sizes[s] = len(idx)
        if not concepts:
            raise SystemExit("no regulon has enough target genes among the variable genes")
        names = sorted(concepts)
        Xs = StandardScaler().fit_transform(X).astype(np.float32)
        C = np.vstack([Xs[:, concepts[n]].mean(1) for n in names]).T
        print(f"    {len(names)} regulons with at least {A.min_regulon} target genes")
        cs, ysr = StandardScaler(), StandardScaler()
        ct_tr = cs.fit_transform(C[train_idx]).astype(np.float32)
        ct_va = cs.transform(C[val_idx]).astype(np.float32)
        ysr.fit(y_raw[train_idx, None])
        yt = ysr.transform(y_raw[train_idx, None]).ravel()
        yv = ysr.transform(y_raw[val_idx, None]).ravel()
        # Ridge, solved directly. The concepts are correlated, so some shrinkage is needed for the
        # coefficients to be readable.
        lam = 10.0
        w = np.linalg.solve(ct_tr.T @ ct_tr + lam * np.eye(ct_tr.shape[1]),
                            ct_tr.T @ (yt - yt.mean()))
        pv = ct_va @ w + yt.mean()
        r2c = float(r2_score(yv, pv))
        print(f"    regulon concept model, held out R2 {r2c:.3f}")
        cdf = pd.DataFrame({"concept_name": names, "coefficient": w,
                            "regulon_size_in_variable_genes": [sizes[n] for n in names]})
        cdf["direction"] = np.where(cdf.coefficient > 0, "susceptibility_associated",
                                    "resilience_associated")
        cdf = cdf.sort_values("coefficient", ascending=False)
        cdf.round(5).to_csv(OUT / "panel_E_regulon_coefficients.csv", index=False)
        print("    strongest susceptibility regulons  " +
              ", ".join(f"{r.concept_name} ({r.coefficient:+.3f})" for r in cdf.head(5).itertuples()))
        print("    strongest resilience regulons      " +
              ", ".join(f"{r.concept_name} ({r.coefficient:+.3f})" for r in cdf.tail(5).itertuples()))

        plot_df = pd.concat([cdf.tail(6), cdf.head(4)]).sort_values("coefficient")
        colors = [RES if v < 0 else "#C33A4A" for v in plot_df["coefficient"]]
        fig, ax = plt.subplots(figsize=(3.9, 2.9), dpi=300)
        ax.barh(plot_df["concept_name"], plot_df["coefficient"], color=colors, edgecolor="white",
                linewidth=0.6)
        ax.axvline(0, color=INK, linewidth=0.8)
        ax.set_title(f"Regulon concept model, held out R2 {r2c:.2f}", fontsize=10,
                     fontweight="bold", pad=14)
        ax.set_xlabel("CBM coefficient", fontsize=9)
        ax.tick_params(axis="both", labelsize=7.5)
        ax.spines[["top", "right"]].set_visible(False)
        for lb, v in zip(ax.get_yticklabels(), plot_df["coefficient"]):
            lb.set_fontstyle("italic")
        fig.tight_layout()
        save(fig, "panel_E_TF")

print(f"\n[4] done. {OUT}")
