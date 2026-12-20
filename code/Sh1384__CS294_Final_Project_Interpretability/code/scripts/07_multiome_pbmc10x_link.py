"""10x PBMC 10k multiome, stages B + C (CPU): ATAC-derived scores and their link to RNA-derived feature activity.

ATAC scores (ATAC modality only; atac.obsm['gene_activity'] -> per-cell normalisation to 1e4 -> log1p):
  lineage  log gene activity of lineage TFs and marker genes (LINEAGE_TF / LINEAGE_MARKER below), plus per lineage the
           composite LIN_TF_<lineage> / LIN_MARKER_<lineage> = mean of the z-scored genes
  tf       CollecTRI regulon accessibility (TFs with >= 15 positive targets among detected gene-activity genes)
  chip     ChIP-seq target-set accessibility (D.load_chipseq_targets, Part A)
  program  accessibility of the 29 a-priori programs
  (tf / chip / program: scsteer.metrics.score_genesets as in 07_multiome_chromatin.py; no motif deviations: no
   fragments / motif scan for this dataset)
Feature activity: results/multiome/pbmc10x_<run>_L<layer>/act_<dict>.npy from scripts/07_multiome_pbmc10x.py, for
--runs tcell_scgpt (dictionaries fit on Cano-Gamez CD4 T cells) and pbmc_scgpt (fit on Kang PBMC).
Links (multiome_linklib, same statistics as 07_multiome_link.py): Spearman pooled over all cells; within cell-type
strata (15 marker-based fine labels, types with < 50 cells dropped); within + RNA/ATAC depth partialled out; BH over
features x scores per kind; per-feature max-T permutation (ATAC rows shuffled inside cell types).
(i)  lineage check: per dictionary and lineage the feature with the best one-vs-rest RNA AUROC -> its correlation with
     the lineage-TF accessibility composite, pooled / within cell type / within the lineage's own cells
(ii) per-method summary with random directions as the null (fitted random / random_cov, 16 each, plus 256 isotropic
     random directions and 256 drawn from the covariance of this dataset's mean residuals, via cell_resid.npy).
Writes results/multiome/pbmc10x_chromatin/, results/multiome/pbmc10x_<run>_L<layer>/{method_summary.csv,
lineage_features.csv, lineage_across_features.csv, features/<dict>.parquet, link_meta.json} and
results/report/figs/multiome_pbmc10x_summary.{png,pdf}.
"""
import argparse
import json
import os

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy import stats

import multiome_linklib as ML
from scsteer import data as D
from scsteer.metrics import auroc_features, score_genesets

p = argparse.ArgumentParser()
p.add_argument("--layer", type=int, default=7)
p.add_argument("--runs", default="tcell_scgpt,pbmc_scgpt")
p.add_argument("--n_perm", type=int, default=200)
p.add_argument("--min_cells", type=int, default=50)
p.add_argument("--root", default="results")
p.add_argument("--plot_only", action="store_true")
p.add_argument("--no_fig", action="store_true", help="tables only (other models: the figure is made by 14_cross_model_chipseq_multiome.py)")
a = p.parse_args()
# a run may carry its own layer as <run>:<layer> (other models), e.g. --runs tcell_geneformer:8,tcell_uce:16
RL = {r.split(":")[0]: int(r.split(":")[1]) if ":" in r else a.layer for r in a.runs.split(",")}
runs = list(RL)
cdir = f"{a.root}/multiome/pbmc10x_chromatin"
os.makedirs(cdir, exist_ok=True)

LINEAGE_TF = dict(Monocyte=["SPI1", "CEBPA", "CEBPB"], B=["PAX5", "EBF1"], NK=["TBX21", "EOMES"], T=["TCF7", "LEF1", "GATA3"])
LINEAGE_MARKER = dict(Monocyte=["CD14", "LYZ", "CSF1R"], B=["MS4A1", "CD79A", "CD19"], NK=["NKG7", "GNLY", "KLRD1"],
                      T=["CD3E", "CD3D", "IL7R"])
COARSE2LIN = {"Monocyte": "Monocyte", "B": "B", "NK": "NK", "CD4 T": "T", "CD8 T": "T", "other T": "T"}
KINDS = ["lineage", "tf", "chip", "program"]
KNICE = dict(lineage="Lineage TFs / markers\n(gene activity)", tf="CollecTRI regulon\naccessibility", chip="ChIP-seq target\naccessibility",
             program="Program\naccessibility")


def run_links():
    rna, atac = D.load_multiome()
    assert (rna.obs_names == atac.obs_names).all()
    GA = atac.obsm["gene_activity"].tocsr().astype(np.float32)
    ga_genes = [str(g) for g in atac.uns["gene_activity_genes"]]
    lib = np.asarray(GA.sum(1)).ravel()
    logGA = sp.diags(1e4 / np.maximum(lib, 1)).dot(GA).tocsc()
    logGA.data = np.log1p(logGA.data)
    det = np.asarray((GA > 0).mean(0)).ravel()
    gset = set(np.array(ga_genes)[det > 0])
    gi = {g: i for i, g in enumerate(ga_genes)}
    obs = rna.obs.copy()
    ct = obs["cell_type"].astype(str).values
    coarse = obs["cell_type_coarse"].astype(str).values
    lin = np.array([COARSE2LIN.get(c, "other") for c in coarse])
    vc = pd.Series(ct).value_counts()
    keep = np.isin(ct, vc[vc >= a.min_cells].index)
    print("cells", len(ct), "kept", keep.sum(), "dropped types:", vc[vc < a.min_cells].to_dict(), flush=True)
    print(pd.crosstab(ct[keep], lin[keep]).to_string(), flush=True)

    # ---- scores
    blocks = []
    ln, lcols = [], []
    for nm, dd in (("TF", LINEAGE_TF), ("MARKER", LINEAGE_MARKER)):
        for L_, gs in dd.items():
            gs = [g for g in gs if g in gi]
            Z = logGA[:, [gi[g] for g in gs]].toarray()
            for j, g in enumerate(gs):
                ln.append(g)
                lcols.append(Z[:, j])
            ln.append(f"LIN_{nm}_{L_}")
            lcols.append(stats.zscore(Z, axis=0).mean(1))
    blocks.append(("lineage", ln, np.stack(lcols, 1)))
    net = D.load_collectri()
    tf_sets = {}
    for tf, g in net.groupby("source"):
        pos = sorted(set(g.loc[g.weight > 0, "target"]) & gset)
        if len(pos) >= 15:
            tf_sets[tf] = pos
    csets = {k: sorted(set(v) & gset) for k, v in D.load_chipseq_targets().items()}
    for k, ss in (("tf", tf_sets), ("chip", csets), ("program", D.load_programs())):
        sc = score_genesets(logGA, ga_genes, ss)
        blocks.append((k, list(sc), np.stack([sc[x] for x in sc], 1)))
    kind = np.concatenate([[k] * len(n) for k, n, _ in blocks])
    sname = np.concatenate([n for _, n, _ in blocks])
    Ball = np.concatenate([m for _, _, m in blocks], 1).astype(np.float32)
    DEFAULT = a.runs == "tcell_scgpt,pbmc_scgpt"  # only the original scGPT call (re)writes the shared chromatin scores
    if DEFAULT or not os.path.exists(f"{cdir}/scores.npy"):
        np.save(f"{cdir}/scores.npy", Ball)
        pd.DataFrame(dict(kind=kind, name=sname)).to_csv(f"{cdir}/score_names.csv", index=False)
    else:  # other runs: read-only check that the scores are the ones the scGPT analysis used
        ref = np.load(f"{cdir}/scores.npy")
        assert ref.shape == Ball.shape and (pd.read_csv(f"{cdir}/score_names.csv")["name"].values == sname).all()
        print("chromatin scores vs stored pbmc10x_chromatin/scores.npy: max abs diff", float(np.abs(ref - Ball).max()), flush=True)
        assert np.allclose(ref, Ball, atol=1e-4)
        Ball = ref
    # sanity: how well does each ATAC score separate its lineage (one-vs-rest AUROC over kept cells)?
    san = []
    for L_ in LINEAGE_TF:
        yv = lin[keep] == L_
        au = auroc_features(Ball[keep], yv)
        for j in np.where(kind == "lineage")[0]:
            san.append(dict(lineage=L_, score=sname[j], auroc_atac=au[j]))
    san = pd.DataFrame(san).pivot(index="score", columns="lineage", values="auroc_atac")
    if DEFAULT or not os.path.exists(f"{cdir}/lineage_score_auroc.csv"):
        san.to_csv(f"{cdir}/lineage_score_auroc.csv")
    print("ATAC lineage scores: one-vs-rest AUROC by lineage\n", san.round(2).to_string(), flush=True)

    B = Ball[keep]
    strata = pd.factorize(ct[keep])[0]
    C = np.stack([np.log10(obs["n_counts"].values[keep] + 1), np.log10(atac.obs["n_peak_counts"].values[keep] + 1)], 1).astype(np.float32)
    SC = ML.Scores(B, kind, sname, strata, C, ML.make_perms(strata, a.n_perm))
    linK, ctK = lin[keep], ct[keep]
    N = int(keep.sum())
    print("scores:", {k: int((kind == k).sum()) for k in KINDS}, "N", N, "strata", SC.S, flush=True)

    for run in runs:
        src = f"{a.root}/multiome/pbmc10x_{run}_L{RL[run]}"
        os.makedirs(f"{src}/features", exist_ok=True)
        o2 = pd.read_parquet(f"{src}/obs.parquet")
        assert (o2["obs_name"].values == rna.obs_names.values).all()
        resid = np.load(f"{src}/cell_resid.npy")
        rng = np.random.default_rng(100)
        W = rng.standard_normal((256, resid.shape[1])).astype(np.float32)
        w_, V_ = np.linalg.eigh(np.cov(resid[keep].T))
        Wc = W @ (V_ * np.sqrt(np.maximum(w_, 0))).astype(np.float32).T
        extra = {"random256": resid @ (W / np.linalg.norm(W, axis=1, keepdims=True)).T,
                 "random_cellcov256": resid @ (Wc / np.linalg.norm(Wc, axis=1, keepdims=True)).T}
        names = [n for n in ["pca", "ica"] + [f"sae_s{i}" for i in range(5)] + ["diffmeans", "probe", "random", "random_cov"]
                 if os.path.exists(f"{src}/act_{n}.npy")] + list(extra)
        summ, linrows, across = [], [], []
        for name in names:
            A = (extra[name] if name in extra else np.load(f"{src}/act_{name}.npy"))[keep]
            alive = ((A != 0).mean(0) > 1e-3) & (A.std(0) > 0)
            fidx = np.where(alive)[0]
            Aa = A[:, fidx]
            L = SC.link(Aa)
            row = dict(dict=name, K=A.shape[1], n_alive=len(fidx))
            row.update(SC.method_row(L))
            fs = pd.DataFrame(dict(dict=name, feature=fidx, frac_nonzero=(Aa != 0).mean(0)))
            for k in KINDS:
                c = np.where(kind == k)[0]
                for tag, RR, QQ in (("", L["Rw"], L["Qw"]), ("_adj", L["Rwa"], L["Qwa"])):
                    ab = np.abs(RR[:, c])
                    fs[f"{k}_max_abs_rho_within{tag}"] = ab.max(1)
                    fs[f"{k}_best{tag}"] = sname[c][ab.argmax(1)]
                    fs[f"{k}_n_sig{tag}"] = (QQ[:, c] < 0.05).sum(1)
                fs[f"{k}_max_abs_rho_pooled"] = np.abs(L["R"][:, c]).max(1)
                fs[f"{k}_p_maxT"] = L["pmax"][k]
            # ---- (i) lineage check
            for L_ in LINEAGE_TF:
                yv = linK == L_
                au = auroc_features(Aa, yv)
                fs[f"auroc_{L_}"] = au
                eff = np.maximum(au, 1 - au)
                i = int(eff.argmax())
                sg = 1 if au[i] >= 0.5 else -1
                jt = {l2: int(np.where(sname == f"LIN_TF_{l2}")[0][0]) for l2 in LINEAGE_TF}
                j = jt[L_]
                own = {l2: float(L["R"][i, jt[l2]] * sg) for l2 in LINEAGE_TF}
                # within the lineage's own cells only (strata = its fine cell types)
                m = yv
                st = pd.factorize(ctK[m])[0]
                aw = ML.rankz_within(Aa[m][:, [i]], st)[:, 0]
                bw = ML.rankz_within(B[m][:, [j]], st)[:, 0]
                r_in = float((aw * bw).mean())
                p_in = float(ML.pval(np.array([r_in]), m.sum() - len(np.unique(st)) - 1)[0])
                signed_pooled = L["R"][:, j] * np.where(au >= 0.5, 1, -1)
                linrows.append(dict(
                    dict=name, lineage=L_, feature=int(fidx[i]), auroc=float(au[i]), sign=sg, n_features=len(fidx),
                    rho_pooled_own_linTF=own[L_], best_matching_lineage_by_pooled_rho=max(own, key=own.get),
                    own_is_best=bool(max(own, key=own.get) == L_),
                    rank_among_features_by_abs_pooled_rho=int(1 + (np.abs(L["R"][:, j]) > abs(L["R"][i, j])).sum()),
                    is_top_feature_for_linTF=bool(np.abs(L["R"][:, j]).argmax() == i),
                    rho_within_celltype=float(L["Rw"][i, j] * sg), q_within=float(L["Qw"][i, j]),
                    rho_within_adj=float(L["Rwa"][i, j] * sg), q_within_adj=float(L["Qwa"][i, j]),
                    rho_within_own_lineage_cells=r_in * sg, p_within_own_lineage_cells=p_in, n_own_lineage_cells=int(m.sum()),
                    **{f"rho_pooled_{g}": float(L["R"][i, np.where(sname == g)[0][0]] * sg) for g in LINEAGE_TF[L_] if g in set(sname)},
                    **{f"rho_within_{g}": float(L["Rw"][i, np.where(sname == g)[0][0]] * sg) for g in LINEAGE_TF[L_] if g in set(sname)}))
                if len(fidx) >= 10:
                    across.append(dict(dict=name, lineage=L_, n_features=len(fidx),
                                       spearman_auroc_vs_pooled_rho=float(stats.spearmanr(au, L["R"][:, j])[0]),
                                       spearman_auroc_vs_within_rho=float(stats.spearmanr(au, L["Rw"][:, j])[0]),
                                       spearman_auroc_vs_within_rho_p=float(stats.spearmanr(au, L["Rw"][:, j])[1]),
                                       spearman_auroceff_vs_abs_within_rho=float(stats.spearmanr(eff, np.abs(L["Rw"][:, j]))[0])))
            fs.to_parquet(f"{src}/features/{name}.parquet")
            summ.append(row)
            print(f"[{run}] {name}: alive {len(fidx)} | " + " | ".join(
                f"{k}: sig {row[f'{k}_frac_sig']:.2f} maxT {row[f'{k}_frac_maxT_p05']:.2f} med|rho| {row[f'{k}_maxrho_median']:.3f} "
                f"null95 {row[f'{k}_null95_max_abs_rho']:.3f}" for k in KINDS), flush=True)
        pd.DataFrame(summ).to_csv(f"{src}/method_summary.csv", index=False)
        lr = pd.DataFrame(linrows)
        lr.to_csv(f"{src}/lineage_features.csv", index=False)
        pd.DataFrame(across).to_csv(f"{src}/lineage_across_features.csv", index=False)
        json.dump(dict(layer=RL[run], run=run, n_cells=N, n_strata=int(SC.S), n_perm=a.n_perm, min_cells=a.min_cells,
                       kinds={k: int((kind == k).sum()) for k in KINDS}, cells_per_stratum=pd.Series(ctK).value_counts().to_dict()),
                  open(f"{src}/link_meta.json", "w"), indent=1)
        pd.set_option("display.width", 300)
        print(lr[["dict", "lineage", "feature", "auroc", "rho_pooled_own_linTF", "own_is_best", "rank_among_features_by_abs_pooled_rho",
                  "rho_within_celltype", "q_within", "rho_within_adj", "q_within_adj", "rho_within_own_lineage_cells",
                  "p_within_own_lineage_cells"]].round(3).to_string(index=False), flush=True)
        print(pd.DataFrame(across).round(3).to_string(index=False), flush=True)


if not a.plot_only:
    run_links()
if a.no_fig:
    print("DONE (no figure)", flush=True)
    raise SystemExit(0)

# ------------------------------------------------------------------ figure (B-ii); style from scripts/08_report.py
INK, MUTED, GRID = "#1f1f1f", "#6b6b6b", "#e4e4e4"
COL = dict(pca="#f47230", ica="#00b894", sae="#f2a600", random="#8a8a8a")
plt.rcParams.update({"font.size": 9, "axes.edgecolor": MUTED, "axes.labelcolor": INK, "text.color": INK,
                     "xtick.color": MUTED, "ytick.color": MUTED, "axes.spines.top": False, "axes.spines.right": False,
                     "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6, "axes.axisbelow": True,
                     "legend.frameon": False, "figure.dpi": 150, "savefig.bbox": "tight", "lines.linewidth": 2,
                     "axes.titlesize": 10, "axes.titleweight": "bold", "axes.titlelocation": "left"})
GROUPS = [("PCA", ["pca"], "pca"), ("ICA", ["ica"], "ica"), ("SAE\n5 seeds", [f"sae_s{i}" for i in range(5)], "sae"),
          ("Random\nfitted\n(32)", ["random", "random_cov"], "random"), ("Random\niso\n(256)", ["random256"], "random"),
          ("Random\ncov\n(256)", ["random_cellcov256"], "random")]
RUN_NICE = {"tcell_scgpt": "Dictionaries fit on CD4 T cells (Cano-Gamez)", "pbmc_scgpt": "Dictionaries fit on PBMC (Kang)"}
fig, axs = plt.subplots(len(runs), len(KINDS), figsize=(13, 3.1 * len(runs)), sharey=True, squeeze=False)
for r, run in enumerate(runs):
    src = f"{a.root}/multiome/pbmc10x_{run}_L{RL[run]}"
    ms = pd.read_csv(f"{src}/method_summary.csv").set_index("dict")
    for c, k in enumerate(KINDS):
        ax = axs[r, c]
        for x, (lab, ds, col) in enumerate(GROUPS):
            f = pd.concat([pd.read_parquet(f"{src}/features/{d}.parquet") for d in ds])
            v = f[f"{k}_max_abs_rho_within"].values
            q = np.quantile(v, [.05, .25, .5, .75, .95])
            ax.plot([x, x], [q[0], q[4]], color=COL[col], lw=1, solid_capstyle="round")
            ax.plot([x, x], [q[1], q[3]], color=COL[col], lw=5, solid_capstyle="round")
            ax.plot([x], [q[2]], "o", ms=5, mfc="white", mec=INK, mew=1.2, zorder=3)
            n95 = np.mean([ms.loc[d, f"{k}_null95_max_abs_rho"] for d in ds])
            ax.plot([x - 0.32, x + 0.32], [n95, n95], color=INK, lw=1.2, ls=(0, (2, 1.5)))
            fr = np.mean(f[f"{k}_p_maxT"].values < 0.05)
            ax.text(x, q[4] + 0.012, f"{100 * fr:.0f}%", ha="center", va="bottom", fontsize=7.5, color=INK)
        ax.set_xticks(range(len(GROUPS)))
        ax.set_xticklabels([g[0] for g in GROUPS] if r == len(runs) - 1 else [], fontsize=7.5)
        ax.set_xlim(-0.6, len(GROUPS) - 0.4)
        ax.grid(axis="x", visible=False)
        if r == 0:
            ax.set_title(KNICE[k].replace("\n", " "), fontsize=9)
        if c == 0:
            ax.set_ylabel(f"{RUN_NICE.get(run, run)}\n\nmax |ρ within cell type| per feature", fontsize=8)
axs[0, 0].set_ylim(0, 0.26)
fig.suptitle("10x PBMC multiome (11,095 cells, scGPT layer 7): strongest within-cell-type chromatin link of each feature, by method",
             x=0.01, ha="left", fontsize=10.5, fontweight="bold")
fig.text(0.01, -0.02, "Thick bar = interquartile range over features, thin bar = 5–95 %, circle = median. Dashed tick = 95th percentile of the permutation null "
         "(ATAC shuffled within cell type). Number = % of features with max-T permutation p < 0.05.\nRandom = random directions (null): "
         "the 16 + 16 fitted with each dictionary set; 256 isotropic; 256 drawn from this dataset's residual covariance.",
         fontsize=7.5, color=MUTED, ha="left", va="top")
fig.tight_layout(rect=(0, 0, 1, 0.96))
os.makedirs(f"{a.root}/report/figs", exist_ok=True)
fig.savefig(f"{a.root}/report/figs/multiome_pbmc10x_summary.png", dpi=200)
fig.savefig(f"{a.root}/report/figs/multiome_pbmc10x_summary.pdf")
print("DONE", flush=True)
