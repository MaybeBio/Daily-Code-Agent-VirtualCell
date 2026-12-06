"""Infer gene-gene networks from gene representations and score them against GO and perturb-seq DE."""

import gc
import os
import shutil
import subprocess
import sys
import tempfile
import numpy as np
import time
import pickle
import pandas as pd
import matplotlib.pyplot as plt
import scanpy as sc
import networkx as nx
from scipy.sparse import issparse, csr_matrix
from scipy.stats import fisher_exact
from sklearn.preprocessing import StandardScaler
from sklearn.decomposition import PCA
from sklearn.metrics import roc_auc_score, average_precision_score, roc_curve, precision_recall_curve
from inverse_covariance import QuicGraphicalLasso, QuicGraphicalLassoCV
from statsmodels.stats.multitest import multipletests


# ─── Config ──────────────────────────────────────────────────────────────────

LAM_LIST = [0.5, 0.3, 0.2, 0.1, 0.05]

USE_SCEPTRE_DE = True

# shared building blocks (single source of truth) — see GNEval/
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
from GNEval import (
    EMBEDDING_SOURCES, load_embedding, pc1_residualize,
    quantile_gaussianize, GAUSSIANIZE_SOURCES,
    precision_to_partial_corr, get_all_edges_from_partial,
    load_go_csv, evaluate_edges_with_go,
)
from GNEval.data_loading import load_counts_adata, CONDITION_LOADERS
from CSCORE import CSCORE

DATA_DIR = "data"
PROJECT_DIR = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CSCORE_RESULTS_DIR = os.path.join(PROJECT_DIR, "CSCORE", "results1")

CELLORACLE_DIR = os.path.join(PROJECT_DIR, "celloracle", "outputs", "celloracle")
CELLORACLE_P_THRESHOLD = 0.001

SUBSAMPLE_DIR = "subsample_1000"

MIN_PAIR_CELLS = 10

# (source name, file prefix, kind)
CONTEXTUAL_SPECS = [
    ("scGPT_ctx",         "scgpt",        "hidden"),
    ("Geneformer_ctx",    "geneformer",   "hidden"),
    ("scFoundation_ctx",  "scfoundation", "hidden"),
    ("GeneCompass_ctx",   "genecompass",  "hidden"),
    ("scGPT_attn",        "scgpt",        "attention"),
    ("Geneformer_attn",   "geneformer",   "attention"),
    ("scFoundation_attn", "scfoundation", "attention"),
    ("GeneCompass_attn",  "genecompass",  "attention"),
    ("RegFormer_ctx",     "regformer",    "hidden"),
    ("scPRINT_ctx",       "scprint",      "hidden"),
    ("scPRINT_attn",      "scprint",      "attention"),
]

SCORE_MATRIX_SOURCES = {"CSCORE", "CSCORE_stat", "CSCORE_p", "scGPT_attn",
                        "Geneformer_attn", "scFoundation_attn", "GeneCompass_attn",
                        "scPRINT_attn", "CellOracle"}

GO_ONLY_DATASETS = set(CONDITION_LOADERS)

PRECOMPUTED_UNIVERSE_DATASETS = {"GWCD4i", "WholeBrain_ExcitatoryNeuron"}

GO_REFS = [
    ("go", "go.csv"),        # Jaccard > 0.1
    ("go03", "go_j03.csv"),  # Jaccard > 0.3
]
GO_METRIC_SUFFIXES = [
    "auroc", "auroc_p", "auprc", "auprc_fold",
    "precision_all_edges", "fisher_p_all_edges",
]

sys.path.insert(0, os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "sceptre_de"))
import adapters as _sceptre_adapters
from export import NON_TARGETING, hvg_adata_from_adapter


def adata_from_adapter(dataset):
    """AnnData from the sceptre adapter (raw -> 1e4/log1p)."""
    ao = _sceptre_adapters.REGISTRY[dataset]()
    adata = hvg_adata_from_adapter(ao, dataset)   # obs_names already = post-QC cell ids

    cell_pos = {str(c): i for i, c in enumerate(ao.cell_ids)}
    qc_idx = np.array([cell_pos[str(c)] for c in adata.obs_names], dtype=int)
    gc_ = ao.grna_counts.tocsr()[qc_idx]
    targets = np.asarray(ao.grna_target)
    cell_target = targets[np.asarray(gc_.argmax(axis=1)).ravel()]
    adata.obs["condition"] = ["ctrl" if t == NON_TARGETING else f"{t}+ctrl"
                              for t in cell_target]
    adata.obs["control"] = (cell_target == NON_TARGETING).astype(int)

    raw = ao.response_counts
    if not issparse(raw):
        raw = csr_matrix(raw)
    gene_col = {g: i for i, g in enumerate(np.asarray(ao.gene_symbols, dtype=str))}
    gene_idx = np.array([gene_col[g] for g in adata.var_names])
    adata.layers["counts"] = raw[qc_idx][:, gene_idx].astype(np.float32)
    return adata


def cosine_similarity_matrix(gene_emb_input: np.ndarray) -> np.ndarray:
    """Gene-gene cosine similarity on the RAW embedding (coexpression mode)."""
    X = np.asarray(gene_emb_input, dtype=float)
    norms = np.linalg.norm(X, axis=1, keepdims=True)   # one norm per gene (row)
    norms[norms == 0] = 1.0                            # all-zero gene -> 0, not NaN
    Xn = X / norms
    S = np.clip(Xn @ Xn.T, -1.0, 1.0)                  # clip float drift outside [-1,1]
    np.fill_diagonal(S, 1.0)
    return S


def aligned_score_matrix(gene_emb_input: np.ndarray) -> np.ndarray:
    """A square gene-aligned matrix used as the edge score directly (coexpression mode)."""
    M = np.asarray(gene_emb_input, dtype=float)
    assert M.ndim == 2 and M.shape[0] == M.shape[1], (
        f"CSCORE score matrix must be square and gene-aligned, got {M.shape}")
    M = 0.5 * (M + M.T)                       # symmetric by construction; float noise only
    M = np.nan_to_num(M, nan=0.0, posinf=0.0, neginf=0.0)
    np.fill_diagonal(M, 1.0)                  # CSCORE_IRLS writes inf for neg-variance genes
    return M


def threshold_similarity_by_density(sim: np.ndarray, target_density: float):
    """Keep the top-K gene pairs by similarity, K chosen to hit `target_density`."""
    p = sim.shape[0]
    n_pairs = p * (p - 1) // 2
    k = int(min(max(round(target_density * n_pairs), 1), n_pairs))

    iu_i, iu_j = np.triu_indices(p, k=1)
    vals = sim[iu_i, iu_j]
    strength = np.abs(vals)

    n_usable = int((strength > 0).sum())
    if k > n_usable:
        print(f"  WARNING: target density {target_density} needs {k} pairs but only "
              f"{n_usable} have a nonzero score (= density "
              f"{n_usable / n_pairs:.4f}, the densest network possible here). "
              f"Recording NaN for this cell instead of a lower-density stand-in.")
        return None
    sel = np.argpartition(strength, n_pairs - k)[n_pairs - k:]

    out = np.zeros_like(sim)
    out[iu_i[sel], iu_j[sel]] = vals[sel]     # signed value, |value| chose it
    out += out.T
    np.fill_diagonal(out, 1.0)
    return out, float(strength[sel].min())


DISCARDED_DIR = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "discarded")


def prune_superseded_lam_dirs(outdir: str) -> list:
    """Move superseded sibling best_lam_* dirs into discarded/."""
    root = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
    parent = os.path.dirname(outdir)
    keep = os.path.basename(outdir)
    moved = []
    for name in sorted(os.listdir(parent)):
        path = os.path.join(parent, name)
        if name == keep or not name.startswith("best_lam_") or not os.path.isdir(path):
            continue
        dst = os.path.join(DISCARDED_DIR, os.path.relpath(parent, root), name)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        if os.path.exists(dst):        # an even older copy already parked here
            shutil.rmtree(dst)
        shutil.move(path, dst)
        moved.append(name)
    if moved:
        print(f"  Moved {len(moved)} superseded dir(s) to discarded/: {', '.join(moved)}")
    return moved


def _fit_glasso(model_input: np.ndarray, target_density: float, method: str):
    """Sweep lambda until the graphical lasso edge density reaches `target_density`."""
    lams_coarse = np.array([0.5, 0.35, 0.25, 0.18, 0.12, 0.08,
                            0.05, 0.03, 0.02, 0.012, 0.008, 0.005])
    p = model_input.shape[1]

    results = []
    Theta0, Sigma0 = None, None

    for lam in lams_coarse:
        t0 = time.time()
        kwargs = dict(lam=lam, init_method='corrcoef', tol=1e-4, max_iter=200)
        if Theta0 is not None:
            kwargs.update(Theta0=Theta0, Sigma0=Sigma0)
        m = QuicGraphicalLasso(**kwargs).fit(model_input)
        Theta0, Sigma0 = m.precision_, m.covariance_  # warm start for next iteration

        nnz = (np.abs(m.precision_) > 1e-8).sum() - p
        d = nnz / (p * (p-1))
        elapsed = time.time() - t0
        print(f"lam={lam:.4f}, density={d:.4f}, time={elapsed:.1f}s")
        results.append((lam, d, elapsed, m))

        if d >= target_density:
            break

    reached = results[-1][1] >= target_density
    if not reached:
        print(f"  WARNING: lam grid exhausted at lam={results[-1][0]:.4f} with "
              f"density={results[-1][1]:.4f} < target {target_density}. Returning "
              f"the densest fit available, NOT a fit at the requested density — "
              f"do not report this as a distinct target_density arm. Extend lams_coarse.")

    if reached and len(results) >= 2:
        lam_hi, d_hi, _, m_hi = results[-2]   # previous, density < target
        lam_lo, d_lo, _, m_lo = results[-1]   # current, density >= target

        if abs(d_lo - target_density) / target_density > 0.10:
            # use lam_hi's solution as warm start (sparser solution is a more stable init)
            Theta0, Sigma0 = m_hi.precision_, m_hi.covariance_

            for _ in range(4):  # at most 4 bisection rounds
                lam_mid = (lam_hi + lam_lo) / 2
                t0 = time.time()
                m = QuicGraphicalLasso(
                    lam=lam_mid, init_method='corrcoef',
                    tol=1e-4, max_iter=200,
                    Theta0=Theta0, Sigma0=Sigma0,
                ).fit(model_input)

                nnz = (np.abs(m.precision_) > 1e-8).sum() - p
                d = nnz / (p * (p-1))
                elapsed = time.time() - t0
                print(f"  [fine]   lam={lam_mid:.4f}, density={d:.4f}, time={elapsed:.1f}s")
                results.append((lam_mid, d, elapsed, m))

                if d < target_density:
                    lam_hi, m_hi = lam_mid, m
                    Theta0, Sigma0 = m.precision_, m.covariance_
                else:
                    lam_lo, m_lo = lam_mid, m

                # stop once close to target
                if abs(d - target_density) / target_density < 0.05:
                    break

    # pick the one closest to target
    best = min(results, key=lambda r: abs(r[1] - target_density))
    best_lam, best_d, _, m = best
    prec = m.precision_
    nnz = (np.abs(prec) > 1e-8).sum() - p
    density = nnz / (p * (p - 1))
    print(f"  Selected: lam={best_lam:.4f}")
    lam_str = str(best_lam).replace(".", "_")
    label = f"{method} lam={best_lam:.4f}"

    return precision_to_partial_corr(prec), best_lam, prec, nnz, density, lam_str, label


def _cscore_stat_p_scores(stat, p_value):
    """Score matrices for CSCORE_stat and CSCORE_p from CS-CORE's test statistics and p-values."""
    stat = np.nan_to_num(np.asarray(stat, dtype=float),
                         nan=0.0, posinf=0.0, neginf=0.0)
    p_value = np.nan_to_num(np.asarray(p_value, dtype=float), nan=1.0)
    sig = 1.0 - p_value
    return stat, sig


def _drop_nan_cscore_genes(coexp, p_value, test_stat, genes):
    """Shared NaN handling for every CS-CORE path below."""
    p = coexp.shape[0]
    off_diag = ~np.eye(p, dtype=bool)
    fully_nan = (np.isnan(coexp) & off_diag).sum(axis=1) == (p - 1)
    n_fully_nan = int(fully_nan.sum())
    if n_fully_nan:
        print(f"  CSCORE: dropping {n_fully_nan}/{p} genes with no usable "
              f"(all-NaN) co-expression estimates.")
        keep = ~fully_nan
        coexp = coexp[np.ix_(keep, keep)]
        p_value = p_value[np.ix_(keep, keep)]
        test_stat = test_stat[np.ix_(keep, keep)]
        genes = [g for g, k in zip(genes, keep) if k]

    n_nan_remaining = int(np.isnan(coexp).sum())
    if n_nan_remaining:
        print(f"  CSCORE: {n_nan_remaining} remaining NaN entries among "
              f"partially-NaN genes zeroed out.")
        coexp = np.nan_to_num(coexp, nan=0.0)

    if len(genes) < 10:
        print(f"  CSCORE: only {len(genes)} genes left after dropping "
              f"all-NaN genes; skipping.")
        return None, None, None, None
    return coexp, p_value, test_stat, genes


def compute_cscore_embedding(adata, unique_genes, cell_mask):
    """CS-CORE co-expression matrix as a gene embedding (one row of co-expression values per gene)."""
    input_genes = [g for g in unique_genes if g in set(adata.var_names)]
    if len(input_genes) < 10:
        print(f"  CSCORE: only {len(input_genes)}/{len(unique_genes)} genes present; skipping.")
        return None, None, None

    sub = adata[cell_mask, input_genes].copy()
    raw_view = sub.copy()
    raw_view.X = raw_view.layers["counts"]
    sub.raw = raw_view   # CSCORE requires raw UMI counts in adata.raw.X

    t0 = time.time()
    coexp, p_value, test_stat = CSCORE(sub, np.arange(len(input_genes)))
    print(f"  CSCORE ({len(input_genes)} genes, {sub.n_obs} cells): {time.time() - t0:.1f}s")

    coexp, p_value, test_stat, input_genes = _drop_nan_cscore_genes(
        coexp, p_value, test_stat, input_genes)
    if input_genes is None:
        return None, None, None

    stat, sig = _cscore_stat_p_scores(test_stat, p_value)
    return ({g: coexp[i] for i, g in enumerate(input_genes)},
            {g: stat[i] for i, g in enumerate(input_genes)},
            {g: sig[i] for i, g in enumerate(input_genes)})


CONTROL_EXTRACT_AWK = r'''
NR==FNR { keep[$1] = ++k; next }
/^%/    { next }
!dims   { dims = 1; next }
($2 in keep) { print $1"\t"keep[$2]"\t"$3 }
'''


def cscore_embedding_from_sceptre_input(dataset, unique_genes):
    """CS-CORE for the datasets that have no in-memory adapter."""
    idir = os.path.join(DATA_DIR, dataset, "sceptre_input")
    need = ["response_matrix.mtx", "response_ids.txt", "grna_matrix.mtx",
            "grna_target_data_frame.csv", "cell_covariates.csv"]
    if not all(os.path.exists(os.path.join(idir, f)) for f in need):
        print(f"  CSCORE: {dataset} lacks a complete sceptre_input; skipping.")
        return None, None, None

    genes = [ln.strip() for ln in open(os.path.join(idir, "response_ids.txt")) if ln.strip()]

    # control cells = any cell carrying a non-targeting guide
    grna = pd.read_csv(os.path.join(idir, "grna_target_data_frame.csv"))
    nt_rows = set(np.nonzero(
        (grna["grna_target"].astype(str) == NON_TARGETING).to_numpy())[0] + 1)
    control_cols, n_cells = set(), None
    with open(os.path.join(idir, "grna_matrix.mtx")) as fh:
        for line in fh:
            if line.startswith("%"):
                continue
            a, b, _ = line.split()
            if n_cells is None:
                n_cells = int(b)
                continue
            if int(a) in nt_rows:
                control_cols.add(int(b))
    if len(control_cols) < 100:
        print(f"  CSCORE: only {len(control_cols)} control cells for {dataset}; skipping.")
        return None, None, None
    wanted = sorted(control_cols)

    t0 = time.time()
    with tempfile.TemporaryDirectory() as tmp:
        colfile = os.path.join(tmp, "cols.txt")
        with open(colfile, "w") as fh:
            fh.write("\n".join(map(str, wanted)) + "\n")
        trip = os.path.join(tmp, "trip.tsv")
        with open(trip, "w") as out:
            subprocess.run(["awk", CONTROL_EXTRACT_AWK, colfile,
                            os.path.join(idir, "response_matrix.mtx")],
                           stdout=out, check=True)
        cols = np.loadtxt(trip, dtype=np.int64)
    if cols.size == 0:
        print(f"  CSCORE: no counts extracted for {dataset}; skipping.")
        return None, None, None
    # mtx is genes x cells; transpose into the cells x genes CS-CORE wants
    counts = csr_matrix(
        (cols[:, 2].astype(np.float32), (cols[:, 1] - 1, cols[:, 0] - 1)),
        shape=(len(wanted), len(genes)))
    print(f"  CSCORE: extracted {counts.nnz:,} counts for {len(wanted):,} control "
          f"cells x {len(genes)} genes in {time.time() - t0:.0f}s", flush=True)

    cov = pd.read_csv(os.path.join(idir, "cell_covariates.csv"),
                      usecols=["response_depth_user"])
    seq_depth = cov["response_depth_user"].to_numpy()[np.array(wanted) - 1].astype(float)

    adata = sc.AnnData(counts)
    adata.var_names = genes
    adata.raw = adata
    t0 = time.time()
    coexp, p_value, test_stat = CSCORE(adata, np.arange(len(genes)), seq_depth=seq_depth)
    print(f"  CSCORE ({len(genes)} genes, {counts.shape[0]:,} cells): "
          f"{time.time() - t0:.0f}s", flush=True)

    coexp, p_value, test_stat, keep_genes = _drop_nan_cscore_genes(
        coexp, p_value, test_stat, list(genes))
    if keep_genes is None:
        return None, None, None

    order = [g for g in unique_genes if g in set(keep_genes)]
    at = {g: i for i, g in enumerate(keep_genes)}
    idx = [at[g] for g in order]
    coexp = coexp[np.ix_(idx, idx)]
    stat, sig = _cscore_stat_p_scores(test_stat[np.ix_(idx, idx)],
                                      p_value[np.ix_(idx, idx)])
    return ({g: coexp[i] for i, g in enumerate(order)},
            {g: stat[i] for i, g in enumerate(order)},
            {g: sig[i] for i, g in enumerate(order)})


def cscore_embedding_from_subsample(dataset, unique_genes):
    """CS-CORE on exactly the cells the contextual sources saw (--subsample)."""
    path = os.path.join(DATA_DIR, dataset, SUBSAMPLE_DIR, "expression.h5ad")
    if not os.path.exists(path):
        print(f"  CSCORE: no {SUBSAMPLE_DIR}/expression.h5ad for {dataset}; skipping.")
        return None, None, None

    adata = sc.read_h5ad(path)
    if "grna_target" in adata.obs:
        ctrl = (adata.obs["grna_target"].astype(str) == NON_TARGETING).to_numpy()
        print(f"  CSCORE: {SUBSAMPLE_DIR} holds {int(ctrl.sum())}/{adata.n_obs} "
              f"control cells.")
        adata = adata[ctrl].copy()
    if adata.n_obs < 100:
        print(f"  CSCORE: only {adata.n_obs} control cells in "
              f"{SUBSAMPLE_DIR} for {dataset}; skipping.")
        return None, None, None
    if "response_depth_user" not in adata.obs:
        print(f"  CSCORE: {SUBSAMPLE_DIR}/expression.h5ad for {dataset} carries no "
              f"response_depth_user; skipping rather than correlating on HVG-panel "
              f"depth.")
        return None, None, None

    genes = [str(g) for g in adata.var_names]
    seq_depth = adata.obs["response_depth_user"].to_numpy().astype(float)
    adata.raw = adata   # CSCORE requires raw UMI counts in adata.raw.X
    t0 = time.time()
    coexp, p_value, test_stat = CSCORE(adata, np.arange(len(genes)), seq_depth=seq_depth)
    print(f"  CSCORE ({len(genes)} genes, {adata.n_obs:,} cells from "
          f"{SUBSAMPLE_DIR}): {time.time() - t0:.1f}s", flush=True)

    coexp, p_value, test_stat, keep_genes = _drop_nan_cscore_genes(
        coexp, p_value, test_stat, genes)
    if keep_genes is None:
        return None, None, None

    order = [g for g in unique_genes if g in set(keep_genes)]
    at = {g: i for i, g in enumerate(keep_genes)}
    idx = [at[g] for g in order]
    coexp = coexp[np.ix_(idx, idx)]
    stat, sig = _cscore_stat_p_scores(test_stat[np.ix_(idx, idx)],
                                      p_value[np.ix_(idx, idx)])
    return ({g: coexp[i] for i, g in enumerate(order)},
            {g: stat[i] for i, g in enumerate(order)},
            {g: sig[i] for i, g in enumerate(order)})


def _contextual_axis(z):
    """(gene symbols, mask of the genes carrying data) for either model's npz."""
    genes = [str(g) for g in (z["gene_symbols"] if "gene_symbols" in z.files
                              else z["genes"])]
    observed = (np.asarray(z["observed"], dtype=bool) if "observed" in z.files
                else np.ones(len(genes), dtype=bool))
    return genes, observed


def _contextual_path(dataset, model, kind):
    path = os.path.join(DATA_DIR, dataset, SUBSAMPLE_DIR, f"{model}_{kind}.npz")
    return path if os.path.exists(path) else None


def load_contextual_hidden(dataset, model, unique_genes):
    """dict[gene -> final hidden state] from <model>_hidden_states.npz."""
    path = _contextual_path(dataset, model, "hidden_states")
    if path is None:
        return None
    z = np.load(path)
    genes, observed = _contextual_axis(z)
    hidden = np.asarray(z["gene_hidden_states"], dtype=float)
    at = {g: i for i, g in enumerate(genes)}
    order = [g for g in unique_genes if g in at and observed[at[g]]]
    if len(order) < 10:
        print(f"  {model} contextual: only {len(order)} usable genes; skipping.")
        return None
    return {g: hidden[at[g]] for g in order}


def load_celloracle_score_matrix(dataset, unique_genes):
    """CellOracle's global GRN as a gene x gene score matrix, or None if absent."""
    path = os.path.join(CELLORACLE_DIR, dataset, f"{dataset}_global_GRN_raw.csv")
    if not os.path.exists(path):
        print(f"  CellOracle: no GRN at {path}; skipping.")
        return None

    df = pd.read_csv(path)
    idx = {g: i for i, g in enumerate(unique_genes)}
    n_raw = len(df)

    exact = int((df["source"].isin(idx) & df["target"].isin(idx)).sum())
    if exact == 0 and len(df):
        up = {g.upper(): g for g in unique_genes}
        hit = {g for g in set(df["source"]) | set(df["target"]) if g.upper() in up}
        if len(hit) >= 10:
            print(f"  CellOracle ({dataset}): 0 edges match by exact gene name but "
                  f"{len(hit):,} genes match case-insensitively (mouse symbols vs the "
                  f"universe's uppercase relabel); matching on upper-case.")
            df = df.assign(source=df["source"].str.upper().map(up).fillna(df["source"]),
                           target=df["target"].str.upper().map(up).fillna(df["target"]))
    df = df[df["source"].isin(idx) & df["target"].isin(idx)]
    df = df[df["source"] != df["target"]]
    n_in_universe = len(df)
    df = df[df["p"] < CELLORACLE_P_THRESHOLD]
    if df.empty:
        print(f"  CellOracle: no edges survive p < {CELLORACLE_P_THRESHOLD}; skipping.")
        return None

    i = df["source"].map(idx).to_numpy()
    j = df["target"].map(idx).to_numpy()
    v = df["coef_mean"].to_numpy(dtype=float)
    lo, hi = np.minimum(i, j), np.maximum(i, j)

    p = len(unique_genes)
    M = np.zeros((p, p), dtype=float)
    order = np.argsort(np.abs(v), kind="stable")
    M[lo[order], hi[order]] = v[order]
    M = M + M.T
    np.fill_diagonal(M, 1.0)

    n_pairs = int((M[np.triu_indices(p, k=1)] != 0).sum())
    touched = int((np.abs(M).sum(axis=0) > 1.0).sum())
    print(f"  CellOracle ({dataset}): {n_raw:,} raw edges -> {n_in_universe:,} in "
          f"universe -> {n_pairs:,} undirected pairs at p < {CELLORACLE_P_THRESHOLD} "
          f"(density {2 * n_pairs / (p * (p - 1)):.4f}, {df['source'].nunique()} "
          f"regulators, {touched}/{p} genes touched).")
    return {g: M[k] for k, g in enumerate(unique_genes)}


def load_contextual_attention(dataset, model, unique_genes):
    """dict[gene -> its row of the attention matrix] from <model>_attention.npz."""
    path = _contextual_path(dataset, model, "attention")
    if path is None:
        return None
    z = np.load(path)
    genes, observed = _contextual_axis(z)
    attn = np.asarray(z["attention"], dtype=float)

    if "pair_cells" in z.files:
        thin = np.asarray(z["pair_cells"]) < MIN_PAIR_CELLS
        n_thin = int((thin & (attn != 0)).sum())
        attn = np.where(thin, 0.0, attn)
        print(f"  {model} attention: zeroed {n_thin} entries seen in "
              f"< {MIN_PAIR_CELLS} cells.")
    attn = 0.5 * (attn + attn.T)
    attn = np.nan_to_num(attn, nan=0.0, posinf=0.0, neginf=0.0)

    at = {g: i for i, g in enumerate(genes)}
    order = [g for g in unique_genes if g in at and observed[at[g]]]
    if len(order) < 10:
        print(f"  {model} attention: only {len(order)} usable genes; skipping.")
        return None
    idx = [at[g] for g in order]
    attn = attn[np.ix_(idx, idx)]
    return {g: attn[i] for i, g in enumerate(order)}


def build_contextual_sources(dataset, unique_genes, sources_filter):
    """The contextual sources available for this dataset, CS-CORE style."""
    out = []
    for name, model, kind in CONTEXTUAL_SPECS:
        if sources_filter is not None and name not in sources_filter:
            continue
        loader = (load_contextual_hidden if kind == "hidden"
                  else load_contextual_attention)
        embedding = loader(dataset, model, unique_genes)
        if embedding is None:
            continue
        out.append({
            "name": name, "path": None, "format": None,
            "results_dir": os.path.join(PROJECT_DIR, name, "results1"),
            "_embedding": embedding,
        })
        print(f"  {name}: {len(embedding)} genes, "
              f"dim {len(next(iter(embedding.values())))}")
    return out


def plot_evaluation_results(result: dict, title_suffix: str = ""):
    df = result["annotated_edges"]
    per_k = result["per_k"]
    auroc = result["auroc"]
    auprc = result["auprc"]
    baseline = result["baseline_auprc"]
    fold = result["auprc_fold_over_random"]
    all_res = result["all_edges_results"]

    y_true = df["in_go"].values
    y_score = df["abs_partial_corr"].values

    fig = plt.figure(figsize=(15, 10))
    gs = fig.add_gridspec(3, 3, hspace=0.4, wspace=0.35)

    ax1 = fig.add_subplot(gs[0, 0])
    fpr, tpr, _ = roc_curve(y_true, y_score)
    ax1.plot(fpr, tpr, color="#c0392b", lw=2, label=f"AUROC = {auroc:.3f}")
    ax1.plot([0, 1], [0, 1], "--", color="gray", lw=1, label="Random")
    ax1.set_xlabel("False Positive Rate")
    ax1.set_ylabel("True Positive Rate")
    ax1.set_title("ROC Curve")
    ax1.legend(loc="lower right", fontsize=9)
    ax1.grid(alpha=0.3)

    ax2 = fig.add_subplot(gs[0, 1])
    prec_arr, rec_arr, _ = precision_recall_curve(y_true, y_score)
    ax2.plot(rec_arr, prec_arr, color="#2980b9", lw=2, label=f"AUPRC = {auprc:.3f}")
    ax2.axhline(baseline, ls="--", color="gray", lw=1, label=f"Random = {baseline:.4f}")
    ax2.set_xlabel("Recall")
    ax2.set_ylabel("Precision")
    ax2.set_title(f"PR Curve (fold over random: {fold:.1f}×)")
    ax2.legend(loc="upper right", fontsize=9)
    ax2.grid(alpha=0.3)

    ax3 = fig.add_subplot(gs[0, 2])
    ax3.axis("off")
    summary_text = (
        f"Universe size:    {result['total_possible_pairs']:,} pairs\n"
        f"GO pairs:         {result['total_go_pairs_in_universe']:,}\n"
        f"Baseline rate:    {baseline:.4f}\n\n"
        f"─── Continuous metrics ───\n"
        f"AUROC:            {auroc:.3f}\n"
        f"AUPRC:            {auprc:.3f}\n"
        f"Fold over random: {fold:.1f}×\n\n"
        f"─── All non-zero edges ───\n"
        f"Edges:            {all_res['K']:,}\n"
        f"GO overlap:       {all_res['overlap']:,}\n"
        f"Precision:        {all_res['precision@K']:.3f}\n"
        f"Recall:           {all_res['recall@K']:.3f}\n"
        f"F1:               {all_res['f1@K']:.3f}\n"
        f"Fisher OR:        {all_res['fisher_odds_ratio']:.2f}\n"
        f"Fisher p:         {all_res['fisher_p_value']:.2e}"
    )
    ax3.text(0.02, 0.999, summary_text, transform=ax3.transAxes, fontsize=9.5,
             family="monospace", verticalalignment="top",
             bbox=dict(boxstyle="round,pad=0.5", facecolor="#f5f5f5", edgecolor="gray"))

    if not per_k.empty:
        ax4 = fig.add_subplot(gs[1, 0])
        ax4.plot(per_k["K"], per_k["precision@K"], "o-", color="#27ae60", lw=2)
        ax4.set_xlabel("K (top edges)")
        ax4.set_ylabel("Precision@K")
        ax4.set_title("Precision vs K")
        ax4.set_xscale("log")
        ax4.grid(alpha=0.3)

        ax5 = fig.add_subplot(gs[1, 1])
        ax5.plot(per_k["K"], per_k["recall@K"], "o-", color="#8e44ad", lw=2)
        ax5.set_xlabel("K (top edges)")
        ax5.set_ylabel("Recall@K")
        ax5.set_title("Recall vs K")
        ax5.set_xscale("log")
        ax5.grid(alpha=0.3)

        ax6 = fig.add_subplot(gs[1, 2])
        ax6.plot(per_k["K"], per_k["f1@K"], "o-", color="#d35400", lw=2)
        ax6.set_xlabel("K (top edges)")
        ax6.set_ylabel("F1@K")
        ax6.set_title("F1 vs K")
        ax6.set_xscale("log")
        ax6.grid(alpha=0.3)

    ax7 = fig.add_subplot(gs[2, 0:2])
    scores_in = y_score[y_true == 1]
    scores_out = y_score[y_true == 0]
    scores_in_nz = scores_in[scores_in > 0]
    scores_out_nz = scores_out[scores_out > 0]
    if len(scores_in_nz) and len(scores_out_nz):
        all_nz = np.concatenate([scores_in_nz, scores_out_nz])
        bins = np.linspace(0, np.percentile(all_nz, 99.5), 40)
        ax7.hist(
            [scores_out_nz, scores_in_nz], bins=bins, stacked=True,
            label=[f"Not in GO (n={len(scores_out_nz):,})", f"In GO (n={len(scores_in_nz):,})"],
            color=["steelblue", "salmon"], edgecolor="white", linewidth=0.3,
        )
        ax7.set_xlabel("|Partial correlation| (non-zero edges only)")
        ax7.set_ylabel("Count")
        ax7.set_title("Score distribution: GO vs non-GO (stacked)")
        ax7.legend()
        ax7.grid(alpha=0.3)

    ax8 = fig.add_subplot(gs[2, 2])
    if not per_k.empty:
        pvals = per_k["fisher_p_value"].clip(lower=1e-300)
        ax8.plot(per_k["K"], -np.log10(pvals), "o-", color="#16a085", lw=2)
        ax8.axhline(-np.log10(0.05), ls="--", color="red", lw=1, label="p=0.05")
        ax8.set_xlabel("K (top edges)")
        ax8.set_ylabel("−log10(Fisher p)")
        ax8.set_title("Significance vs K")
        ax8.set_xscale("log")
        ax8.legend(fontsize=9)
        ax8.grid(alpha=0.3)

    fig.suptitle(f"GO Pathway Alignment Evaluation {title_suffix}", fontsize=13, y=1.00)
    plt.tight_layout()
    return fig


def parse_condition(cond: str) -> list:
    return [x.strip() for x in str(cond).split("+")]


def is_single_gene_perturbation(cond: str, regulator: str) -> bool:
    parts = parse_condition(cond)
    return len(parts) == 2 and "ctrl" in parts and regulator in parts


def get_control_mask(obs: pd.DataFrame) -> pd.Series:
    if "control" in obs.columns:
        return obs["control"].astype(int).astype(bool)
    return obs["condition"].astype(str) == "ctrl"


def run_de_for_one_regulator_single_only(adata, regulator: str, min_cells: int = 20):
    cond_values = adata.obs["condition"].astype(str)
    control_mask = get_control_mask(adata.obs)
    pert_mask = cond_values.apply(lambda x: is_single_gene_perturbation(x, regulator))

    if int(pert_mask.sum()) < min_cells or int(control_mask.sum()) < min_cells:
        return None

    sub = adata[pert_mask | control_mask].copy()
    sub.obs = sub.obs.copy()
    sub_pert_mask = pert_mask.loc[sub.obs_names]
    sub.obs["group_tmp"] = np.where(sub_pert_mask, "pert", "ctrl")

    sc.tl.rank_genes_groups(sub, groupby="group_tmp", groups=["pert"],
                            reference="ctrl", method="wilcoxon")
    de_df = sc.get.rank_genes_groups_df(sub, group="pert")
    de_df = de_df.rename(columns={"names": "gene", "logfoldchanges": "logFC", "pvals_adj": "fdr"})
    de_df["gene"] = de_df["gene"].astype(str)
    return de_df


def load_sceptre_de_cache(dataset: str) -> dict:
    """Load data/<dataset>/sceptre_de.csv as {regulator -> DataFrame[gene, logFC, fdr]}."""
    path = os.path.join(DATA_DIR, dataset, "sceptre_de.csv")
    if not os.path.exists(path):
        print(f"  No sceptre_de.csv for {dataset}; falling back to Wilcoxon DE.")
        return None
    df = pd.read_csv(path)
    df["gene"] = df["gene"].astype(str)
    de_cache = {}
    for reg, g in df.groupby("regulator"):
        g = g.dropna(subset=["p_value"])
        if g.empty:
            continue
        fdr = multipletests(g["p_value"].values, method="fdr_bh")[1]
        de_cache[str(reg)] = pd.DataFrame({
            "gene": g["gene"].values,
            "logFC": g["log_2_fold_change"].values,
            "fdr": fdr,
        })
    return de_cache


def regulator_has_single_gene_cells(adata, regulator: str, min_cells: int = 20) -> bool:
    cond_values = adata.obs["condition"].astype(str)
    pert_mask = cond_values.apply(lambda x: is_single_gene_perturbation(x, regulator))
    return int(pert_mask.sum()) >= min_cells


def validate_regulator_targets(
    regulator: str,
    predicted_targets: set,
    de_df: pd.DataFrame,
    universe_genes: set,
    fdr_thresh: float = 0.05,
    abs_logfc_thresh: float = 0.25,
) -> dict:
    if de_df is None or len(predicted_targets) == 0:
        return {
            "regulator": regulator, "n_predicted_targets": len(predicted_targets),
            "n_testable_targets": 0, "n_supported_edges": 0,
            "support_rate": np.nan, "enrichment_odds_ratio": np.nan,
            "enrichment_p_value": np.nan, "supported_targets": [],
        }

    testable_targets = sorted(set(predicted_targets) & universe_genes)
    sig_de_genes = set(
        de_df[(de_df["fdr"] < fdr_thresh) & (de_df["logFC"].abs() > abs_logfc_thresh)]["gene"]
    )
    supported_targets = [g for g in testable_targets if g in sig_de_genes]

    predicted = set(testable_targets)
    de_set = sig_de_genes & universe_genes
    a = len(predicted & de_set)
    b = len(predicted - de_set)
    c = len(de_set - predicted)
    d = len(universe_genes - predicted - de_set)
    odds_ratio, p_value = fisher_exact([[a, b], [c, d]], alternative="greater")

    return {
        "regulator": regulator,
        "n_predicted_targets": len(predicted_targets),
        "n_testable_targets": len(testable_targets),
        "n_supported_edges": len(supported_targets),
        "support_rate": len(supported_targets) / len(testable_targets) if testable_targets else np.nan,
        "enrichment_odds_ratio": odds_ratio,
        "enrichment_p_value": p_value,
        "supported_targets": supported_targets,
    }


def build_neighbor_dict(edges_df: pd.DataFrame) -> dict:
    neighbors = {}
    for _, row in edges_df.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        neighbors.setdefault(g1, set()).add(g2)
        neighbors.setdefault(g2, set()).add(g1)
    return neighbors


def run_perturb_validation(all_edges, universe_genes, de_cache):
    neighbor_dict = build_neighbor_dict(all_edges)
    results = []
    for regulator, predicted_targets in neighbor_dict.items():
        if regulator not in de_cache:
            continue
        res = validate_regulator_targets(
            regulator=regulator,
            predicted_targets=predicted_targets,
            de_df=de_cache[regulator],
            universe_genes=universe_genes,
        )
        results.append(res)

    df = pd.DataFrame(results)
    if df.empty:
        return df
    valid_mask = df["enrichment_p_value"].notna()
    if valid_mask.sum() > 0:
        _, fdrs, _, _ = multipletests(df.loc[valid_mask, "enrichment_p_value"], method="fdr_bh")
        df.loc[valid_mask, "enrichment_fdr"] = fdrs
    df = df.sort_values(["support_rate", "enrichment_p_value"], ascending=[False, True])
    return df


def extract_supported_edges(perturb_validation_df: pd.DataFrame, all_edges: pd.DataFrame) -> pd.DataFrame:
    supported_map = {
        row["regulator"]: set(row["supported_targets"])
        for _, row in perturb_validation_df.iterrows()
        if isinstance(row["supported_targets"], list)
    }
    supported_rows = []
    for _, row in all_edges.iterrows():
        g1, g2 = row["gene1"], row["gene2"]
        if g1 in supported_map and g2 in supported_map[g1]:
            supported_rows.append({"regulator": g1, "target": g2,
                                   "partial_corr": row["partial_corr"],
                                   "abs_partial_corr": row["abs_partial_corr"]})
        if g2 in supported_map and g1 in supported_map[g2]:
            supported_rows.append({"regulator": g2, "target": g1,
                                   "partial_corr": row["partial_corr"],
                                   "abs_partial_corr": row["abs_partial_corr"]})
    return pd.DataFrame(supported_rows).drop_duplicates()


def plot_perturb_validation(perturb_validation_df, outdir, label):
    if (perturb_validation_df.empty
            or "n_testable_targets" not in perturb_validation_df.columns):
        print(f"  No testable regulators for {label}; skipping perturb-validation plot.")
        return
    df_plot = perturb_validation_df[perturb_validation_df["n_testable_targets"] > 0].copy()
    df_plot = df_plot.sort_values("support_rate", ascending=True).reset_index(drop=True)

    fig, axes = plt.subplots(1, 2, figsize=(14, max(4, len(df_plot) * 0.3 + 1)))  # noqa: F841

    fdr_col = df_plot.get("enrichment_fdr", df_plot["enrichment_p_value"])
    colors = ["#d62728" if (v is not None and not np.isnan(v) and v < 0.05) else "#aec7e8"
              for v in fdr_col]
    axes[0].barh(df_plot["regulator"], df_plot["support_rate"], color=colors)
    mean_sr = df_plot["support_rate"].mean()
    axes[0].axvline(mean_sr, color="gray", linestyle="--", linewidth=1, label=f"mean={mean_sr:.2f}")
    axes[0].set_xlabel("Support Rate")
    axes[0].set_title(f"Perturb-seq Support Rate ({label})\n(red = FDR < 0.05)")
    axes[0].legend(fontsize=8)

    df_sc = df_plot.dropna(subset=["enrichment_odds_ratio", "enrichment_p_value"])
    x = df_sc["enrichment_odds_ratio"]
    y = -np.log10(df_sc["enrichment_p_value"].clip(lower=1e-300))
    sc_plot = axes[1].scatter(x, y, c=y, cmap="RdYlBu_r", alpha=0.8,
                              edgecolors="gray", linewidths=0.3, s=60)
    plt.colorbar(sc_plot, ax=axes[1], label="-log10(p)")
    sig_mask = df_sc["enrichment_p_value"] < 0.05
    for _, row in df_sc[sig_mask].iterrows():
        axes[1].annotate(row["regulator"],
                         (row["enrichment_odds_ratio"], -np.log10(row["enrichment_p_value"] + 1e-300)),
                         fontsize=7, xytext=(4, 2), textcoords="offset points")
    axes[1].axhline(-np.log10(0.05), color="red", linestyle="--", linewidth=0.8, label="p=0.05")
    axes[1].set_xlabel("Enrichment Odds Ratio")
    axes[1].set_ylabel("-log10(p-value)")
    axes[1].set_title(f"Regulator Enrichment ({label})")
    axes[1].legend(fontsize=8)

    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "perturb_validation.png"), bbox_inches="tight")
    plt.close()


def plot_grn_network(validated_edges_df, outdir, label):
    G = nx.DiGraph()
    for _, row in validated_edges_df.iterrows():
        G.add_edge(row["regulator"], row["target"], weight=float(row["abs_partial_corr"]))

    if len(G.nodes) == 0:
        print(f"  [{label}] No validated edges to plot.")
        return

    fig, ax = plt.subplots(figsize=(10, 8))  # noqa: F841
    pos = nx.spring_layout(G, seed=42, k=1.5)
    node_degrees = dict(G.degree())
    node_sizes = [300 + node_degrees[n] * 80 for n in G.nodes()]
    nx.draw_networkx_nodes(G, pos, node_size=node_sizes, node_color="steelblue", alpha=0.85, ax=ax)
    nx.draw_networkx_labels(G, pos, font_size=7, font_color="white", ax=ax)
    edge_weights = [G[u][v]["weight"] * 4 for u, v in G.edges()]
    nx.draw_networkx_edges(G, pos, width=edge_weights, edge_color="gray", alpha=0.6,
                           arrows=True, arrowsize=12, connectionstyle="arc3,rad=0.1", ax=ax)
    ax.set_title(
        f"Validated GRN  {label}  ({G.number_of_nodes()} genes, {G.number_of_edges()} edges)\n"
        "Edge width ∝ |partial correlation|  |  Node size ∝ degree",
        fontsize=10,
    )
    ax.axis("off")
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, "validated_grn_network.png"), bbox_inches="tight", dpi=150)
    plt.close()


# ─── One-time data loading ───────────────────────────────────────────────────

print("Loading common data (GO, perturb-seq)...")

summary_rows = []  # one row per (method, target_density) for this dataset

argv = [a for a in sys.argv[1:] if not a.startswith("-")]
GAUSSIANIZE = ("--gaussianize" in sys.argv
               or os.environ.get("GLASSO_GAUSSIANIZE", "").strip() not in ("", "0"))
COEXPRESSION = ("--coexpression" in sys.argv
                or os.environ.get("GLASSO_COEXPRESSION", "").strip() not in ("", "0"))
_ct = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--coexp-transform=")),
           os.environ.get("GLASSO_COEXP_TRANSFORM", "raw"))
COEXP_TRANSFORM = (_ct or "raw").strip().lower()
if COEXP_TRANSFORM not in ("raw", "pc1", "gauss"):
    raise SystemExit(f"--coexp-transform must be raw|pc1|gauss, got {COEXP_TRANSFORM!r}")
if COEXP_TRANSFORM != "raw" and not COEXPRESSION:
    raise SystemExit("--coexp-transform only applies with --coexpression")
COEXP_TAG = {"raw": "+cos", "pc1": "+cos_pc1", "gauss": "+cos_gauss"}[COEXP_TRANSFORM]
COEXP_DIR = {"raw": "coexpression", "pc1": "coexpression_pc1",
             "gauss": "coexpression_gauss"}[COEXP_TRANSFORM]
KEEP_STALE = ("--keep-stale" in sys.argv
              or os.environ.get("GLASSO_KEEP_STALE", "").strip() not in ("", "0"))
if COEXPRESSION and GAUSSIANIZE:
    raise SystemExit("--coexpression and --gaussianize are mutually exclusive: "
                     "the gaussianize ablation transforms the residualized glasso "
                     "input, which coexpression mode does not build.")
_sub_arg = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--subsample=")),
                os.environ.get("GLASSO_SUBSAMPLE", "").strip() or None)
SUBSAMPLE_N = None
SUBSAMPLE_TAG = None
if _sub_arg:
    _name = _sub_arg[len("subsample_"):] if _sub_arg.startswith("subsample_") else _sub_arg
    SUBSAMPLE_DIR = f"subsample_{_name}"
    if _name.isdigit():
        SUBSAMPLE_N = int(_name)
        SUBSAMPLE_TAG = f"n{_name}"
    else:
        SUBSAMPLE_TAG = _name
    print(f"Subsample variant: contextual sources read {SUBSAMPLE_DIR}/; "
          f"results land in <src>/results1/.../{SUBSAMPLE_TAG}/.")

_sources_arg = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--sources=")), None)
_sources_raw = _sources_arg if _sources_arg is not None else os.environ.get("GLASSO_SOURCES", "")
SOURCES_FILTER = {s.strip() for s in _sources_raw.split(",") if s.strip()} or None
DATASET = (argv[0] if argv else os.environ.get("GLASSO_DATASET", "")).strip()
if not DATASET:
    raise SystemExit("usage: python eval/pert_val.py <dataset> [--gaussianize]   (one dataset per run)")
PARTIALS_DIR = "summary_partials"

_topk_arg = next((a.split("=", 1)[1] for a in sys.argv[1:] if a.startswith("--top-k=")), None)
TOP_K_ALL = "all"
TOP_K_LIST = ([x.strip() if x.strip() == TOP_K_ALL else int(x)
               for x in _topk_arg.split(",") if x.strip()] if _topk_arg else None)
if TOP_K_LIST:
    print(f"Top-K variant: fixing the edge count at {TOP_K_LIST} instead of sweeping "
          f"target density; results land in <src>/results1/.../topk_<K>/.")

if GAUSSIANIZE:
    print(f"Gaussianize variant: quantile-matching {sorted(GAUSSIANIZE_SOURCES)} "
          "to a standard normal per gene; other embeddings skipped.")

for pertdata in [DATASET]:
    # load every available GO reference (prefix -> go_pairs) for this dataset
    go_refs = {}
    for prefix, fname in GO_REFS:
        path = os.path.join(DATA_DIR, pertdata, fname)
        if os.path.exists(path):
            _, go_refs[prefix] = load_go_csv(path)
        else:
            print(f"No {fname} at {path}; skipping '{prefix}' GO evaluation for {pertdata}.")
    has_go = len(go_refs) > 0

    go_only = pertdata in GO_ONLY_DATASETS
    precomputed = pertdata in PRECOMPUTED_UNIVERSE_DATASETS
    if precomputed:
        adata = None
        resp = os.path.join(DATA_DIR, pertdata, "sceptre_input", "response_ids.txt")
        with open(resp) as f:
            unique_genes = [ln.strip() for ln in f if ln.strip()]
        print(f"{pertdata}: precomputed universe of {len(unique_genes)} genes "
              f"(no adapter; sceptre DE only).")
    elif go_only:
        adata = load_counts_adata(pertdata, controls_only=False)
        adata.layers["counts"] = adata.X.copy()   # raw UMI counts, for CSCORE
        sc.pp.normalize_total(adata, target_sum=1e4)
        sc.pp.log1p(adata)
        adata.var["gene_name"] = adata.var["gene_name"].astype(str)
        adata.var_names = adata.var["gene_name"]
        X = adata.X
        if issparse(X):
            mean = np.asarray(X.mean(axis=0)).ravel()
            mean_sq = np.asarray(X.multiply(X).mean(axis=0)).ravel()
            variances = mean_sq - mean ** 2
        else:
            variances = np.var(X, axis=0)
        top_idx = np.argsort(variances)[::-1][:1000]
        unique_genes = adata.var_names[top_idx].tolist()
    else:
        adata = adata_from_adapter(pertdata)
        adata.var["gene_name"] = adata.var["gene_name"].astype(str)
        adata.var_names = adata.var["gene_name"]
        hv = adata.var["highly_variable"].to_numpy()
        unique_genes = adata.var["gene_name"][hv].astype(str).tolist()

    universe_genes = set(unique_genes)

    de_caches = {}

    if go_only:
        print(f"{pertdata}: non-perturbation dataset — GO validation only, skipping DE.")
    else:
        # Wilcoxon DE disabled — use the precomputed sceptre DE table only.
        sceptre_cache = load_sceptre_de_cache(pertdata)
        if sceptre_cache is None:
            print(f"No sceptre DE table for {pertdata}; perturb validation will be skipped.")
        else:
            de_caches["sceptre"] = sceptre_cache
            print(f"DE cache loaded from sceptre for {len(sceptre_cache)} regulators.")


    cscore_embedding = cscore_stat_embedding = cscore_p_embedding = None
    CSCORE_SOURCE_NAMES = {"CSCORE", "CSCORE_cos", "CSCORE_stat", "CSCORE_p"}
    if GAUSSIANIZE:
        print("\n# Skipping CSCORE: gaussianize variant only touches embeddings.")
    elif SOURCES_FILTER is not None and not (CSCORE_SOURCE_NAMES & SOURCES_FILTER):
        print("\n# Skipping CSCORE: excluded by the --sources filter.")
    elif SUBSAMPLE_TAG:
        print(f"\n# CSCORE for {pertdata} from {SUBSAMPLE_DIR}/ "
              f"(cell-matched to the contextual sources).")
        cscore_embedding, cscore_stat_embedding, cscore_p_embedding = \
            cscore_embedding_from_subsample(pertdata, unique_genes)
    elif precomputed:
        print(f"\n# CSCORE for {pertdata} from sceptre_input (no in-memory adapter).")
        cscore_embedding, cscore_stat_embedding, cscore_p_embedding = \
            cscore_embedding_from_sceptre_input(pertdata, unique_genes)
    else:
        cell_mask = (np.ones(adata.n_obs, dtype=bool) if go_only
                     else (adata.obs["control"].to_numpy() == 1))
        cscore_embedding, cscore_stat_embedding, cscore_p_embedding = \
            compute_cscore_embedding(adata, unique_genes, cell_mask)

    sources_to_run = list(EMBEDDING_SOURCES)
    if cscore_embedding is not None:
        sources_to_run.append({
            "name": "CSCORE", "path": None, "format": None,
            "results_dir": CSCORE_RESULTS_DIR, "_embedding": cscore_embedding,
        })
        if COEXPRESSION:
            sources_to_run.append({
                "name": "CSCORE_cos", "path": None, "format": None,
                "results_dir": os.path.join(PROJECT_DIR, "CSCORE_cos", "results1"),
                "_embedding": cscore_embedding,
            })
    if COEXPRESSION and cscore_stat_embedding is not None:
        sources_to_run.append({
            "name": "CSCORE_stat", "path": None, "format": None,
            "results_dir": os.path.join(PROJECT_DIR, "CSCORE_stat", "results1"),
            "_embedding": cscore_stat_embedding,
        })
    if COEXPRESSION and cscore_p_embedding is not None:
        sources_to_run.append({
            "name": "CSCORE_p", "path": None, "format": None,
            "results_dir": os.path.join(PROJECT_DIR, "CSCORE_p", "results1"),
            "_embedding": cscore_p_embedding,
        })
    if GAUSSIANIZE:
        print("\n# Skipping contextual sources: gaussianize variant only touches "
              "the static embeddings.")
    else:
        print(f"\n# Contextual sources for {pertdata}:")
        contextual = build_contextual_sources(pertdata, unique_genes, SOURCES_FILTER)
        if not contextual:
            print("  none available (no subsample_1000 outputs for this dataset).")
        sources_to_run.extend(contextual)
    if COEXPRESSION and (SOURCES_FILTER is None or "CellOracle" in SOURCES_FILTER):
        celloracle_matrix = load_celloracle_score_matrix(pertdata, unique_genes)
        if celloracle_matrix is not None:
            sources_to_run.append({
                "name": "CellOracle", "path": None, "format": None,
                "results_dir": os.path.join(PROJECT_DIR, "CellOracle", "results1"),
                "_embedding": celloracle_matrix,
            })

    if SOURCES_FILTER is not None:
        sources_to_run = [s for s in sources_to_run if s["name"] in SOURCES_FILTER]
        print(f"\n# --sources filter active: running {[s['name'] for s in sources_to_run]} only.")

    # ─── Main loop: embedding source × lam ──────────────────────────────────────

    for source in sources_to_run:
        src_name = source["name"]
        if GAUSSIANIZE and src_name not in GAUSSIANIZE_SOURCES:
            print(f"\n# Skipping {src_name}: already Gaussian, no gaussianized variant.")
            continue
        if GAUSSIANIZE:
            method = f"{src_name}+gauss"
            results_dir = os.path.join(source["results_dir"], "gaussianized")
        elif COEXPRESSION:
            method = (f"{src_name}+raw" if src_name in SCORE_MATRIX_SOURCES
                      else f"{src_name}{COEXP_TAG}")
            results_dir = os.path.join(source["results_dir"], COEXP_DIR)
        else:
            method = src_name
            results_dir = source["results_dir"]
        if SUBSAMPLE_TAG:
            results_dir = os.path.join(results_dir, SUBSAMPLE_TAG)
        print(f"\n{'#'*60}")
        print(f"# Embedding source: {method}")
        print(f"{'#'*60}")

        gene_embedding = source.get("_embedding") or load_embedding(source)
        genes_in_emb = set(gene_embedding.keys())

        input_genes = [g for g in unique_genes if g in genes_in_emb]
        gene_emb_input = np.stack([gene_embedding[g] for g in input_genes])
        print(f"  Input genes: {len(input_genes)}, embedding dim: {gene_emb_input.shape[1]}")

        if COEXPRESSION:
            if src_name in SCORE_MATRIX_SOURCES:
                sim = aligned_score_matrix(gene_emb_input)
                what = {
                    "CSCORE": "CS-CORE co-expression value (baseline, no similarity step)",
                    "CSCORE_stat": "CS-CORE signed test statistic (no similarity step)",
                    "CSCORE_p": "CS-CORE 1-p significance, unsigned (no similarity step)",
                    "CellOracle": ("CellOracle bagging-ridge coefficient, signed, "
                                   f"p < {CELLORACLE_P_THRESHOLD} (no similarity step)"),
                }.get(src_name, "mean of the two attention directions (no similarity step)")
            elif COEXP_TRANSFORM == "raw":
                # No residualization, no standardization, no glasso.
                sim = cosine_similarity_matrix(gene_emb_input)
                what = "cosine on the raw embedding"
            else:
                model_input, residualized = pc1_residualize(gene_emb_input)
                what = ("cosine on the PC1-residualized embedding" if residualized
                        else "cosine on the embedding (residualization not triggered)")
                if COEXP_TRANSFORM == "gauss":
                    model_input = quantile_gaussianize(model_input)
                    what = "cosine on the PC1-residualized, quantile-gaussianized embedding"
                sim = cosine_similarity_matrix(model_input.T)
            p = sim.shape[0]
            off = ~np.eye(p, dtype=bool)
            print(f"  Coexpression mode: {what} "
                  f"({p} genes; off-diagonal mean {sim[off].mean():.3f}, "
                  f"{(sim[off] > 0).mean() * 100:.1f}% positive).")
        else:
            model_input, residualized = pc1_residualize(gene_emb_input)
            if residualized:
                print("  High correlation in embeddings -> residualized (removed top-1 PC).")

            if GAUSSIANIZE:
                model_input = quantile_gaussianize(model_input)
                print("  Per-gene D'Agostino p-values non-uniform -> "
                      "quantile-matched each gene to a standard normal.")

        n_genes_here = len(input_genes)
        max_pairs = n_genes_here * (n_genes_here - 1) / 2
        if TOP_K_LIST:
            k_list = []
            for k in TOP_K_LIST:
                if k == TOP_K_ALL:
                    if not COEXPRESSION:
                        print("  Skipping top-all: only meaningful in coexpression "
                              "mode (the glasso arm scores every pair).")
                        continue
                    iu = np.triu_indices(sim.shape[0], k=1)
                    k = int((np.abs(sim[iu]) > 0).sum())
                    print(f"  top-all resolves to K = {k:,} for {method} "
                          f"(every pair it scores nonzero).")
                if k not in k_list:
                    k_list.append(k)
            targets = [(f"topk_{k}", 2.0 * k / (n_genes_here * (n_genes_here - 1)), k)
                       for k in k_list if k <= max_pairs]
            for k in k_list:
                if k > max_pairs:
                    print(f"  Skipping top-{k}: only {int(max_pairs)} pairs exist "
                          f"among {n_genes_here} genes.")
        else:
            targets = [(f"density_{str(td).replace('.', '_')}", td, np.nan)
                       for td in [0.05, 0.1, 0.15]]

        for td_dirname, target_density, top_k in targets:

            if COEXPRESSION:
                print(f"  Selecting top-scoring edges at target density {target_density}...")
                selection = threshold_similarity_by_density(sim, target_density)
                if selection is None:
                    nan_go = {f"{prefix}_{suf}": np.nan
                              for prefix, _ in GO_REFS for suf in GO_METRIC_SUFFIXES}
                    for de_test in (list(de_caches) or ["none"]):
                        summary_rows.append({
                            "dataset": pertdata, "method": method, "de_test": de_test,
                            "gaussianize": GAUSSIANIZE, "coexpression": COEXPRESSION,
                            "subsample_cells": SUBSAMPLE_N,
                            "target_density": target_density, "top_k": top_k, "lam": np.nan,
                            "actual_density": np.nan,
                            "reg_tested": np.nan, "supported_reg": np.nan,
                            "support_rate": np.nan, "enrich_sig": np.nan,
                            "enrich_sig_rate": np.nan, "validated_edges": np.nan,
                            **nan_go,
                        })
                    continue
                partial_corr, best_lam = selection
                best_lam = round(best_lam, 4)
                graph_mat = partial_corr
                nnz = int((np.abs(partial_corr) > 1e-8).sum() - p)
                density = nnz / (p * (p - 1))
                score_name = {"CSCORE": "coexp", "CSCORE_stat": "|stat|",
                              "CSCORE_p": "1-p"}.get(
                    src_name, "attn" if src_name in SCORE_MATRIX_SOURCES else "cos")
                bar = "" if score_name.startswith("|") else "|"
                print(f"  Selected: {bar}{score_name}{bar} >= {best_lam:.4f}")
                lam_str = f"{best_lam:.4f}".replace(".", "_")
                label = f"{method} {score_name}>={best_lam:.4f}"
            else:
                print(f"  Running Graphical Lasso with target density {target_density}...")
                partial_corr, best_lam, graph_mat, nnz, density, lam_str, label = _fit_glasso(
                    model_input, target_density, method)

            print(f"nnz = {nnz}, density = {density:.4f}")

            adj = (np.abs(graph_mat) > 1e-8).astype(int)
            np.fill_diagonal(adj, 0)
            degrees = adj.sum(axis=1)
            print(f"  Mean degree: {degrees.mean():.1f}  Max: {degrees.max()}  "
                    f"Isolated: {(degrees == 0).sum()}")

            outdir = os.path.join(results_dir, f"{pertdata}/{td_dirname}/best_lam_{lam_str}")
            os.makedirs(outdir, exist_ok=True)

            print(f"\n  {'='*50}")
            print(f"  {label}  ->  {outdir}")
            print(f"  {'='*50}")

            all_edges = get_all_edges_from_partial(partial_corr, input_genes)
            all_edges.to_csv(os.path.join(outdir, "all_edges.csv"), index=False)
            n_neg = int((all_edges["partial_corr"] < 0).sum())
            print(f"  Edges: {len(all_edges)} ({n_neg} negative, "
                  f"{n_neg / max(len(all_edges), 1):.1%}) -> all_edges.csv")

            # GO evaluation (DE-independent; computed once per method/target_density)
            top_k_list = [50, 100, 200, 500, 1000, 2000]
            top_k_list = [k for k in top_k_list if k <= len(all_edges) // 2]
            go_metrics = {
                f"{prefix}_{suf}": np.nan
                for prefix, _ in GO_REFS for suf in GO_METRIC_SUFFIXES
            }
            for prefix, go_pairs in go_refs.items():
                fsuffix = "" if prefix == "go" else f"_{prefix}"
                go_result = evaluate_edges_with_go(
                    all_edges=all_edges, go_pairs=go_pairs, gene_names=input_genes, top_k_list = top_k_list,
                )
                go_result["per_k"].to_csv(
                    os.path.join(outdir, f"go_evaluation{fsuffix}_per_k.csv"), index=False)
                print(f"[{prefix}]")
                print(go_result["per_k"].to_string(index=False))

                fig = plot_evaluation_results(go_result, title_suffix=f"({label}) [{prefix}]")
                fig.savefig(os.path.join(outdir, f"go_evaluation{fsuffix}.png"), bbox_inches="tight", dpi=150)
                plt.close(fig)

                go_all = go_result["all_edges_results"]
                go_metrics[f"{prefix}_auroc"] = float(go_result["auroc"])
                go_metrics[f"{prefix}_auroc_p"] = float(go_result["auroc_p_value"])
                go_metrics[f"{prefix}_auprc"] = float(go_result["auprc"])
                go_metrics[f"{prefix}_auprc_fold"] = float(go_result["auprc_fold_over_random"])
                go_metrics[f"{prefix}_precision_all_edges"] = float(go_all["precision@K"])
                go_metrics[f"{prefix}_fisher_p_all_edges"] = float(go_all["fisher_p_value"])

            for de_test, de_cache in de_caches.items():
                de_outdir = os.path.join(outdir, de_test)
                os.makedirs(de_outdir, exist_ok=True)
                de_label = f"{label} [{de_test}]"

                perturb_validation_df = run_perturb_validation(all_edges, universe_genes, de_cache)
                perturb_validation_df.to_csv(os.path.join(de_outdir, "perturb_validation.csv"), index=False)
                plot_perturb_validation(perturb_validation_df, de_outdir, de_label)

                # Validated edges + network
                validated_edges_df = extract_supported_edges(perturb_validation_df, all_edges)
                validated_edges_df.to_csv(os.path.join(de_outdir, "validated_edges.csv"), index=False)

                # accumulate one row per (method, target_density, de_test)
                n_reg = len(perturb_validation_df)
                if n_reg:
                    n_supp = int((perturb_validation_df["n_supported_edges"] >= 1).sum())
                    n_enrich = (int((perturb_validation_df["enrichment_fdr"] < 0.05).sum())
                                if "enrichment_fdr" in perturb_validation_df.columns else np.nan)
                else:
                    n_supp, n_enrich = 0, np.nan
                summary_rows.append({
                    "dataset": pertdata, "method": method, "de_test": de_test,
                    "gaussianize": GAUSSIANIZE, "coexpression": COEXPRESSION,
                    "subsample_cells": SUBSAMPLE_N,
                    "target_density": target_density, "top_k": top_k, "lam": best_lam,
                    "actual_density": density,
                    "reg_tested": n_reg, "supported_reg": n_supp,
                    "support_rate": (n_supp / n_reg) if n_reg else np.nan,
                    "enrich_sig": n_enrich,
                    "enrich_sig_rate": (n_enrich / n_reg) if n_reg else np.nan,
                    "validated_edges": len(validated_edges_df),
                    **go_metrics,
                })

                plot_grn_network(validated_edges_df, de_outdir, de_label)

            if not de_caches:
                summary_rows.append({
                    "dataset": pertdata, "method": method, "de_test": "none",
                    "gaussianize": GAUSSIANIZE, "coexpression": COEXPRESSION,
                    "subsample_cells": SUBSAMPLE_N,
                    "target_density": target_density, "top_k": top_k, "lam": best_lam,
                    "actual_density": density,
                    "reg_tested": np.nan, "supported_reg": np.nan,
                    "support_rate": np.nan, "enrich_sig": np.nan,
                    "enrich_sig_rate": np.nan,
                    "validated_edges": np.nan,
                    **go_metrics,
                })

            if not KEEP_STALE:
                prune_superseded_lam_dirs(outdir)

            print(f"  Saved to {outdir}/")
            plt.close('all')
            gc.collect()

    # end of source loop — free large embedding matrix before next pertdata
    del adata, de_caches, go_refs
    gc.collect()


os.makedirs(PARTIALS_DIR, exist_ok=True)
partial_suffix = ("_gauss" if GAUSSIANIZE else
                  (COEXP_TAG.replace("+", "_") if COEXPRESSION else ""))
if TOP_K_LIST:
    partial_suffix += "_topk"
if SUBSAMPLE_TAG:
    partial_suffix += "_" + SUBSAMPLE_TAG
if SOURCES_FILTER is not None:
    partial_suffix += "_only-" + "-".join(sorted(SOURCES_FILTER))
partial_path = os.path.join(PARTIALS_DIR, f"{DATASET.replace('/', '-')}{partial_suffix}.csv")
pd.DataFrame(summary_rows).to_csv(partial_path, index=False)
print(f"\nWrote summary partial for {DATASET} -> {partial_path}")

