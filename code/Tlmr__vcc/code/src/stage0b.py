"""
Stage 0b.1 — does cell-state composition shift under perturbation? (PLAN.md
"analytic causal track", Stage 0b, step 0b.1.)

Measures, on a single-cell Replogle 2022 file, per perturbation k:

    w_k        cycle-phase fractions (G1 / S / G2M) among cells carrying guide k
    w_ctrl,k   the same fractions in non-targeting (NTC) cells, weighted to k's
               gem_group composition (batch-matched control)
    |dw_k|     total-variation distance 0.5 * sum_s |w_k,s - w_ctrl,k,s|

and compares |dw_k| against (a) the exact multinomial sampling floor at k's own
cell count, and (b) the magnitude of k's transcriptional response. It also
directly measures the plan's compositional term

    comp_k = log2( sum_s w_k,s x_s  /  sum_s w_ctrl,k,s x_s )      x_s = NTC mean in phase s

against the observed pseudobulk logFC, so we know what share of the response
we score is cells redistributing between phases rather than genes responding.

Cycle phases use the Tirosh 2016 S / G2M signatures scored Seurat-style on
log1p(CP10k) (signature mean minus expression-bin-matched control-gene mean;
phase = argmax if positive else G1). No scaling step, no regression — this is
the measurement that decides whether stratification is worth building, so it
should be the plainest version.

The single-cell matrix is streamed in row chunks through h5py; nothing bigger
than one chunk (plus small per-group accumulators) is ever resident.

Run: python -m src.stage0b --line RPE1
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd
from scipy import sparse, stats

RAW = Path("data/raw")
PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
SEED = 0
CHUNK = 20_000                 # cells per streamed block
TARGET_SUM = 1e4               # CP10k
N_BINS, N_CTRL_PER_GENE = 25, 50   # scanpy.tl.score_genes defaults
PHASES = ["G1", "S", "G2M"]
NULL_DRAWS = 50                # multinomial draws per perturbation for the sampling floor
MIN_CELLS = 20                 # perturbations below this are reported but not used in correlations
EXPR_FLOOR = 0.05              # CP10k mean in NTC below which a gene is excluded from response norms

SC_FILES = {
    "RPE1": RAW / "replogle2022" / "rpe1_raw_singlecell_01.h5ad",
    "K562_essential": RAW / "replogle2022" / "K562_essential_raw_singlecell_01.h5ad",
    "K562": RAW / "replogle2022" / "K562_gwps_raw_singlecell_01.h5ad",
}
PSEUDOBULK_NPZ = {
    "RPE1": PROC / "RPE1_replogle2022.npz",
    "K562_essential": PROC / "K562_replogle2022.npz",
    "K562": PROC / "K562_replogle2022.npz",
}


# ----------------------------------------------------------------------------
# I/O helpers
# ----------------------------------------------------------------------------
def open_matrix(f: h5py.File):
    """Return (row_reader, n_obs, n_var). Handles dense and CSR-encoded X."""
    X = f["X"]
    if isinstance(X, h5py.Dataset):
        n_obs, n_var = X.shape

        def read(i, j):
            return np.asarray(X[i:j], dtype=np.float32)
    else:
        ds = ad.io.sparse_dataset(X)
        n_obs, n_var = ds.shape

        def read(i, j):
            blk = ds[i:j]
            return blk.toarray().astype(np.float32) if sparse.issparse(blk) else np.asarray(blk, dtype=np.float32)
    return read, n_obs, n_var


def pick_column(df: pd.DataFrame, candidates: list[str], what: str) -> str:
    for c in candidates:
        if c in df.columns:
            return c
    raise KeyError(f"no {what} column among {list(df.columns)}; tried {candidates}")


def load_signatures(var_symbols: pd.Index) -> dict[str, np.ndarray]:
    sig = pd.read_csv(RAW / "signatures" / "tirosh2016_cell_cycle.tsv", sep="\t", comment="#")
    sym_to_idx = {s: i for i, s in enumerate(var_symbols)}
    out, missing = {}, {}
    for phase in ("S", "G2M"):
        idx = []
        miss = []
        for _, r in sig[sig.phase == phase].iterrows():
            names = [r.symbol] + ([r.current_symbol] if isinstance(r.current_symbol, str) else [])
            hit = next((sym_to_idx[n] for n in names if n in sym_to_idx), None)
            (idx.append(hit) if hit is not None else miss.append(r.symbol))
        out[phase] = np.array(idx, dtype=int)
        missing[phase] = miss
    return out, missing


# ----------------------------------------------------------------------------
# core computation
# ----------------------------------------------------------------------------
def normalize_log(block: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """Return (libsize, CP10k linear, log1p CP10k) for a dense block of raw counts."""
    lib = block.sum(1)
    lib_safe = np.where(lib > 0, lib, 1.0)
    cp = block * (TARGET_SUM / lib_safe)[:, None]
    return lib, cp, np.log1p(cp)


def control_gene_sets(gene_mean_log: np.ndarray, sig_idx: dict[str, np.ndarray], rng) -> dict[str, np.ndarray]:
    """scanpy.tl.score_genes' binning: rank all genes by mean, cut into N_BINS
    equal-count bins, and for every signature gene draw N_CTRL_PER_GENE genes
    from its own bin (excluding signature genes). Union per signature."""
    order = np.argsort(gene_mean_log, kind="stable")
    rank = np.empty_like(order)
    rank[order] = np.arange(len(order))
    bins = (rank * N_BINS) // len(order)
    all_sig = np.concatenate(list(sig_idx.values()))
    out = {}
    for phase, idx in sig_idx.items():
        ctrl = set()
        for b in np.unique(bins[idx]):
            pool = np.setdiff1d(np.where(bins == b)[0], all_sig)
            n = min(N_CTRL_PER_GENE * int((bins[idx] == b).sum()), len(pool))
            ctrl.update(rng.choice(pool, size=n, replace=False).tolist())
        out[phase] = np.array(sorted(ctrl), dtype=int)
    return out


def assign_phase(s_score: np.ndarray, g2m_score: np.ndarray) -> np.ndarray:
    phase = np.zeros(len(s_score), dtype=np.int8)           # 0 = G1
    s_wins = (s_score > g2m_score) & (s_score > 0)
    g_wins = (g2m_score >= s_score) & (g2m_score > 0)
    phase[s_wins] = 1
    phase[g_wins] = 2
    return phase


def tv_distance(a: np.ndarray, b: np.ndarray) -> np.ndarray:
    return 0.5 * np.abs(a - b).sum(-1)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="RPE1", choices=list(SC_FILES))
    ap.add_argument("--max-cells", type=int, default=None, help="debug: stop after this many cells")
    args = ap.parse_args()
    line = args.line
    rng = np.random.default_rng(SEED)
    FIGS.mkdir(parents=True, exist_ok=True)

    path = SC_FILES[line]
    print(f"[{line}] opening {path} ({path.stat().st_size / 2**30:.2f} GiB)")
    with h5py.File(path, "r") as f:
        obs = ad.io.read_elem(f["obs"])
        var = ad.io.read_elem(f["var"])
        read, n_obs, n_var = open_matrix(f)
        if args.max_cells:
            n_obs = min(n_obs, args.max_cells)
        print(f"  X: {n_obs} cells x {n_var} genes; obs columns: {list(obs.columns)}; var columns: {list(var.columns)}")

        target_col = pick_column(obs, ["gene", "gene_symbol", "target", "perturbation"], "target-gene")
        batch_col = pick_column(obs, ["gem_group", "gemgroup", "batch", "lane"], "batch")
        sym_col = next((c for c in ["gene_name", "gene_symbol", "symbol"] if c in var.columns), None)
        var_symbols = pd.Index(var[sym_col].astype(str)) if sym_col else var.index.astype(str)

        target = obs[target_col].astype(str).to_numpy()[:n_obs]
        is_ntc = target == "non-targeting"
        batch = pd.Categorical(obs[batch_col].astype(str).to_numpy()[:n_obs])
        batch_codes, batches = batch.codes.astype(int), np.asarray(batch.categories)
        n_batch = len(batches)
        print(f"  NTC cells: {is_ntc.sum()}  perturbed: {(~is_ntc).sum()}  gem_groups: {n_batch}  "
              f"unique targets: {len(np.unique(target[~is_ntc]))}")

        sig_idx, sig_missing = load_signatures(var_symbols)
        print(f"  signature genes found: S {len(sig_idx['S'])}/43  G2M {len(sig_idx['G2M'])}/54  "
              f"missing: {sig_missing}")

        # ---- pass 1: library size, per-gene mean of log1p CP10k (for control-gene bins) ----
        lib_all = np.zeros(n_obs, dtype=np.float32)
        gene_log_sum = np.zeros(n_var, dtype=np.float64)
        for i in range(0, n_obs, CHUNK):
            j = min(i + CHUNK, n_obs)
            lib, _, lg = normalize_log(read(i, j))
            lib_all[i:j] = lib
            gene_log_sum += lg.sum(0)
            print(f"  pass 1: {j}/{n_obs}", end="\r", flush=True)
        print()
        gene_mean_log = gene_log_sum / n_obs
        ctrl_idx = control_gene_sets(gene_mean_log, sig_idx, rng)

        # ---- pass 2: scores -> phase; accumulate per-(target, phase) and per-(NTC batch, phase) sums ----
        pert_names = np.unique(target[~is_ntc])
        pert_code = {g: i for i, g in enumerate(pert_names)}
        n_pert = len(pert_names)
        cell_pert = np.full(n_obs, -1, dtype=int)
        for i, g in enumerate(target):
            if not is_ntc[i]:
                cell_pert[i] = pert_code[g]

        s_score = np.zeros(n_obs, dtype=np.float32)
        g2m_score = np.zeros(n_obs, dtype=np.float32)
        phase_all = np.zeros(n_obs, dtype=np.int8)
        # CP10k linear sums (for pseudobulk means), float64 accumulators
        pert_phase_sum = np.zeros((n_pert, 3, n_var), dtype=np.float64)
        pert_phase_n = np.zeros((n_pert, 3), dtype=np.int64)
        pert_batch_n = np.zeros((n_pert, n_batch), dtype=np.int64)
        ntc_batch_phase_sum = np.zeros((n_batch, 3, n_var), dtype=np.float64)
        ntc_batch_phase_n = np.zeros((n_batch, 3), dtype=np.int64)
        for i in range(0, n_obs, CHUNK):
            j = min(i + CHUNK, n_obs)
            _, cp, lg = normalize_log(read(i, j))
            ss = lg[:, sig_idx["S"]].mean(1) - lg[:, ctrl_idx["S"]].mean(1)
            gg = lg[:, sig_idx["G2M"]].mean(1) - lg[:, ctrl_idx["G2M"]].mean(1)
            ph = assign_phase(ss, gg)
            s_score[i:j], g2m_score[i:j], phase_all[i:j] = ss, gg, ph
            pc, bc, ntc = cell_pert[i:j], batch_codes[i:j], is_ntc[i:j]
            for p in range(3):
                m = (ph == p) & ~ntc
                if m.any():
                    np.add.at(pert_phase_sum[:, p, :], pc[m], cp[m])
                    np.add.at(pert_phase_n[:, p], pc[m], 1)
                m = (ph == p) & ntc
                if m.any():
                    np.add.at(ntc_batch_phase_sum[:, p, :], bc[m], cp[m])
                    np.add.at(ntc_batch_phase_n[:, p], bc[m], 1)
            np.add.at(pert_batch_n, (pc[~ntc], bc[~ntc]), 1)
            print(f"  pass 2: {j}/{n_obs}", end="\r", flush=True)
        print()

    # ------------------------------------------------------------------------
    # fractions, matched controls, dw
    # ------------------------------------------------------------------------
    n_k = pert_phase_n.sum(1)
    w_k = pert_phase_n / np.maximum(n_k, 1)[:, None]
    ntc_n_batch = ntc_batch_phase_n.sum(1)
    w_ntc_batch = ntc_batch_phase_n / np.maximum(ntc_n_batch, 1)[:, None]          # (batch, phase)
    w_ntc_global = ntc_batch_phase_n.sum(0) / ntc_batch_phase_n.sum()
    # batch-matched control fraction for k: weight each gem_group's NTC phase mix by k's cell share there
    batch_share = pert_batch_n / np.maximum(n_k, 1)[:, None]
    has_ntc = ntc_n_batch > 0
    w_ctrl = batch_share[:, has_ntc] @ w_ntc_batch[has_ntc]
    w_ctrl /= np.maximum(batch_share[:, has_ntc].sum(1, keepdims=True), 1e-12)   # renormalise if some groups lack NTC
    dw = w_k - w_ctrl
    tv = tv_distance(w_k, w_ctrl)

    # exact sampling floor: multinomial(n_k, w_ctrl) -> TV to w_ctrl, NULL_DRAWS per perturbation
    null_tv = np.zeros((n_pert, NULL_DRAWS))
    for k in range(n_pert):
        if n_k[k] == 0:
            continue
        draws = rng.multinomial(n_k[k], w_ctrl[k] / w_ctrl[k].sum(), size=NULL_DRAWS) / n_k[k]
        null_tv[k] = tv_distance(draws, w_ctrl[k][None, :])
    null_mean = null_tv.mean(1)
    null_p = (null_tv >= tv[:, None]).mean(1)          # one-sided empirical p-value per perturbation
    excess_tv = tv - null_mean

    # NTC-vs-NTC batch heterogeneity: TV of each gem_group's NTC mix to the global NTC mix
    ntc_batch_tv = tv_distance(w_ntc_batch[has_ntc], w_ntc_global[None, :])

    # ------------------------------------------------------------------------
    # transcriptional response vs compositional term (CP10k means, log2 ratio)
    # ------------------------------------------------------------------------
    eps = 1.0 * TARGET_SUM / 1e4 * 0.1     # pseudocount in CP10k units (0.1 = ~1 UMI at 1e5 depth)
    ntc_phase_sum = ntc_batch_phase_sum.sum(0)                       # (phase, gene)
    ntc_phase_n = ntc_batch_phase_n.sum(0)
    x_s = ntc_phase_sum / np.maximum(ntc_phase_n, 1)[:, None]        # NTC mean per phase
    # batch-matched NTC mean for k: mixture of gem_group NTC means by k's batch share
    ntc_batch_mean = ntc_batch_phase_sum.sum(1) / np.maximum(ntc_n_batch, 1)[:, None]      # (batch, gene)
    ntc_matched_mean = (batch_share[:, has_ntc] @ ntc_batch_mean[has_ntc]) / np.maximum(batch_share[:, has_ntc].sum(1, keepdims=True), 1e-12)
    pert_mean = pert_phase_sum.sum(1) / np.maximum(n_k, 1)[:, None]
    expressed = (ntc_phase_sum.sum(0) / max(ntc_phase_n.sum(), 1)) > EXPR_FLOOR

    delta_obs = np.log2((pert_mean[:, expressed] + eps) / (ntc_matched_mean[:, expressed] + eps))
    comp = np.log2(((w_k @ x_s)[:, expressed] + eps) / ((w_ctrl @ x_s)[:, expressed] + eps))
    de_norm = np.linalg.norm(delta_obs, axis=1) / np.sqrt(expressed.sum())      # RMS log2FC over expressed genes
    comp_norm = np.linalg.norm(comp, axis=1) / np.sqrt(expressed.sum())
    comp_share = comp_norm / np.maximum(de_norm, 1e-12)
    cos = (comp * delta_obs).sum(1) / np.maximum(np.linalg.norm(comp, axis=1) * np.linalg.norm(delta_obs, axis=1), 1e-12)
    # variance of delta_obs explained by a least-squares fit on comp (per perturbation)
    beta = (comp * delta_obs).sum(1) / np.maximum((comp * comp).sum(1), 1e-12)
    resid = delta_obs - beta[:, None] * comp
    r2_comp = 1 - (resid ** 2).sum(1) / np.maximum((delta_obs ** 2).sum(1), 1e-12)

    # cross-check DE magnitude against the Stage 0 pseudobulk (per-target mean of Y_pert rows)
    pb = np.load(PSEUDOBULK_NPZ[line], allow_pickle=True)
    pb_targets = pb["pert_target_gene"].astype(str)
    Ypb = np.where(np.isnan(pb["Y_pert"]), 0.0, pb["Y_pert"]).astype(np.float32)
    pb_norm = np.linalg.norm(Ypb[:, pb["expressed_mask"]], axis=1) / np.sqrt(pb["expressed_mask"].sum())
    pb_by_target = pd.Series(pb_norm).groupby(pb_targets).mean()
    de_norm_pb = pb_by_target.reindex(pert_names).to_numpy()

    # ------------------------------------------------------------------------
    # summary statistics
    # ------------------------------------------------------------------------
    ok = n_k >= MIN_CELLS
    def sp(a, b, m=ok):
        m = m & np.isfinite(a) & np.isfinite(b)
        r, p = stats.spearmanr(a[m], b[m])
        return float(r), float(p), int(m.sum())

    top_decile = de_norm >= np.nanquantile(de_norm[ok], 0.9)
    summary = {
        "line": line, "n_cells": int(n_obs), "n_genes": int(n_var), "n_expressed_genes": int(expressed.sum()),
        "n_ntc_cells": int(ntc_phase_n.sum()), "n_perturbations": int(n_pert),
        "n_perturbations_ge_min_cells": int(ok.sum()), "median_cells_per_perturbation": float(np.median(n_k)),
        "ntc_phase_fractions": dict(zip(PHASES, np.round(w_ntc_global, 4).tolist())),
        "ntc_gem_group_tv_to_global_median": float(np.median(ntc_batch_tv)),
        "ntc_gem_group_tv_to_global_max": float(ntc_batch_tv.max()),
        "tv_quantiles_ok": {q: float(np.quantile(tv[ok], q)) for q in (0.1, 0.25, 0.5, 0.75, 0.9, 0.99)},
        "null_tv_median_ok": float(np.median(null_mean[ok])),
        "excess_tv_quantiles_ok": {q: float(np.quantile(excess_tv[ok], q)) for q in (0.25, 0.5, 0.75, 0.9)},
        "frac_perturbations_shift_p<0.01": float((null_p[ok] < 0.01).mean()),
        "frac_perturbations_shift_p<0.001": float((null_p[ok] < 0.001).mean()),
        "frac_perturbations_tv>0.05": float((tv[ok] > 0.05).mean()),
        "frac_perturbations_tv>0.10": float((tv[ok] > 0.10).mean()),
        "spearman_tv_vs_de_norm": sp(tv, de_norm),
        "spearman_excess_tv_vs_de_norm": sp(excess_tv, de_norm),
        "spearman_tv_vs_de_norm_pseudobulk_stage0": sp(tv, de_norm_pb),
        "spearman_tv_vs_n_cells": sp(tv, n_k.astype(float)),
        "spearman_de_norm_vs_n_cells": sp(de_norm, n_k.astype(float)),
        "comp_share_quantiles_ok": {q: float(np.quantile(comp_share[ok], q)) for q in (0.25, 0.5, 0.75, 0.9)},
        "comp_share_median_top_decile_de": float(np.median(comp_share[ok & top_decile])),
        "comp_r2_median_ok": float(np.median(r2_comp[ok])),
        "comp_r2_median_top_decile_de": float(np.median(r2_comp[ok & top_decile])),
        "comp_cos_median_ok": float(np.median(cos[ok])),
        "comp_cos_median_top_decile_de": float(np.median(cos[ok & top_decile])),
        "signature_genes_missing": sig_missing,
    }
    print(json.dumps(summary, indent=1, default=str))

    # ------------------------------------------------------------------------
    # persist
    # ------------------------------------------------------------------------
    PROC.mkdir(exist_ok=True)
    np.savez_compressed(
        PROC / f"{line}_strata_0b1.npz",
        pert_names=pert_names, n_cells=n_k, w_pert=w_k.astype(np.float32), w_ctrl=w_ctrl.astype(np.float32),
        dw=dw.astype(np.float32), tv=tv.astype(np.float32), null_tv_mean=null_mean.astype(np.float32),
        null_p=null_p.astype(np.float32), de_norm=de_norm.astype(np.float32), de_norm_pb=de_norm_pb.astype(np.float32),
        comp_share=comp_share.astype(np.float32), comp_r2=r2_comp.astype(np.float32), comp_cos=cos.astype(np.float32),
        pert_phase_n=pert_phase_n, pert_batch_n=pert_batch_n, batches=batches,
        w_ntc_batch=w_ntc_batch.astype(np.float32), w_ntc_global=w_ntc_global.astype(np.float32),
        x_s=x_s.astype(np.float32), var_symbols=np.asarray(var_symbols), expressed=expressed,
        cell_phase=phase_all, cell_s_score=s_score, cell_g2m_score=g2m_score, cell_pert=cell_pert,
        cell_batch=batch_codes.astype(np.int32), cell_is_ntc=is_ntc, cell_libsize=lib_all,
    )
    # per-(perturbation, phase) CP10k sums: Stage 0b.3's stratified targets are built from these
    np.savez(PROC / f"{line}_pert_phase_sums.npz", pert_names=pert_names, pert_phase_sum=pert_phase_sum.astype(np.float32),
             pert_phase_n=pert_phase_n, ntc_batch_phase_sum=ntc_batch_phase_sum.astype(np.float32),
             ntc_batch_phase_n=ntc_batch_phase_n, batches=batches, var_symbols=np.asarray(var_symbols))

    # per-perturbation table for eyeballing
    tab = pd.DataFrame({
        "target": pert_names, "n_cells": n_k, **{f"w_{p}": w_k[:, i] for i, p in enumerate(PHASES)},
        **{f"dw_{p}": dw[:, i] for i, p in enumerate(PHASES)}, "tv": tv, "null_tv_mean": null_mean,
        "null_p": null_p, "de_rms_log2fc": de_norm, "de_rms_log2fc_pseudobulk": de_norm_pb,
        "comp_share": comp_share, "comp_r2": r2_comp, "comp_cos": cos,
    }).sort_values("tv", ascending=False)
    tab.to_csv(REPORTS / f"stage0b1_{line}_per_perturbation.csv", index=False, float_format="%.4f")
    with open(REPORTS / f"stage0b1_{line}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)

    make_figure(line, tv, null_mean, de_norm, comp_share, n_k, ok, summary)
    print(f"wrote reports/stage0b1_{line}_summary.json, reports/stage0b1_{line}_per_perturbation.csv, "
          f"reports/figs/stage0b1_{line}.png, data/proc/{line}_strata_0b1.npz")


def make_figure(line, tv, null_mean, de_norm, comp_share, n_k, ok, summary):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blue, orange, ink, muted, grid = "#2a78d6", "#eb6834", "#1a1a19", "#6b6a63", "#e6e5df"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink, "xtick.color": muted,
                         "ytick.color": muted, "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), facecolor="#fcfcfb")
    for ax in axes:
        ax.set_facecolor("#fcfcfb"); ax.grid(True, color=grid, linewidth=0.6); ax.set_axisbelow(True)

    ax = axes[0]
    bins = np.linspace(0, max(0.3, np.quantile(tv[ok], 0.995)), 40)
    ax.hist(tv[ok], bins=bins, color=blue, alpha=0.9, label="observed |Δw| (TV distance)")
    ax.hist(null_mean[ok], bins=bins, histtype="step", color=orange, linewidth=2, label="multinomial sampling floor")
    ax.set_xlabel("|Δw| = ½ Σ|w_pert − w_ctrl|  (phase-fraction shift)"); ax.set_ylabel("perturbations")
    ax.legend(frameon=False, fontsize=8); ax.set_title(f"{line}: composition shift per perturbation", loc="left", color=ink)

    ax = axes[1]
    ax.scatter(de_norm[ok], tv[ok], s=6, color=blue, alpha=0.5, linewidths=0)
    r, p, n = summary["spearman_tv_vs_de_norm"]
    ax.set_xlabel("response magnitude (RMS log2FC over expressed genes)"); ax.set_ylabel("|Δw|")
    ax.set_title(f"|Δw| vs response, Spearman ρ={r:.2f} (n={n})", loc="left", color=ink)
    ax.set_xscale("log")

    ax = axes[2]
    ax.scatter(de_norm[ok], comp_share[ok], s=6, color=blue, alpha=0.5, linewidths=0)
    ax.axhline(1.0, color=muted, linewidth=1, linestyle="--")
    ax.set_xscale("log"); ax.set_yscale("log")
    ax.set_xlabel("response magnitude (RMS log2FC)"); ax.set_ylabel("‖composition term‖ / ‖observed Δ‖")
    ax.set_title(f"compositional share, median={summary['comp_share_quantiles_ok'][0.5]:.2f}", loc="left", color=ink)
    fig.tight_layout()
    fig.savefig(FIGS / f"stage0b1_{line}.png", dpi=150)


if __name__ == "__main__":
    main()
