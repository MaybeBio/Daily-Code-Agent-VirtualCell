"""
Stage 0b.2 — the power budget for stratification (PLAN.md, Stage 0b, step
0b.2: "Choose the number of strata by a power calculation against the
silent-gene noise floor from Stage 0, not by preference").

0b.1 established that phase composition shifts and that the shift is
entangled with the response. That decides stratification is needed. It does
not say how many strata the data can pay for. This step measures the price.

What it measures, per cycle phase s and per cell count n:

    noise(n, s) = RMS log2FC of a pseudobulk of n NTC cells of phase s
                  against a batch-matched NTC reference of the SAME phase

built by splitting each phase's NTC cells into two disjoint halves (A / B,
split stratified by gem_group), cutting half A into disjoint random groups of
n cells, and scoring each group against a reference mixed out of half B's
per-gem_group means with the group's own gem_group weights. No real effect is
present in such a comparison, so whatever RMS logFC comes out is the floor a
real per-stratum estimate has to clear.

Why NTC cells rather than Stage 0's `target_silent` perturbations: the plan
names the silent-gene sample as the noise reference, and Stage 0 does carry
217 of them for RPE1 -- but those are pseudobulk rows at one row per guide,
with no cell-level resolution and no phase, so they cannot give noise as a
function of n *within a stratum*. The NTC construction is the same idea
(compare something with no effect through the identical pipeline) at the
resolution this step needs. Stage 0's silent-gene floor is read back in as a
cross-check on the unstratified end of the curve.

Also recorded here, because 0b.2 asks for it and the answer is cheap once the
per-cell assignments exist: how far sequencing depth differs between each
perturbation's cells and its matched control, per phase. The plan says depth
is technical and must be REGRESSED OUT rather than stratified on; this
quantifies how much there is to regress.

Reads the per-cell assignments and per-(perturbation, phase) sums that 0b.1
already wrote, so the phase calls are identical to 0b.1's by construction.
Only the 11,485 NTC rows are pulled from the 8.7GB matrix.

Run: python -m src.stage0b2 --line RPE1
"""
import argparse
import json
from pathlib import Path

import anndata as ad
import h5py
import numpy as np
import pandas as pd

RAW = Path("data/raw")
PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
SEED = 0
TARGET_SUM = 1e4
EPS = 0.1                      # CP10k pseudocount, identical to stage0b.py
PHASES = ["G1", "S", "G2M"]
N_SPLITS = 8                   # independent A/B splits per phase
GROUP_SIZES = [5, 10, 20, 40, 80, 160, 320]
READ_CHUNK = 4000
PER_GENE_REF_N = [20, 80]      # cell counts at which the per-gene floor is stored

SC_FILES = {
    "RPE1": RAW / "replogle2022" / "rpe1_raw_singlecell_01.h5ad",
    "K562_essential": RAW / "replogle2022" / "K562_essential_raw_singlecell_01.h5ad",
    "K562": RAW / "replogle2022" / "K562_gwps_raw_singlecell_01.h5ad",
}
# K562_essential maps to the gwps pseudobulk: Stage 0 was run on the genome-wide
# screen, and the essential screen is a separate experiment over a subset of the
# same targets. Used as a SCALE reference only, never as a matched control.
STAGE0_NPZ = {"RPE1": PROC / "RPE1_replogle2022.npz", "K562": PROC / "K562_replogle2022.npz",
              "K562_essential": PROC / "K562_replogle2022.npz"}


def read_rows_cp10k(path: Path, rows: np.ndarray) -> np.ndarray:
    """CP10k-normalised dense block for the given row indices (sorted)."""
    with h5py.File(path, "r") as f:
        X = f["X"]
        ds = X if isinstance(X, h5py.Dataset) else ad.io.sparse_dataset(X)
        out = np.empty((len(rows), X.shape[1]), dtype=np.float32)
        for i in range(0, len(rows), READ_CHUNK):
            blk = np.asarray(ds[rows[i:i + READ_CHUNK]], dtype=np.float32)
            lib = blk.sum(1)
            out[i:i + READ_CHUNK] = blk * (TARGET_SUM / np.where(lib > 0, lib, 1.0))[:, None]
            print(f"  reading NTC rows: {min(i + READ_CHUNK, len(rows))}/{len(rows)}", end="\r", flush=True)
    print()
    return out


def stratified_halves(batch: np.ndarray, rng) -> tuple[np.ndarray, np.ndarray]:
    """Split cell positions into two halves with matched gem_group mixes."""
    a, b = [], []
    for grp in np.unique(batch):
        idx = np.where(batch == grp)[0]
        rng.shuffle(idx)
        cut = len(idx) // 2
        a.append(idx[:cut])
        b.append(idx[cut:])
    return np.concatenate(a), np.concatenate(b)


def batch_means(cp: np.ndarray, batch: np.ndarray, n_batch: int) -> tuple[np.ndarray, np.ndarray]:
    """Per-gem_group mean CP10k over the given cells; also cells per group."""
    sums = np.zeros((n_batch, cp.shape[1]), dtype=np.float64)
    counts = np.zeros(n_batch, dtype=np.int64)
    np.add.at(sums, batch, cp)
    np.add.at(counts, batch, 1)
    means = sums / np.maximum(counts, 1)[:, None]
    return means, counts


def matched_reference(group_batch: np.ndarray, ref_means: np.ndarray, ref_counts: np.ndarray,
                      n_batch: int) -> np.ndarray:
    """Mix the reference's per-gem_group means with the group's own gem_group weights."""
    share = np.bincount(group_batch, minlength=n_batch).astype(np.float64)
    share[ref_counts == 0] = 0.0            # a group cell in a gem_group with no reference cell
    total = share.sum()
    if total == 0:
        return ref_means[ref_counts > 0].mean(0)
    return (share / total) @ ref_means


def logfc(group_mean: np.ndarray, ref: np.ndarray, expressed: np.ndarray) -> np.ndarray:
    return np.log2((group_mean[expressed] + EPS) / (ref[expressed] + EPS))


def noise_curve(cp: np.ndarray, batch: np.ndarray, expressed: np.ndarray, n_batch: int,
                label: str, rng) -> tuple[dict[int, list[float]], dict[int, np.ndarray]]:
    """noise(n) for one stratum: RMS logFC of n-cell NTC groups vs matched NTC.

    Returns the per-group RMS values (the floor as a single number per n) and
    the PER-GENE standard deviation of those same logFC vectors. The per-gene
    version is what tells a weak response apart from a response concentrated in
    a few hundred genes, and it is the weighting Stage 1 needs.
    """
    n_genes = int(expressed.sum())
    out: dict[int, list[float]] = {n: [] for n in GROUP_SIZES}
    gsum = {n: np.zeros(n_genes) for n in GROUP_SIZES}
    gsq = {n: np.zeros(n_genes) for n in GROUP_SIZES}
    gn = {n: 0 for n in GROUP_SIZES}
    kept = {n: [] for n in PER_GENE_REF_N}   # logFC vectors kept to measure the null hit rate
    for split in range(N_SPLITS):
        a_idx, b_idx = stratified_halves(batch, rng)
        ref_means, ref_counts = batch_means(cp[b_idx], batch[b_idx], n_batch)
        for n in GROUP_SIZES:
            if n * 2 > len(a_idx):          # need at least two groups to be worth a draw
                continue
            perm = a_idx.copy()
            rng.shuffle(perm)
            n_groups = len(perm) // n
            for g in range(n_groups):
                cells = perm[g * n:(g + 1) * n]
                ref = matched_reference(batch[cells], ref_means, ref_counts, n_batch)
                lfc = logfc(cp[cells].mean(0), ref, expressed)
                out[n].append(float(np.sqrt((lfc ** 2).mean())))
                gsum[n] += lfc
                gsq[n] += lfc ** 2
                gn[n] += 1
                if n in kept:
                    kept[n].append(lfc.astype(np.float32))
        print(f"  {label}: split {split + 1}/{N_SPLITS}", end="\r", flush=True)
    print()
    per_gene = {n: np.sqrt(np.maximum(gsq[n] / gn[n] - (gsum[n] / gn[n]) ** 2, 0.0))
                for n in GROUP_SIZES if gn[n] > 1}
    # how many genes an EMPTY comparison already pushes past 2x its own gene's
    # SD -- the count a real perturbation has to beat, measured not assumed
    null_hits = {}
    for n, vecs in kept.items():
        if n in per_gene and vecs:
            thr = 2.0 * per_gene[n]
            null_hits[n] = float(np.median([int((np.abs(v) > thr).sum()) for v in vecs]))
    return {n: v for n, v in out.items() if v}, per_gene, null_hits


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--line", default="RPE1", choices=list(SC_FILES))
    args = ap.parse_args()
    line = args.line
    rng = np.random.default_rng(SEED)
    FIGS.mkdir(parents=True, exist_ok=True)

    strata = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    sums = np.load(PROC / f"{line}_pert_phase_sums.npz", allow_pickle=True)
    expressed = strata["expressed"]
    n_batch = len(strata["batches"])
    cell_phase = strata["cell_phase"]
    cell_batch = strata["cell_batch"].astype(int)
    is_ntc = strata["cell_is_ntc"]
    libsize = strata["cell_libsize"]
    pert_phase_n = strata["pert_phase_n"]
    pert_names = strata["pert_names"].astype(str)

    ntc_rows = np.where(is_ntc)[0]
    print(f"[{line}] NTC cells {len(ntc_rows)}, genes used {int(expressed.sum())}, gem_groups {n_batch}")
    cp = read_rows_cp10k(SC_FILES[line], ntc_rows)
    ntc_phase = cell_phase[ntc_rows]
    ntc_batch = cell_batch[ntc_rows]

    # ---- noise floor per stratum, and unstratified for comparison -----------
    # "cycling" = S + G2M pooled. 0b.1 found the shift runs along G1 vs the rest,
    # and the per-phase cell budget below is too thin to keep S and G2M apart, so
    # the merged stratum's floor has to be measured rather than interpolated: a
    # pooled stratum carries its own within-stratum heterogeneity.
    selections = {name: ntc_phase == p for p, name in enumerate(PHASES)}
    selections["cycling (S+G2M)"] = np.isin(ntc_phase, [1, 2])
    selections["unstratified"] = np.ones(len(ntc_phase), dtype=bool)
    curves, per_gene, null_hits = {}, {}, {}
    for name, sel in selections.items():
        print(f"  stratum {name}: {int(sel.sum())} NTC cells")
        curves[name], per_gene[name], null_hits[name] = noise_curve(
            cp[sel], ntc_batch[sel], expressed, n_batch, name, rng)

    table = []
    for name, curve in curves.items():
        for n, vals in sorted(curve.items()):
            v = np.asarray(vals)
            table.append({"stratum": name, "n_cells": n, "n_draws": len(v), "noise_median": float(np.median(v)),
                          "noise_mean": float(v.mean()), "noise_p90": float(np.quantile(v, 0.9))})
    noise_df = pd.DataFrame(table)
    print(noise_df.to_string(index=False))

    # ---- what the noise floor costs: cells available per stratum -----------
    budget = []
    for p, name in enumerate(PHASES):
        n_ks = pert_phase_n[:, p]
        budget.append({
            "stratum": name,
            "median_cells_per_perturbation": float(np.median(n_ks)),
            "q25_cells": float(np.quantile(n_ks, 0.25)),
            "q75_cells": float(np.quantile(n_ks, 0.75)),
            "perturbations_with_0_cells": int((n_ks == 0).sum()),
            "perturbations_ge_10_cells": int((n_ks >= 10).sum()),
            "perturbations_ge_20_cells": int((n_ks >= 20).sum()),
        })
    for name, n_ks in [("cycling (S+G2M)", pert_phase_n[:, 1:].sum(1)),
                       ("unstratified", pert_phase_n.sum(1))]:
        budget.append({
            "stratum": name,
            "median_cells_per_perturbation": float(np.median(n_ks)),
            "q25_cells": float(np.quantile(n_ks, 0.25)),
            "q75_cells": float(np.quantile(n_ks, 0.75)),
            "perturbations_with_0_cells": int((n_ks == 0).sum()),
            "perturbations_ge_10_cells": int((n_ks >= 10).sum()),
            "perturbations_ge_20_cells": int((n_ks >= 20).sum()),
        })
    budget_df = pd.DataFrame(budget)
    print(budget_df.to_string(index=False))

    # ---- depth: how much is there to regress out? --------------------------
    # per (perturbation, phase): mean log10 libsize of its cells minus the
    # batch-matched NTC mean of the same phase, on the same weighting as 0b.1.
    loglib = np.log10(np.maximum(libsize, 1.0))
    n_pert = len(pert_names)
    pert_code = strata["cell_pert"]
    depth_delta = np.full((n_pert, 3), np.nan, dtype=np.float32)
    ntc_bp_sum = np.zeros((n_batch, 3), dtype=np.float64)
    ntc_bp_n = np.zeros((n_batch, 3), dtype=np.int64)
    np.add.at(ntc_bp_sum, (ntc_batch, ntc_phase), loglib[ntc_rows])
    np.add.at(ntc_bp_n, (ntc_batch, ntc_phase), 1)
    ntc_bp_mean = ntc_bp_sum / np.maximum(ntc_bp_n, 1)
    for p in range(3):
        m = (~is_ntc) & (cell_phase == p)
        codes, batches_, vals = pert_code[m], cell_batch[m], loglib[m]
        psum = np.bincount(codes, weights=vals, minlength=n_pert)
        pn = np.bincount(codes, minlength=n_pert)
        # matched NTC depth: weight each gem_group's NTC depth by the perturbation's cell share there
        share = np.zeros((n_pert, n_batch), dtype=np.float64)
        np.add.at(share, (codes, batches_), 1.0)
        ok_b = ntc_bp_n[:, p] > 0
        w = share[:, ok_b]
        denom = w.sum(1)
        ref = np.divide(w @ ntc_bp_mean[ok_b, p], np.maximum(denom, 1e-12))
        with np.errstate(invalid="ignore", divide="ignore"):
            depth_delta[:, p] = np.where(pn > 0, psum / np.maximum(pn, 1) - ref, np.nan)
    depth_summary = {
        name: {
            "median_delta_log10_libsize": float(np.nanmedian(depth_delta[:, p])),
            "p10": float(np.nanquantile(depth_delta[:, p], 0.1)),
            "p90": float(np.nanquantile(depth_delta[:, p], 0.9)),
            "frac_abs_gt_0.1": float(np.nanmean(np.abs(depth_delta[:, p]) > 0.1)),
        }
        for p, name in enumerate(PHASES)
    }

    # ---- Stage 0 silent-gene floor, as a cross-check on the unstratified end
    stage0_floor = None
    if line in STAGE0_NPZ and STAGE0_NPZ[line].exists():
        s0 = np.load(STAGE0_NPZ[line], allow_pickle=True)
        Y = np.where(np.isnan(s0["Y_pert"]), 0.0, s0["Y_pert"])
        mask = s0["expressed_mask"]
        silent = s0["target_silent"]
        rms = np.sqrt((Y[:, mask] ** 2).mean(1))
        stage0_floor = {
            "n_silent_perturbations": int(silent.sum()),
            "silent_rms_log2fc_median": float(np.median(rms[silent])),
            "all_rms_log2fc_median": float(np.median(rms)),
            "note": "pseudobulk rows, one per guide; no phase resolution -- scale reference only",
        }

    summary = {
        "line": line,
        "n_ntc_cells": int(len(ntc_rows)),
        "n_genes_scored": int(expressed.sum()),
        "n_splits_per_stratum": N_SPLITS,
        "group_sizes": GROUP_SIZES,
        "noise_floor": noise_df.to_dict("records"),
        "cell_budget": budget_df.to_dict("records"),
        "null_genes_past_2sd": {k: v for k, v in null_hits.items()},
        "depth_delta_log10_libsize": depth_summary,
        "stage0_silent_gene_floor": stage0_floor,
    }
    print(json.dumps({k: v for k, v in summary.items() if k not in ("noise_floor", "cell_budget")},
                     indent=1, default=str))

    np.savez_compressed(
        PROC / f"{line}_noise_floor_0b2.npz",
        strata=np.asarray(list(curves.keys())),
        n_cells=np.asarray(sorted({n for c in curves.values() for n in c})),
        noise_median=np.asarray([[np.median(curves[s][n]) if n in curves[s] else np.nan
                                  for n in sorted({m for c in curves.values() for m in c})]
                                 for s in curves]),
        depth_delta=depth_delta, pert_names=pert_names,
        var_symbols=strata["var_symbols"][expressed],
        per_gene_strata=np.asarray(list(per_gene)),
        per_gene_n=np.asarray(PER_GENE_REF_N),
        # per-gene noise SD at PER_GENE_REF_N cells, one row per stratum
        null_hits_2sd=np.asarray([[null_hits[s_name].get(n, np.nan) for n in PER_GENE_REF_N]
                                  for s_name in per_gene], dtype=np.float32),
        per_gene_sd=np.asarray([[per_gene[s_name][n] if n in per_gene[s_name]
                                 else np.full(int(expressed.sum()), np.nan)
                                 for n in PER_GENE_REF_N] for s_name in per_gene], dtype=np.float32),
    )
    noise_df.to_csv(REPORTS / f"stage0b2_{line}_noise_floor.csv", index=False, float_format="%.5f")
    with open(REPORTS / f"stage0b2_{line}_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1, default=str)
    make_figure(line, noise_df, budget_df)
    print(f"wrote reports/stage0b2_{line}_summary.json, reports/stage0b2_{line}_noise_floor.csv, "
          f"reports/figs/stage0b2_{line}.png, data/proc/{line}_noise_floor_0b2.npz")


def make_figure(line, noise_df, budget_df):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    ink, muted, grid = "#1a1a19", "#6b6a63", "#e6e5df"
    colors = {"G1": "#2a78d6", "S": "#eb6834", "G2M": "#2f9e6f",
              "cycling (S+G2M)": "#8b5cf6", "unstratified": "#6b6a63"}
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 2, figsize=(9.5, 3.6), facecolor="#fcfcfb")
    for ax in axes:
        ax.set_facecolor("#fcfcfb")
        ax.grid(True, color=grid, linewidth=0.6)
        ax.set_axisbelow(True)

    ax = axes[0]
    for name, grp in noise_df.groupby("stratum"):
        grp = grp.sort_values("n_cells")
        ax.plot(grp.n_cells, grp.noise_median, "o-", color=colors.get(name, ink), linewidth=1.8,
                markersize=4, label=name, linestyle="--" if name == "unstratified" else "-")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("cells in the pseudobulk group")
    ax.set_ylabel("noise floor (RMS log2FC, NTC vs NTC)")
    ax.set_title(f"{line}: what an empty comparison scores", loc="left", color=ink)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    order = [r for r in budget_df.stratum]
    ax.bar(order, budget_df.median_cells_per_perturbation,
           color=[colors.get(s, ink) for s in order], alpha=0.9)
    for i, r in enumerate(budget_df.itertuples()):
        ax.plot([i, i], [r.q25_cells, r.q75_cells], color=ink, linewidth=1.4)
    ax.set_yscale("log")
    ax.set_ylabel("cells per perturbation")
    ax.set_title("cells available per stratum (median, IQR)", loc="left", color=ink)
    fig.tight_layout()
    fig.savefig(FIGS / f"stage0b2_{line}.png", dpi=150)


if __name__ == "__main__":
    main()
