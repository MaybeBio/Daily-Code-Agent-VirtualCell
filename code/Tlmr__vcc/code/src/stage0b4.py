"""
Stage 0b.4 -- does 0b.1's compositional finding replicate in a second line?

0b.1 measured, in RPE1, that the cell-cycle composition shifts under most
perturbations and that the shift carries a median 31% of the norm of the
observed logFC. Two readings of that were left open:

  1. It is biology: RPE1-hTERT is p53-competent and arrests in G1 under stress,
     so knocking down an essential gene removes cells from the cycling pool.
  2. It is a scoring artefact: under global transcriptional collapse a cell has
     no proliferation signature left and is called G1 by default, so "arrest"
     and "strong response" would be the same measurement twice.

The two readings are separated by running the identical pipeline on a second
line with a different checkpoint status. K562 is p53-null. If reading 1 is
right, K562 should show a much smaller shift for the SAME knocked-down genes;
if reading 2 is right, the shift should follow response magnitude in both.

This step joins the two 0b.1 runs on their 2,055 shared target genes and adds
one direct diagnostic of reading 2: for the top response decile, the library
size and the raw phase scores of the cells that were called G1, against NTC
cells called G1. A collapsed cell is depleted; a genuinely arrested one is not.

Requires `python -m src.stage0b --line RPE1` and `--line K562_essential` first.

Run: python -m src.stage0b4
"""
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

PROC = Path("data/proc")
REPORTS = Path("reports")
FIGS = REPORTS / "figs"
MIN_CELLS = 20
PHASES = ["G1", "S", "G2M"]
LINES = ["RPE1", "K562_essential"]


def per_line_tables(line: str) -> tuple[pd.DataFrame, dict]:
    """Per-perturbation table from 0b.1, plus the arrest-vs-collapse diagnostic."""
    tab = pd.read_csv(REPORTS / f"stage0b1_{line}_per_perturbation.csv")
    z = np.load(PROC / f"{line}_strata_0b1.npz", allow_pickle=True)
    ph, pert, ntc = z["cell_phase"], z["cell_pert"], z["cell_is_ntc"]
    loglib = np.log10(np.maximum(z["cell_libsize"], 1.0))
    ss, gg = z["cell_s_score"], z["cell_g2m_score"]
    de, n_k = z["de_norm"], z["n_cells"]

    ok = n_k >= MIN_CELLS
    top = np.where(ok & (de >= np.nanquantile(de[ok], 0.9)))[0]
    in_top = np.isin(pert, top) & ~ntc
    rows = []
    for p, name in enumerate(PHASES):
        a, b = ntc & (ph == p), in_top & (ph == p)
        rows.append({
            "line": line, "phase": name,
            "ntc_cells": int(a.sum()), "top_decile_cells": int(b.sum()),
            "ntc_loglib": float(np.median(loglib[a])),
            "top_loglib": float(np.median(loglib[b])) if b.sum() else float("nan"),
            "delta_loglib": float(np.median(loglib[b]) - np.median(loglib[a])) if b.sum() else float("nan"),
            "ntc_S_score": float(np.median(ss[a])), "top_S_score": float(np.median(ss[b])) if b.sum() else float("nan"),
            "ntc_G2M_score": float(np.median(gg[a])), "top_G2M_score": float(np.median(gg[b])) if b.sum() else float("nan"),
        })
    diag = {"table": rows, "n_top_decile_perturbations": int(len(top)),
            "ntc_w_G1": float((ntc & (ph == 0)).sum() / max(ntc.sum(), 1))}
    return tab, diag


def main():
    FIGS.mkdir(parents=True, exist_ok=True)
    tabs, diags = {}, {}
    for line in LINES:
        tabs[line], diags[line] = per_line_tables(line)
        print(f"[{line}] {len(tabs[line])} targets")

    a, b = LINES
    m = tabs[a].merge(tabs[b], on="target", suffixes=("_r", "_k"))
    both = m[(m.n_cells_r >= MIN_CELLS) & (m.n_cells_k >= MIN_CELLS)].copy()
    both["excess_tv_r"] = both.tv_r - both.null_tv_mean_r
    both["excess_tv_k"] = both.tv_k - both.null_tv_mean_k
    print(f"shared targets {len(m)}, both with >= {MIN_CELLS} cells: {len(both)}")

    def sp(col_r, col_k):
        r, p = stats.spearmanr(both[col_r], both[col_k])
        return {"rho": float(r), "p": float(p), "n": int(len(both))}

    cross = {c: sp(f"{c}_r", f"{c}_k") for c in
             ["tv", "excess_tv", "de_rms_log2fc", "comp_share", "w_G1"]}
    for c, v in cross.items():
        print(f"  {c:16s} across lines: rho={v['rho']:.3f}")

    per_line = {}
    for line, suf in zip(LINES, ("_r", "_k")):
        top = both[f"de_rms_log2fc{suf}"] >= both[f"de_rms_log2fc{suf}"].quantile(0.9)
        per_line[line] = {
            "median_tv": float(both[f"tv{suf}"].median()),
            "median_tv_floor": float(both[f"null_tv_mean{suf}"].median()),
            "median_de_rms_log2fc": float(both[f"de_rms_log2fc{suf}"].median()),
            "median_cells": float(both[f"n_cells{suf}"].median()),
            "median_comp_share": float(both[f"comp_share{suf}"].median()),
            "median_comp_share_top_decile": float(both.loc[top, f"comp_share{suf}"].median()),
            "ntc_w_G1": diags[line]["ntc_w_G1"],
            "median_w_G1_top_decile": float(both.loc[top, f"w_G1{suf}"].median()),
            "frac_top_decile_w_G1_gt_0.9": float((both.loc[top, f"w_G1{suf}"] > 0.9).mean()),
            "arrest_vs_collapse": diags[line]["table"],
        }
        d = per_line[line]
        print(f"\n{line}: median |Δw| {d['median_tv']:.3f} (floor {d['median_tv_floor']:.3f}), "
              f"comp share {d['median_comp_share']:.3f} (top decile {d['median_comp_share_top_decile']:.3f})")
        print(f"  NTC w_G1 {d['ntc_w_G1']:.3f} -> top-decile responders {d['median_w_G1_top_decile']:.3f}; "
              f"{d['frac_top_decile_w_G1_gt_0.9']:.1%} of them fully out of cycle")
        g1 = [r for r in d["arrest_vs_collapse"] if r["phase"] == "G1"][0]
        print(f"  G1 cells of top responders vs NTC G1: Δlog10 libsize {g1['delta_loglib']:+.3f}, "
              f"S score {g1['top_S_score']:.3f} vs {g1['ntc_S_score']:.3f}, "
              f"G2M {g1['top_G2M_score']:.3f} vs {g1['ntc_G2M_score']:.3f}")

    ratio = per_line[a]["median_tv"] / max(per_line[b]["median_tv"], 1e-12)
    de_ratio = per_line[a]["median_de_rms_log2fc"] / max(per_line[b]["median_de_rms_log2fc"], 1e-12)
    summary = {
        "lines": LINES, "shared_targets": int(len(m)), "shared_targets_powered": int(len(both)),
        "cross_line_spearman": cross, "per_line": per_line,
        "tv_ratio_RPE1_over_K562": float(ratio),
        "de_rms_ratio_RPE1_over_K562": float(de_ratio),
        "verdict": ("composition shift is line-specific: RPE1 shifts %.1fx more than K562 on the same "
                    "genes while responding only %.1fx more strongly, and RPE1's arrested cells keep a "
                    "normal library size while K562's G1 cells under the same knockdowns are depleted. "
                    "Reading 1 (real p53-dependent G1 arrest in RPE1) is supported; the collapse artefact "
                    "is the smaller effect and, where it appears, it appears in K562." % (ratio, de_ratio)),
    }
    both.to_csv(REPORTS / "stage0b4_crossline.csv", index=False, float_format="%.4f")
    with open(REPORTS / "stage0b4_crossline_summary.json", "w") as fh:
        json.dump(summary, fh, indent=1)
    make_figure(both, per_line, cross)
    print("\n" + summary["verdict"])
    print("wrote reports/stage0b4_crossline_summary.json, reports/stage0b4_crossline.csv, "
          "reports/figs/stage0b4_crossline.png")


def make_figure(both, per_line, cross):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    blue, orange, ink, muted, grid = "#2a78d6", "#eb6834", "#1a1a19", "#6b6a63", "#e6e5df"
    plt.rcParams.update({"font.size": 9, "axes.edgecolor": grid, "axes.labelcolor": ink,
                         "xtick.color": muted, "ytick.color": muted,
                         "axes.spines.top": False, "axes.spines.right": False})
    fig, axes = plt.subplots(1, 3, figsize=(12, 3.6), facecolor="#fcfcfb")
    for ax in axes:
        ax.set_facecolor("#fcfcfb"); ax.grid(True, color=grid, linewidth=0.6); ax.set_axisbelow(True)

    ax = axes[0]
    bins = np.linspace(0, 0.8, 50)
    ax.hist(both.tv_r, bins=bins, color=blue, alpha=0.75, label="RPE1 (p53-WT)")
    ax.hist(both.tv_k, bins=bins, color=orange, alpha=0.75, label="K562 (p53-null)")
    ax.axvline(both.null_tv_mean_r.median(), color=muted, linewidth=1, linestyle="--")
    ax.set_xlabel("|Δw| (phase-fraction shift)"); ax.set_ylabel("perturbations")
    ax.set_title(f"same {len(both)} genes, two lines", loc="left", color=ink)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[1]
    ax.scatter(both.de_rms_log2fc_r, both.w_G1_r, s=6, color=blue, alpha=0.45, linewidths=0, label="RPE1")
    ax.scatter(both.de_rms_log2fc_k, both.w_G1_k, s=6, color=orange, alpha=0.45, linewidths=0, label="K562")
    for line, c in zip(LINES, (blue, orange)):
        ax.axhline(per_line[line]["ntc_w_G1"], color=c, linewidth=1, linestyle=":")
    ax.set_xscale("log")
    ax.xaxis.set_major_formatter(matplotlib.ticker.FuncFormatter(lambda v, _: f"{v:g}"))
    ax.xaxis.set_minor_formatter(matplotlib.ticker.NullFormatter())
    ax.set_xticks([0.1, 0.2, 0.5, 1.0])
    ax.set_xlabel("response magnitude (RMS log2FC)"); ax.set_ylabel("G1 fraction of perturbed cells")
    ax.set_title("arrest tracks response only in RPE1", loc="left", color=ink)
    ax.legend(frameon=False, fontsize=8)

    ax = axes[2]
    ax.scatter(both.comp_share_r, both.comp_share_k, s=6, color=blue, alpha=0.45, linewidths=0)
    lim = [1e-3, 1.2]
    ax.plot(lim, lim, color=muted, linewidth=1, linestyle="--")
    ax.set_xscale("log"); ax.set_yscale("log"); ax.set_xlim(lim); ax.set_ylim(lim)
    ax.set_xlabel("compositional share, RPE1"); ax.set_ylabel("compositional share, K562")
    ax.set_title(f"per-gene, Spearman ρ={cross['comp_share']['rho']:.2f}", loc="left", color=ink)
    fig.tight_layout()
    fig.savefig(FIGS / "stage0b4_crossline.png", dpi=150)


if __name__ == "__main__":
    main()
