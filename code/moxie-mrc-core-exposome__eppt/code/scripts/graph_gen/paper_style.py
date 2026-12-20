"""Shared plotting style for EPPT paper figures.

Colours, markers, and axis styling used by every ``plot_*.py`` script in
``scripts/graph_gen`` so that all manuscript figures match the CellTypeAI
manuscript look (bold labels, black spines, viridis-derived palette).
"""

from pathlib import Path

import matplotlib.pyplot as plt


def default_graph_output_dir(split):
    """Return the workspace-level graph output directory for a data split."""
    workspace_root = Path(__file__).resolve().parents[4]
    return workspace_root / "model_output" / "graphs" / split


# ── Method ordering, display labels, and colours ────────────────────────────
# (column key as it appears in metric CSVs, display label, colour)
METHODS = [
    ("eppt", "EPPT", "#440154"),
    ("no_change", "No Change", "#482878"),
    ("context_mean", "Context Mean", "#3e4989"),
    ("scGPT → kNN", "scGPT → kNN", "#31688e"),
    ("PCA → kNN", "PCA → kNN", "#35b779"),
    ("Random → kNN", "Random → kNN", "#90d743"),
    ("STRING GNN → kNN", "STRING GNN → kNN", "#fde725"),
]
MARKERS = ["o", "s", "D", "^", "v", "P", "X"]

# Fallback colours for method keys not listed above
EXTRA_COLORS = ["#b5de2b", "#6ece58", "#35b779", "#1f9e89", "#31688e"]

# Snake-case keys used in LODO/LOSO metric CSVs → METHODS display keys
METHOD_ALIASES = {
    "scgpt_knn": "scGPT → kNN",
    "pca_knn": "PCA → kNN",
    "random_knn": "Random → kNN",
    "string_gnn": "STRING GNN → kNN",
}

# ── Category colours (high-data / low-data / control drugs) ─────────────────
CATEGORY_COLORS = {
    "high-data": "#482878",
    "low-data": "#35b779",
    "control": "#9f9f9f",
}

# ── Ablation variant ordering and labels ────────────────────────────────────
VARIANTS = [
    ("full", "Full model", "#440154"),
    ("no_attention", "Without attention", "#3e4989"),
    ("no_change", "No change", "#90d743"),
    ("no_ctd_mask", "No CTD mask", "#482878"),
    ("no_gnn", "No GNN", "#3e4989"),
    ("no_bulkformer", "No BulkFormer", "#35b779"),
    ("no_mi_weights", "No MI weights", "#90d743"),
]

# ── Metric display labels ───────────────────────────────────────────────────
METRIC_LABELS = {
    "mse": "MSE",
    "huber": "Huber Loss",
    "pearson": "Pearson r",
    "spearman": "Spearman ρ",
    "deg_pearson": "Pearson r (DE genes)",
    "deg_f1": "DEG F1",
}


def deg_setting_label(df):
    """Human-readable DEG definition from per_drug_metrics.csv, e.g. '(top-50 DEGs)'.

    Reads the 'deg_mode' / 'deg_cutoff' columns written by compare_baselines.py;
    returns '' for older CSVs without them or with mixed settings.
    """
    if "deg_mode" not in df.columns:
        return ""
    modes = df["deg_mode"].dropna().unique()
    if len(modes) != 1:
        return ""
    cutoffs = df["deg_cutoff"].dropna().unique() if "deg_cutoff" in df.columns else []
    cutoff = cutoffs[0] if len(cutoffs) == 1 else None
    if modes[0] == "topk":
        return f"(top-{int(cutoff)} DEGs)" if cutoff is not None else "(top-k DEGs)"
    return f"(|LFC| ≥ {cutoff:g})" if cutoff is not None else "(|LFC| threshold)"


def resolve_methods(available_keys):
    """Return ``(key, label, colour)`` triples for the methods actually present.

    Manuscript ordering is preserved; unknown keys are appended in sorted
    order with :data:`EXTRA_COLORS`.

    The returned *key* is the original one found in the data (snake-case
    aliases are only resolved to the canonical label and colour) so callers
    can keep filtering the DataFrame with it.
    """
    canonical = {k: METHOD_ALIASES.get(k, k) for k in available_keys}
    known = {entry[0] for entry in METHODS}
    found = []
    for canon_key, label, colour in METHODS:
        for key in sorted(k for k, c in canonical.items() if c == canon_key):
            found.append((key, label, colour))
    extras = sorted(k for k, c in canonical.items() if c not in known)
    for i, key in enumerate(extras):
        found.append((key, key, EXTRA_COLORS[i % len(EXTRA_COLORS)]))
    return found


def resolve_variants(available_keys):
    """Return ``(key, label, colour)`` triples for ablation variants present."""
    available = set(available_keys)
    found = [entry for entry in VARIANTS if entry[0] in available]
    known = {entry[0] for entry in VARIANTS}
    for i, key in enumerate(sorted(available - known)):
        found.append((key, key, EXTRA_COLORS[i % len(EXTRA_COLORS)]))
    return found


def style_axes(ax):
    """Apply the manuscript axis styling (black spines, small ticks, no grid)."""
    ax.grid(False)
    ax.tick_params(axis="both", which="major", length=4, width=1, labelsize=8)
    for spine in ax.spines.values():
        spine.set_visible(True)
        spine.set_color("black")
        spine.set_linewidth(1)


def add_ref_gridlines(ax):
    """Faint dashed horizontal gridlines at 25/50/75% of the current y-range."""
    y_min, y_max = ax.get_ylim()
    for frac in (0.25, 0.5, 0.75):
        ax.axhline(
            y=y_min + (y_max - y_min) * frac,
            color="gray",
            linestyle="--",
            alpha=0.3,
            linewidth=0.5,
        )


def save_fig(fig, output_dir, stem):
    """Save a figure as 300-dpi PNG and vector PDF (same as plot_loso/plot_lodo)."""
    out = Path(output_dir)
    out.mkdir(parents=True, exist_ok=True)
    fig.savefig(out / f"{stem}.png", dpi=300, bbox_inches="tight")
    fig.savefig(out / f"{stem}.pdf", bbox_inches="tight")
    plt.close(fig)
    print(f"  Saved {out / f'{stem}.png'}")
