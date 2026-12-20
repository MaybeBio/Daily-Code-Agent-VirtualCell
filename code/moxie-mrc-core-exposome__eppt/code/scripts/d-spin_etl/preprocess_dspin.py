"""Preprocess the D-SPIN PBMC drug-profiling h5ad for EPPT training.

Same spirit as scripts/sciplex_etl/preprocess_sciplex.py, but the D-SPIN
pipeline is applied verbatim, in this exact order:

  1. Drop anti-CD3-stimulated cells        obs.is_cd3 is True
  2. Drop NK cells                         obs.cell_type_coarse in {NK}
  3. Drop artifact / QC-only classes       obs.cell_type_coarse in {Other}
     (TM_Doublet, OOEP_T_Cell, OOEP_Mono, OOEP_B-cell, HSC, RBC, BTZ_specific)
  4. Roll surviving granular obs.cell_type up into 4 lineage bins
     written to obs.cell_type_bin:
         CD8T  <- coarse CD8T   | CD4T    <- coarse CD4T
         Myeloid <- coarse Myeloid | BCell <- coarse B_cell
     Bin membership is read from the file's OWN cell_type_coarse column
     (verified 1:1 and pure w.r.t. cell_type) — it is NOT name parsing.
     The exact granular -> bin map is asserted present in BINS: if the input
     ever contains a granular label the authors did not place in one of the
     four lineages (or one placed in two coarse labels), the run fails loudly
     instead of silently mislabelling cells.
  5. Filter sparse cells        min_genes = 300
  6. Normalise                  counts layer + total counts -> 1e4 + log1p
  7. Match CTD drug csv filenames in .../ctd_files/exact against
     obs["condition_merged"]; reports unit_cell_counts.csv and
     run_report.json are written into --outdir.
  8. Write the trainable h5ad   datasets/scrna-seq/d-spin/d-spin_processed.h5ad

Run:
  python scripts/d-spin_etl/preprocess_dspin.py
  python scripts/d-spin_etl/preprocess_dspin.py --outdir /path/to/reports
"""

import argparse
import json
import re
import shutil
import time
from pathlib import Path

import pandas as pd
import scanpy as sc
import scipy.sparse as sp


# ── Paths ──────────────────────────────────────────────────────────────
DEFAULT_INPUT = "path/to/d-spin_preprocessed.h5ad"
DEFAULT_OUTPUT = "path/to/d-spin_processed.h5ad"
DEFAULT_CTD_DIR = "path/to/exact"

# ── Parameters (verbatim) ──────────────────────────────────────────────
MIN_GENES_PER_CELL = 300  # filter sparse sciRNA-seq cells
TARGET_SUM = 1e4

# ── Cell-set definition ────────────────────────────────────────────────
DROP_NK = {"NK"}
# Artifact / QC-only coarse classes; the granular labels they cover are
# TM_Doublet, OOEP_T_Cell, OOEP_Mono, OOEP_B-cell, HSC, RBC, BTZ_specific.
DROP_OTHER = {"Other"}

# coarse lineage label (file's OWN cell_type_coarse values) -> bin name
COARSE_TO_BIN = {
    "CD8T": "CD8T",
    "CD4T": "CD4T",
    "Myeloid": "Myeloid",
    "B_cell": "BCell",
}

# Exact granular (obs.cell_type) -> bin map the authors placed by hand.
# Every surviving granular label MUST be a key here, and its value MUST
# agree with the label's own cell_type_coarse lineage — otherwise raise.
BINS = {
    # coarse CD8T
    "CD8_Tn": "CD8T",
    "CD8_Tm": "CD8T",
    "CD8_Tmp": "CD8T",
    "CD8_Tepi": "CD8T",
    "CD8_TGC": "CD8T",
    "CD8_MAIT": "CD8T",
    "CD8_Teff_1_FGFBP2": "CD8T",
    "CD8_Teff_2_KLRD1": "CD8T",
    "CD8_Teff_3_LAG3": "CD8T",
    "CD8_Teff_4_GZMK": "CD8T",
    # coarse CD4T
    "CD4_Tn": "CD4T",
    "CD4_Tcm": "CD4T",
    "CD4_Tem": "CD4T",
    "CD4_Teff": "CD4T",
    "CD4_Treg": "CD4T",
    # coarse Myeloid
    "Monocyte": "Myeloid",
    "DC": "Myeloid",
    "Mac_Act": "Myeloid",
    "Mac_Act_GC": "Myeloid",
    "Mac_Act_IL8": "Myeloid",
    "Mac_Act_CCL4": "Myeloid",
    "Mac_Act_combo": "Myeloid",
    # coarse B_cell
    "B_Naive": "BCell",
    "B_Act_1": "BCell",
    "B_Act_2": "BCell",
    "B_Early_Act": "BCell",
    "Plasma_B_cell": "BCell",
}


# ── obs filtering (steps 1–4) ──────────────────────────────────────────
def filter_obs(adata):
    """Apply drops 1–3 to obs, in order; return (keep-mask, step counts).

    The masks are computed sequentially (so the printed drop counts follow
    the specified order) but materialised in one slice later, keeping peak
    RAM at ~nnz of the kept cells when the input is read backed='r'.
    """
    obs = adata.obs
    keep = pd.Series(True, index=obs.index)
    steps = {"raw": int(keep.sum())}

    # 1. drop anti-CD3-stimulated cells
    print("Dropping anti-CD3-stimulated cells (obs.is_cd3 is True)...")
    cd3 = obs["is_cd3"].eq(True)
    n_before = int(keep.sum())
    keep &= ~cd3
    print(
        f"  Dropped {n_before - int(keep.sum()):,} cells "
        f"→ {int(keep.sum()):,} remaining\n"
    )
    steps["after_cd3_drop"] = int(keep.sum())

    # 2. drop NK cells
    print(f"Dropping NK cells (obs.cell_type_coarse in {sorted(DROP_NK)})...")
    nk = obs["cell_type_coarse"].isin(DROP_NK)
    n_before = int(keep.sum())
    keep &= ~nk
    print(
        f"  Dropped {n_before - int(keep.sum()):,} cells "
        f"→ {int(keep.sum()):,} remaining\n"
    )
    steps["after_nk_drop"] = int(keep.sum())

    # 3. drop artifact / QC-only classes
    print(
        f"Dropping artifact / QC-only classes (obs.cell_type_coarse in "
        f"{sorted(DROP_OTHER)})..."
    )
    other = obs["cell_type_coarse"].isin(DROP_OTHER)
    n_before = int(keep.sum())
    keep &= ~other
    print(
        f"  Dropped {n_before - int(keep.sum()):,} cells "
        f"→ {int(keep.sum()):,} remaining\n"
    )
    steps["after_other_drop"] = int(keep.sum())

    return keep, steps


def assign_lineage_bins(adata):
    """Roll granular obs.cell_type up into obs.cell_type_bin (step 4)."""
    obs = adata.obs

    coarse = obs["cell_type_coarse"].astype(str)
    granular = obs["cell_type"].astype(str)

    # The file's OWN coarse column decides the bin — no name parsing.
    unknown_coarse = sorted(set(coarse.unique()) - set(COARSE_TO_BIN))
    if unknown_coarse:
        raise AssertionError(
            "cell_type_coarse values outside the four lineages survived the "
            f"drops: {unknown_coarse}. Add them to COARSE_TO_BIN or extend "
            "the drop rules."
        )

    # Purity: one granular label must live in exactly one coarse label.
    purity = obs.groupby("cell_type", observed=True)["cell_type_coarse"].nunique()
    impure = sorted(purity[purity > 1].index.astype(str))
    if impure:
        raise AssertionError(
            "granular cell_type labels found in TWO coarse labels "
            f"(cannot bin): {impure}"
        )

    # Every surviving granular label must be present in BINS...
    present = sorted(set(granular.unique()))
    missing = [g for g in present if g not in BINS]
    if missing:
        raise AssertionError(
            "granular cell_type labels NOT present in BINS — the authors did "
            f"not place them in one of the four lineages: {missing}"
        )

    # ...and BINS must agree with the file's own coarse lineage.
    coarse_by_granular = (
        obs[["cell_type", "cell_type_coarse"]]
        .drop_duplicates()
        .set_index("cell_type")["cell_type_coarse"]
    )
    disagree = {
        g: (BINS[g], COARSE_TO_BIN[str(coarse_by_granular[g])])
        for g in present
        if BINS[g] != COARSE_TO_BIN[str(coarse_by_granular[g])]
    }
    if disagree:
        raise AssertionError(
            "BINS disagrees with the file's own cell_type_coarse lineage "
            f"(granular: (BINS, coarse-derived)): {disagree}"
        )

    obs["cell_type_bin"] = coarse.map(COARSE_TO_BIN)
    if obs["cell_type_bin"].isna().any():
        bad = sorted(
            obs.loc[obs["cell_type_bin"].isna(), "cell_type_coarse"]
            .astype(str)
            .unique()
        )
        raise AssertionError(f"unbinned cell_type_coarse values: {bad}")

    # Observed BINS keys not present in this file are reported, not fatal.
    unused = sorted(set(BINS) - set(present))
    print("Rolling granular obs.cell_type up into 4 lineage bins → obs.cell_type_bin")
    print(
        f"  Verified {len(present)} granular labels against BINS "
        f"(1:1 and pure w.r.t. cell_type)"
    )
    for bin_name in ("CD8T", "CD4T", "Myeloid", "BCell"):
        n = int((obs["cell_type_bin"] == bin_name).sum())
        print(f"    {bin_name:8s}: {n:,}")
    if unused:
        print(f"  BINS keys not present in this file: {unused}")
    print()


# ── CTD drug matching (step 7) ─────────────────────────────────────────
def _norm_exact(text):
    return re.sub(r"\s+", " ", str(text)).strip().casefold()


def _norm_alnum(text):
    return re.sub(r"[^0-9a-z]+", "", str(text).casefold())


def match_ctd_drugs(units, ctd_dir):
    """Match each obs['condition_merged'] unit against CTD exact csv names.

    Two tiers: exact (whitespace/case-insensitive filename equality) and
    normalized (punctuation-insensitive, e.g. '(+/-)' vs '(+:-)', '/' vs '_').
    Returns one row dict per unit.
    """
    stems = sorted(p.stem for p in Path(ctd_dir).glob("*.csv"))
    if not stems:
        raise FileNotFoundError(f"no .csv drug files found in {ctd_dir}")

    by_exact = {_norm_exact(s): s for s in stems}
    by_alnum = {}
    for s in stems:  # first (alphabetical) stem wins on collisions
        by_alnum.setdefault(_norm_alnum(s), s)

    rows = []
    for unit in sorted(units):
        is_control = str(unit) == "CONTROL"
        if is_control:
            tier, csv_name = "control", ""
        elif _norm_exact(unit) in by_exact:
            tier, csv_name = "exact", by_exact[_norm_exact(unit)]
        elif _norm_alnum(unit) in by_alnum:
            tier, csv_name = "normalized", by_alnum[_norm_alnum(unit)]
        else:
            tier, csv_name = "none", ""
        rows.append(
            {
                "condition_merged": unit,
                "is_control": is_control,
                "ctd_match": tier,
                "ctd_csv": csv_name,
            }
        )
    return rows, len(stems)


# ── Main ───────────────────────────────────────────────────────────────
def main():
    parser = argparse.ArgumentParser(
        description="Preprocess the D-SPIN PBMC h5ad for EPPT training."
    )
    parser.add_argument("--input", default=DEFAULT_INPUT, help="Input h5ad")
    parser.add_argument("--output", default=DEFAULT_OUTPUT, help="Output h5ad path")
    parser.add_argument(
        "--ctd-dir", default=DEFAULT_CTD_DIR, help="CTD exact drug csv dir"
    )
    parser.add_argument(
        "--outdir",
        default=None,
        help="Report directory (default: directory of --output)",
    )
    args = parser.parse_args()

    outdir = Path(args.outdir) if args.outdir else Path(args.output).parent
    outdir.mkdir(parents=True, exist_ok=True)
    output_path = Path(args.output)
    output_path.parent.mkdir(parents=True, exist_ok=True)

    # ── Load (backed; only kept cells are materialised) ────────────────
    print(f"Loading:\n  {args.input}")
    t0 = time.time()
    adata = sc.read_h5ad(args.input, backed="r")
    n_raw = adata.shape[0]
    n_vars = adata.shape[1]
    n_raw_units = adata.obs["condition_merged"].nunique()
    print(f"  Raw: {n_raw:,} cells × {n_vars:,} genes")
    print(f"  condition_merged units: {n_raw_units}\n")

    # ── 1–3. Drops (in order) ──────────────────────────────────────────
    keep, steps = filter_obs(adata)

    print("Materialising kept cells...")
    adata = adata[keep.to_numpy()].to_memory()
    print(
        f"  Kept: {adata.shape[0]:,} cells × {adata.shape[1]:,} genes "
        f"({time.time() - t0:.0f}s)\n"
    )

    # ── 4. Lineage bins ────────────────────────────────────────────────
    assign_lineage_bins(adata)
    units_after_drops = adata.obs["condition_merged"].nunique()

    # ── 5. Filter low-quality cells ────────────────────────────────────
    print(f"Filtering cells with < {MIN_GENES_PER_CELL} genes...")
    n_before = adata.shape[0]
    sc.pp.filter_cells(adata, min_genes=MIN_GENES_PER_CELL)
    n_after_filter = adata.shape[0]
    print(f"  Dropped {n_before - adata.shape[0]} cells → {adata.shape[0]} remaining\n")

    # ── 6. Normalize ───────────────────────────────────────────────────
    print("Normalizing (total counts → 1e4, log1p)...")
    x = adata.X
    if not isinstance(x, sp.csr_matrix):  # runtime: csr after to_memory()
        x = sp.csr_matrix(x)
    adata.layers["counts"] = x.copy()
    sc.pp.normalize_total(adata, target_sum=TARGET_SUM)
    sc.pp.log1p(adata)
    print("  Done.\n")

    # ── 7. CTD drug matching report ────────────────────────────────────
    units = sorted(adata.obs["condition_merged"].astype(str).unique())
    rows, n_csv = match_ctd_drugs(units, args.ctd_dir)
    unit_counts = adata.obs["condition_merged"].astype(str).value_counts()
    for row in rows:
        row["n_cells"] = int(unit_counts[row["condition_merged"]])

    unit_df = pd.DataFrame(rows)[
        ["condition_merged", "n_cells", "is_control", "ctd_match", "ctd_csv"]
    ].sort_values("condition_merged")
    unit_csv_path = outdir / "unit_cell_counts.csv"
    unit_df.to_csv(unit_csv_path, index=False)

    n_exact = int((unit_df["ctd_match"] == "exact").sum())
    n_norm = int((unit_df["ctd_match"] == "normalized").sum())
    n_none = int((unit_df["ctd_match"] == "none").sum())
    unmatched = sorted(unit_df.loc[unit_df["ctd_match"] == "none", "condition_merged"])
    print(
        f"Matching CTD exact csv filenames ({n_csv} files) against "
        f"obs['condition_merged']..."
    )
    print(
        f"  Units: {len(unit_df)}  exact: {n_exact}  "
        f"normalized: {n_norm}  unmatched: {n_none}  "
        f"control: {int(unit_df['is_control'].sum())}"
    )
    if unmatched:
        print(f"  Unmatched units: {unmatched}")
    print(f"  Wrote {unit_csv_path}\n")

    # ── 8. Save ────────────────────────────────────────────────────────
    bytes_est = int(x.nnz) * 8 * 2  # X + counts layer (data+indices)
    free = shutil.disk_usage(output_path.parent).free
    if bytes_est > free:
        print(
            f"WARNING: estimated output ~{bytes_est / 1e9:.1f} GB but only "
            f"{free / 1e9:.1f} GB free on {output_path.parent}"
        )

    report = {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "input": str(args.input),
        "output": str(output_path),
        "ctd_dir": str(args.ctd_dir),
        "outdir": str(outdir),
        "params": {
            "min_genes_per_cell": MIN_GENES_PER_CELL,
            "target_sum": TARGET_SUM,
            "coarse_to_bin": COARSE_TO_BIN,
        },
        "cells": {
            **steps,
            "after_min_genes": n_after_filter,
            "final": int(adata.shape[0]),
        },
        "units": {
            "raw": int(n_raw_units),
            "after_drops": int(units_after_drops),
            "final": int(len(unit_df)),
        },
        "cell_type_bin_counts": {
            b: int((adata.obs["cell_type_bin"] == b).sum())
            for b in ("CD8T", "CD4T", "Myeloid", "BCell")
        },
        "ctd_matching": {
            "n_csv_files": n_csv,
            "n_units": int(len(unit_df)),
            "n_exact": n_exact,
            "n_normalized": n_norm,
            "n_unmatched": n_none,
            "unmatched_units": unmatched,
        },
        "output_shape": [int(adata.shape[0]), int(adata.shape[1])],
        "load_seconds": round(time.time() - t0, 1),
    }

    report_path = outdir / "run_report.json"
    with open(report_path, "w") as f:
        json.dump(report, f, indent=2)
    print(f"Wrote {report_path}")

    print(f"Saving to:\n  {output_path}")
    adata.write_h5ad(output_path)
    print(f"  Done ({adata.shape[0]:,} cells × {adata.shape[1]:,} genes).")


if __name__ == "__main__":
    main()
