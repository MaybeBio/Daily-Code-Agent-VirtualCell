"""
Preprocess the D-SPIN PBMC drug-profiling h5ad for EPPT training.

Changes applied (see docs/h5ad_preprocessing.md):
  1. Remove time-course (TC) batch cells.
  2. Create `condition` column — strip MULT batch suffix from sample_batch.
  3. Create `condition_merged` column — unify control replicate numbers.

Usage:
  python scripts/preprocess_dspin_pbmc.py [input.h5ad] [output.h5ad]

Defaults to the canonical paths used in this project.
"""

import argparse
import re
import sys
from pathlib import Path

import anndata as ad

DEFAULT_INPUT = "path/to/drug_profiling_raw_counts.h5ad"

DEFAULT_OUTPUT = "path/to/drug_profiling_preprocessed.h5ad"


def main():
    parser = argparse.ArgumentParser(description="Preprocess D-SPIN PBMC h5ad.")
    parser.add_argument(
        "input", nargs="?", default=DEFAULT_INPUT, help="Input h5ad path"
    )
    parser.add_argument(
        "output", nargs="?", default=DEFAULT_OUTPUT, help="Output h5ad path"
    )
    args = parser.parse_args()

    input_path = Path(args.input)
    output_path = Path(args.output)

    if not input_path.exists():
        print(f"ERROR: Input file not found: {input_path}")
        sys.exit(1)

    print(f"Loading: {input_path}")
    adata = ad.read_h5ad(input_path)
    n_original = adata.n_obs
    print(f"  Cells: {n_original:,}  Genes: {adata.n_vars:,}")

    # ── Change 1: Remove TC batch ──────────────────────────────────────
    tc_mask = adata.obs["batch"] == "TC"
    n_tc = tc_mask.sum()
    print(f"\n[1] Removing TC batch: {n_tc:,} cells")
    adata = adata[~tc_mask].copy()
    print(f"  Remaining: {adata.n_obs:,}")

    # ── Change 2: Create `condition` column ─────────────────────────────
    # Strip _MULT-XX or _MULT-XX-sm suffix from sample_batch
    mult_pattern = re.compile(r"_MULT-\d+(-sm)?$")
    adata.obs["condition"] = adata.obs["sample_batch"].apply(
        lambda x: mult_pattern.sub("", str(x))
    )

    n_unique_cond = adata.obs["condition"].nunique()
    n_unique_sb = adata.obs["sample_batch"].nunique()
    print("\n[2] Created `condition` column")
    print(f"  sample_batch unique: {n_unique_sb}")
    print(f"  condition unique:    {n_unique_cond}")
    print(f"  Merged {n_unique_sb - n_unique_cond} replicate entries")

    # Show a few examples
    examples = (
        adata.obs[["sample_batch", "condition"]]
        .drop_duplicates()
        .head(10)
        .values.tolist()
    )
    print("  Examples:")
    for sb, cond in examples:
        print(f"    {sb!r:55s} → {cond!r}")

    # ── Change 3: Create `condition_merged` (unify replicates) ──────────
    control_cd3_pattern = re.compile(r"^CONTROL_CD3_\d+$")
    control_rest_pattern = re.compile(r"^CONTROL_\d+$")
    # Strip trailing replicate number from dosage combos:
    #   Dasatinib_1000nM_1  → Dasatinib_1000nM
    #   Motolimod_1000nM_Halcinonide_1000nM_2 → Motolimod_1000nM_Halcinonide_1000nM
    dosage_rep_pattern = re.compile(r"_\d+nM_\d+$")

    def merge_controls(cond):
        if control_cd3_pattern.match(cond):
            return "CONTROL_CD3"
        if control_rest_pattern.match(cond):
            return "CONTROL"
        # Strip trailing replicate number from dosage conditions
        cond = dosage_rep_pattern.sub(lambda m: m.group(0).rsplit("_", 1)[0], cond)
        return cond

    adata.obs["condition_merged"] = adata.obs["condition"].apply(merge_controls)

    n_merged = adata.obs["condition_merged"].nunique()
    print("\n[3] Created `condition_merged` column")
    print(f"  condition unique:         {n_unique_cond}")
    print(f"  condition_merged unique:  {n_merged}")

    # Show control mapping
    ctrl_conds = [
        c for c in adata.obs["condition"].unique() if str(c).startswith("CONTROL")
    ]
    print("  Control mappings:")
    for c in sorted(ctrl_conds):
        merged = merge_controls(str(c))
        n = (adata.obs["condition"] == c).sum()
        print(f"    {c!r:30s} → {merged!r:20s}  ({n:,} cells)")

    # ── Change 4: Boolean CD3 indicator from condition label ───────────
    # Derive from the condition string rather than the raw CD3 float column,
    # which has an unexplained 1.25 value.
    cd3_label_pattern = re.compile(r"_CD3(?:_|$)")
    adata.obs["is_cd3"] = adata.obs["condition"].apply(
        lambda x: bool(cd3_label_pattern.search(str(x)))
    )

    n_cd3 = adata.obs["is_cd3"].sum()
    n_rest = adata.n_obs - n_cd3
    print("\n[4] Created `is_cd3` boolean column")
    print(f"  CD3-stimulated cells:  {n_cd3:>10,}")
    print(f"  Resting cells:         {n_rest:>10,}")

    # ── Save label mapping CSV for manual review ───────────────────────
    label_map = (
        adata.obs[["sample_batch", "condition", "condition_merged"]]
        .drop_duplicates()
        .sort_values("sample_batch")
        .reset_index(drop=True)
    )
    label_csv_path = output_path.parent / "label_mapping.csv"
    label_map.to_csv(label_csv_path, index=False)
    print(f"\nSaved label mapping CSV ({len(label_map)} rows): {label_csv_path}")

    # ── Summary ────────────────────────────────────────────────────────
    print(f"\n{'=' * 60}")
    print("Summary")
    print(f"  Original cells:    {n_original:>10,}")
    print(f"  After TC removal:  {adata.n_obs:>10,}")
    print("  New obs columns:   condition, condition_merged, is_cd3")
    print(f"  Total obs columns: {len(adata.obs.columns)}")
    print(f"\nAll obs columns: {list(adata.obs.columns)}")

    # ── Save ───────────────────────────────────────────────────────────
    output_path.parent.mkdir(parents=True, exist_ok=True)
    print(f"\nSaving to: {output_path}")
    adata.write_h5ad(output_path)
    print("Done.")


if __name__ == "__main__":
    main()
