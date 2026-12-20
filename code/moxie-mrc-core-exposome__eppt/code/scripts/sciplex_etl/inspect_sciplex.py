"""Inspect processed SciPlex3 dataset: list unique drugs, targets, and RunConfig values.

Run: python scripts/inspect_sciplex.py
"""

import scanpy as sc


# ── Path ───────────────────────────────────────────────────────────────
PROCESSED_PATH = "path/to/sciplex3_processed.h5ad"


def main():
    print("Loading processed SciPlex3...")
    adata = sc.read_h5ad(PROCESSED_PATH)
    print(f"  Shape: {adata.shape}\n")

    # ── Unique perturbations ───────────────────────────────────────────
    perts = sorted(adata.obs["perturbation"].unique().tolist())
    print("=" * 60)
    print(f"UNIQUE PERTURBATIONS ({len(perts)})")
    print("=" * 60)
    for p in perts:
        n = (adata.obs["perturbation"] == p).sum()
        print(f"  {p}  ({n:,} cells)")
    print()

    # ── Unique targets ─────────────────────────────────────────────────
    targets = sorted(adata.obs["target"].dropna().unique().tolist())
    print("=" * 60)
    print(f"UNIQUE TARGETS ({len(targets)})")
    print("=" * 60)
    for t in targets:
        n = (adata.obs["target"] == t).sum()
        print(f"  {t}  ({n:,} cells)")
    print()

    # ── Perturbation → Target mapping ──────────────────────────────────
    print("=" * 60)
    print("PERTURBATION → TARGET MAPPING")
    print("=" * 60)
    mapping = (
        adata.obs[["perturbation", "target"]]
        .drop_duplicates()
        .sort_values("perturbation")
    )
    for _, row in mapping.iterrows():
        print(f"  {row['perturbation']:30s} → {row['target']}")
    print()

    # ── RunConfig values ───────────────────────────────────────────────
    print("=" * 60)
    print("RunConfig VALUES")
    print("=" * 60)
    print(f"""
    anndata_path:        "{PROCESSED_PATH}"
    main_gnn_embeddings_paths:  (your STRING + TRRUST .npz paths)
    composite_exposure_dictionary:  (your composite dict)
    save_path:           (your output directory)
    checkpoint_path:     (your checkpoint .pt path)
    unique_sample_col:   "plate"
    condition_col:       "perturbation"
    control_value:       "DMSO"
    perturbed_value:     (list of drug names — see above)
    celltype_col:        "cell_line"
    shap_n_cells_per_type:  50
    train:               True
    """)

    # ── Export perturbed_value list ─────────────────────────────────────
    drug_list = [p for p in perts if p != "DMSO"]
    print("=" * 60)
    print(f"perturbed_value LIST ({len(drug_list)} drugs)")
    print("=" * 60)
    print("Copy this into your RunConfig:\n")
    print("perturbed_value = [")
    for d in drug_list:
        print(f'    "{d}",')
    print("]")


if __name__ == "__main__":
    main()
