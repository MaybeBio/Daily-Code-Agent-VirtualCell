"""Inspect all downloaded real human scRNA-seq .h5ad atlases and verify columns, cell counts, and gene overlap."""

from __future__ import annotations

import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.configs import DATASET_FILES
from scbridge_fm.data import inspect_h5ad, load_normalized_h5ad
from scbridge_fm.paths import configure_local_caches


def main() -> None:
    paths = configure_local_caches()
    report: dict[str, dict] = {}
    total_cells = 0
    gene_sets: dict[str, set[str]] = {}

    for item in DATASET_FILES:
        fpath = paths.data_raw / item.local_relpath
        if not fpath.exists():
            print(f"[MISSING] {fpath}")
            continue
        info = inspect_h5ad(fpath)
        report[item.local_relpath] = info
        total_cells += info["n_obs"]
        _, genes, _, _ = load_normalized_h5ad(fpath)
        gene_sets[item.dataset_key] = gene_sets.get(item.dataset_key, set()) | set(genes)
        print(
            f"[OK] {item.local_relpath:34s} | cells={info['n_obs']:6d} | genes={info['n_vars']:6d} "
            f"| ct_col={str(info['celltype_col']):12s} ({info['n_celltypes']:2d}) "
            f"| batch_col={str(info['batch_col']):10s} ({info['n_batches']:2d}) "
            f"| x=[{info['x_min']}, {info['x_max']}]"
        )

    # Check shared gene intersection across organs
    keys = list(gene_sets.keys())
    if keys:
        inter_all = set.intersection(*(gene_sets[k] for k in keys))
        inter_pan_mye = gene_sets.get("hpancreas", set()) & gene_sets.get("myeloid", set())
        inter_pan_ms = gene_sets.get("hpancreas", set()) & gene_sets.get("ms", set())
        inter_pan_lung = gene_sets.get("hpancreas", set()) & gene_sets.get("lung", set())
        print("\n=== Corpus Summary ===")
        print(f"Total real human single cells across all 5 atlases: {total_cells:,}")
        print(f"Genes shared across ALL {len(keys)} organs: {len(inter_all):,}")
        print(f"hPancreas ∩ Myeloid: {len(inter_pan_mye):,} | hPancreas ∩ MS: {len(inter_pan_ms):,} | hPancreas ∩ Lung: {len(inter_pan_lung):,}")
        report["_summary"] = {
            "total_cells": total_cells,
            "shared_genes_all_organs": len(inter_all),
            "per_organ_gene_counts": {k: len(v) for k, v in gene_sets.items()},
        }

    out_path = paths.outputs_summary / "dataset_inventory.json"
    out_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Saved dataset inventory -> {out_path}")


if __name__ == "__main__":
    main()
