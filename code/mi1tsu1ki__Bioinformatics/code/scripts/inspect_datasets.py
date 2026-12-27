"""Inspect all downloaded real human scRNA-seq .h5ad atlases and verify columns, cell counts, and gene overlap."""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.paths import configure_local_caches

configure_local_caches()

from scbridge_fm.configs import DATASET_FILES
from scbridge_fm.data import inspect_h5ad, load_normalized_h5ad


def main() -> None:
    parser = argparse.ArgumentParser(description="Inspect downloaded scBridge-FM raw .h5ad datasets")
    parser.add_argument(
        "--allow-partial",
        action="store_true",
        help="Allow overwriting dataset_inventory.json when only a subset of raw files are present",
    )
    args = parser.parse_args()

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
        info["path"] = f"data/raw/{item.local_relpath}"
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

    n_found = len(report)
    out_path = paths.outputs_summary / "dataset_inventory.json"
    if n_found == 0:
        print(
            f"\n[ERROR] 未在 {paths.data_raw} 下检测到任何原始 .h5ad 图谱文件（0/{len(DATASET_FILES)}）。\n"
            f"        请先运行 `python scripts/download_datasets.py` 下载数据集；已保留现有 {out_path.name} 不变。"
        )
        raise SystemExit(1)

    if n_found < len(DATASET_FILES) and out_path.exists() and not args.allow_partial:
        print(
            f"\n[Notice] 当前仅检测到部分原始数据集（{n_found}/{len(DATASET_FILES)}），"
            f"未覆盖已有完整清单 {out_path}（如需强制写入部分清单请加 --allow-partial）。"
        )
        return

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

    out_path.write_text(json.dumps(report, ensure_ascii=False, indent=2), encoding="utf-8")
    print(f"Saved dataset inventory -> {out_path}")


if __name__ == "__main__":
    main()
