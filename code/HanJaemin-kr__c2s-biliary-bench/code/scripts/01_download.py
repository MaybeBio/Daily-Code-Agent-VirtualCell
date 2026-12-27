"""Download a dataset from GEO and save it as one .h5ad file."""

from __future__ import annotations

import argparse
from pathlib import Path

from c2s_biliary import geo, gse201425


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--dataset", choices=["GSE125449", "GSE201425"], default="GSE125449")
    parser.add_argument("--data-dir", type=Path, default=Path("data"))
    args = parser.parse_args()

    module = geo if args.dataset == "GSE125449" else gse201425
    name = args.dataset.lower()
    raw_dir = args.data_dir / f"{name}_raw"
    print(f"Downloading {args.dataset} into {raw_dir} ...")
    module.download(raw_dir)

    adata = module.load(raw_dir)
    out = args.data_dir / f"{name}.h5ad"
    adata.write_h5ad(out)
    print(f"Saved {adata.n_obs} cells x {adata.n_vars} genes to {out}")
    print()
    if "cell_type" in adata.obs:
        table = adata.obs.groupby(["cancer_type", "cell_type"], observed=True).size()
        print(table.unstack(fill_value=0))
    else:
        print(adata.obs.groupby(["cancer_type", "sample"], observed=True).size())
        print("\nThis dataset has no author labels. Run scripts/04_reference_labels.py next.")


if __name__ == "__main__":
    main()
