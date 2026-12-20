"""Write the public cell table and the example upload, then check that bphbench reproduces the paper.

Usage: python -m src.export_download
"""
import anndata as ad
import numpy as np
import pandas as pd

from bphbench import evaluate

from .common import H5AD, OUT, ROOT

PUB = ROOT / "web" / "public" / "data"


def main() -> None:
    z = np.load(OUT / "embeddings_all.npz")
    harmony = z["Harmony_(PCA)"]
    obs = ad.read_h5ad(H5AD / "combined.h5ad", backed="r").obs.iloc[: len(harmony)]
    meta = pd.DataFrame(dict(cell_id=obs.index, donor=obs.donor.astype(str).values,
                             study=obs.study.astype(str).values, label=obs.lineage.astype(str).values))
    meta.to_csv(PUB / "cells.csv.gz", index=False)

    dims = pd.DataFrame(harmony, columns=[f"h{i}" for i in range(harmony.shape[1])]).round(4)
    full = pd.concat([meta, dims], axis=1)
    example = full.sample(n=6000, random_state=0).sort_index()
    example.to_csv(PUB / "example_harmony.csv.gz", index=False)

    for name, key in (("PCA", "PCA_(HVG)"), ("Harmony", "Harmony_(PCA)"), ("GF", "Geneformer-10M_zero-shot_(L512)")):
        r = evaluate(z[key], meta)
        print(name, "cv", round(r["internal"]["macro_f1"], 3), "ext", round(r["external"]["macro_f1"], 3))
    r = evaluate(example[dims.columns].to_numpy(), example)
    print("example", round(r["internal"]["macro_f1"], 3), round(r["external"]["macro_f1"], 3),
          (PUB / "example_harmony.csv.gz").stat().st_size, (PUB / "cells.csv.gz").stat().st_size)


if __name__ == "__main__":
    main()
