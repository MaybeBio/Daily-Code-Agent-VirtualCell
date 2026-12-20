"""Export real per-cell 3D layouts and result tables for the web demo.

Usage: python -m src.export_web
"""
import json

import anndata as ad
import numpy as np
import pandas as pd
import umap

from .common import H5AD, OUT, ROOT

PUB = ROOT / "web" / "public" / "data"
LINEAGES = ["Epithelial", "Fibroblast", "SmoothMuscle", "Endothelial", "Myeloid", "Tcell_NK",
            "Bcell_Plasma", "Mast", "ambiguous"]
STUDIES = ["S1", "S2", "S3", "S4", "S5"]
LAYOUTS = {"pca": "PCA_(HVG)", "harmony": "Harmony_(PCA)", "scvi": "scVI_(batch=library)",
           "gf": "Geneformer-10M_zero-shot_(L512)"}


def normalise(xyz: np.ndarray) -> np.ndarray:
    xyz = xyz - np.median(xyz, axis=0)
    return np.clip(xyz / np.percentile(np.linalg.norm(xyz, axis=1), 99), -1.6, 1.6)


def csv(name: str) -> list:
    return json.loads(pd.read_csv(OUT / f"{name}.csv").to_json(orient="records"))


def main() -> None:
    PUB.mkdir(parents=True, exist_ok=True)
    z = np.load(OUT / "embeddings_all.npz")
    n = z[LAYOUTS["pca"]].shape[0]
    obs = ad.read_h5ad(H5AD / "combined.h5ad", backed="r").obs.iloc[:n]
    parts = []
    for key, name in LAYOUTS.items():
        print("umap", key, flush=True)
        xyz = umap.UMAP(n_components=3, metric="cosine", n_neighbors=30, min_dist=0.25,
                        random_state=0).fit_transform(z[name])
        parts.append((normalise(xyz) / 1.6 * 32767).astype(np.int16).ravel())
    np.concatenate(parts).tofile(PUB / "layouts.bin")
    codes = np.stack([pd.Categorical(obs[c], categories=v).codes
                      for c, v in (("lineage", LINEAGES), ("study", STUDIES))]).astype(np.uint8)
    codes.tofile(PUB / "codes.bin")

    results = dict(
        cells=int(n), donors=int(obs.donor.nunique()), libraries=int(obs.library.nunique()),
        series=sorted(obs.series.astype(str).unique().tolist()),
        lineages=LINEAGES, studies=STUDIES, layouts=list(LAYOUTS),
        study_cells={s: int((obs.study == s).sum()) for s in STUDIES},
        summary=csv("benchmark_summary"), internal=csv("supervised_internal_cv"),
        external=csv("supervised_external_heads"), curve=csv("learning_curve_donors"),
        finetune_cv=csv("finetune_internal_cv"), finetune_ext=csv("finetune_external"),
        control128=csv("control128_external"),
    )
    (PUB / "results.json").write_text(json.dumps(results), encoding="utf-8")
    print(n, results["donors"], results["libraries"], results["study_cells"],
          (PUB / "layouts.bin").stat().st_size)


if __name__ == "__main__":
    main()
