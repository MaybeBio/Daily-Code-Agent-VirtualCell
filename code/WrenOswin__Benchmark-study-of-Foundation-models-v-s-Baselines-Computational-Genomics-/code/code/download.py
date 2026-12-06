"""Download the inputs the notebooks need (run in the code/ folder with the tasks environment's Python).

    python download.py embeddings              # all precomputed embeddings -> CGBENCH_EMBEDDINGS_DIR (46.6 GB)
    python download.py embeddings scvi uce     # only some models (plus the shared _meta files)
    python download.py data                    # the three raw datasets -> CGBENCH_DATA_DIR/raw/

Both come from public Kaggle datasets (no account needed): ``EMBEDDINGS_KAGGLE`` in code/.env and the
``kaggle=`` fields in code/common/cgbench/datasets.py. Files that are already complete are skipped, so an
interrupted download can simply be started again.
"""
from __future__ import annotations

import argparse
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parent   # the code/ folder
sys.path.insert(0, str(CODE / "common"))
from cgbench.config import embeddings_dir, env, env_list, load_settings  # noqa: E402
from cgbench.download import download  # noqa: E402

BASELINES = ["hvg_pca", "hvg_pca_harmony", "scvi", "scdreamer"]
FMS = ["scimilarity", "scgpt", "geneformer", "uce", "transcriptformer", "tahoe_x1"]
# every embedding the tasks score: the 10 models plus each FM's PCA-50 and PCA-50 + Harmony versions
EMBEDDINGS = BASELINES + FMS + [f"{fm}_pca50{h}" for fm in FMS for h in ("", "_harmony")]
META_FILES = ["dataset.json", "obs.parquet", "probe_idx.npy"]   # Embeddings/_meta/<dataset>/


def get_embeddings(models: list[str]) -> None:
    slug = env("EMBEDDINGS_KAGGLE")
    if not slug:
        raise SystemExit("Set EMBEDDINGS_KAGGLE=<owner>/<dataset> in code/.env first.")
    unknown = sorted(set(models) - set(EMBEDDINGS))
    if unknown:
        raise SystemExit(f"Unknown embedding(s) {unknown}; choose from: {', '.join(EMBEDDINGS)}")
    emb = embeddings_dir()
    datasets = env_list("DATASETS", [])
    files = [f"_meta/{ds}/{f}" for ds in datasets for f in META_FILES]
    files += [f"{m}/{ds}.h5" for m in (models or EMBEDDINGS) for ds in datasets]
    print(f"kaggle.com/datasets/{slug} -> {emb}  ({len(files)} files)")
    for i, rel in enumerate(files, 1):
        # Kaggle serves one file of a dataset at <dataset url>/<path inside the dataset, URL-encoded>
        url = f"https://www.kaggle.com/api/v1/datasets/download/{slug}/{rel.replace('/', '%2F')}"
        print(f"[{i}/{len(files)}] {rel}")
        download(url, emb / rel)
    print(f"done: {emb}")


def get_data() -> None:
    from cgbench.datasets import DATASET_NAMES, fetch

    for name in env_list("DATASETS", DATASET_NAMES):
        print(f"{name}: {fetch(name)}")


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("what", choices=["embeddings", "data"])
    ap.add_argument("models", nargs="*", help="embeddings only: which ones (default: all)")
    a = ap.parse_args()
    load_settings()
    get_embeddings(a.models) if a.what == "embeddings" else get_data()
