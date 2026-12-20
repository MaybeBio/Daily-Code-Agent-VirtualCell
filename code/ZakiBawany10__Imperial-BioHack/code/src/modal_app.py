"""Packet C (Finn): Modal app — shared image, volume and data functions.

Run from the repo root, e.g.:
    modal run src/modal_app.py::fetch_atlas
    modal run src/modal_app.py::inspect_helical
"""
import modal

ATLAS_URL = ("https://helicalpackage.s3.eu-west-2.amazonaws.com/cookbooks/hackathon/"
             "IBDverse_TI_atlas_300k_cells.h5ad")
VOL_DIR = "/vol"
ATLAS_PATH = f"{VOL_DIR}/atlas/IBDverse_TI_atlas_300k_cells.h5ad"

app = modal.App("biohack-c")
vol = modal.Volume.from_name("biohack", create_if_missing=True)

image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "curl")
    .pip_install("helical", extra_index_url="https://download.pytorch.org/whl/cu128")
    .pip_install("scanpy", "scikit-learn")
    .add_local_dir("ref", "/root/ref")
)


@app.function(image=image, volumes={VOL_DIR: vol}, timeout=3600, cpu=2, memory=8192)
def fetch_atlas():
    """Download the atlas from S3 into the volume (skipped if already there)."""
    import os
    import subprocess

    os.makedirs(os.path.dirname(ATLAS_PATH), exist_ok=True)
    if os.path.exists(ATLAS_PATH) and os.path.getsize(ATLAS_PATH) > 2_000_000_000:
        print("atlas already on volume:", os.path.getsize(ATLAS_PATH))
        return
    tmp = ATLAS_PATH + ".part"
    subprocess.run(["curl", "-L", "-sS", "-o", tmp, ATLAS_URL], check=True)
    os.replace(tmp, ATLAS_PATH)
    vol.commit()
    print("downloaded:", os.path.getsize(ATLAS_PATH))


SUBSET_PATH = f"{VOL_DIR}/data/subset_fibro_macro.h5ad"
CAP_PER_DONOR = 300
SEED = 0


@app.function(image=image, volumes={VOL_DIR: vol}, timeout=3600, cpu=4, memory=32768)
def make_subset():
    """Fibroblasts + macrophages, all three conditions, cap 300 cells per donor per group.

    Writes raw counts with var['ensembl_id'] (helical/Geneformer key) and obs['group'].
    """
    import os

    import anndata as ad
    import numpy as np
    import pandas as pd

    groups = pd.read_csv("/root/ref/celltype_groups.csv")
    lab2grp = dict(zip(groups.label, groups.group))
    keep_labels = [l for l, g in lab2grp.items() if g in ("fibroblast", "macrophage")]

    a = ad.read_h5ad(ATLAS_PATH, backed="r")
    obs = a.obs[["individual_id", "condition", "label", "category"]].copy()
    obs["group"] = obs["label"].astype(str).map(lab2grp)
    sel = obs[obs["label"].astype(str).isin(keep_labels)]

    rng = np.random.default_rng(SEED)
    keep = []
    for _, idx in sel.groupby(["individual_id", "group"], observed=True).groups.items():
        idx = np.asarray(idx)
        if len(idx) > CAP_PER_DONOR:
            idx = rng.choice(idx, CAP_PER_DONOR, replace=False)
        keep.extend(idx)
    keep_mask = obs.index.isin(keep)
    sub = a[keep_mask].to_memory()
    sub.obs["group"] = sub.obs["label"].astype(str).map(lab2grp)
    sub.var["ensembl_id"] = sub.var["gene_ids"].astype(str)
    sub.obs["n_counts"] = np.asarray(sub.X.sum(axis=1)).ravel()

    os.makedirs(os.path.dirname(SUBSET_PATH), exist_ok=True)
    sub.write_h5ad(SUBSET_PATH)
    vol.commit()
    summ = (sub.obs.groupby(["group", "condition"], observed=True)
            .agg(cells=("individual_id", "size"), donors=("individual_id", "nunique")))
    print(sub.shape)
    print(summ.to_string())
    return summ.reset_index().to_dict("records")


@app.function(image=image, timeout=600, cpu=2)
def inspect_helical():
    """Print helical's Geneformer API so we follow it instead of guessing."""
    import importlib
    import inspect
    import pkgutil

    import helical
    print("helical", getattr(helical, "__version__", "?"))
    import helical.models.geneformer as gf
    print("geneformer exports:", [n for n in dir(gf) if not n.startswith("_")])
    for m in pkgutil.walk_packages(helical.__path__, "helical."):
        if any(k in m.name.lower() for k in ("geneformer", "fine", "perturb", "classif")):
            print("module:", m.name)
    from helical.models.geneformer import GeneformerConfig
    print("GeneformerConfig", inspect.signature(GeneformerConfig))
    import torch.nn as nn
    base = set(dir(nn.Module))
    for name in ("Geneformer", "GeneformerFineTuningModel"):
        obj = getattr(gf, name, None)
        if obj is None:
            continue
        print(f"\n== {name}{inspect.signature(obj)}")
        for meth, fn in inspect.getmembers(obj, inspect.isfunction):
            if not meth.startswith("_") and meth not in base:
                print(f"  .{meth}{inspect.signature(fn)}")
    ft = getattr(gf, "GeneformerFineTuningModel", None)
    if ft is not None:
        for meth in ("__init__", "train", "get_outputs"):
            print(f"\n---- source {meth} ----\n", inspect.getsource(getattr(ft, meth))[:3500])
    import helical.models.geneformer.model as gm
    src = inspect.getsource(gm)
    for key in ("def process_data", "def get_embeddings"):
        i = src.find(key)
        print(f"\n---- {key} ----\n", src[i: i + 2500])


@app.local_entrypoint()
def main():
    fetch_atlas.remote()
    inspect_helical.remote()
