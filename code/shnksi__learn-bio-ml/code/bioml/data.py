"""Dataset contracts, partitions, and preprocessing for every course modality."""
import csv
from dataclasses import dataclass
import gzip
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data" / "mice.csv.gz"
SPLIT_SEED = 381


@dataclass
class Study:
    x: np.ndarray
    y: np.ndarray
    mouse: np.ndarray
    features: list[str]
    split: dict[str, np.ndarray]


def load_study():
    with gzip.open(DATA, "rt", newline="") as stream:
        reader = csv.DictReader(stream)
        features = [name for name in reader.fieldnames if name.endswith("_N")]
        rows = list(reader)
    x = np.array([[float(row[f]) if row[f] else np.nan for f in features] for row in rows], dtype="float32")
    y = np.array([int(row["Genotype"] == "Ts65Dn") for row in rows])
    mouse = np.array([row["MouseID"].rsplit("_", 1)[0] for row in rows])
    # Fixed before experimentation. Balance labels across evaluation partitions.
    rng = np.random.default_rng(SPLIT_SEED)
    parts = {name: [] for name in ("train", "dev", "cal", "test")}
    for label in (0, 1):
        animals = rng.permutation(np.unique(mouse[y == label]))
        for name, group in zip(("test", "cal", "dev", "train"), np.split(animals, [5, 10, 16])):
            parts[name].extend(group)
    split = {name: np.flatnonzero(np.isin(mouse, group)) for name, group in parts.items()}
    return Study(x, y, mouse, features, split)


def fit_scaler(x):
    median = np.nanmedian(x, axis=0)
    median = np.nan_to_num(median).astype("float32")
    filled = np.where(np.isfinite(x), x, median)
    return median, filled.mean(0), filled.std(0).clip(1e-6)


def transform(x, scaler):
    median, mean, scale = scaler
    return ((np.where(np.isfinite(x), x, median) - mean) / scale).astype("float32")


def development():
    study = load_study()
    train, dev = study.split["train"], study.split["dev"]
    x = transform(study.x, fit_scaler(study.x[train]))
    return x[train], study.y[train], study.mouse[train], x[dev], study.y[dev], study.mouse[dev]


def pool(values, labels, animals):
    groups = np.unique(animals)
    return (np.array([values[animals == g].mean(axis=0) for g in groups]),
            np.array([labels[animals == g][0] for g in groups]), groups)


def load_genotypes():
    with np.load(ROOT / "data" / "genotypes_chr22.npz") as d:
        return d["dosages"].astype("float32"), d["ancestry"].astype("int64"), d["sample_ids"], d["snps"]


def load_yeast():
    with np.load(ROOT / "data" / "yeast_counts.npz") as d:
        return d["counts"].astype("float32"), d["condition"].astype("int64"), d["genes"], d["samples"]


def load_dna():
    with np.load(ROOT / "data" / "dna_regulatory.npz") as d:
        return d["seqs"].astype("int64"), d["labels"].astype("int64"), d["blocks"].astype("int64")


def load_proteins():
    with np.load(ROOT / "data" / "ecoli_proteins.npz") as d:
        return (d["tokens"].astype("int64"), d["tm_distal"].astype("int64"),
                d["clusters"].astype("int64"), d["is_dev"].astype(bool), d["names"])


def load_pbmc():
    with np.load(ROOT / "data" / "pbmc_panel.npz") as d:
        return d["counts"].astype("int32"), d["genes"], d["train"].astype(bool)


def load_folds():
    with np.load(ROOT / "data" / "fold_windows.npz") as d:
        return d["xyz"].astype("float32"), d["labels"].astype("int64"), d["entry"]
