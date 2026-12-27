"""Download and load GSE125449 (Ma et al., Cancer Cell 2019).

Single-cell RNA-seq of liver tumours from 19 patients: 9 hepatocellular
carcinoma (HCC) and 10 intrahepatic cholangiocarcinoma (iCCA). The authors
published a cell type label for every cell, which is the ground truth here.
"""

from __future__ import annotations

import gzip
import urllib.request
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy import io, sparse

GEO_SUPPL_URL = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE125nnn/GSE125449/suppl/"
SETS = ("Set1", "Set2")
PARTS = ("barcodes.tsv.gz", "genes.tsv.gz", "matrix.mtx.gz", "samples.txt.gz")

ICCA = "iCCA"
HCC = "HCC"

# Cancer type of each sample, from the GEO sample records of GSE125449.
SAMPLE_CANCER_TYPE = {
    "S16_P10_LCP18": HCC,
    "S02_P01_LCP21": HCC,
    "S10_P05_LCP23": HCC,
    "S09_P04_LCP25": ICCA,
    "S08_P03_LCP26": ICCA,
    "S07_P02_LCP28": HCC,
    "S11_P06_LCP29": ICCA,
    "S12_P07_LCP30": HCC,
    "S20_P12_LCP35": ICCA,
    "S21_P13_LCP37": HCC,
    "S15_P09_LCP38": HCC,
    "S19_P11_LCP39": ICCA,
    "S351_P10_LCP34": HCC,
    "S355_P13_LCP42": ICCA,
    "S358_P16_LCP46": ICCA,
    "S305_P06_LCP56": ICCA,
    "S300_P02_LCP60": ICCA,
    "S364_P21_LCP65": HCC,
    "S365_P22_LCP66": ICCA,
}


def _file_name(set_name: str, part: str) -> str:
    return f"GSE125449_{set_name}_{part}"


def download(data_dir: Path) -> list[Path]:
    """Fetch the GEO supplementary files. Files already on disk are kept."""
    data_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for set_name in SETS:
        for part in PARTS:
            name = _file_name(set_name, part)
            target = data_dir / name
            if not target.exists():
                partial = target.with_suffix(target.suffix + ".part")
                urllib.request.urlretrieve(GEO_SUPPL_URL + name, partial)
                partial.replace(target)
            paths.append(target)
    return paths


def load_set(data_dir: Path, set_name: str) -> ad.AnnData:
    """Load one set as cells x genes AnnData with the authors' labels in obs."""

    def path(part: str) -> Path:
        return data_dir / _file_name(set_name, part)

    with gzip.open(path("matrix.mtx.gz"), "rb") as handle:
        matrix = sparse.csr_matrix(io.mmread(handle).T)  # file is genes x cells

    genes = pd.read_csv(path("genes.tsv.gz"), sep="\t", header=None, names=["ensembl", "symbol"])
    barcodes = pd.read_csv(path("barcodes.tsv.gz"), sep="\t", header=None, names=["barcode"])
    samples = pd.read_csv(path("samples.txt.gz"), sep="\t").rename(
        columns={"Sample": "sample", "Cell Barcode": "barcode", "Type": "cell_type"}
    )

    if matrix.shape != (len(barcodes), len(genes)):
        raise ValueError(
            f"{set_name}: matrix is {matrix.shape} but there are "
            f"{len(barcodes)} barcodes and {len(genes)} genes"
        )
    if samples["barcode"].duplicated().any() or barcodes["barcode"].duplicated().any():
        raise ValueError(f"{set_name}: duplicate cell barcodes")

    obs = barcodes.merge(samples, on="barcode", how="left", validate="one_to_one")
    if obs["cell_type"].isna().any():
        missing = int(obs["cell_type"].isna().sum())
        raise ValueError(f"{set_name}: {missing} cells have no label in samples.txt")

    unknown = sorted(set(obs["sample"]) - set(SAMPLE_CANCER_TYPE))
    if unknown:
        raise ValueError(f"{set_name}: samples without a known cancer type: {unknown}")

    obs["cancer_type"] = obs["sample"].map(SAMPLE_CANCER_TYPE)
    obs["set"] = set_name
    obs.index = set_name + "_" + obs["barcode"]
    obs.index.name = "cell_id"

    var = genes.copy()
    var.index = var["ensembl"].astype(str)
    var.index.name = None
    if not var.index.is_unique:
        raise ValueError(f"{set_name}: duplicate Ensembl ids in genes.tsv")
    return ad.AnnData(X=matrix, obs=obs.drop(columns="barcode"), var=var)


def load(data_dir: Path) -> ad.AnnData:
    """Load both sets and stack them, keeping the genes they share."""
    parts = [load_set(data_dir, set_name) for set_name in SETS]
    combined = ad.concat(parts, join="inner", merge="same")
    combined.obs_names.name = "cell_id"
    return combined
