"""Download and load GSE201425 (advanced biliary tract cancer, 5 patients).

Sixteen single-cell RNA-seq samples from two gallbladder carcinoma (GBC), two
intrahepatic cholangiocarcinoma (iCCA) and one distal cholangiocarcinoma
(dCCA) patient: primary tumour, metastasis, lymph node and blood.

GEO has count matrices only. There are no per-cell labels from the authors,
so this loader returns unlabelled cells; see ``reference.py`` for the
marker-based reference labels this project adds.
"""

from __future__ import annotations

import gzip
import urllib.request
from pathlib import Path

import anndata as ad
import pandas as pd
from scipy import io, sparse

GBC = "GBC"
ICCA = "iCCA"
DCCA = "dCCA"

PARTS = ("barcodes.tsv.gz", "features.tsv.gz", "matrix.mtx.gz")

# (GSM id, file prefix, patient, cancer type, tissue as given in the GEO
# sample record). Two GBC samples of patient 230723 have a file name that
# disagrees with their GEO tissue field (marked below); the GEO field is kept.
SAMPLES = [
    ("GSM6063506", "230093_primary_focus", "230093", ICCA, "primary tumour"),
    ("GSM6063508", "230093_PBMC", "230093", ICCA, "blood"),
    ("GSM6063510", "230093_metastasis", "230093", ICCA, "peritoneal metastasis"),
    ("GSM6063512", "230498_primary_focus", "230498", DCCA, "primary tumour"),
    ("GSM6063514", "230498_lymph_node", "230498", DCCA, "lymph node"),
    ("GSM6063516", "230498_PBMC", "230498", DCCA, "blood"),
    ("GSM6063518", "357818_primary_focus", "357818", ICCA, "primary tumour"),
    ("GSM6063520", "357818_PBMC", "357818", ICCA, "blood"),
    ("GSM6063522", "357818_metastasis", "357818", ICCA, "liver metastasis"),
    ("GSM6063524", "230723_primary_focus", "230723", GBC, "primary tumour"),
    ("GSM6063526", "230723_lymph_node", "230723", GBC, "liver metastasis"),  # file says lymph_node
    ("GSM6063528", "230723_metastasis", "230723", GBC, "lymph node"),  # file says metastasis
    ("GSM6063530", "230723_PBMC", "230723", GBC, "blood"),
    ("GSM6063532", "231260_primary_focus", "231260", GBC, "primary tumour"),
    ("GSM6063534", "231260_lymph_node", "231260", GBC, "lymph node"),
    ("GSM6063536", "231260_PBMC", "231260", GBC, "blood"),
]


def _file_name(gsm: str, prefix: str, part: str) -> str:
    return f"{gsm}_{prefix}_{part}"


def _url(gsm: str, name: str) -> str:
    return f"https://ftp.ncbi.nlm.nih.gov/geo/samples/{gsm[:-3]}nnn/{gsm}/suppl/{name}"


def download(data_dir: Path) -> list[Path]:
    """Fetch the per-sample GEO files. Files already on disk are kept."""
    data_dir.mkdir(parents=True, exist_ok=True)
    paths = []
    for gsm, prefix, *_ in SAMPLES:
        for part in PARTS:
            name = _file_name(gsm, prefix, part)
            target = data_dir / name
            if not target.exists():
                partial = target.with_suffix(target.suffix + ".part")
                urllib.request.urlretrieve(_url(gsm, name), partial)
                partial.replace(target)
            paths.append(target)
    return paths


def load_sample(data_dir: Path, gsm: str, prefix: str, patient: str, cancer: str, tissue: str):
    """Load one sample as cells x genes AnnData."""

    def path(part: str) -> Path:
        return data_dir / _file_name(gsm, prefix, part)

    with gzip.open(path("matrix.mtx.gz"), "rb") as handle:
        matrix = sparse.csr_matrix(io.mmread(handle).T)  # file is genes x cells

    genes = pd.read_csv(path("features.tsv.gz"), sep="\t", header=None).iloc[:, :2]
    genes.columns = ["ensembl", "symbol"]
    barcodes = pd.read_csv(path("barcodes.tsv.gz"), sep="\t", header=None, names=["barcode"])
    if matrix.shape != (len(barcodes), len(genes)):
        raise ValueError(
            f"{gsm}: matrix is {matrix.shape} but there are "
            f"{len(barcodes)} barcodes and {len(genes)} genes"
        )
    if barcodes["barcode"].duplicated().any():
        raise ValueError(f"{gsm}: duplicate cell barcodes")

    obs = pd.DataFrame(
        {
            "sample": f"{patient}_{tissue.replace(' ', '_')}",
            "patient": patient,
            "cancer_type": cancer,
            "tissue": tissue,
            "gsm": gsm,
            "dataset": "GSE201425",
        },
        index=(gsm + "_" + barcodes["barcode"]).rename("cell_id"),
    )
    var = genes.copy()
    var.index = var["ensembl"].astype(str)
    var.index.name = None
    if not var.index.is_unique:
        raise ValueError(f"{gsm}: duplicate Ensembl ids in features.tsv")
    return ad.AnnData(X=matrix, obs=obs, var=var)


def load(data_dir: Path) -> ad.AnnData:
    """Load all sixteen samples and stack them, keeping the genes they share."""
    parts = [load_sample(data_dir, *row) for row in SAMPLES]
    combined = ad.concat(parts, join="inner", merge="same")
    combined.obs_names.name = "cell_id"
    return combined
