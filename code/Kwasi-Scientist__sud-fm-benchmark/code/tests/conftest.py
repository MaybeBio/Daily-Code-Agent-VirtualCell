"""Deterministic 12-donor synthetic DLPFC snRNA-seq fixtures for Stage 04 testing."""

from __future__ import annotations

import anndata as ad
import numpy as np
import pandas as pd
import pytest
from scipy import sparse

CELL_CLASSES = ("Excitatory_Neuron", "Astrocyte", "Microglia")
CANONICAL_SYMBOLS = [
    "SLC17A7",
    "SATB2",
    "AQP4",
    "GFAP",
    "CSF1R",
    "P2RY12",
    "NFKB1",
    "STAT3",
    "IL1B",
    "TNF",
    "MT-CO1",
    "MT-ND1",
    "MT-CYB",
    "DUPGENE",
    "DUPGENE",  # intentional Ensembl->HGNC collision pair for ADR-002 audit tests
]


def build_synthetic_dlpfc_adata(
    *,
    seed: int = 42,
    n_donors: int = 12,
    nuclei_per_donor: int = 100,
    n_genes: int = 200,
    donor_random_effect_sd: float = 0.0,
    inject_glial_signal: float = 0.0,
    include_hiv_positive_donor: bool = False,
) -> tuple[ad.AnnData, pd.DataFrame]:
    """Generate a sparse CSR synthetic human DLPFC AnnData and matching GENCODE table."""
    rng = np.random.default_rng(seed)
    n_obs = n_donors * nuclei_per_donor

    ensembl_versioned = [f"ENSG{idx + 1:011d}.1" for idx in range(n_genes)]
    ensembl_stripped = [e.split(".")[0] for e in ensembl_versioned]
    symbols = list(CANONICAL_SYMBOLS) + [
        f"GENE_{idx:03d}" for idx in range(len(CANONICAL_SYMBOLS), n_genes)
    ]
    gencode_df = pd.DataFrame(
        {
            "ensembl_id": ensembl_stripped,
            "ensembl_versioned": ensembl_versioned,
            "gene_symbol": symbols,
            "gene_biotype": ["protein_coding"] * n_genes,
        }
    )

    obs_rows: list[dict[str, object]] = []
    counts = np.zeros((n_obs, n_genes), dtype=np.int32)

    row_cursor = 0
    for d_idx in range(n_donors):
        substance = "AUD" if d_idx < (n_donors // 2) else "OUD"
        cohort_id = f"synth_{substance.lower()}"
        condition = "case" if (d_idx % 2 == 0) else "control"
        donor_id = f"{cohort_id}_D{d_idx:02d}"
        sex = "M" if ((d_idx // 2) % 2 == 0) else "F"
        hiv_status = "positive" if (include_hiv_positive_donor and d_idx == 0) else "negative"
        donor_shift = (
            rng.normal(0.0, donor_random_effect_sd, size=n_genes)
            if donor_random_effect_sd > 0
            else np.zeros(n_genes)
        )

        for n_idx in range(nuclei_per_donor):
            cell_class = CELL_CLASSES[n_idx % len(CELL_CLASSES)]
            base_rate = np.full(n_genes, 1.2, dtype=np.float64)
            # Canonical cortical markers
            if cell_class == "Excitatory_Neuron":
                base_rate[0:2] = 18.0
            elif cell_class == "Astrocyte":
                base_rate[2:4] = 18.0
            else:
                base_rate[4:6] = 18.0
            # Keep mitochondrial counts low (<5% of UMIs)
            base_rate[10:13] = 0.25
            # Optional positive glial NFKB1/STAT3 regulon shift in cases
            if (
                inject_glial_signal > 0
                and condition == "case"
                and cell_class != "Excitatory_Neuron"
            ):
                base_rate[6:10] *= np.exp(inject_glial_signal)

            rate = np.clip(base_rate * np.exp(donor_shift), 0.05, 80.0)
            counts[row_cursor] = rng.poisson(rate).astype(np.int32)
            obs_rows.append(
                {
                    "obs_name": f"{cohort_id}__{donor_id}__BC{n_idx:04d}",
                    "donor_id": donor_id,
                    "cohort_id": cohort_id,
                    "library_id": f"LIB_{d_idx:02d}",
                    "substance": substance,
                    "condition": condition,
                    "brain_region": "DLPFC",
                    "hiv_status": hiv_status,
                    "cell_class": cell_class,
                    "author_cell_type": cell_class,
                    "sex": sex,
                    "age": float(45 + (d_idx % 20)),
                    "pmi": float(12.0 + (d_idx % 8)),
                    "rin": float(7.5 + 0.1 * (d_idx % 5)),
                }
            )
            row_cursor += 1

    obs = pd.DataFrame(obs_rows).set_index("obs_name")
    var = pd.DataFrame(
        {
            "gene_symbol": symbols,
            "gene_biotype": ["protein_coding"] * n_genes,
            "is_mt": [s.startswith("MT-") for s in symbols],
        },
        index=pd.Index(ensembl_versioned, name="gene_id"),
    )

    counts_csr = sparse.csr_matrix(counts, dtype=np.int32)
    lib_sizes = np.asarray(counts_csr.sum(axis=1)).ravel().astype(np.float32)
    scale = np.divide(10_000.0, lib_sizes, out=np.zeros_like(lib_sizes), where=lib_sizes > 0)
    x_norm = sparse.diags(scale) @ counts_csr.astype(np.float32)
    x_norm.data = np.log1p(x_norm.data)

    adata = ad.AnnData(X=x_norm.tocsr(), obs=obs, var=var)
    adata.layers["counts"] = counts_csr
    return adata, gencode_df


@pytest.fixture(scope="session")
def synthetic_dlpfc_bundle() -> tuple[ad.AnnData, pd.DataFrame]:
    """Standard 12-donor × 2-substance × 3-cell-class (1,200 nuclei × 200 genes) DLPFC fixture."""
    return build_synthetic_dlpfc_adata(seed=42, inject_glial_signal=0.8)


@pytest.fixture(scope="session")
def synthetic_null_donor_re_adata() -> ad.AnnData:
    """Zero true disease signal + strong donor random effects for Δ_leak pseudoreplication tests."""
    adata, _ = build_synthetic_dlpfc_adata(
        seed=101, donor_random_effect_sd=0.9, inject_glial_signal=0.0
    )
    return adata


@pytest.fixture(scope="session")
def synthetic_positive_glial_adata() -> ad.AnnData:
    """Injected shared glial NFKB1/STAT3 inflammatory program across AUD & OUD."""
    adata, _ = build_synthetic_dlpfc_adata(
        seed=202, donor_random_effect_sd=0.15, inject_glial_signal=1.5
    )
    return adata


@pytest.fixture(scope="session")
def synthetic_dlpfc_with_hiv_adata() -> ad.AnnData:
    """12-donor synthetic DLPFC dataset with 1 HIV-positive donor for exclusion-gate tests."""
    adata, _ = build_synthetic_dlpfc_adata(seed=99, include_hiv_positive_donor=True)
    return adata
