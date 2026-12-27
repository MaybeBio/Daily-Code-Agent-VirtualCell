"""Strict Pydantic v2 configuration and dataset manifest schemas for Gate 2 invariants."""

from __future__ import annotations

from pathlib import Path
from typing import Literal

import yaml
from pydantic import BaseModel, ConfigDict, Field, field_validator


class SeedsConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    global_seed: int = Field(alias="global")
    subsample: list[int] = Field(min_length=1)
    cv: int
    scvi: int
    permutation: int
    bootstrap: int


class QCConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    min_genes: int = Field(gt=0)
    min_genes_sensitivity: list[int] = Field(min_length=1)
    max_genes: int = Field(gt=0)
    min_counts: int = Field(gt=0)
    max_pct_mt: float = Field(gt=0.0, le=20.0)
    max_pct_mt_sensitivity: list[float] = Field(min_length=1)
    per_donor_mad_audit_k: float = Field(gt=0.0)
    min_cells_per_gene: int = Field(ge=1)
    doublet_method: Literal["scrublet", "scdblfinder", "solo"]
    doublet_rate_per_1k: float = Field(gt=0.0, lt=0.1)
    doublet_rate_bounds: tuple[float, float]
    require_hiv_negative: bool = True
    allowed_primary_regions: list[str] = Field(min_length=1)

    @field_validator("max_genes")
    @classmethod
    def _max_gt_min_genes(cls, v: int, info: object) -> int:
        data = getattr(info, "data", {})
        if "min_genes" in data and v <= data["min_genes"]:
            raise ValueError("max_genes must be strictly greater than min_genes")
        return v

    @field_validator("require_hiv_negative")
    @classmethod
    def _must_require_hiv_negative(cls, v: bool) -> bool:
        if not v:
            raise ValueError("ADR-001 requires HIV-positive donors to be strictly excluded.")
        return v


class SubsamplingConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    max_total_nuclei: int = Field(gt=0)
    min_per_donor_cell_class: int = Field(ge=1)
    min_nuclei_for_aggregation: int = Field(ge=1)
    min_nuclei_sensitivity: list[int] = Field(min_length=1)


class FeaturesBaselinesConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    hvg_flavor: Literal["seurat_v3", "seurat", "cell_ranger"]
    n_top_hvgs: int = Field(gt=0)
    pca_n_comps: int = Field(gt=0)
    scvi_n_latent: int = Field(gt=0)
    scvi_n_latent_sensitivity: list[int] = Field(min_length=1)
    scvi_gene_likelihood: Literal["nb", "zinb"] = "nb"
    scvi_batch_key: str
    pydeseq2_design_factors: list[str] = Field(min_length=1)
    decoupler_network: Literal["collectri", "dorothea"]
    decoupler_method: Literal["ulm", "mlm"]


class GeneformerCheckpointConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    repo_id: str
    subfolder: str
    context_length: Literal[2048, 4096]
    gene_id_type: Literal["ensembl"]
    dtype: Literal["float16", "bfloat16", "float32"]
    t4_batch_size: int = Field(gt=0)


class ScGPTCheckpointConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    checkpoint: str
    n_bins: int = Field(gt=1)
    gene_id_type: Literal["hgnc"]
    duplicate_symbol_policy: Literal["sum_raw_counts"]
    fast_transformer: Literal[False]
    attention_backend: Literal["pytorch_sdpa"]
    dtype: Literal["float16", "bfloat16", "float32"]
    t4_batch_size: int = Field(gt=0)


class FoundationModelsConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    geneformer: list[GeneformerCheckpointConfig] = Field(min_length=1)
    scgpt: list[ScGPTCheckpointConfig] = Field(min_length=1)


class EvaluationConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    outer_cv_folds: int = Field(ge=2)
    outer_cv_small_cohort_threshold: int = Field(ge=4)
    outer_cv_small_cohort_folds: int = Field(ge=2)
    inner_cv_folds: int = Field(ge=2)
    l2_c_grid: list[float] = Field(min_length=1)
    donor_pooling_primary: Literal["l2_mean", "trimmed_mean_10pct", "attention_mil"]
    donor_pooling_sensitivity: list[str] = Field(min_length=1)
    calibration_primary: Literal["temperature", "platt"]
    calibration_secondary: Literal["temperature", "platt"]
    ece_n_bins: int = Field(ge=2, le=20)
    ece_binning_strategy: Literal["quantile", "uniform"]
    primary_calibration_metrics: list[str] = Field(min_length=1)
    permutation_p_formula: Literal["exact_plus_one"]
    n_permutations_ci_null: int = Field(ge=10)
    n_permutations_real_fdr: int = Field(ge=10)
    n_bootstrap: int = Field(ge=50)
    fdr_alpha: float = Field(gt=0.0, lt=1.0)
    fdr_alpha_exploratory: float = Field(gt=0.0, lt=1.0)


class TolerancesConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    cpu_rtol: float = Field(gt=0.0)
    gpu_fp16_min_cosine_sim: float = Field(gt=0.0, le=1.0)
    gpu_fp16_max_delta_auroc: float = Field(gt=0.0, le=1.0)
    max_t4_vram_gb: float = Field(gt=0.0, le=15.0)
    max_cpu_rss_gb: float = Field(gt=0.0)


class StudyConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    study_name: str
    schema_version: str
    seeds: SeedsConfig
    qc: QCConfig
    subsampling: SubsamplingConfig
    features_and_baselines: FeaturesBaselinesConfig
    foundation_models: FoundationModelsConfig
    evaluation: EvaluationConfig
    tolerances: TolerancesConfig


class CellTypeHarmonizationConfig(BaseModel):
    model_config = ConfigDict(extra="forbid")

    canonical_classes: list[str] = Field(min_length=1)
    canonical_markers: dict[str, list[str]]
    aliases: dict[str, list[str]]


class ReferenceGenomeEntry(BaseModel):
    model_config = ConfigDict(extra="forbid")

    build: str
    annotation: str
    sha256: str


class DatasetEntry(BaseModel):
    model_config = ConfigDict(extra="forbid")

    id: str
    role: str
    substance: Literal["AUD", "OUD", "CUD", "CTRL"]
    brain_region: str
    repository: str
    accession: str
    publication: str
    url: str
    open_access: Literal[True]
    hiv_filter_required: bool
    expected_donors: int | None = None
    status: str
    sha256: str


class InputManifest(BaseModel):
    model_config = ConfigDict(extra="forbid")

    manifest_version: str
    reference_genome: ReferenceGenomeEntry
    datasets: list[DatasetEntry] = Field(min_length=1)


def load_study_config(path: str | Path) -> StudyConfig:
    """Load and strictly validate a study YAML configuration file."""
    with Path(path).open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    return StudyConfig.model_validate(raw)


def load_harmonization_config(path: str | Path) -> CellTypeHarmonizationConfig:
    """Load and validate canonical cortical cell-class harmonization rules."""
    with Path(path).open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    return CellTypeHarmonizationConfig.model_validate(raw)


def load_input_manifest(path: str | Path) -> InputManifest:
    """Load and validate open-access input dataset manifest."""
    with Path(path).open("r", encoding="utf-8") as fh:
        raw = yaml.safe_load(fh)
    return InputManifest.model_validate(raw)
