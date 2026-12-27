
from pydantic import BaseModel, Field, ConfigDict

from tools.singlecell import (
    inspect_data,
    quality_control,
    preprocess,
    cluster_cells,
    find_markers,
    annotate_cells
)


class ToolArgs(BaseModel):
    model_config = ConfigDict(
        extra="forbid",
        strict=True
    )


class InspectArgs(ToolArgs):
    pass


class QCArgs(ToolArgs):

    min_genes: int = Field(
        default=200, ge=0
    )

    max_genes: int = Field(
        default=2500, gt=0
    )

    max_mt: float = Field(
        default=5.0, ge=0, le=100,
        description="Maximum mitochondrial percentage"
    )

    min_cells: int = Field(
        default=3, ge=1
    )


class PreprocessArgs(ToolArgs):

    target_sum: float = Field(
        default=10000, gt=0
    )

    n_top_genes: int = Field(
        default=2000, ge=1
    )

    n_pcs: int = Field(
        default=30, ge=1, le=100
    )


class ClusterArgs(ToolArgs):

    resolution: float = Field(
        default=0.5, gt=0, le=3
    )

    n_neighbors: int = Field(
        default=15, ge=2, le=100
    )


class MarkerArgs(ToolArgs):

    cluster_id: str = Field(
        description="Existing Leiden cluster identifier"
    )

    top_n: int = Field(
        default=10, ge=1, le=50
    )


class AnnotationArgs(ToolArgs):

    cluster_id: str | None = Field(
        default=None,
        description="Cluster ID. Null means all clusters."
    )


TOOL_REGISTRY = {

    "inspect_data": {
        "function": inspect_data,
        "args": InspectArgs,
        "description": (
            "Inspect the current dataset dimensions "
            "and analysis state."
        )
    },

    "quality_control": {
        "function": quality_control,
        "args": QCArgs,
        "description": (
            "Filter cells and genes using raw counts. "
            "Always starts from the original raw dataset."
        )
    },

    "preprocess": {
        "function": preprocess,
        "args": PreprocessArgs,
        "description": (
            "Normalize, log-transform, select highly variable "
            "genes and compute PCA. Requires completed QC."
        )
    },

    "cluster_cells": {
        "function": cluster_cells,
        "args": ClusterArgs,
        "description": (
            "Perform Leiden clustering and UMAP. "
            "Requires completed preprocessing and PCA."
        )
    },

    "find_markers": {
        "function": find_markers,
        "args": MarkerArgs,
        "description": (
            "Identify ranked marker genes for a specified "
            "Leiden cluster. Requires clustering."
        )
    },

    "annotate_cells": {
        "function": annotate_cells,
        "args": AnnotationArgs,
        "description": (
            "Infer candidate PBMC cell types using measured "
            "marker expression. Requires clustering. "
            "These are provisional annotations."
        )
    }
}


TOOL_SCHEMAS = [

    {
        "type": "function",
        "function": {
            "name": name,
            "description": spec["description"],
            "parameters": spec["args"].model_json_schema()
        }
    }

    for name, spec in TOOL_REGISTRY.items()
]
