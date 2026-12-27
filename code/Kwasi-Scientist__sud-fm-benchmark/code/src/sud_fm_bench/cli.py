"""CLI entrypoints for sud-fm-bench (called by Snakemake and thin Colab T4 notebooks)."""

from __future__ import annotations

from pathlib import Path
from typing import Annotated

import typer

from sud_fm_bench.config import (
    load_harmonization_config,
    load_input_manifest,
    load_study_config,
)

app = typer.Typer(
    name="sud-fm-bench",
    help="Reproducible benchmarking of single-cell FMs vs. probabilistic models on SUD snRNA-seq.",
    no_args_is_help=True,
)


@app.callback()
def main() -> None:
    """Reproducible CLI for Project 10 SUD foundation model benchmarking."""


@app.command("validate-configs")
def validate_configs(
    study: Annotated[Path, typer.Option(help="Path to study YAML config.")] = Path(
        "configs/study.yaml"
    ),
    harmonization: Annotated[
        Path, typer.Option(help="Path to cell-type harmonization YAML.")
    ] = Path("configs/celltype_harmonization.yaml"),
    manifest: Annotated[Path, typer.Option(help="Path to input datasets manifest YAML.")] = Path(
        "manifests/input_datasets.yaml"
    ),
) -> None:
    """Validate frozen Gate 2 configs and open-access dataset manifest."""
    study_cfg = load_study_config(study)
    harm_cfg = load_harmonization_config(harmonization)
    manifest_cfg = load_input_manifest(manifest)
    typer.echo(
        f"OK: study={study_cfg.study_name} "
        f"classes={len(harm_cfg.canonical_classes)} "
        f"datasets={len(manifest_cfg.datasets)}"
    )


if __name__ == "__main__":
    app()
