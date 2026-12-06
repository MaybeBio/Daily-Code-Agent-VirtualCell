# CC-VAE: Cross-Cancer Variational Autoencoder for Pan-Cancer Single-Cell Integration
# CC-VAE: Cross-Cancer Variational Autoencoder for Pan-Cancer Single-Cell Integration
[![ORCID](https://img.shields.io/badge/ORCID-0009--0003--2640--3086-A6CE39?logo=orcid&logoColor=white)](https://orcid.org/my-orcid?orcid=0009-0003-2640-3086)
[![GitHub](https://img.shields.io/badge/GitHub-minibelfast-181717?logo=github&logoColor=white)](https://github.com/minibelfast)
[![ResearchGate](https://img.shields.io/badge/ResearchGate-Xuanyu_Wang-00CCBB?logo=researchgate&logoColor=white)](https://www.researchgate.net/profile/Xuanyu-Wang-11/research)
[![HuggingFace](https://img.shields.io/badge/HuggingFace-xuanyuwang-FFD21E?logo=huggingface&logoColor=black)](https://huggingface.co/xuanyuwang)

This repository contains the **CC-VAE software and the complete analysis code** for the associated manuscript. It includes the custom shared/cancer/sample model, original CC-VAE baseline, controlled simulations, real-data comparisons, spatial validation, foundation-model baselines, scIB evaluation, resolution-stability analysis, and manuscript-generation utilities.

## Availability

- Repository: https://github.com/minibelfast/Cross-Cancer-Variational-Autoencoder
- Package/import name: `cc_vae`
- Release version: 2.0.0
- Manuscript: *Hierarchical disentangled CC-VAE for interpretable cross-cancer single-cell and spatial integration* (GPB-D-26-00334, under revision)
- License: author approval is required before public release; see `LICENSE_NOTICE.md`.

No raw scRNA-seq/HEST matrices, large checkpoints, credentials, or generated result archives are included.

## Repository structure

```text
src/cc_vae/                       Installable CC-VAE model and AnnData API
examples/                         Generated-count quickstart
tests/                            Model and API regression tests
config/                           Locked model configuration
revision2_disentangled/
  src/                            Current model, simulations, real/spatial analyses, figures
  original_reference/             Original Figure 2 model and evaluation reference code
  original_figure2_grid/data/     User-generated simulation inputs (empty initially)
  models/                         Foundation checkpoints downloaded by the user
  results/                        Analysis outputs (excluded from Git)
revision1_final/scripts/          Shared preprocessing, spatial, and evaluation utilities
legacy/                           Original CC-VAE and downstream-analysis baseline code
final_docgen/                     Manuscript, response, tables, and PDF generation utilities
models/provenance/               Checkpoint sources, hashes, and gene mappings
analysis/                         Path configuration utilities
docs/                             Model card, validation, data, and reproducibility guides
environment/                      Reference environment metadata
run_pipeline.py                   Unified analysis entry points
```

The `legacy` directory is retained only for original-baseline reproduction. It is not the implementation of the current custom CC-VAE architecture.

## Installation

```bash
python -m pip install -e ".[dev]"
pytest -q
python examples/quickstart.py --epochs 12 --output examples/output
```

Reference dependencies are listed in `requirements.txt` and `environment.yml`. CPU execution is supported. The full analysis pipeline may additionally require R, Seurat v5, CUDA, and separate scGPT/Geneformer-compatible environments.

## Configure paths after cloning

The analysis scripts record the reference server root `/mnt/data3/STrnaseq/script/SCbatch`. After cloning to a new location, set that root explicitly:

```bash
python analysis/configure_paths.py --root /path/to/SCbatch
export SCBATCH_ROOT=/path/to/SCbatch
```

For manuscript DOCX/PDF generation, also set the local document root:

```bash
python analysis/configure_paths.py \
  --root /path/to/SCbatch \
  --doc-root /path/to/CC-VAE
```

Review the updated paths before running large jobs. Configuration does not download data or change model results. Manuscript PDF export additionally requires Microsoft Word on Windows; text/table generation itself is platform-independent.

## Main analysis entry points

```bash
# Original CC-VAE/default-scVI baselines on 2/3/4 organs
python run_pipeline.py original-baseline --organs 2,3,4 --replicates 0,1,2

# Complete model and the four final ablations
python run_pipeline.py original-ablations --organs 2,3,4 --replicates 0,1,2

# Foundation models, Seurat/scANVI/scPoli, scIB metrics, and Figure 2
python run_pipeline.py original-extended --organs 2,3,4 --replicates 0,1,2

# All 18 spatial models and eight HEST targets
python run_pipeline.py spatial-all

# Spatial-domain maps and full cluster colour keys
python run_pipeline.py spatial-maps

# Leiden-resolution stability analysis
python run_pipeline.py resolution-stability

# Completeness checks
python run_pipeline.py validate

# Source and wheel builds
python run_pipeline.py build
```

Use `CC_VAE_PYTHON` to select the main environment and `CC_VAE_FOUNDATION_PYTHON` for the separate scGPT/Geneformer environment if needed:

```bash
export CC_VAE_PYTHON=/path/to/revision/bin/python
export CC_VAE_FOUNDATION_PYTHON=/path/to/foundation/bin/python
```

Large jobs are not run automatically by installation or by `pytest`.

## Data access

Raw data are not redistributed. See `docs/DATA.md` for required inputs, accession resources, expected directory layout, and restrictions. In particular:

- raw integer counts are required for ZINB models;
- continuous `after_QC` matrices are not rounded into counts;
- INT21/INT23 spatial material requires author/owner confirmation before public display or redistribution;
- foundation checkpoints are downloaded separately from the official sources recorded in `models/provenance`.

## Reproducibility and validation

The installable package passed six regression tests and the generated-count quickstart. Corrected-expression sample-label invariance and checkpoint round-trip differences were both 0.0. See `docs/VALIDATION.md` for the executed report and `docs/analysis_completeness.json` for the analysis completeness record.

The quickstart is an installation test, not biological evidence. All biological claims require the original data and the full evaluation protocol.

## Scope

- CC-VAE currently uses RNA counts and sample/cancer labels, not ATAC-seq, CITE-seq, treatment history, genetic alterations, or anatomical-site covariates.
- Spatial coordinates are used for downstream evaluation only.
- Complete batch–biology confounding is not identifiable.
- The total 20-dimensional capacity (14+3+3) is a controlled design choice, not a demonstrated optimum for all dataset scales.
- Universal superiority over scVI or other integration methods is not claimed.

## Citation

Please cite the software and the manuscript using `CITATION.cff`. Do not assign an unconfirmed DOI, BioCode, GSA, GWH, or other accession. See `docs/UPLOAD_CHECKLIST.md` before creating a public release.
