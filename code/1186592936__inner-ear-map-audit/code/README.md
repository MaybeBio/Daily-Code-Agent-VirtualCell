# inner-ear-map-audit

Reproducible command-line report generator for the mapping-aware inner-ear single-cell foundation-model benchmark.

## One-line report generation

From an installed environment:

```powershell
inner-ear-map-audit --root <analysis-root> --output <report-directory>
```

Install editable from the repository root with:

```powershell
python -m pip install -e software_package
```

The command writes:

- `audit_report.json`: machine-readable metadata, outcomes and warnings;
- `mapping_summary.csv`: mapping-resource and policy audit;
- `conventional_baseline_metrics.csv`: PCA/HVG, marker-score and KNN controls;
- `foundation_vs_baseline_paired.csv`: paired cell-level uncertainty intervals;
- `sample_level_exact_signflip_tests.csv`: sample-level paired robustness tests;
- `external_confounding_and_permutation_controls.csv`: within-condition label permutations and class-balanced fixed-prediction controls;
- `scanvi_primary_metrics.csv`: long-budget scANVI reference-mapping baseline;
- `controlled_mapping_intervention_summary.csv` and paired deltas: fixed-weight input-layer mapping and tokenization interventions;
- `independent_adult_utricle_external_transfer.csv`, `independent_adult_utricle_leave_sample.csv`: independent Luca/Dabdoub adult validation;
- `independent_fetal_vestibular_external_transfer.csv`: independent HIEDRA fetal vestibular validation;
- `reverse_crosslab_transfer.csv`: reverse Luca-to-GSE207817 transportability;
- `transportability_envelope.csv`: cross-domain ranking summary;
- `module_summary.csv`: biological module and biotype retention;
- `risk_summary.csv`: risk-score calibration results;
- `audit_report.md`: human-readable report.

## Inputs

The report generator reads frozen analysis tables under `work/wp1`, `work/wp6`, `work/wp4` and `work/wp3`. It does not download datasets, download model weights or retrain models. The associated scripts, environment lock, model hashes and benchmark-table manifest document those steps.

## Output semantics

The tool reports mapping-resource-dependent visibility and supervised label-transfer performance. It does not emit a universal “usable” or “unusable” decision. Cells are prediction units, samples or donors are biological units, and seeds are computational repeats. Fixed-weight input perturbations are interpreted as sensitivity to input construction, not as the causal effect of pretraining.

## Data and third-party terms

Original software is MIT licensed. GEO/gEAR datasets and Geneformer/scGPT checkpoints remain under their original terms. Derived benchmark tables are provided with complete provenance and checksums.

## Archival release

Run `release/make_manifest.py` to regenerate SHA-256 manifests. The public repository is <https://github.com/1186592936/inner-ear-map-audit>. A Zenodo DOI is added only after the archival record is actually created; no DOI is fabricated by this package.
