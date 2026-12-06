# Changelog

## 2.0.0 — 2026-12-01

- Released the custom CC-VAE implementation with shared, cancer, and sample latent branches.
- Added a sample-and-cancer-conditional hierarchical prior and non-bypassable residual ZINB decoder.
- Added within-cancer invariance, cross-branch de-leakage, retention, expression-neighbour, and orthogonality objectives.
- Added residual-free corrected expression with a sample-label-invariance regression test.
- Added the `fit`, `predict`, `get_corrected_expression`, `save_model`, and `load_model` API.
- Added a deterministic count simulator, quickstart, locked configuration, model card, and release metadata.
- Added integer-count, standard-prior, forward/backward, short-training, and checkpoint tests.

Earlier scVI-wrapper results are retained only as baselines in the associated research analysis and are not presented as this custom architecture.
