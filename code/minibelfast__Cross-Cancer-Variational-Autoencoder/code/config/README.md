# Configuration

`default.yaml` records the locked real-data configuration for CC-VAE 2.0.0. The public Python entry point uses the same values when `config=None`.

- Total latent capacity: 20 (14 shared + 3 cancer + 3 sample).
- Two-layer, 128-unit branch encoders with batch normalization and dropout 0.1.
- ZINB likelihood, observed library size, and gene-wise dispersion.
- Sample-and-cancer-conditional hierarchical prior and residual scale 0.2.
- Objective weights: shared/cross/cancer = 1/1/1; retention = 5; structure = 0.1; orthogonality = 0.01.
- Adam, learning rate 1e-3, weight decay 1e-5, batch size 128, patience 20, and validation-ELBO selection.
- KL warm-up 400 epochs; residual/adversarial/structure schedules start at 20/5/10 epochs.

This fixed capacity is a controlled comparison setting, not an optimized value for all datasets. For new atlases, use donor-held-out tuning rather than choosing a latent dimension from random cell splits.
