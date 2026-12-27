# Baseline models

This directory contains the baseline models code for logistic regression, XGBoost, and scANVI.

Logistic regression and XGBoost use truncated singular value decomposition fitted on the training expression matrix. Logistic regression additionally scales the retained components using training-set variances. scANVI uses all supplied gene features without highly variable gene selection.

## Foundation model repositories

The source code for the foundation model baselines is available in their respective repositories.

- scGPT (`https://github.com/bowang-lab/scGPT`)
- scFoundation (`https://github.com/biomap-research/scFoundation`)
- scCello (`https://github.com/DeepGraphLearning/scCello`)
