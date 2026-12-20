# Model card · frozen biological study

Create one completed copy in your experiment directory (`cp MODEL-CARD.md runs/16/model-card.md`) before scoring the final split. Include exact counts, checksums, and file names from your run. This exact template also governs your Frontier Portfolio Sprint (Genomics/SCA12, Virtual Cell, or Protein Structure/Active Design).

## Question and intended use

What biological population, assay/panel, experimental unit, target, and downstream decision (clinical triage, wet-lab batch selection, or mechanistic hypothesis) does this model address? What evidence would a new laboratory, donor, ancestry group, or protein family require?

## Data, provenance and leakage audit

Credit every dataset and its license. Record checksums, exact allowed inputs, excluded metadata, missing-value rule, split seed, and partition unit counts. Explicitly audit the relevant leakage boundaries from the 4-split taxonomy (animal/donor IDs, genomic blocks + homology/k-mer overlap, structural fold families, or ancestry/site balance) and state what residual batch or overlap confounds remain possible.

## Registered comparison (complete BEFORE opening final split)

Record every candidate in the preregistered family (always including a trivial/physical baseline such as prevalence, linear transfer, canonical k-mer, or 1-distance), all development metrics (Brier/log loss/AUROC/PR), the selection rule and tie-breaker, training seed, and epoch budget. Record the exact pooling equation, separate calibration unit count, fitted temperature $T$, and decision/abstention threshold (or active-learning $\beta$). State whether development selection changed your prior expectation.

## Reproduction and systems profile

Record Python, NumPy, and PyTorch versions, device (`mps`/`cpu`), precision (`fp32`/`bf16`), training command, frozen checkpoint SHA-256, prediction replay command, and measured synchronized runtime. Confirm exact fresh-process inference replay on `data/example-panel.csv` (or your track's replay input).

## Held-out result

Record the number of independent held-out units, confusion matrix (or regression/retrieval error), sensitivity and specificity with exact denominators, raw vs calibrated Brier and log loss, precision–recall under target prevalence if rare, and the bootstrap interval with its resampling unit. Explicitly state what sources of variance that interval omits (retraining, calibration, cross-lab/cross-donor shift).

## Decision and next wet-lab experiment

State one conclusion strictly justified by this dataset, one negative result or failed ablation from earlier units, one untested biological confound, and the exact independent data collection or wet-lab intervention that could change your decision.
