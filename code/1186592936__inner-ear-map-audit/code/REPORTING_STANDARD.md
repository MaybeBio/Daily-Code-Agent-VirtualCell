# Mapping-aware inner-ear foundation-model reporting standard

Version 0.1.0, frozen 2026-12-26.

## Minimum required report

Every representability analysis must report the following three quantities with explicit denominators:

1. **Gene-level visibility**: mapped or model-visible genes divided by the declared detected-gene denominator.
2. **Expression-weighted visibility**: retained normalized expression divided by total expression over the same declared denominator.
3. **Cell-type/domain-stratified visibility**: either quantities 1–2 within biologically declared groups or a justification that such stratification is not estimable.

For every estimate, report both fields:

- `mapping_resource`: for example NCBI Gene, g:Orth snapshot, or HCOP.
- `mapping_policy`: no mapping, strict single, primary-supported candidate, or explicitly documented multi-orthologue expansion.

Do not call estimates with different mapping resources, mapping policies, gene universes or denominators the same “invisible fraction.”

## Required evaluation boundaries

- Report random-cell and whole-sample/leave-donor results separately.
- Report source and target domain for every cross-domain direction.
- Label cells as prediction units and samples/donors as biological units; model seeds are computational repeats.
- Freeze source data, mapping versions, model weights, tokenizer and vocabulary versions.
- Separate zero-shot/frozen transfer, classification-head training and encoder/full-model adaptation.
- Report native-context encoder training separately from short-context cost or sensitivity experiments.

## Required model-selection outcomes

The four primary outcomes are:

1. expression-weighted visibility;
2. sample-held-out balanced accuracy;
3. directed domain-transfer balanced accuracy;
4. paired full-adaptation minus frozen-head balanced accuracy.

Ordinary accuracy and macro-F1 are secondary. All other analyses are explicitly exploratory or sensitivity analyses.

## Required comparator and perturbation reporting

At minimum, compare fixed foundation-model embeddings with expression-space PCA/HVG plus balanced logistic regression, HVG KNN, marker-score classification and a sufficiently trained scANVI/scArches reference-mapping baseline on identical cells, labels and partitions. Report negative foundation-model contrasts rather than omitting strong conventional baselines.

For input-layer perturbation, hold model weights, cells, labels and partitions fixed while changing only the declared mapping resource, orthologue policy, sequence membership or sequence length. Matched negative controls must balance expression and gene length within biotype where estimable. An input-layer intervention identifies sensitivity to the model's observed input; it does not by itself identify the causal effect of pretraining, tokenizer architecture or checkpoint selection.

Report paired cell-level bootstrap intervals and sample- or donor-level paired tests separately. Do not treat thousands of cells as independent biological replicates. With few samples, state the exact randomization or sign-flip resolution and interpret inference as low-powered robustness evidence.

## Biology module audit

At minimum, report gene-level and expression-weighted retention for predefined hair-cell mechanotransduction, IHC/OHC maturation, synaptic/ion-channel, developmental transcription-factor and hereditary-deafness panels. Also report ncRNA and pseudogene biotypes. Adjusted module comparisons should account for expression and gene length; report unadjusted and adjusted results when they differ.

## Risk score reporting

A composite risk score is exploratory until sample- or domain-held-out validated. Report AUROC, Brier score and expected calibration error, and compare the composite against the simple one-minus-maximum-probability baseline. Do not convert risk scores into universal usable/unusable categories.

## Decision language

Valid conclusions:

- “mapping-policy sensitive”;
- “sample-transfer gap”;
- “direction-dependent domain transfer”;
- “mapping-policy-sensitive supervised transfer”;
- “not calibrated for individual error prediction”.

Invalid conclusions:

- a gene is biologically absent merely because its identifier is unresolved;
- vocabulary width alone explains model performance;
- a global visibility percentage certifies that a cell is usable;
- a fixed-weight input perturbation is automatically a matched pretraining ablation;
- a conventional baseline is omitted because the proposed model is expected to win;
- computational seeds are biological replicates.
