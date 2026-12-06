# Result files

- `v2.1b_test_scorecard.json`: the released model (three copies averaged) and the baselines on held-out test genes in five cell types, with paired 95% intervals, % of the repeat-experiment ceiling, the two-gene test and the familiarity checks. Scored with cell-eval 0.8.2 (vcc profile).
- `v2.1b_ablation_scorecard.json`: the same evaluation for an ablation run.
- `v2.0_test_scorecard_with_scouter.json`: the earlier v2.0 run, which includes the Scouter comparison (official code, fe2a73b, our gene knowledge in place of its gene embeddings).
- `manifest_splits_and_genes.json`: the 3,000 genes and the train / validation / test gene split per dataset.
