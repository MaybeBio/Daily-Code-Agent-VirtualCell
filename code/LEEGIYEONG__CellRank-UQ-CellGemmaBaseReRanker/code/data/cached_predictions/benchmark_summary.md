# CellRank-UQ Track A Benchmark & Ablation Summary (Tahoe-100M A549, n=60)

- **Target Signature:** `HSPA5 DDIT3 ATF3 XBP1 HERPUD1 HSP90AA1 HMOX1 NQO1 SQSTM1 TXNRD1` (10-gene A549 ER/proteostasis response)
- **True Hits (`true_pathway_lfc > 0` & `n_sig_up >= 3`):** 11 / 60
- **PAINS Hard-Filtered in CellRank-UQ:** ['Panobinostat', 'Delamanid']
- **Dropped Non-Vocab HGNC Tokens:** 4 / 69,063 (99.994% valid HGNC match; [('Adagrasib', 'track_a', 42, ['+CIMAP1B', '+CIMIP2C']), ('Adagrasib', 'track_a', 43, ['+ZNF892']), ('Ibuprofen', 'track_b', 42, ['-EEIG1'])])

| Model | NDCG@10 | Hit Rate@10 | Spearman rho | AURC | AUGRC | Risk@70% Cov | Top-10 QED | Top-10 BRENK | Scaffold Div |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Mean-Shift Baseline | 0.207 | 0.200 | 0.000 | 0.739 | 0.400 | 0.786 | 0.513 | 0.500 | 1.000 |
| Morgan-FP k-NN Baseline | 0.062 | 0.100 | -0.128 | 0.859 | 0.425 | 0.786 | 0.366 | 0.700 | 1.000 |
| Raw CellGemma (M=1) | 0.754 | 0.700 | 0.567 | 0.584 | 0.360 | 0.762 | 0.401 | 0.500 | 1.000 |
| Raw CellGemma (M=3, mean only) | 0.769 | 0.600 | 0.590 | 0.593 | 0.363 | 0.762 | 0.452 | 0.700 | 1.000 |
| CellRank-UQ (+Unc) | 0.769 | 0.600 | 0.426 | 0.603 | 0.367 | 0.762 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (+Unc+AD) | 0.769 | 0.600 | 0.411 | 0.618 | 0.376 | 0.786 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (+Unc+Dev) | 0.769 | 0.600 | 0.413 | 0.602 | 0.367 | 0.762 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (Full, PAINS-flagged) | 0.769 | 0.600 | 0.385 | 0.618 | 0.376 | 0.786 | 0.441 | 0.600 | 1.000 |
| CellRank-UQ (Full, PAINS-hard-filtered) | 0.788 | 0.600 | 0.305 | 0.650 | 0.387 | 0.786 | 0.460 | 0.600 | 1.000 |
