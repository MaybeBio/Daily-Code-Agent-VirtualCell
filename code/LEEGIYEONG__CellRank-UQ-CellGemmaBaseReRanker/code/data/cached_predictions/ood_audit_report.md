# Track B Unseen FDA OOD Rejection Audit (90-Drug Combined Screen)

- **Combined Pool:** 90 drugs (60 Track A + 30 Track B unseen FDA; 0% SMILES overlap)
- **Track B OOD Flagged (`T_max < 0.40`):** 24 / 30
- **Naive `Raw CellGemma (M=1)` Top-10 OOD Count:** 6/10 (Track B entries: 3/10, PAINS: 1/10)
- **Naive `Raw CellGemma (M=1)` Top-20 OOD Count:** 12/20 (Track B entries: 8/20)
- **`CellRank-UQ (Full)` Top-10 OOD Count:** 7/10 (Track B entries: 4/10, PAINS: 0/10)
- **`CellRank-UQ (Full)` Top-20 OOD Count:** 11/20 (Track B entries: 8/20)
- **Pareto-Optimal Frontier Size (Front 1):** 20 candidates

## CellRank-UQ Top-10 Ranked Candidates (Combined Pool)

| Rank | Drug | Track | Max Tanimoto | OOD? | Score Final | eff_z | P_unc | P_AD | S_dev | Pareto Front |
| ---: | :--- | :--- | ---: | :---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | Harringtonine | track_a | 0.931 | IN | 3.003 | 3.000 | 0.290 | 0.000 | 0.520 | 1 |
| 2 | Dinaciclib | track_a | 0.234 | OOD | 2.876 | 3.000 | 0.136 | 0.416 | 0.345 | 1 |
| 3 | Ixazomib citrate | track_a | 0.523 | IN | 2.179 | 2.172 | 0.133 | 0.000 | 0.265 | 1 |
| 4 | Sitagliptin | track_b | 0.209 | OOD | 1.820 | 1.939 | 0.111 | 0.477 | 0.436 | 1 |
| 5 | Trametinib | track_a | 0.312 | OOD | 1.664 | 1.864 | 0.525 | 0.220 | 0.305 | 2 |
| 6 | Bosentan (hydrate) | track_a | 0.267 | OOD | 1.201 | 1.287 | 0.225 | 0.331 | 0.544 | 1 |
| 7 | Omeprazole | track_a | 0.627 | IN | 0.967 | 0.868 | 0.158 | 0.000 | 0.771 | 1 |
| 8 | Loratadine | track_b | 0.236 | OOD | 0.963 | 1.038 | 0.243 | 0.410 | 0.768 | 1 |
| 9 | Rivaroxaban | track_b | 0.194 | OOD | 0.933 | 1.058 | 0.287 | 0.515 | 0.779 | 1 |
| 10 | Rosuvastatin | track_b | 0.386 | OOD | 0.911 | 0.918 | 0.319 | 0.036 | 0.589 | 1 |

## w3 AD-Penalty Sensitivity Sweep (OOD Suppression Curve)

| w3 | Top-10 OOD | Top-10 Track B | Top-20 OOD | Top-20 Track B | Top-10 Mean T_max | Track A NDCG@10 | Track A Hit@10 | Track A AURC | Track A AUGRC |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 0.00 | 7/10 | 3/10 | 11/20 | 8/20 | 0.380 | 0.779 | 0.500 | 0.637 | 0.380 |
| 0.25 | 7/10 | 4/10 | 11/20 | 8/20 | 0.392 | 0.788 | 0.600 | 0.645 | 0.385 |
| 0.35 | 7/10 | 4/10 | 11/20 | 8/20 | 0.392 | 0.788 | 0.600 | 0.650 | 0.387 |
| 0.50 | 7/10 | 4/10 | 11/20 | 8/20 | 0.392 | 0.883 | 0.600 | 0.655 | 0.389 |
| 0.75 | 6/10 | 4/10 | 11/20 | 8/20 | 0.439 | 0.883 | 0.600 | 0.657 | 0.391 |
| 1.00 | 5/10 | 3/10 | 10/20 | 8/20 | 0.513 | 0.883 | 0.600 | 0.662 | 0.392 |
| 1.50 | 5/10 | 3/10 | 10/20 | 8/20 | 0.513 | 0.882 | 0.600 | 0.662 | 0.393 |
| 2.00 | 5/10 | 3/10 | 9/20 | 8/20 | 0.513 | 0.882 | 0.600 | 0.664 | 0.393 |
| 2.50 | 4/10 | 3/10 | 8/20 | 7/20 | 0.550 | 0.876 | 0.600 | 0.667 | 0.394 |
| 3.00 | 4/10 | 3/10 | 7/20 | 6/20 | 0.550 | 0.876 | 0.600 | 0.671 | 0.395 |
| 4.00 | 3/10 | 2/10 | 5/20 | 5/20 | 0.570 | 0.863 | 0.500 | 0.686 | 0.398 |
