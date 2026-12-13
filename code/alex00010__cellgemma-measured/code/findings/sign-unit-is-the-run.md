# Result 3 with the run as the unit: the prior wins by 2 points, except in the knockdowns

**7 Dec 2026.** Script `sign_unit_is_the_run.py`, output in `findings/sign-unit-is-the-run.txt`,
numbers in `results/sign_unit_is_the_run.json`. Needs the local `model/` folder for the shipped
prior; no GPU.

Two fair objections to the "86.4 % emitted against 88.0 % prior" comparison: it is a **gene-level**
statistic, against this repository's own rule that the independent unit is the run; and most of
those runs were **truncated** by the token ceiling, while the reading rule adopted from the
third-party audit discards truncated answers. Both are now measured. Each run contributes one
number: the agreement of its own emitted signs, and the agreement of the prior over the genes that
run named.

Over the first 200 genes of each run:

| batch | emitted | prior | difference (bootstrap over runs) | runs the model wins |
|---|---|---|---|---|
| B1 bf16, wrapper, k562 (40) | 85.3 % | 87.5 % | **-2.19 pt [-3.34, -1.08]** | 14 of 38 (p = 0.14) |
| B2 4-bit, no wrapper (110) | 69.4 % | 78.8 % | -9.36 pt [-11.47, -7.29] | 20 of 107 (p = 4e-11) |
| B3 4-bit, wrapper, knockdowns (64) | 90.4 % | 90.3 % | +0.15 pt [-0.28, +0.55] | 33 of 59 (p = 0.44) |

Two readings change:

1. **In B1 the prior is better, not tied.** With the run as the unit the 95 % interval of the
   difference excludes zero (-3.3 to -1.1 points), although the run-level sign test does not reach
   significance. The published "no gain either way" was too kind to the model in one direction and
   too cautious in the other: for this batch, reading the shipped file beats running the model by
   about two points.
2. **Over the whole list, B3 is the one batch where the model beats its own prior**: 87.9 % against
   86.6 %, +1.29 pt [+0.68, +1.83], winning in 54 of 64 runs (p = 2e-8). It is a small margin on a
   knockdown batch scored against a CRISPRa mean, but it is a positive and it belongs in the
   record.

Truncation does not explain any of it. Reconstructing the flag from the tokens (the stored
`termino` is broken in batch generation): B1 closed on its own in 9 of 40, B2 in 84 of 112, B3 in
15 of 64, and the closed and truncated subsets give the same picture (B1 -0.51 pt against
-2.68 pt; B3 +0.79 pt against -0.04 pt).
