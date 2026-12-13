# It was the format for the shape and the replicates, but not for the sign accuracy

**7 Dec 2026.** Script `format_or_compounds.py`, output in `findings/format-or-compounds.txt`.
No GPU: only runs that were already stored.

`format_vs_precision.py` separated the prompt format from 4-bit precision. Two confounders were
left: the batches also differed in **which compounds were prompted** and in **how long the emitted
list was** (median 192 gene mentions in B2 against 512 in B1, and 2,047 in the CPU sessions).
The repository holds what is needed to close both, and the answer splits in two.

## Same four compounds, with and without the wrapper

The CPU sessions of 4 December (`results/20261204-232136_sweep_k562.json` and
`20261204-201221_sweep_k562.json`) generated **13 runs, bf16, with the turn wrapper, k562 decoder,
on the same four compounds as B2** (17-AAG, DMSO, panobinostat, digoxin). `results/k562_4bit` holds
32 more of those compounds at 4 bits **without** the wrapper.

Sign agreement with the measured K562 direction over the **first 200 genes** of each run
(threshold: gene named in at least 3 runs):

| batch | wrapper | compounds | agreement |
|---|---|---|---|
| sweep, bf16 | yes | the four of B2 | **74.7 %** (359 genes) |
| v1, 4-bit | no | the four of B2 | 73.4 % (376) |
| B2, 4-bit | no | the four of B2 | 72.6 % (1,092) |
| B1, bf16 | yes | ten PubChem CIDs | 84.2 % (609) |
| B3, 4-bit | yes | four knockdowns | 88.6 % (936) |

**With the compounds and the list length matched, the gap disappears**: 74.7 % with the wrapper
against 73.4 % and 72.6 % without it. The "69 % against 86 %" contrast was mostly the compound set
and the length of the list, not the format. The 13 wrapper runs are few and come from one CPU
session, but they point the other way from the published claim, so the claim has to be narrowed.

Where the number comes from is visible in the last block of the output: in every batch the emitted
sign tracks the **shipped prior** better than reality, and the agreement with reality is close to
what the prior itself scores over the genes that batch names (85.2 %, 82.9 %, 81.1 %, 79.7 %,
88.6 %). The batches differ in that ceiling.

## What does survive: the shape and the reproducibility

Unchanged by the matching:

- **Shape.** 61 of 112 B2 runs and 18 of 32 v1 runs are 100 % "+"; 0 of 13 sweep runs, 0 of 40 B1
  and 0 of 64 B3 are. Only the unwrapped batches emit monotone lists.
- **Reproducibility.** Median Jaccard of the up-gene sets between two runs of the same compound,
  over the first 200 genes: **0.338 with the wrapper against 0.050 and 0.037 without it**, on the
  same four compounds, with different-compound pairs at 0.006–0.031. Six to nine times, after
  matching both confounders. (With the whole list, 0.235 against 0.040 and 0.033; B1 gives 0.467,
  the figure the paper quotes.)

So the defensible claim is: the required format decides the **shape of the output and whether two
replicates agree with each other**; it does not, on this evidence, decide how often the emitted
direction matches a measured mean.
