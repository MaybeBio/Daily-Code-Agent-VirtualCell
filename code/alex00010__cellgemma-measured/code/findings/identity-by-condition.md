# Phase B: the compound is recovered with the cell swapped too, and the crossed test cannot answer

**6 Dec 2026.** Phase B of the preregistration `preregistrations/compound-identity.md`
(section 4), script `identity_by_condition.py` with 10,000 permutations. Outputs in
`findings/identity-by-condition.txt` and `findings/vocabulary-crosscheck.txt`.

## The preregistered result

| condition | runs | Success | null (95 % CI) | p | MRR |
|---|---|---|---|---|---|
| `normal` (tahoe baseline) | 60 | **0.983** | 0.496 (0.383–0.598) | 1e-04 | 0.961 |
| `cell_swapped` (k562 baseline) | 40 | **0.853** | 0.497 (0.358–0.631) | 1e-04 | 0.677 |
| **crossed** (tahoe query → k562 gallery) | 60 vs 40 | 0.579 | 0.501 (0.362–0.641) | **0.139** | 0.394 |

(The overall figure for all 100, already published, is 0.903: `findings/compound-identity.md`.)

## Reading, with the criterion written before measuring

The preregistration said: *"if recovery does NOT fall when the cell is swapped, the model is
predicting the compound without looking at it, and that bears on the 4-bit question"*.

**It does not fall in a way that changes the conclusion: 0.983 → 0.853, both with p = 1e-04.** Given
a cell different from the one it should have, the signature it emits **still identifies the
compound**. So the chemical-identity component of the output **does not need the right cell**.

That is consistent with everything measured these days: the compound decides **which genes it
names** (and that is strong), while what the cell contributes is small and concentrated in the head
of the list (`findings/only-the-head-is-your-cell.md`).

## The crossed test does NOT answer, and that has to be said

The third row looks like it says something very strong — the signature does not survive the cell
swap — and **it does not hold**. On looking at it before interpreting it
(`findings/vocabulary-crosscheck.txt`):

- the `normal` runs name **1,829** distinct genes and the `cell_swapped` ones **1,724**, and
  **only 147 are in both**: **8 %**.
- The two conditions do not change only the cell: they change the **decoder** (tahoe against k562)
  and with it the vocabulary. Two almost disjoint lists have a Jaccard near zero by construction,
  whether the chemistry wins or loses.
- Raw crossed Jaccard: same compound 0.0078 against 0.0049 for different compounds. Both glued to
  zero.

Restricting to the 147 shared genes (exploratory, not preregistered) the crossed similarity of the
same compound rises to 0.086 against 0.054, and recovery to **0.590 (p = 0.118)**; the other way
round, k562 query against tahoe gallery, **0.633 (p = 0.040)**. One of the two directions grazes
0.05 and the other does not: with 147 genes and 10 compounds **this decides nothing**.

**Conclusion about the crossed test: it is a control that cannot answer the question it was
asked** (the same lesson we took away on 5 Dec: check the resolution before fixing the criterion).
To measure whether the chemical signature survives the cell swap, the two conditions have to be
generated **with the same decoder**, changing only the baseline cell. That needs a GPU and is
written down.

## What this does to the quarantine of the discordant genes

The discordant-gene test came out **+3.10 pt in the 4-bit batch** and **−1.72 pt in these same
`cell_swapped` runs** (`findings/cell-swapped.md`). Phase B adds one datum: in those 40 runs
compound identity is recovered with Success 0.853, so **they are not junk runs** — the model is
doing something coherent with them. What they do not do is follow the expression of the cell they
were given. That reinforces the reading of the quarantine: what fails is not the batch, it is the
claim.

## Reproduce

    .venv/Scripts/python.exe -I scripts/identity_by_condition.py 10000
