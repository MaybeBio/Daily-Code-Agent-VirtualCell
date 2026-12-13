# This gold standard cannot tell a model from a constant

> **⚠ CORRECTED IN THE COLD REVIEW OF 7 DEC 2026.** The title used to say the constant "**beats**
> CellGemma" and the text, "it is not a tie". **That does not stand**: 13 of 20 against 11 of 20 over
> the SAME pairs is not a difference. Exact McNemar, in the most favourable possible case for the
> constant (2 discordants its way and 0 the model's), gives **p = 0.50**; with more discordants,
> worse. The correct claim is the one now in the title: **the test does not resolve the difference
> between the two**. What stands intact, and is what matters, is in the two points at the end: the
> 13-6-1 imbalance, and that the reference its table compares against **cannot** win 6 of the 8
> globin pairs. It is a criticism of the instrument, not of the model. The bound is in a script,
> `mcnemar_bound_gold_standard.py` (rule 1: every claim, a script), which takes the 20 pairs from the
> public `ground_truth.json` and aborts if the file stops being 20/13/6/1.

**6 Dec 2026.** Done **before** any result of our globin run existed — at that moment it had
been generating on the GPU for four minutes. Everything comes from public data and checks in seconds
with no GPU.

## What was looked at

`ZhaojieC/cellgemma-bench` (Chai & Karniadakis, Apache 2.0) scores answers against the literature on
**20 (question, gene) pairs**, split into two blocks, and publishes two columns: CellGemma and a
"mean change" reference. Our scorer reproduces their four numbers exactly
(`score_gold_standard.py --validate`, 4 of 4), so the rule we use is theirs.

What is missing from their table is the bottom line: **what a constant answerer scores**.

## The result

| | CellGemma (their run) | mean-change reference | **constant "up"** | constant "down" |
|---|---|---|---|---|
| monocyte block (12 pairs) | 6 / 12 | 6 / 11 | **7 / 12** | 4 / 12 |
| globin block (8 pairs) | 5 / 8 | 2 / 8 | **6 / 8** | 2 / 8 |
| **total (20 pairs)** | **11 / 20** | 8 / 19 | **13 / 20** | 6 / 20 |

**In both blocks, an answerer that always says "up" — no model, no data, not even reading the
question — scores at least as much as CellGemma.** 13 of 20 against 11 of 20: **it is not that it
wins, it is that they cannot be told apart.** With 20 pairs, the difference needed to separate them
does not fit (exact McNemar, most favourable case for the constant: p = 0.50; with more discordants,
0.63, 0.69, 0.73, 0.75 — `mcnemar_bound_gold_standard.py`). And that is exactly the problem: a test where
a constant ties with a model **is no good for scoring models**, whoever wins.

The reason is that the gold standard is imbalanced: of its 20 pairs, **13 expect "up"**, 6 "down" and
1 "none". In the globin block it is **6 of 8 "up"**, and the mean-change reference is a negative
constant (−0.0513 for HBG1 and −0.0456 for HBG2, identical across the four questions), so it is
**forced to miss all 6**. The 2-against-5 in their table compares CellGemma with a rival that cannot
win.

## What resolution the globin block has left

Of the 8 pairs, 6 are got right by anyone saying "up". **The only discriminating ones are the 2 from
`GATA1 knockdown`** (HBG1 and HBG2, expected "down"), and those two genes are near-identical
paralogues that tend to move together: in practice the whole block decides **one single thing**.

Put another way: with 8 pairs, for CellGemma to separate from the constant it would have to score 7
or 8, and even then there is no significance (an 8 of 8 against a 6 of 8 is not a contrast with a p).
**This block cannot give a statistical result.** It can give a description, and it has to be
presented as one.

This is the fourth time a criterion turns out not to be able to answer, but the first time
it is seen **before** looking at the result. It is written down in
`preregistrations/globin-gold-standard.md`.

## What it does NOT say

- **It does not say CellGemma is worse than a constant in general.** It says that **this** gold
  standard, with 20 pairs and 65 % "up", does not tell a model from a constant. A constant answerer
  is useless the moment you ask it for the direction of a gene that goes down.
- **It accuses nobody of cheating.** The mean-change reference is the one the repository itself
  proposes, and the literature's imbalance (more inductions published than repressions) is not their
  doing.
- **It does not affect** our measurements of the model: none of them uses this gold standard.

## Reproduce

    .venv/Scripts/python.exe -I scripts/score_gold_standard.py --validate third_party_data/zhaojie-bench

and the constants, by counting the `expected` fields of `ground_truth.json`: 13 "up", 6 "down",
1 "none".
