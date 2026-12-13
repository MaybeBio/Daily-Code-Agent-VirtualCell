# How much of the final number is your cell: 1.5 %

**6 Dec 2026.** Step 2 of `RESEARCH-LINE.md`. Measured with `variance_split.py`, no GPU, over 42
real runs (22 tahoe and 20 k562) and with each cell's real baselines. Full output in
`findings/how-much-is-your-cell-output.txt`, numbers in `results/variance_split.json`.

## The question

What we already knew: CellGemma's stage 2, the `ExpressionDecoder`, has **2,699 parameters and 12
inputs**, and from your experiment only **one number per gene** goes in, its expression in the
control cell (`findings/decoder-blind-to-the-gene.md`). The other inputs are the gene's rank in the
list, whether it goes up or down, the two list lengths and the task. We also knew the baseline's
effect is **sublinear**: multiplying it by 5.6 multiplies the response by 0.12.

What was missing is the split: **of the variation of the final number across the genes of one run,
how much is set by your cell and how much by the rank in the list.**

## How

Within a run the task and the two lengths are constant, so a gene's delta is a function of two
things: its position R = (up/down, rank) and its baseline B. A **Hoeffding decomposition**
(two-factor ANOVA) is done over the complete R × B grid, with the two marginals **independent**: the
positions the run actually emitted, and a sample of 256 real baselines from those same genes.

    V_total = V_rank + V_baseline + V_interaction      (an exact identity on a complete grid)

Crossing the marginals instead of using the observed pairs is deliberate. In a run, rank and
baseline go together (the model names the most expressed genes first), and with the observed pairs
there would be no separating what each one does. The grid asks what matters: **if that gene had been
given a different baseline, how much would the number change.**

**Positive control** (rule 2 of the line): the same estimator over four functions with a known
answer. It recovers all four: additive `3r+b` → 90.6 / 9.4 / 0.0 (exact is 90 / 10 / 0); product
`r·b` → 0.5 / 1.2 / 98.3; rank only → 100 / 0 / 0; baseline only → 0 / 100 / 0.

## The number

| decoder | subset | rank | baseline | interaction |
|---|---|---|---|---|
| **tahoe** | all | **91.3 %** | **1.5 %** | 7.2 % |
| tahoe | upregulated only | 97.7 % | 0.1 % | 2.2 % |
| tahoe | downregulated only | 67.7 % | 11.7 % | 20.6 % |
| **k562** | all | **85.1 %** | **0.8 %** | 14.1 % |
| k562 | upregulated only | 90.4 % | 1.2 % | 8.4 % |
| k562 | downregulated only | 81.8 % | 4.5 % | 13.7 % |

**Step 2's criterion (residual < 10 %) is met in tahoe (7.2 %) and NOT in k562 (14.1 %).** In k562
the split cannot be reported as two clean percentages; even so, the sum of everything the cell can
touch — baseline plus interaction — is 15 % in tahoe and 19 % in k562.

In delta units, which is easier to see than a percentage:

| | tahoe | k562 |
|---|---|---|
| moving from the first rank to the last moves | **0.402** | **0.797** |
| moving from the p10 baseline to the p90 moves | **0.023** | **0.036** |
| median \|delta\| | 0.030 | 0.037 |

That is: **the rank in the list moves the number 17–23 times more than the cell** — 17.6x in tahoe
and 22.7x in k562 on the stored run (`recorrido_puesto` / `recorrido_basal_p10_p90` in
`results/variance_split.json`: 0.4034 against 0.0229, and 0.7915 against 0.0349) — and the whole
range of the baseline is the size of an ordinary delta.

The only part where the cell shows is in tahoe's **downregulated genes** (11.7 %), and it is clear
why: the decoder's output cannot go below −baseline (a gene cannot be expressed negatively), so in
the downregulated ones the baseline is the number's cap. That is arithmetic of the constraint, not
biological information.

## What I tried in order to break it

**1. What if the baseline matters little only because the genes the model names all have similar
baselines?** That was the serious objection: the model names the most expressed genes, and their
baselines could all be bunched together. I repeated the measurement with the marginal of **the whole
cell** (14,271 and 14,855 genes, not the 500–1,300 named). The baseline rises from 1.5 % to 2.7 % in
tahoe and **falls** from 0.8 % to 1.4 % in k562. It is not an artefact of the narrow marginal.

**2. What if it is the task?** The one-hot has 8 positions and the README uses the last. I measured
all 8. And here there was a trap I would have fallen into:

| task (tahoe) | rank | baseline | inter. | sd | what it does |
|---|---|---|---|---|---|
| 0, 1, 2 | 91–92 % | 1.4–1.9 % | 6–8 % | 0.07–0.08 | normal response |
| **3** | 0 % | **100 %** | 0 % | 0.23 | **saturated at the floor** |
| **4** | 17 % | **72.6 %** | 10.5 % | 0.086 | real response, but only downward |
| 5, 6 | ~100 % | ~0 % | 0 % | 0.17–0.34 | absurd constant (delta ≈ 68 and ≈ 41) |
| **7** | 90.5 % | 1.8 % | 7.7 % | 0.079 | **the README's** |

In k562, tasks 3, 5 and 6 are saturated and task 4 has sd 0.008: it is a constant, and its "baseline
24.8 %" splits a variance that is practically zero.

If I had stopped at the percentages, the headline would have been *"there are tasks where the cell
explains 100 %"*, and it is false. Those heads are **saturated at the floor**: the MLP emits a very
negative number, the delta sticks to the cap and equals exactly −baseline. `delta/baseline = −1.00`
for baselines from 0.05 to 4. The prediction is always "this gene switches off" and the baseline
enters by arithmetic. That is why the script now carries the `what it does` column and the grid's
standard deviation: **a percentage of variance misleads when the variance is nearly zero or the
function is stuck against a cap.**

**The real exception is tahoe's task 4**: baseline 72.6 %, sd 0.086, not saturated. There is a head
in the decoder where the number really is set by your cell. But it is no use: of 10 positions tried
it gives a **negative delta in all 10**, and more negative for the genes stage 1 marked as UP
(−0.198) than for the down ones (−0.081). It contradicts the very text it has to translate. It is a
head trained for a different objective.

## What it means

In the task the README prescribes, **the number CellGemma gives you for a gene is, 85–91 %, a
function of where in the list that gene came out**. Your cell contributes between 1 and 3 %.

It fits the other findings and closes them: stage 2 **cannot see which gene it is**
(`findings/decoder-blind-to-the-gene.md`), and now we know it **barely looks at your cell either**.
The only thing carrying information is stage 1's ordered list: which genes it names and in what
order. The decoder is a conversion table from rank to magnitude, with a small correction for the
baseline and a floor at −baseline so no expression comes out negative.

Practical consequence, together with step 1's cut: **from the model you have to read the list, not
the numbers.** The first 167 of each list in tahoe (65 %) and 62 in k562 (24 %) have a reliable
sign; the magnitude attached to each gene adds little beyond its rank, which you already had.

## It is a counterfactual grid, and the confounding is measured — section added 7 Dec, cold review

The split above lives on a **counterfactual grid**: every position in the list × every baseline,
with the two marginals independent. That answers the useful question — *if I moved the rank keeping
the cell still, how much would the number change* — but it is not the distribution a real run lives
in: the model names the more expressed genes first, so rank and baseline go arm in arm. The obvious
attack is that, over the **observed** pairs, the split could be different.

Measured (`control_rank_baseline_confound.py`, 100 runs, 50,138 genes):

| | rho(rank, baseline) | rho(delta, rank \| baseline) | rho(delta, baseline \| rank) |
|---|---|---|---|
| tahoe, up | −0.345 | **−0.955** | −0.191 |
| tahoe, down | −0.441 | **+0.908** | −0.388 |
| k562, up | −0.351 | **−0.664** | −0.036 |
| k562, down | −0.439 | **+0.886** | +0.131 |

**The confounding exists** (rho −0.35 to −0.44: the model names the most expressed first) **and it
does not change the conclusion**: on the observed pairs too, with the baseline partialled out, rank
dominates by a factor of 2.3 to 18 in partial Spearman, in all four blocks and both decoders. The
attack stays a label, not a refutation: it has to be said that the 85–91 % is a **counterfactual**
split, and front pages should lead with the comparison that depends on no split — **rank moves the
delta 17–23 times more than the cell, in delta units**.

And step 2's preregistered criterion has to be cited with its failed half: **met in tahoe
(interaction 7.2 %) and NOT in k562**, where it comes out 14.1 % in the finding's run and 14.4 % on
reproducing it on 7 Dec (the split depends on which runs are in the folder). In k562, then, **they
are not two clean percentages** and only the statement in delta units holds.

## What this finding does NOT say

- It does not say the decoder is broken. It does what it looks like it was asked to do: turn an
  ordering into plausible magnitudes without any expression coming out negative.
- It does not say CellGemma ignores your cell. The cell enters **in stage 1**, through the prompt's
  1,000 most expressed genes, and there it does decide which genes get named
  (`findings/neurology-table.md`). What is measured here is stage 2.
- It is not a measure of accuracy. That the number comes from the rank says nothing about whether it
  is right; that is measured against the literature (`score_gold_standard.py`), and is another
  question.

## Reproduce

    .venv/Scripts/python.exe -I scripts/variance_split.py [runs_folder]

Default `results/identity`. Takes ~2 min and needs no GPU or LLM weights, only the 13 decoders and
`controls_sample.json`. Seed 20261206.
