# Discordant genes: when choosing genes, the model follows the control's expression — RETRACTED

> ## ⚠ Two notices, read before anything else
>
> **1. It does not reproduce (6 Dec).** The 40 `cell_swapped` runs of the bf16 batch identity
> study are **k562** runs with **the same A and B lists** (179 and 176 genes) and the same rule.
> There the effect is **−1.72 pt, 13 of 40, p = 0.039**: it flips sign, with p < 0.05 on both
> sides. The 60 `normal` runs (tahoe) are negative too (−2.17 pt, p = 3.2e-06). What is measured
> below is correct **for those 112 runs**, but it **does not transfer**, so it is not cited as a
> property of the model. See `findings/cell-swapped.md`.
>
> **2. And what was left was the prompt's window (6 Dec).** With the degeneracy filter fixed
> (all 112 runs instead of 96), **outside the prompt's window the effect disappears**: +0.56 pt,
> 60/105, p = 0.172. Inside, +5.15 pt (p = 7.4e-06). The positive **was** the window.
>
> Also: these 112 runs were generated **without the turn wrapper**
> (`findings/the-prompt-without-the-wrapper.md`); with well-formed runs the emitted sign is right
> 86.4 % of the time instead of 70.6 %. Cause of the non-reproduction not separated:
> wrapper, quantisation (4-bit vs bf16), compound and concentration.

**6 Dec 2026.** Preregistered analysis `control_discordant_v2.py` over the **112 runs** of
`results/k562_v2_112/`. Output in `findings/discordant-genes-output.txt`. The decision to stop at
112 was taken, before seeing any result. The test was run once.

## The design

Two gene sets built to pull in opposite directions:

- **A (179 genes)**: highly expressed in the control cell (percentile ≥ 75) but with a small decoder
  mean change (percentile ≤ 25). If the model looks at **your cell**, it will name these.
- **B (177 genes)**: barely expressed in the control cell (percentile ≤ 25) but with a large mean
  change (percentile ≥ 75). If the model repeats **its prior**, it will name these.

Within each run, the fraction of A named minus the fraction of B. **The unit is the run**, not the
gene — treating genes as independent was v1's error.

## The result

| | n | A>B | sign | Wilcoxon | mean | 95 % CI |
|---|---|---|---|---|---|---|
| all usable | 96 | **62/92** | p=0.0011 | 3.6e-07 | **+2.72 pt** | +1.86 to +3.64 |
| those that really finished | 95 | 61/91 | p=0.0015 | 6.0e-07 | +2.64 pt | +1.79 to +3.51 |

Per 4-bit batch, separately (written down before running anything): batch A 24/36, +2.49 pt,
Wilcoxon p=0.0033, median +1.10; batch B 38/56, +2.87 pt, p=2.8e-05, median +1.12. Same sign, same
size, same medians: no single batch moves it.

**The degeneracy filter is not the cause of anything here** (checked 6 Dec): the analysis
above discarded runs with `alternation >= 0.95` (16 of 112), a wrong criterion — degenerate means
**repeating** genes. With the right one all 112 enter and the result does not change: **+3.10 pt,
77 of 108, sign p=1.1e-05, Wilcoxon p=1.0e-09**.

**I predicted the opposite** half an hour earlier ("most likely a well-measured zero"), because the
rest of that day pointed at a model that barely looks at the cell. It also does not contradict v1 (17 of 30, p = 0.58, **in the same direction**: 57 % of runs in
favour against 67 % now): that was lack of power, not a zero. v1's earlier p = 0.0021 was the
invalid one, computed with the gene as the unit.

## The deflationary explanation, which turned out to be the whole thing

A are the most expressed genes of the cell, and **the prompt carries precisely the 1,000 most
expressed**. Preregistered check (in the docstring of `discordant_window.py`): repeat the
test splitting A by whether it is inside or outside the window. *Criterion: if outside the window
A−B is still positive with sign p < 0.05, the effect is not only the window.*

Of the 179 A genes, 99 are in the window and 80 are not. Of the 177 B genes, **none** is (B is the
bottom quartile of expression and the window is the top 1,000), so the "inside" comparison is
A-outside against the whole of B. Note too that A is the top quartile of ~14,800 expressed genes,
about 3,700 of them, and only 1,000 fit in the window.

| | n | A>B | sign | mean | median |
|---|---|---|---|---|---|
| whole A (the test above) | 96 | 62/92 | p=0.0011 (W 3.6e-07) | **+2.72 pt** | +1.11 |
| A outside the window | 96 | 56/89 | p=0.019 (W 0.011) | +0.94 pt, CI +0.35 to +1.58 | +0.12 |
| **A outside, with the filter fixed** | **112** | 60/105 | **p=0.172** (W 0.252) | **+0.56 pt**, CI −0.21 to +1.33 | +0.12 |
| A inside the window | 96 | 59/88 | p=0.0018 (W 1.4e-08) | **+4.15 pt** | +1.40 |

(The window is the union of the prompt's two lists, `Source` and `Mean Global prediction`: 1,039
genes; with `Source` alone it comes out identical. These are differences of fractions, so their
SIZE carries the length dependence of the next section; comparisons between rows are valid because
they are the same runs.)

With the right filter, **outside the window nothing measurable is left**. Being in the window adds
+3.21 points by itself.

**Honest conclusion: the positive was the model naming what it has written in front of it.** And
even the remainder would not have proved it reads *your* cell: a gene highly expressed in K562 is
usually highly expressed everywhere. Only swapping the baseline cell separates those, and that is
`findings/cell-swapped.md` — which came out negative.

## And the length of the runs: the effect size is not a transferable figure

**6 Dec**, `length_and_discordant.py`, output in
`findings/length-and-discordant-output.txt`. The A−B difference of a run correlates with how many
genes it named: **ρ = +0.62** (p = 5e-05, null ±0.20). The check was made after measuring that the
answer's length explains 8.9 % of the decoder's number (`findings/decoder-inputs.md`). By thirds of length:

| third | genes named (median) | A>B | sign | mean | median |
|---|---|---|---|---|---|
| short | 24–98 (52) | 13/28 | p=0.85 | +0.15 pt | +0.00 |
| medium | 107–232 (164) | 19/32 | p=0.38 | +1.30 pt | +0.55 |
| long | 233–2,591 (362) | 30/32 | p=2.5e-07 | **+6.71 pt** | +6.12 |

The preregistered criterion ("if the short third is still positive with p < 0.05, it is not the
length") **is not met**. But the criterion was badly chosen, for the same reason as other controls
that week: in the short third a run names 1.19 A genes and 0.91 B genes on average, so the
difference can only be 0 or jump 0.56 pt at once. That third does not say "no effect": it says
**"not measurable here"**.

Without length (exploratory): of the discordant genes a run names, what proportion are from A (A and
B are nearly the same size, so the null is 0.5): median **0.667**, 62/83, **p = 7.5e-06**; by thirds
0.500 (13/24, p=0.84), 0.667 (19/27, p=0.052) and 0.762 (30/32, p=2.5e-07).

So the **+2.72 pt is not transferable** — it holds for this mixture of lengths. And one thing is
left unexplained rather than hidden: the proportion **rises** with length, when A (the most
expressed) should be named first and a longer list should add relatively more B. No mechanism for
that.

## Reproduce

    .venv/Scripts/python.exe -I scripts/control_discordant_v2.py results/k562_v2_112

No GPU. The 112 runs come from two 4-bit batches; why they can be pooled is in `merge_batches.py` and
in that folder's README.
