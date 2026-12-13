# A gene's number depends on how long the answer happened to be

**6 Dec 2026.** `decoder_inputs.py`, full output in
`findings/decoder-inputs-output.txt`, data in `results/decoder_inputs.json`. No GPU:
2,699 parameters per decoder, all 13, two minutes of CPU.

It closes what was missing about the decoder. We already knew it **cannot see the gene**
(`findings/decoder-blind-to-the-gene.md`) and that the final number is **85–91 % the rank in the
list and 1 % your cell** (`findings/how-much-is-your-cell.md`; a split over a **counterfactual
grid**, whose preregistered criterion is met in tahoe, interaction 7.2 %, and **not in k562**, ~14 %,
where only the delta-units statement holds — rank moves the number 17–23 times more than the cell,
7 Dec). What had not been looked at is that among its inputs are `n_up` and `n_down`: **how many
genes the model named in total**. And that is sampling, not biology — the same compound gives lists
of 317 and 553 genes depending on the run — so how much of it enters the number had to be measured.

## The inputs, by how much they move

Range of the delta when moving one input with the others at the reference point
(`up=1, rank=50, 500 up, 500 down, baseline 1.0`), median over the 13 decoders:

| input | median range | from | to |
|---|---|---|---|
| **task one-hot** (8 tasks) | **68.89** | 1.09 | 469.58 |
| rank in the list | 0.715 | 0.330 | 3.659 |
| the sign stage 1 said | 0.701 | 0.288 | 2.991 |
| **number of upregulated genes** (the length) | **0.578** | 0.075 | 2.662 |
| number of downregulated genes | 0.123 | 0.010 | 0.689 |
| **gene's baseline (your cell)** | **0.098** | 0.022 | 0.812 |

Three things can be read here:

1. **The task you declare dominates everything else by two orders of magnitude.** In the model
   card's protocol it is constant (`[0]*7+[1]`, residual over the *mean global*), so it does not
   affect normal use, but it is a trap for anyone reusing the decoder on their own: with the wrong
   one-hot the number means nothing, and nothing warns you.
2. **The length of the answer weighs almost as much as the rank and the sign.** 0.58 against 0.71
   and 0.70.
3. **Your cell is last, 7 times below the rank.** It matches the 1 % measured by another route, and
   reinforces it: it is not an artefact of that grid.

## The headline: the same gene, at the same rank, flips sign

Same gene, **same rank (50)**, same baseline (1.0). The only thing that changes is how many genes
the model named in total:

| decoder | 100 | 200 | 500 | 1,000 | 2,000 | |
|---|---|---|---|---|---|---|
| dong | −0.449 | +0.142 | +0.385 | +0.527 | +0.645 | **flips sign** |
| emeraldbay | −0.151 | −0.015 | +0.057 | +0.070 | +0.120 | **flips sign** |
| hepg2 | −0.237 | −0.006 | +0.153 | +0.298 | +0.483 | **flips sign** |
| jurkat | +0.029 | +0.050 | +0.195 | +0.310 | +0.388 | ×13.6 |
| k562 | −0.106 | −0.014 | +0.062 | +0.305 | +0.457 | **flips sign** |
| l1000 | +0.731 | +0.947 | +1.694 | +2.415 | +3.322 | ×4.6 |
| norman | −0.089 | +0.004 | +0.204 | +0.366 | +0.509 | **flips sign** |
| parse | −0.281 | +0.182 | +0.788 | +1.209 | +1.572 | **flips sign** |
| rpe1 | −0.012 | +0.012 | +0.109 | +0.312 | +0.557 | **flips sign** |
| sciplex | −0.019 | +0.030 | +0.133 | +0.137 | +0.168 | **flips sign** |
| tahoe | +0.005 | +0.036 | +0.127 | +0.168 | +0.220 | ×40.6 |
| tisch | +0.243 | +0.259 | +0.305 | +0.420 | +0.668 | ×2.8 |
| vcc | −0.054 | −0.004 | +0.130 | +0.328 | +0.477 | **flips sign** |

**In 9 of the 13 decoders the delta flips sign, and in the other 4 it is multiplied by between 2.8
and 40.6.** Two runs of the same experiment that came out with 100 and with 2,000 genes give
different numbers — and sometimes opposite directions — for the same gene at the same rank.

**What is happening is that the decoder does not measure "gene number 50": it measures "the gene
that is 2.5 % of the way down the list".** And the 50th of a list of 100 is halfway.

## The constructive half: reading fractions fixes almost all of it

Same exercise, but fixing the **relative position** (10 % of the list) instead of the rank:

| | 100 | 200 | 500 | 1,000 | 2,000 | factor |
|---|---|---|---|---|---|---|
| tahoe | +0.125 | +0.127 | +0.127 | +0.106 | +0.097 | ×1.31 |
| parse | +0.750 | +0.829 | +0.788 | +0.799 | +0.706 | ×1.17 |
| l1000 | +1.855 | +1.856 | +1.694 | +1.503 | +1.510 | ×1.24 |
| median of the 13 | | | | | | **×1.59** |

From sign flips to a factor of 1.6, and in several decoders under 1.3. Two exceptions (vcc ×10.9
and k562, which still flips sign between 100 and 200), so it is not exact, but the practical rule is
clear:

> **Never compare absolute ranks between answers of different lengths. Compare fractions of the
> list.** And since we already knew only the head is reliable, the combination is: the opening
> fraction.

## In the same currency as the cell's 1 %

Hoeffding decomposition over the **relative position × length** grid, which is independent by
construction:

| | median of the 13 | worst case |
|---|---|---|
| relative position | 75.9 % | 53.8 % (tisch) |
| **length of the answer** | **8.9 %** | **33.3 %** (tisch) |
| interaction | 12.9 % | 22.0 % (vcc) |

**The length of the answer explains 8.9 % of the number, about nine times more than your cell
(0.8–1.5 %).** In `tisch` it is a third. Put another way: in the number CellGemma returns, the
accident of the answer coming out long weighs far more than the specific cell you gave it.

This explains, from the stage-2 side, something we had already seen from the stage-1 side in the
ATXN2 work: **the detection of a gene followed the length of the list, not the biology.** There it
was that a deep gene only appears if the list is long; here it is that, on top of that, the number
it receives depends on that length.

## And with the lengths that actually occur

All of the above is a synthetic grid. With the real lengths of our runs, the problem appears or not
depending on the dataset, and that is the practical part:

| | runs | genes named: p10 / median / p90 | gene at rank 50 |
|---|---|---|---|
| **k562** (4-bit, ceiling 8,192) | 102 | 70 / 228 / **2,287** | −0.100 → +0.043 → +0.460: **flips sign** |
| **tahoe** (bf16, ceiling 1,024) | 38 | 495 / 504 / 507 | +0.131 → +0.132 → +0.132: **×1.01** |

**What decides is not the model, it is how wide the distribution of lengths comes out.** In the k562
runs, where an answer goes from 42 to 3,385 genes, the number for the same gene at the same rank
flips sign between a short run and a long one **of the same experiment**. In the tahoe ones, where
the 1,024-token ceiling makes them all come out between 398 and 511 genes, nothing varies: ×1.01.

> **Practical rule: before comparing numbers across runs, look at the spread of their lengths.** If
> it is narrow, they can be compared. If it goes from 42 to 3,385, they cannot.

This corroborates by another route something `reliable_cut.py` was already doing right without
knowing this number: it computes the cut with **each run's** length and gives it in absolute rank
**and** as a fraction of the list, with the reason written in its header. It was the right decision.

A point of method that cost me a pass: to count the good runs here, degenerate ones have to be
filtered by **repeated genes**, not by sign alternation. In tahoe's protocol the model interleaves
up and down by rank, so alternation 1.00 is normal; with the alternation filter I was throwing away
21 of tahoe's 34 good runs. It is the amendment from the identity preregistration, applied here.

## The controls

Two properties the decoder **has** to satisfy, so we know the probe is wired up correctly:

1. **The floor**: expression does not go below zero, so `delta ≥ −baseline`. **0 violations in 390
   points.**
2. **Magnitude decays with rank** in the reliable stretch, measured by another route in section 2 of
   `findings/decoder-blind-to-the-gene.md`. **13 of 13.**

### And a control I invented badly, worth writing down

I asked that `+GENE` with (n_up, n_dn) be the mirror of `−GENE` with (n_dn, n_up). **It fails**:
away from the floor the median mismatch is 0.22 and the p90 is 0.84 over 233 cases.

But **the symmetry did not have to hold, and the control was wrong, not the measurement.**
Expression does not go below zero and rises without a cap, so in the training data up and down are
not mirrors and the decoder learned that asymmetry. Measured: the ratio |delta of going up| /
|delta of going down| at the same rank has median **0.85** and runs from 0.32 to 4.20 depending on
the decoder.

I also tried to free the floor by raising the baseline, and that is another mistake worth not
repeating: **real expression runs from 0.1 to 6.7** (p99.9 between 1.5 and 4.8), so with baseline 10
or 1,000 the decoder is outside its range and answers anything — at baseline 1,000 it returns the
**same sign** for `+GENE` and for `−GENE`. No conclusion can be drawn from there.

## Reproduce

    .venv/Scripts/python.exe -I scripts/decoder_inputs.py

No GPU. The inputs are built as in the model card's `reconstruct` function, where it can also be
seen that **the rank is counted within each list** (the up and down ones both start at 0) and that
the "baseline" input is the *mean global baseline*, not the control's raw expression.
