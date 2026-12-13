# The sign CellGemma emits for K562 is right 70.6 % of the time against real data — and it is its prior

> **⚠ NOTICE, 6 DEC:** the 112 runs this rests on were generated **without the turn
> wrapper** the model card requires. With well-formed runs (the 40 well-formed k562 ones) the
> emitted sign is right **86.4 %** of the time instead of 70.6 %. See
> `findings/the-prompt-without-the-wrapper.md`.

> **The two halves of the result, in the order they came out.**
> **(1)** Against real K562 data (Norman 2019, 111,445 cells), the sign the model emits agrees for
> **70.6 %** of 472 genes, against the 55.5 % expected by chance: **p = 1.5e-11**. By the
> preregistered criterion that is a **positive**, and I had written beforehand that I expected the
> opposite.
> **(2)** But in the **98 genes where its own prior and reality disagree**, the model follows **its
> prior** (55.1 %) and not reality (44.9 %, expected 51.6 %, p = 0.111). **The 70.6 % is explained by
> its prior already being right in K562**, not by it reading anything else.

**6 Dec 2026.** Preregistration in `preregistrations/emitted-sign-vs-real.md`, written
before computing. Script `emitted_sign_vs_real.py`; outputs in
`findings/emitted-sign-vs-real-output.txt` and `findings/sign-disagreements.txt`. No GPU.

## Why this could be done today and not before

Everything measured in this repo compares the model **with itself**: with its prior, its decoder, its
window. To compare it with reality, a `mean_delta_global` for K562 built from public data was needed,
and that is what `NormanWeissman2019` gives once the pipeline is validated (ρ = +0.935 with the
`norman` decoder shipped with the model, `findings/validate-pipeline-norman.md`).

## The design

From the repo's **112 k562 runs** (different compounds, baseline `cell:0`; 96 usable after removing
degenerate loops), for each gene:

    emitted[g] = (runs saying +g − runs saying −g) / runs that name it

With the **508 genes named in 10 or more runs**. The model raises them, on average, 39.8 % of the
time. The sign is compared against three vectors, with the null computed **from each side's
proportion of positives**, not against 50 %.

## First half: the positive

| against | genes | agrees | expected | p |
|---|---|---|---|---|
| **real K562** (Norman, ours) | 472 | **70.6 %** | 55.5 % | **1.5e-11** |
| its own `k562` prior (positive control) | 495 | 73.7 % | 53.3 % | 6.4e-21 |
| **brain** (negative control) | 476 | 52.5 % | 51.5 % | **0.35** |

The negative control behaves: against a tissue that is not its own, the emitted sign is a coin flip.
The positive control behaves too: it resembles its prior more than anything else.

**By the letter of the preregistration this is a positive**, and it is worth saying that **I had
written in the preregistration that I expected the opposite** ("it is the result I expect, and I
write it beforehand so it can be held against me"). It is the second time this week I predict zero
and signal comes out.

## Second half: the test that explains it (done afterwards, and labelled as such)

The model's prior for K562 and real K562 **are not independent**: a prior learned from K562 is
already fairly accurate. The way to separate them is to look **only at the genes where they
disagree**.

Of the 466 genes with all three, its prior and reality **agree on 368 and disagree on 98**.

| | the model is right |
|---|---|
| where prior and reality **agree** (control, does not separate) | 287/368 = **78.0 %** |
| where they **disagree**: follows REALITY | 44/98 = **44.9 %** (expected 51.6 %) |
| where they **disagree**: follows its PRIOR | 54/98 = **55.1 %** |

**p = 0.111**, so the correct statement is not "it follows its prior significantly" but: **there is
no evidence that, when its prior and the real cell contradict each other, the model listens to the
cell.** What is visible points to the prior.

**And it has to be said what this test can and cannot answer**, which is where I failed three times
the night before: with **98 genes**, it would detect the model following reality 65 % of the time,
but it would **not** detect a modest dependence (55–60 %). That is: it rules out the real cell being
in charge, it does not rule out a small contribution.

## What is left, then

- **The emitted sign for K562 really is accurate**, and that is not trivial: a model emitting random
  signs would give 55 %, and it gives 70.6 %.
- **But that accuracy is its prior's.** It is exactly what the rest of the measurements predict: the
  number comes from the rank in the list (`findings/how-much-is-your-cell.md`), the decoder cannot
  see the gene (`findings/decoder-blind-to-the-gene.md`), and the cell enters only when **choosing
  which genes to name** (`findings/discordant-genes-result.md`), not when deciding which way they go.
- **And it fits the cross-tissue sign result**: the mean direction is nearly identical within one
  cell line (97.8 % between two K562 screens) and a coin flip between different tissues
  (`findings/are-the-decoders-alike.md`). A K562 prior is right in K562 because K562's mean direction
  is stable, not because the model looks at your experiment.

## What it does not say

- The 112 runs are **compounds** and Norman is **CRISPRa**: this compares **means**, not perturbation
  by perturbation. Agreement does not prove it is right about a specific perturbation.
- The genes named in ≥ 10 runs are the ones it names most, i.e. the most expressed: this holds for
  **the head of the list**, which is exactly where we already knew to look
  (`findings/only-the-head-is-your-cell.md`).
- It says nothing about other tissues. For brain, the same calculation gives 52.5 % with p = 0.35.

## Reproduce

    python -I scripts/validate_pipeline_norman.py      # writes results/mean_delta_global_norman_ours.json
    python -I scripts/emitted_sign_vs_real.py

## Continuation, 6 Dec: the prior is MORE accurate than the emitted sign

The 70.6 % above only makes sense next to its natural comparison: reading the k562 decoder's
`mean_delta_global`, without switching the model on, is right **79.0 %** of the time over the same
genes. And in the 125 genes where emitted and prior disagree, the prior wins 81 to 44 (p = 0.0012).
Detail in `findings/prior-vs-emitted.md`.
