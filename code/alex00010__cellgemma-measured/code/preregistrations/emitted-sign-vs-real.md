# Preregistration — does the sign the model emits agree with the real change measured in K562?

**Written 6 Dec 2026 at 04:22 (clock checked), before computing any of this.** The 112 runs have
existed since 5 Dec and have been used for other things, but **this quantity has never been looked
at**: the emitted sign has never been compared with real K562 data.

## The question

CellGemma's stage 1 emits `+GENE` and `−GENE`, and the sign is the only thing the gold standard
scores. Everything measured so far compares the model **with itself** (its prior, its decoder, its
window). Now we have **real K562 data**: `NormanWeissman2019` (111,445 K562 cells, 236
perturbations, downloaded and validated,
[`findings/validate-pipeline-norman.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/validate-pipeline-norman.md)).

So the question that matters can be asked: **when the model says a gene goes up, does it really go up
in K562?**

## What is measured

From the **112 k562 runs** (`results/k562_v2_112`, different compounds, baseline cell `cell:0`), for
each gene:

    emitted[g] = (runs saying +g  −  runs saying −g) / runs that name it

Keeping genes named in **≥ 10 runs**, so the mean sign is stable.

The sign of `emitted` is compared with the sign of three vectors, over common genes:

1. **Real K562**, our Norman vector: `mean_delta_global` reconstructed from the public data. **This
   is the target.**
2. **Its own prior**, the `k562` the model ships. This is the **positive control**: the model has to
   resemble its prior; if it does not even resemble that, the measure does not measure.
3. **The brain vector.** This is the **negative control**: it should not resemble it more than chance.

The null **is not 50 %**: it is computed from the proportions of positives on each side over the same
genes, as in [`findings/are-the-decoders-alike.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/are-the-decoders-alike.md).

## The criterion

> **If agreement with REAL K562 beats its null at p < 0.05, the sign the model emits carries true
> biology of that cell**, and not just the echo of its prior.
>
> **If it does not beat that, but does beat its own prior's, the emitted sign is its prior and
> nothing more.** That is the result I expect, and I write it down beforehand so it can be held
> against me.
>
> **If it beats neither, the measure does not measure** and nothing is interpreted.

And a comparison that does not decide but does order things: **how much it resembles its prior
against how much it resembles the real data**. If the prior wins by a lot, the model is repeating
what it learned.

## What this CANNOT decide, said in advance

- The 112 runs are **compounds**; Norman is **CRISPRa**. They are not the same perturbations, so this
  compares **means**, not perturbation by perturbation. A disagreement may be the difference in
  perturbation, not an error of the model's.
- And therefore agreement **does not** show it gets a specific perturbation right either: only that
  the mean direction it emits for K562 goes with what K562 does on average.
- The genes named in ≥ 10 runs are the ones it names most, i.e. the most expressed: the result holds
  for the head of the list, not the tail.

Run once. Script: `emitted_sign_vs_real.py`.
