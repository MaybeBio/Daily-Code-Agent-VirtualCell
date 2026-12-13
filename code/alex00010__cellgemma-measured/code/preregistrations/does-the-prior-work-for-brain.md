# Preregistration — does the token's prior predict how much a gene moves in a tissue the model never saw?

**Written 6 Dec 2026 at 04:19 (clock checked), before computing any of this.**

## Where it comes from

It is already measured that **each gene's embedding predicts how much that gene moves** in the
`tahoe` screen: ρ = 0.930 and R² = 0.804 out of sample, with the shuffled control at 0.005
([`findings/the-prior-is-in-the-token.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/the-prior-is-in-the-token.md)). That is, the
training set's prior is written inside the gene's token.

The question that can now be answered, and could not before: **does that prior work for a tissue the
model did not see?** We have a **brain** `mean_delta_global` built by us and validated (the same
pipeline reproduces the model's `norman` with ρ = +0.935,
[`findings/validate-pipeline-norman.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/validate-pipeline-norman.md)).

It matters because it is the practical question: if someone wants to use CellGemma on a new tissue,
the doubt is not only whether there is a decoder, but **whether what the model has learned about
each gene transfers**.

## What is measured

The same probe, untouched (`probe_embedding_readout.sonda`): ridge on each gene's 2,560-number
embedding, 80/20 split, reporting R² and Spearman **out of sample**. Targets, all as
`log |mean_delta_global|` and **over the same set of common genes**, so the figures are comparable:

1. `tahoe` — from training. **The high reference and the positive control.**
2. `k562` — from training, another tissue.
3. `norman` (the model's) — from training.
4. **`BRAIN`** — ours, human iPSC neurons, which the model never saw.

A null control for each: the same target, shuffled.

## The criterion

> **If brain's ρ lands less than 0.15 below `tahoe`'s, the token's prior transfers to a new
> tissue**: what the model knows about "how much this gene moves" is not specific to the dataset, it
> is general.
>
> **If it lands more than 0.35 below, it does not transfer**: the prior belongs to the training
> tissue, and in a new tissue the model does not even know which genes move.
>
> **Between 0.15 and 0.35: partial transfer**, and it is reported that way.

**Check that the criterion can answer at all** (the one I got wrong three times last night): the
three training targets have to give a high ρ, similar to each other. If `k562` or `norman` already
fall far below `tahoe`, then the probe measures "similarity to tahoe" and not "transferable prior",
and the brain result is not interpreted.

## The confounder, stated in advance

`|mean_delta|` correlates with the gene's expression (ρ = +0.53 to +0.71,
[`findings/brain-decoder.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/brain-decoder.md)), and a gene's expression is similar
across tissues. So a high transfer could be nothing but "the embedding knows whether the gene is
highly expressed". For that reason the probe is also run against **baseline expression**, which is
already measured (ρ = 0.647), and the two are compared. If brain comes out at the expression level
and not at `tahoe`'s, that is the reading, and it is stated.

Run once. Script: `does_the_prior_work_for_brain.py`.
