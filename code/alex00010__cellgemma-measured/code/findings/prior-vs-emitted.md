# Switching the model on adds no direction over the file that ships with it

**6 Dec 2026, corrected the same day and again on 7 Dec.** Scripts `prior_vs_real.py` and
`sign_by_batch.py`; raw output in `findings/prior-vs-emitted-output.txt`,
`findings/sign-with-the-wrapper.txt` and `findings/sign-no-alternation-filter.txt`. No GPU: it reads
runs already generated, the `mean_delta_global` of the `k562` decoder inside the model, and a real
K562 vector built from Norman 2019.

> **The retraction, in one line.** This finding first said that reading the file **beat** the model,
> 79.0 % against 70.6 %. The 112 runs it was measured on were generated **without the turn wrapper**
> the model card requires, and it used the wrong degeneracy filter besides. Properly invoked the two
> are level and the difference is not significant. What survives is the title — the model does not
> improve on its own file — and that is a weaker sentence than the one withdrawn. Retraction #14 in
> [`what-fell-apart.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/what-fell-apart.md).

## The question

For the direction of a single gene there is a rival that needs no GPU and no generation: the
`mean_delta_global.json` of the matching decoder, 19,881 numbers shipped beside the weights. The
question is which of the two agrees more often with reality: the sign the model writes in front of a
gene, or the sign of that file.

Reality here is a K562 mean-change vector built from Norman 2019
(`results/mean_delta_global_norman_ours.json`), which reproduces Google's own `norman` decoder at
rho = **+0.935** (`findings/validate-pipeline-norman.md`) and passes the target-gene control in the
activation direction: CRISPRa raises its own target in **355 of 361** cases, median percentile 0.999
against 0.544 for a random gene, p = 2.9e-93 (`findings/control-activation-target.md`).

## The result, with a properly formed prompt

The 40 bf16 k562 runs of the identity study, which carry the wrapper. A gene enters once it has been
named in at least N runs:

| named in >= N runs | genes | emitted vs real | its prior vs real | where they disagree |
|---|---|---|---|---|
| 5 | 990 | **87.8 %** (null 49.7) | 88.6 % (null 50.0) | prior 47, emitted 39 — **p = 0.45** |
| 10 | 551 | **86.4 %** (null 50.1) | 88.0 % (null 51.3) | prior 31, emitted 22 — **p = 0.27** |

**0.8 to 1.6 points apart, and in neither case significant.** The contrast that depends on no null is
the right-hand column — the genes where the emitted sign and the prior say different things, with
reality as the arbiter — and there the two are indistinguishable.

**Negative control, over the same genes:** the same test against the brain vector scores 54.9 % and
56.5 % instead of 86–88 % (p = 0.0014 and 0.0038, `findings/sign-with-the-wrapper.txt`). The
agreement is with K562, not with any tissue, so the 86 % is not "almost everything goes up".

## The badly invoked batch, kept because the question is a real one

The 112 4-bit runs in `results/k562_v2_112/` sent the prompt bare, with no `<bos>` and no turn
tokens (`findings/the-prompt-without-the-wrapper.md`). They are not deleted: they measure what the
model does when it is invoked badly.

| degeneracy filter | runs | genes | emitted | prior | where they disagree |
|---|---|---|---|---|---|
| alternation < 0.95 (**wrong**) | 96 | 466 | 71.0 % | 79.0 % | prior 81, emitted 44 — p = 0.0012 |
| >= 50 % distinct genes (**right**) | 112 | 1,680 | 69.2 % | 76.0 % | prior 323, emitted 208 — p = 6.8e-07 |

Badly invoked, then, the model does sit **7 points below** its own file. Two reasons not to report
that as a property of CellGemma: the format defect, and the fact that **the gap closes when more
runs per gene are demanded**, which is the sampling escape route this finding once declared closed:

| named in >= N runs | genes | emitted | prior | difference |
|---|---|---|---|---|
| 5 | 3,096 | 63.4 % | 74.9 % | −11.5 pt |
| 10 | 1,680 | 69.2 % | 76.0 % | −6.8 pt |
| 20 | 464 | 78.7 % | 79.3 % | −0.6 pt |
| 30 | 198 | 83.8 % | 80.3 % | **+3.5 pt** |
| 40 | 65 | 86.2 % | 86.2 % | 0.0 pt |

The earlier version of this table was built with the alternation filter, which left too few genes to
reach the high thresholds, and that is why it concluded the gap did not close. It does.

(The two batches also differ in quantisation, 4-bit against bf16, and in the compound. The causes
are not separated; what is certain is the format defect.)

## What can and cannot be said

**Can be said:** for "does this gene go up or down, on average, when K562 is perturbed?", switching
CellGemma on is **no better** than reading the `mean_delta_global` of the decoder that ships in the
same repository. Four other groups measure the same thing by other routes
(`findings/compared-with-the-others.md`), and ours is the narrowest of the four versions.

**Cannot be said** that the model is useless, nor that it is worse. This measures the **mean sign per
gene**, which is exactly the quantity a per-gene mean estimates well by construction. What the file
cannot do and the model can is **choose which genes to name for a specific compound**: there the
prior is one constant for every compound, and that is where the repository's positive result lives
(`findings/compound-identity.md`, Success 0.903).

**And it fits what was measured beside it:** in the same 4-bit batch, among the 98 genes where the
prior and reality disagree, the model goes with the prior in 55.1 % and with reality in 44.9 %
(expected 51.6 %, p = 0.111, `findings/emitted-sign-vs-real.md`) — no resolution to call it, but no
sign of the model departing from the file either. Its accuracy looks like its prior's accuracy.

## Reproduce

    .venv/Scripts/python.exe -I scripts/sign_by_batch.py      # both batches, thresholds 5 and 10, with the brain control
    .venv/Scripts/python.exe -I scripts/prior_vs_real.py      # the 112 badly invoked runs, threshold curve

Needs `results/identity/`, `results/k562_v2_112/`, `results/mean_delta_global_norman_ours.json`
(written by `validate_pipeline_norman.py`) and `model/decoders/k562/mean_delta_global.json`.
