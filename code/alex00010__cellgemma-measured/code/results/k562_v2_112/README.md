# k562 v2 — both batches together (112 runs)

**6 Dec 2026.** The runs from the discordant-genes study (v2, k562, 8,192-token ceiling, 4-bit,
revision `6212145e`), split across **two GPU sessions**, because one session does not reach the end:

- **batch A** (`../k562_v2_partial/batch_a_46`): 46 runs, replicates 0–11. Prefix `a_`.
- **batch B** (`../k562_v2_partial/batch_b_66`): 66 runs, replicates 0–16. Prefix `b_`.
  Downloaded on 6 Dec, when the session ended.

**Both folders are kept on purpose, and yes, that stores the 112 runs twice.** `k562_v2_partial`
holds the two batches exactly as they came off the machine; this folder holds them merged and
prefixed, which is what the analyses read. Keeping only the merged set would make the merge itself
unauditable, which is the one step where a run could quietly be dropped or relabelled. The extra
copy costs about a megabyte and buys the ability to check it: `merge_batches.py` rebuilds this
folder from the other one.

**The prefix is necessary**: the names collide (`run_17-AAG_0.json` is in both batches) and
replicates 0–11 overlap. **They are not the same run**: 0 identical texts across batches
(`merge_batches.py`), so they are independent samples that happen to share a name.

## Why they can be pooled

`merge_batches.py`, with the criterion written before looking at anything from the test:

| measure | batch A | batch B | p (permutation, 10,000) |
|---|---|---|---|
| genes emitted (mean) | 973 | 692 | 0.317 |
| alternation | 0.255 | 0.232 | 0.749 |
| closed on its own | 34.8 % | 39.4 % | 0.693 |

None of them separates the batches. The medians are closer still (230 and 177 genes) and so is the
rate of hitting the ceiling (65 % and 61 %): the difference in means is produced by a few long
runs.

**Caveat, stated honestly:** 973 against 692 is a large nominal difference, and the fact that it is
not distinguishable from noise at these sample sizes is not the same as saying there is no batch
effect. If the test ever lands on a knife edge, the first thing to do is run it on the batches
separately and compare.

## How many are actually usable

Under the criterion in `control_discordant_v2.py` itself (degenerate = alternation ≥ 0.95) and
with truncation **reconstructed from the text**:

- **96 usable** of 112 (16 degenerate).
- **95 of those genuinely closed.** Only **17 of 112 touched the ceiling**, and 16 of those 17 are
  the degenerate ones: of the usable runs, **one** touches the ceiling.
- Token counts for the ones that closed: median 331, maximum 2,317 — far below 8,192.

For comparison: v1 had 30 usable and 14 clean. That is **3.2x and 6.8x**.

**CORRECTION (6 Dec).** The first version of this page said "41 closed on their own" and
that v2's premise was not met. **That was wrong**: it came from the `termino` field in the JSONs,
which is broken when generating in batches (short sequences are padded with `<pad>` and end up
marked as cut off). That had already been diagnosed on 5 Dec and is exactly what
`control_discordant_v2.py` corrects by re-tokenizing the text. The truth is the one above: the
ceiling censors almost nothing.

## What is left

Run `control_discordant_v2.py` over this folder. **Once only**: it is the preregistered question,
and the decision to stop at 112 was taken on 6 Dec, before seeing any result.
