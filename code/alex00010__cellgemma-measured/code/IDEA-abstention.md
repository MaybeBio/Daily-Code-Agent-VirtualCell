# A wrapper that knows when to keep quiet

**Written 5 Dec 2026.** **This is not a finding: it is software.** And that distinction is what
saves it, because every "finding" of that first round was already published by somebody else.

## The problem it solves

CellGemma returns **one number per gene**, and that number is the sum of two very different things:

- **A = the dataset's fixed prior** (`mean_delta_global`), which **does not depend on your
  experiment**: it is a constant of the training.
- **B = the specific delta** of the drug or perturbation you asked about.

When the gene **does not appear** in stage 1's `+GENE`/`-GENE` list, the reconstruction **silently
leaves** that gene at its `mean_delta_global`. So: **B = 0 and the output is pure A, with no
warning.** `nminusonee/cellgemma-diagnostics` measured it over 5,430 runs: `CD274` falls back to the
fixed prior **94.71 %** of the time, `GPNMB` **98.45 %**.

**Nothing tells you when this is happening to you.** That is the gap.

## What the tool does

Given a CellGemma generation and its decoder, for each gene you care about:

| field | what it is | cost |
|---|---|---|
| `named` | whether the gene came out in stage 1's list, and at what rank | free, it is reading the list |
| `A` | its `mean_delta_global` | free, it is in the decoder's JSON |
| `B` | decoder output − A, i.e. the specific part | free, it is a subtraction |
| `baseline_rank` | the gene's rank in that cell's baseline expression | free, it is in the control matrix |
| `verdict` | **"drug-specific"** or **"prior only: abstain"** | free |

**Deterministic, nothing to train, no GPU, and it runs on data we already have.** About 150 lines of
Python. Correct by construction: if the gene is not in the list, B = 0 **because of how the
reconstruction works**, not by estimation.

**What is out of reach, said plainly.** A real interval on B would need many repeated generations
per (cell, drug), because at `temperature = 0.7` sampling is a large part of B. At 2.6 tok/s each
run is ~5 min: 100 runs are 8 hours. **A calibrated interval is out of reach on this hardware.** What
is within reach is the binary, deterministic part: **"this is pure prior" against "this carries a
specific signal"**. The cheap part turns out to be the valuable one. Same for an abstention curve by
abundance: the calibrated version needs many genes and many conditions; the useful version today is
the binary list-membership rule.

---

# Done: `abstention.py`, written and tested 5 Dec 2026

**It works over the generations already saved, with no GPU and without loading the model.** Tested
in three scenarios that come out as they should.

## 1. The 8 neurodegeneration genes, 5 runs of 17-AAG in A549

```
gene         A (prior)  named  rank  signs  verdict
ATXN2        -0.012368    0/5     -      -  PRIOR ONLY: ABSTAIN
ATXN1        -0.009530    0/5     -      -  PRIOR ONLY: ABSTAIN
SOD1         +0.015834    0/5     -      -  PRIOR ONLY: ABSTAIN
TARDBP       +0.020371    0/5     -      -  PRIOR ONLY: ABSTAIN
HTT          +0.007577    0/5     -      -  PRIOR ONLY: ABSTAIN
SNCA         +0.000616    0/5     -      -  PRIOR ONLY: ABSTAIN
APP          +0.045484    5/5   350   +++++  specific signal
GRN          -0.008724    0/5     -      -  PRIOR ONLY: ABSTAIN
```

**7 of 8 → abstain.** For ATXN2, SOD1, TARDBP, HTT, SNCA and GRN — the big genes of ALS,
Huntington's and Parkinson's — **CellGemma returns a training constant**, and without the tool there
is no way to tell from looking at the output.

## 2. The 8 genes with the highest |prior|: 8 of 8 named

`MT-CO3`, `MT-ND1`, `PPP1R15A`, `MYH9`, `HSP90AB1`, `NCL`, `NPM1` come out 5/5, at ranks between 26
and 216. **Zero abstentions.** The other face of the prior's AUC 0.969: the prior predicts what gets
named, so high-prior genes almost never abstain and low-prior genes almost always do. This is the
positive control — it shows the 7 abstentions above belong to those genes and are not a parsing
failure.

## 3. The permuted file: it abstains from 3, not 7

With the labels shuffled, the lists reach ~2,048 genes and far more get named, so abstention drops
from 7/8 to 3/8. **The list-length confounder shows up in the abstention rate too**, which is
consistent with everything else here and has to be said, not hidden. There is a test that asserts
it. Measured: lists of 316–545 (median 454) → **7 of 8 abstentions**; lists of 1,462–1,803 → **3**,
with 4 of the others turning `UNSTABLE`.

## An independent check that came for free

`CD274`'s prior in our `model/decoders/tahoe/mean_delta_global.json` is **+0.0011887**, which
rounds to the **"+0.00119"** that `nminusonee/cellgemma-diagnostics` publishes as the exact modal
value over 5,430 runs. **Two different sources, the same number**: the fallback mechanism is exactly
the one they describe. In the `k562` decoder the same gene is **+0.000030**: the priors are **not**
interchangeable.

## Declared limit, written in the docstring

The **value** of B only comes out by running the decoder, which needs the cell's baseline expression
(not on disk here). When the gene is **not** named, B = 0 exactly and the answer is complete — which
is the case that matters. When it is named, the tool says B ≠ 0 and gives its rank, but not its
magnitude.

## Two figures of mine withdrawn

1. The README example carried lists of 396–504 and APP at rank 279. **They were from another file.**
   The real values for the example file are 316–545 (median 454) and APP at **350**. Corrected, and
   `example_output.txt` is the literal output of that run.
2. I had written that `MT-ATP6`, with prior −0.1499, was emitted as `+` in every run ("direction is
   not inherited from the prior"). **It does not reproduce**: in `tahoe` it comes out `-----` and in
   `k562` `----`, consistent with its prior in both. **Withdrawn from the README**, not softened.

## Reading the official code fixed three things

`model/README.md` carries Google's reference implementation. Until then I had the fallback mechanism
from the diagnostics repo and from somebody else's reimplementation. **My description was inaccurate
in three places:**

```python
residual_vec = np.zeros_like(baseline)       # baseline = max(0, ctrl + mean_delta_global)
... # the decoder is called ONLY for the genes stage 1 named
residual_vec[idxs] = deltas
predicted_expr = baseline + residual_vec
return predicted_expr, predicted_expr - ctrl_expr
```

- **The decoder does not "substitute" anything: it is not called** for an unnamed gene. The residual
  stays 0 and the prediction is the baseline. The fallback lives in `reconstruct`, not inside
  `ExpressionDecoder`.
- The predicted **expression** is not a dataset constant: it is `max(0, ctrl + mdg)`, which depends
  on the cell. What `mean_delta_global` equals is the **LFC**, and only when `ctrl + mdg >= 0`;
  otherwise the clamp leaves it at `-ctrl_expr`.
- `parse_genes` **does not deduplicate**, `rank` counts duplicates, and `residual_vec[idxs] = deltas`
  with repeated indices **keeps the LAST appearance**. The tool deduplicates by the first: now
  documented as a limit, not hidden.

**And one piece of advice of mine was false, so it was removed.** The tool used to say "regenerate
with `repetition_penalty = 1.0`" to escape the alternating loop. A published table gives 50/80 =
62.5 % exact loops already at `rp = 1.00`, and my 12 loops out of 30 runs came out with no penalty at
all. No sampling setting removes it: the run is discarded, full stop.

**And the tool had a real bug, now fixed.** In an alternating loop of 2,048 genes almost everything
comes out "named", so it gave `specific` to genes the model never predicted. It now measures
**sign alternation over the raw stream** (it has to be raw: after deduplication a perfect loop drops
to 76–89 % and escapes), discards runs at ≥ 95 %, and if they all are it **refuses to give a verdict
and exits with code 2**. 25 tests. Measured over 30 generations: 18 runs between 49.2 % and 86.9 %,
12 between 99.9 % and 100 %, nothing in between.

## The five public reimplementations are faithful

Audited against the reference (`ayushgml/cellscreen`, `moritztng/tt-bio`,
`LEEGIYEONG/anndata-cellgemma`, `fariazz/cellgemma-hello-world`, `bradleylab/ml-containers`): all
five pass `baseline[idx]` to the decoder (not `ctrl_expr`, which was the subtle fault I was looking
for), all five compute the LFC as `predicted − control`, and the task one-hot and the clamp at 88 are
right. `anndata-cellgemma` deduplicates and `cellscreen` has it as a named mode
(`legacy_dedup_v1`): a conscious decision, not a bug. **Nothing to fix.**

## What the documentation does not say, and the hosted demo does

Google's hosted demo (`huggingface.co/spaces/google/cellgemma/raw/main/engine.py`, saved in
`third_party_data/hf-space/`) does **two things that appear in no documentation**:

```python
seen: set[str] = set()
...
if sym in g2i and sym not in seen:          # deduplicates by FIRST appearance
...
eff_up = float(max(len(up), 550) if is_truncated else len(up))   # FLOOR of 550 if truncated
```

The model card and `inference.md` **do not mention** `is_truncated`, deduplication, or the 550
(checked by grep in the three official sources and in the diagnostics report: zero hits). The only
public code that implements it is `LEEGIYEONG/anndata-cellgemma` (`truncation_floor: int = 550`),
copied from the demo — what I took for a deviation of theirs was fidelity to the demo.

**Documented and deployed do not agree**, and that answers the open question of what a notebook
should do when it hits the token ceiling without an EOS: what Google's own demo already does. For the
tool it means the dedup limit goes from "I deviate from the reference" to "the two official
implementations disagree and this one follows the hosted demo", plus a warning that in a truncated
run "named" does not tell you what the decoder saw, because of the 550 floor.
