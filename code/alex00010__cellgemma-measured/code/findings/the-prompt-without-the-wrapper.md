# The 112 4-bit runs were generated with a badly formed prompt

**6 Dec 2026.** Found while looking line by line at why the discordant-gene test flips sign
between batches. It changes nothing about the model; it changes **how much several numbers in this
repository can be trusted**.

## The defect

The model card (`model/README.md`, line 325) says it literally:

> "Wrap the prompt in the Gemma 4 turn format: `<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n`.
> Tokenize with `add_special_tokens=False` so `<bos>` isn't added twice."

- `notebooks/cellgemma_k562_v2.ipynb` (the **112 runs** of `results/k562_v2_112`) sends
  `f"{PREAMBLE}\n\n{pert}\n\nSource: …\nTarget: "` **bare**, with `add_special_tokens=False`: no
  `<bos>`, no turn tokens.
- `notebooks/identity_gpu.py` (the **100 runs** of `results/identity`), the screening notebook and
  the globin one **do** wrap it.

## What it does to the numbers

The sign test against real K562 data, identical in both batches (`sign_by_batch.py`, output in
`findings/sign-with-the-wrapper.txt`):

| runs | genes | emitted vs real | prior vs real | where they disagree |
|---|---|---|---|---|
| 4-bit, **without** wrapper | 466 | 71.0 % (null 55.9) | **79.0 %** | prior wins 81–44, **p=0.0012** |
| bf16, **with** wrapper | 551 | **86.4 %** (null 50.1) | 88.0 % | 31–22, p=0.27 |

**Properly invoked, the model gets a gene's direction right 15 points more often** (86.4 % against
71.0 %) and **matches its prior** instead of sitting 8 points below.

(The two batches also differ in quantisation — 4-bit against bf16 — and in the compound, so the
causes are not separated. What is certain is the format defect.)

## What is affected

Everything measured **only** on `results/k562_v2_112`: `findings/prior-vs-emitted.md` (corrected,
headline falls), `findings/emitted-sign-vs-real.md` (the 70.6 % is badly invoked runs; with the
wrapper, 86.4 %), `findings/discordant-genes-result.md` (already quarantined; this is the main
candidate to explain it), plus `length_and_discordant`, `discordant_window`,
`decoder_inputs`, `run_reproducibility` (the 4 % Jaccard), `analysis_ceiling`,
`control_sign` and `analysis_sign_decoder`.

**Not affected**: anything measured on `results/identity` (bf16), on the model's own files
(decoder blind to the gene, pathway map, prior inside the token, embeddings) or on public data
(Norman, Tian, gold standard).

What to do: mark every claim coming from the 112 with this warning; when there is a GPU, regenerate
a k562 batch **with the wrapper and at 4-bit**, which separates format from quantisation at last;
and do not delete the 112 — they stand as "what the model does when invoked badly", which is a
legitimate question with a measured answer.

Checked with:

    grep -n "turn" model/README.md
    .venv/Scripts/python.exe -I scripts/sign_by_batch.py

---

## What the wrapper really changes: **the whole shape of the answer**

`findings/format-and-shape-of-the-output.txt`. These are two different operating modes.

| batch | n | tokens (median) | **% of + signs** | repeated genes | alternation |
|---|---|---|---|---|---|
| 4-bit k562, **without** wrapper | 112 | 192 | **100.0 %** | 1.3 % | **0.000** |
| bf16 k562, **with** wrapper | 40 | 512 | **50.0 %** | 1.8 % | **1.000** |
| bf16 tahoe, **with** wrapper | 60 | 512 | **50.0 %** | 1.4 % | **1.000** |

**With the wrapper**, the output is `+GENE -GENE +GENE -GENE …`: an **ordered, interleaved** list of
rises and falls, exactly 50 % of each sign and **with no repeated genes** (1.4–1.8 %, same as the
other batch). Real example:

    +BHLHE40 -APOE +BTG2 -CCT7 +ATF7IP2 -HSPA4 +SMYD3 -STIP1 …

**Without it**, each run picks a sign and emits a **monotone** list: 61 of 96 runs are 100 % "+",
and the minimum is 0.0 % (some are 100 % "−"). Real example:

    H1-4 +TXNIP +GYPB +VMP1 +FAM89A +RALGAPA1 +BTG1 …

### Three consequences

**1. The "alternation" filter is still in the scripts, and we already knew it is wrong.** Degenerate
means **repeating genes** (fewer than 50 % distinct), corrected on 5 Dec. But
`control_discordant_v2.py`, `emitted_sign_vs_real.py` and `prior_vs_real.py` **still filter by
`alternation < 0.95`**, and on well-formed runs that filter throws away exactly the good ones:
the bf16 ones have alternation 1.000 with 1.4–1.8 % repeated genes. It has to go.

**2. The 4-bit batch's "emitted sign" is barely a sign.** Of 508 genes named in 10 or more runs, 95
carry "+" in all of them. The 70.6 % accuracy of `findings/emitted-sign-vs-real.md` was measured on a
model that, run by run, says one single thing.

**3. ~~It explains the discordant-gene sign flip~~ — PROPOSED AND REFUTED.** The
idea was that one batch names only rises and the other both. Checked directly by keeping only the
"+" genes of the bf16 runs, which is all the 4-bit batch had
(`findings/discordant-only-upregulated.txt`):

| k562 runs | all genes | only "+" | only "−" |
|---|---|---|---|
| bf16, with wrapper | −1.72 pt (13/40) | **−4.35 pt (0/40**, p=1.8e-12) | +2.62 pt (38/40, p=1.5e-09) |
| 4-bit, without wrapper | +3.56 pt (72/96, p=9.7e-07) | *(the same: it only has "+")* | — |

**Restricted to rises, the well-formed batch gives −4.35 and the badly formed one +3.56: the
contradiction not only survives, it grows.**

*(A floor effect worth knowing: among genes marked as falls, A always beats B — barely expressed
genes cannot fall much — and among rises, B wins. The discordant test is sensitive to the emitted
sign even though it does not look at it.)*

**Left unexplained:** the sign flip survives truncating by length, changing the degeneracy filter
and restricting to the same sign. Quantisation, compound, concentration and the wrapper **as a
whole** remain, and those can only be separated by generating.

It also answers one of the project's open problems: the "endless monotone lists" are this, the
prompt without the wrapper. And the "alternating-sign loops" have to be looked at again, because
alternation by itself is not a loop.

## Added 6 Dec: the missing negative control

If the 86.4 % were a generic effect ("almost everything goes up"), the same test against the
**brain** vector would score similarly. It does not (now in `sign_by_batch.py`):

| runs | vs real K562 | vs **brain** (negative control) |
|---|---|---|
| bf16, **with** wrapper, threshold 5 | **87.8 %** (null 49.7) | 54.9 % (null 50.0), p=0.0014 |
| bf16, **with** wrapper, threshold 10 | **86.4 %** (null 50.1) | 56.5 % (null 50.5), p=0.0038 |
| 4-bit, **without** wrapper, threshold 10 | 69.2 % (null 51.3) | 52.4 % (null 50.4), p=0.045 |

**Thirty points of specificity.** The agreement is with K562, not with any tissue; the residual 5–6
points for brain is the expected overlap between two tissues' mean changes
(`results/are_the_decoders_alike.json`).

With this, the sign agreement with a properly formed prompt becomes **the best-controlled positive
result in the repository about stage 1**: 86.4 % against a marginal null of 50.1 and a foreign-tissue
control of 56.5. What does **not** change is that its own prior scores the same (88.0 %).

## Added 6 Dec: reproducibility was the prompt too

Third negative headline to fall from the same cause: two runs of the same compound share **47 %** of
the upregulated genes with a properly formed prompt (Jaccard 0.467), not 3.5 %.
`findings/reproducibility-with-the-wrapper.md`.
