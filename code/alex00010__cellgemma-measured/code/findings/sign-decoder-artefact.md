# The "decoder sign bug" reproduces, and the patch still does not apply

**Measured on 5 Dec 2026 and redone from scratch on 7 Dec to write this finding**, which was
missing: the result was in the scripts and the notes, but had no page of its own, and
`what-fell-apart.md` linked to a file that did not exist. Scripts `control_sign.py`,
`analysis_sign_decoder.py` and `analysis_sign_decoder_all.py`. **CPU only**: the decoders weigh
12 KB. Raw output in `sign-decoder-artefact-output.txt`.

## The outside claim

It is going round (`dsugurtuna/cellgemma-chemistry-bench`) that the decoder **inverts the sign** of
50.8 % of `+GENE` tokens and 31.9 % of `-GENE` ones, with a three-line "sign-clamp" as the fix.
`LiangClub/cellgemma-repro` points at the same thing from another angle: "the target gene does get
placed, but the sign is not trustworthy", and describes a **double `BatchNorm`** in the reference
decoder whose fix changes the output by 3.3e-07, i.e. nothing.

## It reproduces, and worse

126 usable runs, 30,310 tokens, `k562` decoder:

| token | n | comes out inverted | agrees |
|---|---|---|---|
| `+GENE` | 20,004 | **64.2 %** | 35.8 % |
| `-GENE` | 10,306 | **41.6 %** | 58.4 % |
| total | 30,310 | **56.5 %** | 43.5 % |

Worse than the 50.8 / 31.9 the outside repo claims. If the number were the whole story, the patch
would be justified.

## But the diagnosis is false: it is in the deltas that are zero

The disagreement is **not evenly spread**. Sorting the 31,881 tokens by the size of the delta that
comes out:

| \|delta\| | n | % of total | sign correct |
|---|---|---|---|
| < 0.00001 | 1,755 | 5.5 % | **5.2 %** |
| 0.00001–0.001 | 4,778 | 15.0 % | **2.2 %** |
| 0.001–0.01 | 4,459 | 14.0 % | 24.4 % |
| 0.01–0.1 | 12,971 | 40.7 % | 49.3 % |
| **> 0.1** | 7,918 | 24.8 % | **70.5 %** |

Where the number matters, the sign is right 70.5 % of the time. Where it "fails" is almost always
where the delta is a millionth: 20 % of the tokens with 2–5 % accuracy, which is what inflates the
total.

**The mechanism.** The model card's formula returns `ctrl*(exp(x/ctrl)-1)` for negative deltas. With
`ctrl ≈ 0` — a gene not expressed in the starting cell — that collapses to ±1e-6, because expression
cannot go below zero. The sign that comes out there is numerical noise, not a prediction. And the
decoder **does use** the token's sign: flipping it changes the delta's sign in 82–96 % of cases.

**Decision: we do not apply the sign clamp.** It would act on values that are a millionth, and the
decoder is not miswired. What does have to be declared, and is the useful half of all this: **in the
\|delta\| 0.01–0.1 band — 41 % of the tokens — the sign is a coin flip (49.3 %)**. That band is not
used for anything.

## And it is not the same across the thirteen decoders

| decoder | `len_up` it expected | `+GENE` ok | `-GENE` ok | |
|---|---|---|---|---|
| `l1000` | 1,175 | **88.0 %** | **94.9 %** | the good one |
| `rpe1` | 721 | 62.4 % | 75.1 % | |
| `tahoe` | 960 | 61.8 % | 73.0 % | |
| `dong` | 947 | 60.5 % | 69.6 % | |
| `k562` | 1,022 | 56.8 % | 64.1 % | |
| `vcc` | 2,713 | 55.1 % | 57.1 % | |
| `sciplex` | 1,135 | 44.2 % | 54.6 % | unbalanced |
| `emeraldbay` | 1,114 | **22.2 %** | 79.4 % | unbalanced |
| `tisch` | 2,068 | **19.6 %** | 84.9 % | unbalanced |

A side fact that turned out useful in other measurements: **each decoder's `BatchNorm` stores its
training statistics**, so you can read what list lengths it was trained with. `k562` expected lists
of 1,022 up and 625 down; ours measure 202 and 81. That connects with
`findings/decoder-inputs.md`: the length of the list is an input to the decoder, and we are a long
way from what it saw in training.

## What this finding CANNOT say

The 126 runs come from `results/k562_4bit` and `results/k562_v2_partial`, from the same 4-bit batch
as the 112 in `k562_v2_112`: **generated without the turn wrapper** the model card requires
(`findings/the-prompt-without-the-wrapper.md`). The decoder's arithmetic does not depend on the
wrapper — it receives tokens, not the prompt — but **the mix of genes does**, and with a better
prompt the model names more highly expressed genes, which is exactly where the sign is right. So the
56.5 % is probably **pessimistic**. The shape of the curve by delta size, which is this finding's
argument, does not change for that.

And it does not affect the ATXN2 screen, which scores with the **sign in the text** and never calls
`reconstruct()`.

## The lesson

Faced with someone else's striking number, reproduce it **before** adopting their fix. Here the
number was true and larger than claimed, and the fix still did not apply. They are two different
questions and are best kept apart.
