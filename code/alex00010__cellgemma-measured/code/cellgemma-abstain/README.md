# cellgemma-abstain

Tells you which of the genes you asked about CellGemma actually predicted, and which ones it
silently answered with a dataset-wide constant.

## The problem

CellGemma predicts in two stages. Stage 1 is a language model that emits a ranked list of
differentially expressed genes as `+GENE` / `-GENE` tokens. Stage 2 is a per-dataset MLP
(`ExpressionDecoder`) that turns that list into expression values.

Both stages work on a *residual*. The prompt already hands the model a mean-shift baseline,
`baseline = max(0, control + mean_delta_global)`, and asks only for the residual from it.
Reconstruction then does, in the reference implementation:

```python
residual_vec = np.zeros_like(baseline)
...                                     # decoder is called only for genes Stage 1 named
residual_vec[idxs] = deltas
predicted_expr = baseline + residual_vec
return predicted_expr, predicted_expr - ctrl_expr
```

So for a gene Stage 1 never names, **the decoder is not called at all**: its residual stays
exactly `0`, and the prediction collapses to the baseline it was given. The returned log-fold
change is then that gene's `mean_delta_global` — a fixed per-decoder constant, identical for
every condition in the dataset — except where `control + mean_delta_global < 0`, in which case
the `max(0, ...)` clamp makes it `-control` instead. Nothing in the output says any of this
happened. You get a number back either way:

| what happened | what you see |
|---|---|
| the model predicted a change for your gene | a number |
| the model never mentioned your gene | the same kind of number |

This tool separates them. Note where the fallback lives: it is in the reconstruction step, not a
bug inside `ExpressionDecoder`.

How often it happens was measured and reported by
[`nminusonee/cellgemma-diagnostics`](https://github.com/nminusonee/cellgemma-diagnostics), over
5,430 `tahoe` generations — `CD274` lands on its exact prior in 94.71% of runs, `GPNMB` in
98.45%. That measurement is theirs. This repository is only the inference-time check: given
generations you have already saved, which of *your* genes fell through to the prior.

## Install

No dependencies beyond the standard library. Python 3.9+.

```
git clone <this repo>
cd cellgemma-abstain
python -m unittest -v
```

## Use

```
python cellgemma_abstain.py RUNS.json \
    --decoder-dir /path/to/decoders/<decoder_name> \
    --genes ATXN2,ATXN1,SOD1,TARDBP,HTT,SNCA,APP,GRN
```

`RUNS.json` is whatever you saved from your own generation loop. Accepted shapes: a list of
objects, a single object, or an object with a `runs` / `generations` / `corridas` list; the text of
each generation is read from `salida`, `output`, `text` or `generation`, and a bare string works
too. The `--decoder-dir` is the directory holding that decoder's `mean_delta_global.json`.

Runs caught in the alternating loop of limit 4 are dropped before anything is computed; pass
`--include-degenerate` to keep them.

Instead of `--genes` you can pass `--top-prior N` to query the N genes with the largest
`|mean_delta_global|` — useful as a positive control, since those are the genes most likely to be
named. Add `--stats` for stage-1 list lengths.

## Worked example

Five generations for the vehicle (DMSO) condition in the `tahoe` decoder, eight
neurodegeneration genes:

```
runs: 5   genes queried: 8   prior entries: 19720
Stage-1 list lengths: min 316  median 454  max 545
(abstention rates are only comparable at matched list length)

gene            A (prior)      named  position    signs  verdict
------------------------------------------------------------------------------
ATXN2           -0.012368      0/5           -        -  PRIOR ONLY
ATXN1           -0.009530      0/5           -        -  PRIOR ONLY
SOD1            +0.015834      0/5           -        -  PRIOR ONLY
TARDBP          +0.020371      0/5           -        -  PRIOR ONLY
HTT             +0.007577      0/5           -        -  PRIOR ONLY
SNCA            +0.000616      0/5           -        -  PRIOR ONLY
APP             +0.045484      5/5         350    +++++  specific
GRN             -0.008724      0/5           -        -  PRIOR ONLY

ABSTAIN on 7 of 8 genes: ATXN2, ATXN1, SOD1, TARDBP, HTT, SNCA, GRN
For those, CellGemma's output is exactly mean_delta_global:
it carries no information about the perturbation you asked about.
```

Seven of the eight genes were never named in any of the five generations. Whatever number the
decoder returns for them is the same number it would return for any other condition in that
dataset. Only APP was predicted, and it was predicted in every run at a consistent position.

Run the same query with `--top-prior 8` as a positive control. In the same five generations, the
eight genes with the largest `|mean_delta_global|` come back 5/5 named and zero abstentions, at
positions 3 to 21 — so the abstentions above are about those particular genes, not about the tool
failing to parse anything.

## Reading the verdicts

- **`specific`** — named in every run. The decoder had a stage-1 token to work from.
- **`PRIOR ONLY`** — named in no run. The value is the dataset-wide prior. Abstain.
- **`UNSTABLE`** — named in some runs and not others. The value depends on which sample you
  happened to keep. Treat as no answer, or sample more.

## Limits

These are real and you should read them before quoting any number from this tool.

1. **It reports whether the fallback happened, not what the specific value was.** It reads saved
   generations, so for a named gene it tells you the gene was named and where in the list — not
   the decoder's output for it. If you want the prior and the specific prediction side by side you
   need to instrument the decoder itself.

2. **Abstention rate depends on stage-1 list length, and list length varies a lot.** A longer
   list names more genes, so it abstains less, for reasons that have nothing to do with the
   biology. In the example above the lists were 316-545 genes long (median 454). The same
   eight-gene query against generations whose lists ran 1462-1803 genes long abstained on 3 genes
   instead of 7, and four of the others came back `UNSTABLE` rather than `specific`. **Comparisons
   between conditions are only meaningful at matched list length** - `--stats` prints the lengths
   so you can check. A test in the suite asserts this behaviour rather than hiding it.

   The practical consequence is worse than "noise", because list length is not independent of the
   condition: a perturbation the model thinks does a lot gets a long list, so **a token cap that
   truncates some runs censors precisely the conditions with the largest predicted response.**
   The loss is systematic and per-condition, not random across the sample. In a screen scored by
   "was my gene named", a strong compound whose list ran into the cap and a weak compound whose
   list ended early both come back abstained, for opposite reasons. Before comparing two groups,
   check the truncation rate **within each group**: if they differ, the comparison is confounded
   by the cap and the gap between the groups is not an effect you can attribute to the biology.
   `--stats` prints the length distribution; whether each run hit your cap is something only your
   generation loop knows, so record it there.

3. **`specific` means "named", not "correct".** A gene can be named with the wrong sign or the
   wrong magnitude. This tool tells you the model committed to an answer for that gene; it says
   nothing about whether the answer is right. Validating the values themselves is a separate job
   and needs ground-truth expression data.

4. **Runs stuck in the alternating loop are dropped, and that is not optional.** Some
   generations degenerate into an exact `+GENE -GENE +GENE ...` ping-pong and run to the token
   cap. In that mode the list is enormous and almost every gene gets "named", so a verdict
   computed from such a run reads `specific` for genes the model never committed to. **This was
   a real bug in this tool** until the guard was added. The loop trap and its cause
   was identified by the diagnostics repository above, section 3.1, which found `272/360` runs
   ending in exact `1024/1024` alternating loops; the credit is theirs. Raising
   `repetition_penalty` above 1.0 makes it worse, but does not cause it: their own table reports
   `50/80` (62.5%) loops at `rp = 1.00`, and the 12 loops measured here came from runs with no
   repetition penalty at all. **There is no sampling setting that turns this off** — the run has
   to be discarded. The tool now measures each run's sign alternation over the **raw** token stream - it
   has to be the raw stream, because the loop repeats genes and after de-duplication a perfectly
   alternating run measures only 76-89% - and drops any run at or above 95%. On 30 saved
   generations the statistic was bimodal: 18 runs between 49.2% and 86.9%, 12 between 99.9% and
   100%, nothing in between, so the exact cut-off inside that gap does not matter.

5. **The position shown is the first occurrence, and the two official implementations disagree
   about that.** The model card's reference `reconstruct()` keeps duplicate gene mentions, uses
   each one's index within the up/down list as the `rank` feature, and writes results with
   `residual_vec[idxs] = deltas` — so a repeated gene's **last** occurrence wins. Google's own
   [hosted demo](https://huggingface.co/spaces/google/cellgemma/blob/main/engine.py) instead
   keeps the **first** valid occurrence of each symbol (`if sym in g2i and sym not in seen`).
   This tool follows the hosted demo. The demo also applies a mitigation that appears in no
   documentation: when the generation was truncated it floors the effective list lengths at 550
   (`eff_up = max(len(up), 550) if is_truncated`), changing the `rank`/`len` features the decoder
   is given. For a truncated run, then, "named" does not by itself tell you what the decoder saw.

6. **Your token cap is part of the result.** The model card recommends `max_new_tokens=8192`.
   Generations cut at a lower cap are not just shorter: the diagnostics repository shows
   cap-dependent drift, with previously high-scoring arms collapsing on identical inputs once the
   cap was raised. The runs behind the example above were capped well below 8192, so the list
   lengths here are not what you would get at the recommended setting.

## When it refuses

If every run in the file is in the alternating loop, there is nothing to measure and the tool
says so instead of printing a table:

```
DROPPED 6 of 6 runs stuck in the alternating +GENE -GENE loop (limit 4):
  sign alternation 99.9-100.0% of adjacent tokens, 12-29% of tokens repeat a gene.
Those runs name almost every gene, so verdicts from them would read 'specific'
for genes the model never committed to. Use --include-degenerate to keep them.

NO USABLE RUNS: all 6 runs are in the alternating loop.
No verdict can be given from this file. Note that the loop is NOT cured by setting
repetition_penalty = 1.0: the diagnostics report sees it in 50/80 runs at rp = 1.00.
Re-run with --include-degenerate only if you know what you are looking at.
```

Exit status is `2` in that case, so it fails loudly in a pipeline. When only some runs are
degenerate they are dropped and the count is printed above the table, so the denominator you see
(`named 1/4`, not `1/8`) is the number of runs that were actually usable.

## Checking the prior file is the one you think it is

`mean_delta_global.json` is per decoder and the values are not interchangeable. One spot check: in
the `tahoe` decoder, `CD274` has a prior of `+0.001189`, matching the `+0.00119` published by the
diagnostics repository above. The same gene in the `k562` decoder is `+0.000030`. If your numbers
disagree with the decoder you think you loaded, you are reading a different one.

## License

MIT. See `LICENSE`.
