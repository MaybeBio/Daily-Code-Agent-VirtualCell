# Preregistration — the globin batch against the gold standard

**Written 6 Dec 2026 at 04:45**, with generation already running on GPU (started 04:41, 64 runs to
do) and **with no finished run yet in existence**: the Drive folder holds only the log. Nothing here
will be touched after seeing a number.

## The rival, fixed before measuring

The repository's table compares CellGemma (5/8) with a "mean change" reference (2/8). That reference
**cannot win**: it is a negative constant and 6 of the 8 pairs expect "up"
([`findings/gold-standard-vs-a-constant.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/gold-standard-vs-a-constant.md), measured at
04:44). The honest rival is a different one:

> **The bar is 6 of 8, which is what answering always "up" scores with no model at all.**

## What will be reported

1. The score of our 64 runs over the 8 pairs, with `score_gold_standard.py` (already validated: it
   reproduces the repository's four published numbers).
2. **Always alongside**, in the same table and at the same size: the constant "up" at 6/8, their
   published batch at 5/8, and the mean-change reference at 2/8.
3. The per-question breakdown, including how many runs name each gene (the gold standard's rule only
   looks at the majority sign, and "it never names it" is a failure in the pairs with a direction).

## The resolution, said in advance

- 6 of the 8 pairs are got right by any "up" constant. **The only ones that discriminate are the 2
  of `GATA1 knockdown`**, and HBG1/HBG2 are paralogues that move together: in practice the block
  decides **one single thing**.
- With 8 pairs there is no contrast with a usable p: not even 8 of 8 against 6 of 8 reaches
  significance. **This block cannot give a statistical result and will not be asked for one.**

## The criterion, in consequence

> **There is no pass/fail criterion, because the measure has no resolution to sustain one.** What is
> published is the descriptive table above with the 6/8 bar in plain view, plus one sentence: if
> CellGemma scores 7 or 8 it is said to be "above the constant, with 8 pairs and no significance";
> if it scores 6 or fewer it is said "it does not separate from answering always up".

Declaring it this way, before seeing the number, is what prevents picking the most flattering rival
afterwards.

## The graph leak, which also goes in the report

2 of the 8 pairs (`BCL11A` and `KLF1`) carry the gene HBG1 written in the graph sentence that enters
the prompt ([`findings/graph-leak.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/graph-leak.md)). The graph gives away **the gene**,
never the **direction**, which is the only thing the gold standard scores; and HBG2 appears in none of
the four sentences. Even so, the report has to say which those two pairs are.

## Exclusions

- Runs that do not terminate (`termino=False`) are **not** excluded: the gold standard's rule speaks
  of "complete responses", and with batch size 1 the token count is exact, so the score will be given
  **with all of them** and, separately, **only with those that closed on their own**. If the two
  figures differ, both are given and neither is chosen.
- Degenerate runs (alternation ≥ 0.95) are excluded, by the same criterion as the rest of the
  repository.

## Appendix, 6 Dec at 04:46: this batch's `termino` flag is wrong and gets reconstructed

The first run came out with **571 tokens and a `TOPE` (ceiling) flag** with a ceiling of 8,192. The
cause is a change I made myself when fixing the notebook: setting
`eos_token_id=[tok.eos_token_id, EOT]` makes generation also stop at the normal eos, which is **not**
EOT, and the line `termino = (gen == EOT).any()` counts that as a cut.

**The running notebook is not touched** (interrupting it costs another load of the model). The flag is
reconstructed at scoring time, unambiguously: `generate` only stops at the ceiling or at a stop
token, so **`tokens_generados < 8192` means it closed on its own**. That is the rule the report will
use, written here before having any result.

The repo's notebook already looks at both stop tokens, for next time.

## Appendix, 6 Dec at 05:16: our runs do not look like theirs, and that has to be said

Measured at 05:12 (`shape_of_the_output.py`): **with the turn wrapper — which this notebook does use —
the model emits an ordered, interleaved `+gene -gene` list of ~512 tokens**, and with this batch's
ceiling of 8,192 the lists will run to thousands of genes. The first run already gave 571 tokens and
the second 8,192.

Consequences for scoring, **written before scoring anything**:

1. **HBG1 and HBG2 are going to come out almost always.** In the repository's published batch,
   `BCL11A knockdown` named neither of the two (0 up, 0 down) and that is why it failed two pairs.
   With lists of thousands of genes that will not happen to us, so **our score is not comparable to
   theirs pair by pair**, even though the rule is the same. It will be said in the report.
2. **The sign is decided by which half of the interleaving the gene falls in**, which is exactly what
   the gold standard wants to measure (whether the model puts it among those going up or those going
   down). That is legitimate; what cannot be done is counting "how many go up and how many down" in
   total, because that is 50 % by construction.
3. **The position** of HBG1 and HBG2 within the list will also be reported, because a list of 4,000
   genes names almost everything and what is informative is **where** it puts them, not that it names
   them. It is the same lesson as
   [`findings/only-the-head-is-your-cell.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/only-the-head-is-your-cell.md): from a
   response you use the head.

None of this changes the criterion (there is no pass/fail criterion) or the bar (6/8).

## Appendix, 6 Dec at 11:16: the ceiling drops from 8,192 to 3,072, with the measurement in hand

the session died at 06:46 with 12 of the 64 runs done (3 replicates of each question). Before launching the
remaining 52, where the scored gene falls was measured (`globin_position.py`, report in
[`findings/globin-12-of-64.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/globin-12-of-64.md)):

- **the latest token at which HBG1 or HBG2 appears, over 12 runs, is 1,185**;
- trimming the outputs and rescoring, **from 1,536 tokens on the score is identical to 8,192's**
  (with the control that trimming to 8,192 returns the untrimmed score);
- the 8,192 ceiling cost 21 min per run at ~6 tokens/s: the remaining 52 would be ~14 h of GPU on a
  platform that drops every 3 h.

**It is lowered to 3,072** (2.6 times the worst case measured), in the repo's notebook
`notebooks/cellgemma_globin_gold.ipynb`, not only in the notebook cell.

What this does **not** change: the bar (6/8), the absence of a pass/fail criterion, the scoring rule,
the reconstruction of `termino` (`tokens_generados < ceiling`) or the exclusions.

What it **does** change, in full: the second figure (only those that closed on their own) is computed
against a lower ceiling, so a run that would have closed on its own between 3,072 and 8,192 tokens
will count as cut. **Among the 12 measured there is no such run**: the 4 that closed on their own did
so at 571, 2,099, 2,167 and 2,641 tokens, and the 8 that were cut exhausted the whole 8,192, i.e.
they were nowhere near closing.

This appendix is written **with the 3/8 of the first 12 already in view**, and for that reason the
direction in which it could bias is stated: lowering the ceiling cannot raise the score (no run would
name the gene later for having less room), it only makes the runs cheaper. If anyone wants the 52 at
the original ceiling, the change is one line.

### Note, 6 Dec at 11:35: the final batch mixes two ceilings, and why it does not matter

The first 12 runs (replicates 0–2 of the four questions) were generated with a ceiling of 8,192 in one
one session; the remaining 52, with 3,072 in another session (the first ran out of GPU). The final
batch therefore **mixes two ceilings**, and each run stores its own in `max_new_tokens`, so the
analysis can separate them at any time.

Why it does not affect what is scored: the sign with which the model names HBG1/HBG2 does not depend
on the ceiling — a run that reaches the gene names it the same at 3,072 as at 8,192 — and the gene
appears at the latest at token 1,185. The only thing sensitive to the ceiling is the "closed on its
own" classification, and there the two groups are consistent: a run closing at 2,641 tokens counts as
closed on its own under both ceilings. Only runs closing between 3,072 and 8,192 would differ, and
among the 12 measured there is none (the 8 cut ones exhausted the whole 8,192).

In the notebook, the 12 already done are skipped with a frozen list (`YA_HECHAS`), not by Drive's
`os.path.exists`, which does not see them from the new session.

### Closing, 6 Dec 2026, 18:45

Batch complete: **64 runs**, `results/globin_gold_64/`. Final reading in
**[`findings/globin-gold-standard.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/globin-gold-standard.md)** (the partial
[`findings/globin-12-of-64.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/globin-12-of-64.md) is superseded and carries its
warning). Result: **7/8 counting everything**, **5/8 with only those that closed on their own** — the
two figures this preregistration required be given without choosing — against the constant's bar of
**6/8**, their published **5/8** and the mean change's **2/8**.

Two things this preregistration did not foresee, said here: (1) the exclusion written as "alternation
≥ 0.95" no longer coincides with "the same criterion as the rest of the repository", which on 6 Dec
became distinct genes ≥ 0.5; the second was applied, and with the literal one 18 runs would have been
left and **GATA1 with none**; (2) the bench's rule counts the gene if it appears with a sign **at any
point**, not at the first mention, and the two readings differ on ZBTB7A HBG2 (8–6 against 5–6). Both
are in the report.
