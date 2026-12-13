# Fetal-globin gold standard: CellGemma does **not** beat the bar of always answering "up"

Measured on 6 Dec 2026 over the **64 runs** (4 questions × 16 replicates), gathered in
`results/globin_gold_64/`. Preregistration `preregistrations/globin-gold-standard.md`, written
before there were results. Gold standard: `ZhaojieC/cellgemma-bench` (Chai & Karniadakis, Apache
2.0), scored with our own implementation of their rule (`score_gold_standard.py`), **without running
their code**.

## The result, with the three bars beside it

| | hits |
|---|---|
| answering **"up" always** (constant, no model) | **6 of 8** |
| CellGemma, **with all runs** | **7 of 8** |
| CellGemma, **only those that finished on their own** (the gold standard's rule) | **5 of 8** |
| their published figure | 5 of 8 |
| **mean change** reference | 2 of 8 |

The preregistration says: *"if the two figures differ, give both and do not choose"*. They differ,
so both are given.

**Honest reading:** the only figure above the bar clears it **by one pair**, and it is the one that
**breaks the gold standard's own rule**, which scores complete answers. Applying the rule as
written, it is **5 of 8, below the constant**. Of the 8 pairs, **6 expect "up"**. With n = 8, a pair
either way distinguishes nothing.

## Where the difference comes from: GATA1 never finishes

| question | runs | finished on their own | vote with all | vote with finished only |
|---|---|---|---|---|
| BCL11A knockdown | 16 | 9 | up ✔ | up ✔ |
| KLF1 knockdown | 16 | 2 | up ✔ | up ✔ |
| ZBTB7A knockdown | 16 | 4 | HBG1 down ✘ / HBG2 up ✔ | same |
| **GATA1 knockdown** | 16 | **0** | **down ✔ (0 up / 16 down)** | **"none" ✘** |

With all runs, GATA1 is unanimous: **16 of 16 put it down**, which is what is expected. Under the
gold standard's rule GATA1 has **not one complete answer** and both pairs count as misses. The
7/8-vs-5/8 difference **is GATA1 entirely**, not a general improvement.

## Two things the preregistration required saying

**1. The prompt's graph gives away the gene in 2 of the 8 pairs.** `BCL11A` and `KLF1` carry HBG1
written into the graph sentence (`findings/graph-leak.md`). The graph gives **the gene**, never the
**direction**, which is the only thing scored; and HBG2 appears in none of the four sentences. Even
so: those two pairs are **2 of the 5–7 hits**.

**2. The run mixes two token ceilings** (12 runs at 8,192, 52 at 3,072, in two sessions because the
first ran out of GPU). Each run stores its own. The preregistration already wrote down why it does
not matter: the sign a gene is named with does not depend on the ceiling, and the first mention
falls at **character 90 on median (1 % of the text)**.

## Method correction: it was not a degenerate loop

During the run I read the `alternation` field (46 of 64 runs at ≥ 0.95) and took it for the already
catalogued degenerate loop. **That was wrong.** The repository had corrected it that same day in
`control_discordant_v2.distintos()`: **alternating signs is the model's normal output**; what is
degenerate is **repeating genes**. By the repo's current criterion — distinct genes / genes named
≥ 0.5 — **all 64 pass**, most at 0.9. The old alternation filter would have thrown away **46
well-formed runs**.

The preregistration wrote the exclusion as "alternation ≥ 0.95 … with the same criterion as the rest
of the repository". Those two halves no longer agree, so the second applies, which is what it defers
to. **Said so nobody has to take it on trust: with the literal alternation filter, 18 runs of 64
would be left — BCL11A 11, ZBTB7A 4, KLF1 3 and GATA1 ZERO — so that version of the preregistration
could not score two of the eight pairs.**

Real consequence: "CEILING" here **is not a loop**, it is that **the list is long and does not
fit**. And that is exactly what strangles the good figure: the gold standard's rule discards the
incomplete and leaves **15 runs of 64**.

## `termino` flag reconstructed, as the preregistration required

The JSON flag is broken in the 12 runs with ceiling 8,192 (a normal `eos` is not EOT and counted as
a cut): **4 finished on their own and say `False`**. The preregistration required reconstructing it
from the tokens (`tokens_generados < max_new_tokens`), a rule written before seeing anything; with
it there are **15** instead of 11. In the 52 runs at ceiling 3,072 both flags **agree in all 52**.

## What can and cannot be said

- **Yes:** with all 64 runs, CellGemma gets 7 of 8 fetal-globin pairs right, above the published 5/8
  and the mean change's 2/8.
- **No:** that it beats having no model. The bar for always answering "up" is **6 of 8**, and the
  figure that respects the benchmark's rule is **5 of 8**. With n = 8 there is no power to separate
  anything.
- **The most informative thing about the run is not the score:** it is that the model **finishes its
  answer 15 times out of 64**, and in GATA1 **never**.

Reproduce:

```
.venv/Scripts/python.exe -I scripts/export_gold_standard.py results/globin_gold_64 \
    results/analysis/globin_all.csv --gold third_party_data/zhaojie-bench --all
.venv/Scripts/python.exe -I scripts/score_gold_standard.py third_party_data/zhaojie-bench \
    results/analysis/globin_all.csv
```
(without `--all` you get the "finished on their own" figure).

## Did we answer the question? Yes — and the answer is that this benchmark cannot answer it

**1. Their published figure reproduces exactly.** Applying their own rule gives **5 of 8**, which is
what they publish. Their number is correct and reproducible without running their code.

**2. It does not beat having no model**: with their rule, 5/8 against a constant's 6/8.

**3. And something worth more comes out: the globin subset cannot tell a model from a constant, by
construction.** Its 4 perturbations are:

| perturbation | expected | why |
|---|---|---|
| BCL11A knockdown | up | fetal-globin repressor |
| ZBTB7A knockdown | up | repressor |
| KLF1 knockdown | up | repressor (via BCL11A) |
| **GATA1 knockdown** | **down** | **activator — the only one that goes the other way** |

Three of the four go the same way, and each counts **twice** (HBG1 and HBG2, paralogues that move
together). So answering "up" to everything gives away **6 of 8 rows**, and **all the measurable
margin above the constant is one single perturbation: GATA1**. Getting it right or not is a coin
flip. **No model can get a significant result out of this**, this one or any other, however many
replicates are run.

And the replicates are already exhausted: `globin_futility.py` over the 64 gives **0 of 8 pairs
within reach**. The measurement is finished; what is short is the instrument.

### What each hit rests on (worth seeing before believing the 7/8)

| row | runs naming the gene | votes | |
|---|---|---|---|
| GATA1 HBG1 | **16 of 16** | 0 up / 16 down | ✔ unanimous |
| GATA1 HBG2 | **16 of 16** | 0 / 16 | ✔ unanimous |
| KLF1 HBG1 | 9 of 16 | 6 / 3 | ✔ |
| KLF1 HBG2 | 8 of 16 | 5 / 3 | ✔ |
| ZBTB7A HBG2 | 14 of 16 | 8 / 6 | ✔ **by 2 votes, and it flips under another reading** |
| BCL11A HBG2 | 5 of 16 | 5 / 0 | ✔ |
| BCL11A HBG1 | **1 of 16** | 1 / 0 | ✔ **decided by one single run** |
| ZBTB7A HBG1 | 4 of 16 | 0 / 4 | ✘ |

The 7/8 rests on one pair decided by **one run**, another by **2 votes of 16**, and GATA1. Take away
GATA1 and the two fragile ones and what is left is KLF1.

### How the vote is counted (correcting something I said mid-afternoon)

The **gold standard's rule** looks at whether the gene appears with `+` or `-` **anywhere** in the
answer, and one run can count on both sides. The futility check used another reading, **the first
mention**. They agree on 7 of the 8 rows; on **ZBTB7A HBG2 they do not**: 8–6 "up" by the
benchmark's rule, 5–6 "down" by first mention. Only 3 runs name that gene with both signs. It is the
most fragile row in the table, which is why it is flagged.
