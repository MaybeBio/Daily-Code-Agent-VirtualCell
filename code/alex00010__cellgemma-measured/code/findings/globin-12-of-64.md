> **⚠ SUPERSEDED on 6 Dec 2026. The good reading is
> [`globin-gold-standard.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/globin-gold-standard.md).** This was the partial with **12 of the 64**
> runs (3 replicates of 16). With the full run the 3/8 rises to **7/8 with all runs** and **5/8 with
> the gold standard's rule**, and the sentence that the model "puts fetal globin among the
> downregulated no matter what" **falls**: with 16 replicates, KLF1 and BCL11A come out "up" and are
> right. The file is kept for what it showed at the time, not as a current result.

# Fetal globin against the gold standard — partial reading with 12 of the 64 runs

**Measured on 6 Dec 2026**, with `globin_position.py` and `score_gold_standard.py`. The session
died with 12 runs done (3 replicates of each of the 4 questions); they are in
`results/globin_gold_12/`.

The preregistration is `preregistrations/globin-gold-standard.md` and **has not been touched**: it
says there is no pass/fail criterion, that the bar is 6/8 and that both figures are given (all runs,
and separately only those that finished on their own).

## The number, with its rivals beside it

| who | hits of 8 pairs |
|---|---|
| constant "up", no model at all | **6 / 8** ← the bar |
| the repository's published run | 5 / 8 |
| **CellGemma, our 12 runs (all)** | **3 / 8** |
| **CellGemma, only the 4 that finished on their own** | **3 / 8** |
| "mean change" reference | 2 / 8 |
| constant "down" | 2 / 8 |

Our two figures agree in number but **not in which pairs**, and the second is no use for comparison:
of the 4 runs that finished on their own **none is GATA1**, so its 2 pairs enter as "no data" =
miss. Both are given because the preregistration requires it; the one to read is the 12-run figure.

**What can be said: with 12 of 64 runs, CellGemma is below always answering "up".** Not that it
"fails to separate" from the bar, as the preregistration foresaw for a 6 or less: it is half of it.
With 8 pairs there is no significance to ask for, and this is still a 3-replicate reading where the
gold standard asks for 16.

## Why it fails: it says "down" almost always

Of the 24 occasions (12 runs × 2 genes), it names the gene **4 times as going up and 13 as going
down** (7 times it does not name it). Per question:

| question | expected | up | down | not named | right |
|---|---|---|---|---|---|
| BCL11A knockdown | up | 2 | 0 | 4 | HBG2 yes, HBG1 never named |
| ZBTB7A knockdown | up | 0 | 3 | 3 | no |
| KLF1 knockdown | up | 2 | 4 | 0 | no (2 of 3 replicates say down) |
| GATA1 knockdown | **down** | 0 | 6 | 0 | **yes, both, 3 of 3** |

The only pair that discriminates is GATA1 — the only one expecting "down" — and it is the one it
gets right, 6 of 6. The three expecting "up" it misses. That is the profile of something that tends
to put fetal globin **among the downregulated** whatever happens, not of a constant "up".

With 12 runs that is a description, not proof: BCL11A breaks the pattern (2 of 2 "up"), and in KLF1
the majority is 2-1, which with 16 replicates can flip. **The missing 52 runs decide KLF1 and
BCL11A; GATA1 and ZBTB7A are already 3 of 3.**

## The preregistration's prediction that came out wrong

The earlier appendix said "HBG1 and HBG2 will come out almost always", because with the turn wrapper
the lists run to thousands of genes. **It does not happen.** HBG1 is absent from 4 of the 12 runs
and HBG2 from 2; in `BCL11A knockdown` HBG1 appears in none of the 3, with lists of 280, 1,010 and
2,958 genes. Naming 3,000 genes does not guarantee naming the two you are asked about.

What stands from that appendix is the other half: what is informative is **where** it puts them.

## Where it puts them, and the token ceiling actually needed

| question | rank of HBG1 / HBG2 in the list | estimated token |
|---|---|---|
| GATA1 | 10-168 / **2** | 3-328 |
| ZBTB7A | 4 / **2** | 4-7 |
| BCL11A | — / 43-237 | 83-475 |
| KLF1 | 111-528 / 101-569 | 198-**1,185** |

**The latest token at which one of the two genes appears, in 12 runs, is 1,185.** In GATA1 and
ZBTB7A, HBG2 comes out at **rank 2**: the gene being asked about is at the head of the list, which
is where `findings/only-the-head-is-your-cell.md` says there is signal.

The check that decides is not that estimate but truncating the outputs and rescoring
(`globin_position.py`, with the control that a ceiling of 8,192 returns the untruncated score,
which it does):

| ceiling | score with all | with those that finished on their own |
|---|---|---|
| 512 | **changes** | same |
| 1,024 | **changes** | same |
| 1,536 | same | same |
| 2,048 and up | same | same |

**From 1,536 tokens, the score is identical to 8,192's.** The 8,192 ceiling was spending 21 min per
run (the model runs at ~6 tokens/s) without changing a single pair.

## What this changes for the missing 52

Proposal: **ceiling 3,072**, not 8,192.

- 2.6 times the worst observed case (1,185), and 2 times the ceiling from which the score stops
  changing (1,536).
- Takes a run from 21 min to 8.5 min: the 52 go from ~14 h of GPU to ~7 h.
- **The only deviation it introduces** is in the preregistration's second figure: a run that would
  have finished on its own between 3,072 and 8,192 tokens would be marked as cut. In the 12 measured
  there is **none**: the 4 that finished did so at 571, 2,099, 2,167 and 2,641 tokens, all below
  3,072, and the 8 cut ones reached the full 8,192, so they were nowhere near finishing.
- It touches nothing else in the preregistration: not the bar (6/8), the criterion (there is none),
  the scoring rule or the `termino` reconstruction (`tokens_generados < ceiling`).

Written **before** launching the 52, with the 12-run number already in view: the ceiling change
cannot improve the score, it only makes the runs cheaper.
