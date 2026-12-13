# The stage-2 decoder cannot see the gene, and past 60 % of the list it inverts the sign

Measured on 6 Dec 2026 with no GPU and without loading the large model: 2,699 parameters, CPU, 10
minutes. Script: `probe_decoder.py`. Data: `results/probe_decoder.json`.

## 1. The inputs

From the model's own README (the `reconstruct` function), the `ExpressionDecoder`'s 12 inputs are:

    [up, rank_in_the_list, n_up, n_down] + task one-hot (constant)

plus the gene's baseline value as input 13. **It does not receive the gene's identity.** Not the
name, not an embedding, nothing that tells it apart from another gene with the same rank and the
same baseline.

Direct consequence: **the decoder cannot contain biology about any specific gene.** It is a
magnitude calibrator. Everything specific to the perturbation enters through stage 1 (which genes
come out and in what order) and through your cell (the baseline). This reframes what
"dataset-specific decoder" means: it is not a model of that tissue, it is that tissue's curve of
effect sizes.

## 2. Past ~60 % of the list, the decoder contradicts stage 1

Rank from which a gene marked `+GENE` receives a **negative** delta (baseline 1.0):

| decoder | lists of 100 | 200 | 500 | 1000 |
|---|---|---|---|---|
| dong | 63 | 115 | 321 | 562 |
| emeraldbay | 41 | 86 | 185 | 410 |
| hepg2 | 46 | 115 | 288 | 600 |
| jurkat | 91 | 131 | 304 | 479 |
| k562 | 42 | 111 | 350 | 649 |
| l1000 | never | 194 | 479 | never |
| norman | 52 | 105 | 332 | 625 |
| parse | 64 | 128 | 358 | 594 |
| rpe1 | 65 | 116 | 294 | 479 |
| sciplex | 67 | 110 | 236 | 736 |
| tahoe | 76 | 125 | 309 | 639 |
| tisch | never | never | 308 | 431 |
| vcc | 48 | 106 | 246 | 533 |

**In 11 of 13 decoders the crossover is around 60 % of the list's length**, and it appears in all 13
with lists of 500. It is not an implementation bug: these are 13 decoders trained separately, on
different datasets, and they all learned the same thing. The reasonable reading is that in the tail
of the list stage 1 is so unreliable that the calibrator learned to invert it.

Magnitude profile (tahoe, lists 500+500, baseline 1.0):

    +GENE  r0=+0.328  r50=+0.167  r100=+0.106  r200=+0.045  r300=+0.001  r400=-0.010  r499=-0.147
    -GENE  r0=-0.357  r50=-0.176  r100=-0.121  r200=-0.042  r300=-0.008  r400=+0.006  r499=+0.127

## 3. What to do with this

- **Practical, for anyone using the model:** only the first ~60 % of the list carries the sign the
  model said. If you read the whole ranking as "these go up", you take the last 40 % with its sign
  flipped by stage 2.
- **It is a second "sign failure" mechanism**, distinct from the one we had already dismissed: ours
  was an artefact of near-zero deltas (`findings/sign-decoder-artefact.md`); this one is real,
  deterministic and reproduces in all 13.
- **It does not affect our analyses**: our signature is the first 200 genes with the sign from the
  TEXT, not from the decoder, and 200 sits inside the reliable stretch when a run goes past 500
  genes. The signature's cap should not be raised above 60 % of the shortest list.
- **The baseline's effect is sublinear**: with baseline 0.05 the delta is 5.6 times the baseline;
  with baseline 5.0 it is 0.12 times. The cell counts, but compressed.

## 4. What this says about "building ourselves a decoder"

It really is cheap: 2,699 parameters, 13 inputs, fits on CPU. What **cannot** be put into it is
knowledge of brain, because it cannot see the gene. A "neural decoder" would only recalibrate
magnitudes to the brain's effect sizes. The biology would have to come from stage 1, which is the
part that demands fine-tuning on brain data, and is the part that failed in
`raphaelhauser/cellgemma-brain` (30 of 64 criteria).

Reproduce: `python -I scripts/probe_decoder.py`

## 5. Verified on real runs (6 Dec)

The probe above is synthetic: equal lists and baseline fixed at 1.0. An attempt to knock it down
with real runs, reconstructing **exactly** as the README does (`verify_real_sign.py`): rank
within its own list, real `n_up` and `n_dn`, and `ctrl` = the baseline of the tahoe cell's
mean-shift, gene by gene.

**It holds, with room to spare.** Over 26 runs and 13,006 emitted genes:

| | |
|---|---|
| genes with the sign inverted by stage 2 | **3,892 of 13,006 = 29.9 %** (see section 7: it mixed two cells; with tahoe alone it is 31.9 %) |
| median per run | 31.0 % |
| range per run | 23.6 % – 34.4 % |

That is: **almost a third of the genes the model writes with one sign come out of the decoder with
the other.** It is not an edge effect or a curiosity of the synthetic grid: it is what happens when
the model is used as its own README says. Cases with `|delta| < 1e-5` (the decoder's epsilon) are
not counted as inverted.

Reproduce: `python -I scripts/verify_real_sign.py results/identity tahoe`

## 7. The reliable cut (6 Dec): there is not one, and the earlier 29.9 % mixed two things

`reliable_cut.py`, with real runs and each cell's real baseline. **First, a correction:** the 29.9 %
of section 5 was computed by putting ALL runs through the tahoe decoder, including those that came
from a K562 cell. That mixes different vocabularies and baselines. Split by cell:

### tahoe (20 runs, 10,094 genes) — the clean number

| rank band | genes | inverted |
|---|---|---|
| 1–50 | 3,800 | **0.0 %** |
| 51–100 | 3,800 | 1.9 % |
| 101–150 | 3,568 | 4.9 % |
| **151–200** | 3,352 | **46.5 %** |
| 201–300 | 4,069 | 84.6 % |

By fraction of the list: the first **40 % has not a single inverted gene**; 40–60 % has 1.9 %;
60–80 %, 54.6 %; the last 20 %, 88.8 %.

**RECOMMENDED CUT for tahoe: the first 167 of each list** (65 % of a 256-gene list), the last rank
with the cumulative below 5 %. Total inverted over the whole run: 31.9 %.

### k562 (18 runs, 8,953 genes) — much worse, and with a caveat

| band | inverted |
|---|---|
| 1–25 | 0.0 % |
| 26–50 | 4.0 % |
| **51–100** | **29.2 %** |
| 151–200 | 92.9 % |

**CUT for k562: the first 62** (24 % of the list). Total inverted: 53.7 %.

**Important caveat, which stops this being read as "the k562 decoder is worse":** those 18 runs are
phase B of our ablation, i.e. a compound on a K562 cell, which is an against-the-grain use — the
k562 decoder was trained with CRISPR knockdowns, not drugs. So the tahoe number is the clean one and
the k562 one is indicative. What is established is that **the cut is specific to the decoder and to
the use, and runs from 24 % to 65 % of the list**: giving a single 60 % rule would have been a
mistake.

Reproduce: `python -I scripts/reliable_cut.py results/identity tahoe` (and `k562`)

## 8. Continuation (6 Dec): and it barely looks at your cell either

If stage 2 cannot see the gene, the question is what it does look at. Measured in
**`findings/how-much-is-your-cell.md`**: of the variation of the delta across the genes of one run,
the **rank in the list contributes 91.3 % (tahoe) and 85.1 % (k562)** — a decomposition over a
**counterfactual grid**; its preregistered criterion is met in tahoe (interaction 7.2 %) and **not in
k562** (~14 %), where only the statement in delta units holds: there rank moves the number 17–23
times more than the cell (7 Dec) — and your cell's baseline **1.5 %** and **0.8 %**. The decoder is,
in practice, a table that turns rank into magnitude, with a small correction for the baseline and a
floor at −baseline so that no expression comes out negative. Together with the cut in section 7:
**from the model you read the list, not the numbers.**
