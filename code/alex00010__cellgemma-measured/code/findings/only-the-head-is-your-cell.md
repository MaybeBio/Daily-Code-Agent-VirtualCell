# Only the head of the list comes from your cell

**6 Dec 2026.** Measured with `prompt_order.py`, no GPU, over 46 real runs (26 with a tahoe
baseline and 20 with a k562 one). Full output in `findings/only-the-head-is-your-cell-output.txt`,
numbers in `results/prompt_order.json`.

## The question

After steps 1 and 2 of `RESEARCH-LINE.md` we know the number attached to each gene is worth little:
rank in the list sets 85–91 % of it and your cell 1 % (a decomposition over a **counterfactual
grid**; its preregistered criterion is met in tahoe, interaction 7.2 %, and **not in k562**, ~14 %:
there only the statement in delta units holds, where rank moves the number 17–23 times more than the
cell — 7 Dec) (`findings/how-much-is-your-cell.md`). So **all the information is in the ordered list
stage 1 writes**, and an uncomfortable hypothesis remains that nobody had measured:

> What if that list is largely the prompt's 1,000 genes in the order they came in?

The prompt carries the 1,000 most expressed genes of the control cell, in order. If the model were
reading them top to bottom and attaching a sign, the order would be ours and the "prediction" would
not be a prediction.

## Short answer

**It is not a copy of the prompt, but most of the genes it names do not come from your cell.**

| | tahoe | k562 |
|---|---|---|
| genes emitted per run | 498 | 491 |
| annotated in the cell | 99.9 % | 99.7 % |
| **inside the prompt's window of 1,000** | **31.3 %** | **41.3 %** |
| → answered from memory | **69 %** | **59 %** |
| Spearman emission vs rank in the window | **+0.304** ± 0.127 | **+0.206** ± 0.102 |
| null for that mean (shuffling each run) | −0.001, 95 % CI ±0.036 | +0.001, 95 % CI −0.031/+0.036 |

The Spearman is **far from +1** (a copy) and **well outside the null**: there is a gentle sweep of
the prompt from top to bottom, but the order is nearly all its own. That part of the hypothesis
falls, and it is good news for the model.

What is not good news: **of every 10 genes it names, 6 or 7 were not in the prompt.** They are
annotated in the cell (99.9 % are), but below the cut of 1,000, so the model never saw their value.
And for those genes stage 2 can only apply the global mean change from training, which is the same
for any perturbation (`preflight.py`).

## The important part: coverage falls with depth

| band of the emitted list | tahoe: in the window | k562: in the window |
|---|---|---|
| 1–25 | **72.8 %** | 59.0 % |
| 26–50 | 65.5 % | 56.2 % |
| 51–100 | 55.7 % | 55.9 % |
| 101–200 | 39.2 % | 51.9 % |
| 201–400 | 20.2 % | 35.5 % |
| 401+ | **14.3 %** | 26.5 % |

The model **starts with what it read from your cell and ends up drawing on memory**. In the first 25
genes, 3 in 4 come from your experiment; past gene 400, only 1 in 7.

It matches the depth profile: the mean rank those genes had in the window falls too (tahoe: 299 in
the first 50 emitted → 541 in those from 201 to 400). It is a sweep, progressively weaker and
further from the head of the prompt.

## What I tried in order to break it

**Could it be running out of window genes?** That was the serious alternative explanation: if by the
end of the list it had already used up the prompt's 1,000 genes, coverage would fall on its own
without the model degrading at all. It is easy to measure: by the end of the list it has named
**20.4 % of the window in tahoe** (maximum 25.9 %) and **15.6 % in k562**. That leaves **80 and 84
genes in every 100 unused**. Exhaustion does not explain the fall.

**And the null?** Testing a single run decides nothing: with ~250 genes inside the window, the
null's 95 % CI is ±0.13, wider than the effect. That is why the test is done on the **mean across
runs**, shuffling each run on every pass (400 permutations): 95 % CI ±0.036, and both means fall
outside. The first draft tested the longest run and gave "inside the null" for k562, which is what
happens when you use a test with no power.

## What this closes

That makes **three independent falls with the depth of the list**, measured separately:

1. **The sign stops being reliable**: in tahoe, the cumulative share of genes with the sign inverted
   by stage 2 passes 5 % at rank 167 (`reliable_cut.py`).
2. **The number says nothing new**: it is set by the rank, not by your cell
   (`findings/how-much-is-your-cell.md`).
3. **The genes stop coming from your cell**: from 73 % to 14 % (this).

All three point to the same place: **from a CellGemma answer you use the head of the list.** In
tahoe, the first 25–50 genes have high coverage and a clean sign; from 167 on the sign no longer
holds and the genes are already from memory. What comes after is filler with the right shape.

This is also the repo's first measurement that looks at **stage 1**, the LLM. The earlier ones
looked at stage 2 (2,699 parameters) or at the vocabulary. And stage 1 comes out better than I
expected: the order it writes is its own, not the prompt's.

## What is deliberately NOT measured here

Anything that uses **the compound's label**. The similarity between replicates of the same compound
against those of another is the **preregistered** question of
`preregistrations/compound-identity.md`, and the study was still running (46 of 100 runs as this was
written). Looking at it now with half the data would be peeking at the preregistration, and then the
later number would be worthless. It closes when it finishes, with the analysis written beforehand.

## Caveats

- The runs with a **k562** baseline are the "cell swapped" condition of the identity study: an
  against-the-grain use (the decoder and the baseline are not the pair that combination was trained
  with). Their numbers are given separately for that reason, and the main reading is tahoe's.
- All runs are with a **ceiling of 1,024 tokens and temperature 0.7**. Part of the coverage fall
  could be sampling, not the model. To separate them a temperature-0 run would be needed, which
  requires a GPU.
- Coverage measures whether the model **had the gene's value in front of it**, not whether it was
  right. That is another question and is measured against the literature
  (`score_gold_standard.py`).

## Reproduce

    .venv/Scripts/python.exe -I scripts/prompt_order.py [runs_folder]

Default `results/identity`. Takes ~1 min, needs no GPU and none of the LLM's weights.
Seed 20261206.

## Confirmed with all 100 runs (6 Dec 2026)

The above was measured with 46 runs, while the identity study was still going. All **100** are now
in (`results/identity`, 40 k562 and 60 tahoe, all with the turn wrapper). Both analyses repeated
without touching anything, **the figures do not move**:

| | 46 runs | 100 runs |
|---|---|---|
| inside the window, tahoe | 31 % | **31.9 % ± 9.7** |
| inside the window, k562 | 41 % | **40.7 % ± 7.2** |
| ρ emission vs window, tahoe | +0.30 | **+0.282 ± 0.130** (null 95 % CI ±0.025) |
| ρ emission vs window, k562 | +0.21 | **+0.192 ± 0.123** |
| coverage tahoe, 1-25 → 401+ | 73 % → 14 % | **73.7 % → 15.9 %** |
| coverage k562, 1-25 → 401+ | 59 % → 27 % | **57.3 % → 26.0 %** |
| reliable sign cut, tahoe | rank 167 | **rank 164** (64 % of the list) |
| reliable sign cut, k562 | rank 62 | **rank 59** (23 % of the list) |
| exhaustion (window used by the end) | — | tahoe 16.0 %, k562 19.8 % |

And the new detail only visible with all of them: the sign inversion is not gradual, it is a jump.
In tahoe it goes from **3.9 % inverted at ranks 101–150 to 52.9 % at 151–200**, and in k562 from
44.5 % to 92.8 % over the same bands. By fraction of the list, the jump is between 40–60 % and
60–80 % in both decoders (tahoe 2.2 % → 61.9 %; k562 44.3 % → 96.2 %).

Reproduce:

    .venv/Scripts/python.exe -I scripts/prompt_order.py results/identity
    .venv/Scripts/python.exe -I scripts/reliable_cut.py results/identity tahoe
    .venv/Scripts/python.exe -I scripts/reliable_cut.py results/identity k562
