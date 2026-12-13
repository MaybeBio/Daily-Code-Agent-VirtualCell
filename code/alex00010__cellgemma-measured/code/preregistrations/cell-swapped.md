# Preregistration — does CellGemma read the cell you give it, or does it know which genes are usually high?

**Written 6 Dec 2026 at 02:40, before measuring anything about these runs.** Stated precisely,
because it matters: the runs **already existed** (the run was at about 55 of 100 and had been
generating since 22:46 on 5 Dec), but **nobody had computed or looked at a single Δ**. What this
preregisters is the analysis, not the generation of the data, and the script enforces it: without the
100 runs it refuses to give the result, and its `--dry-run` mode allows the plumbing to be tested
without computing the statistic. **This analysis is run ONCE, when the identity study finishes**, and
nothing here is touched afterwards on seeing a number.

## Where the question comes from

The discordant-genes test came out positive: when choosing which genes to name, the model follows the
control's expression over its decoder's mean change (+2.72 pt, p = 0.0011;
[`findings/discordant-genes-result.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/discordant-genes-result.md)). The window check
trimmed the headline: a good two thirds of that effect is the model naming what it has written in
front of it, and outside the window +0.94 pt is left (p = 0.019).

**And that remainder admits two readings the design does not separate:**

1. **It reads your cell.** The model uses the expression of the control you gave it.
2. **It knows which genes are usually high.** A gene highly expressed in K562 usually is in general
   (ribosomes, housekeeping), and the model may have learned that in training without looking at your
   experiment.

More runs of the same design do not tell one from the other, however many there are. **What separates
them is swapping the baseline cell while keeping the compound**, and that is exactly what the bf16
identity study is generating: the same perturbations in condition `normal` (tahoe baseline) and
`cell_swapped` (k562 baseline).

## What is measured

For each cell X ∈ {tahoe, k562}, its two discordant sets are built **with the same rule as
`control_discordant_v2.py`**, with that cell's `CTRL` and `mean_delta_global` and the same 0.75
cut:

- **A(X)**: expression percentile ≥ 0.75 and |mean change| percentile ≤ 0.25.
- **B(X)**: expression percentile ≤ 0.25 and |mean change| percentile ≥ 0.75.

They are restricted to genes annotated in both cells, so that A(tahoe) and A(k562) are comparable.

For **each run**, which is the unit, we compute

    d_own     = fraction of A(its cell) it names − fraction of B(its cell)
    d_foreign = fraction of A(the other)         − fraction of B(the other)
    Δ         = d_own − d_foreign

**Δ > 0 means the run resembles the profile of the cell it was given more than the other's.** If the
model only knew which genes are usually high, both profiles would give it the same thing and Δ would
be 0.

## Exclusions, fixed here

- Degenerate runs by `analysis_identity.degenerada` (they repeat genes), which is the identity
  preregistration's criterion for that protocol.
- Runs with fewer than 50 recognisable genes.
- Truncation is **not** an exclusion: the `termino` flag is broken in batch generation and this
  analysis does not need it.

## Statistic and null

- **Main:** sign test on Δ, all usable runs together, two-tailed.
- Also reported: Wilcoxon, the mean with a 10,000-sample bootstrap 95 % CI, and the median.
- **Secondary, with no power to decide:** the same separately in `normal` and in
  `cell_swapped`. It shows whether one of the two moves everything, not to decide.

## The criterion

> **If Δ is positive with sign p < 0.05, the model uses the expression of the control you give it:
> it is not just general knowledge about which genes are high.**
>
> **If Δ does not separate from 0 (p ≥ 0.05), the discordant effect is general knowledge**, and it
> has to be said that there is no evidence CellGemma reads your cell beyond naming the genes written
> in the prompt.

A significant **negative** Δ is predicted by neither hypothesis; if it came out, it is published as
an anomaly and not interpreted without a mechanical explanation.

## What this analysis does NOT decide

- It does not say whether it is right. The correct direction of a change is measured against the
  literature (`score_gold_standard.py`), not here.
- It does not say how much the cell weighs in the final **number**: that is already measured and it
  is 1 % ([`findings/how-much-is-your-cell.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/how-much-is-your-cell.md)). This is about
  **which genes are named**, stage 1.
- The `cell_swapped` runs are an against-the-grain use (the baseline and the decoder are not the
  pair that combination was trained with). That affects the quality of those runs, not the
  comparison, because Δ is internal to each run.

## When

When `results/identity` has the 100 runs, or when it is decided to stop earlier **for a written,
dated reason that is not having seen a result**.

## Appendix, 6 Dec at 02:43: the plumbing, validated before seeing any number

The script is `analysis_cell_swapped.py`. **Nothing above has changed**: the statistic, the
exclusions and the criterion are those of 02:40. What has been done is checking that the analysis
works without looking at the result.

- **A guard in the code.** Without the 100 runs the script refuses to compute the statistic and
  forces passing `--stop-before "dated reason"`. To test the plumbing there is a `--dry-run` mode that
  prints the counts and does **not** compute Δ. That is what was used: at 02:43, with 62 runs, all 62
  are usable, no exclusions, median 483 recognisable genes per run.
- **The sets, measured.** A(tahoe) 182 genes and B(tahoe) 161; A(k562) 179 and B(k562) 176, after
  restricting to the 18,127 genes annotated in both cells. Something I did not expect: **A(tahoe) and
  A(k562) share only 3 genes**, and the Bs, 2. The two profiles are almost disjoint, which is the best
  possible news for Δ's power.
- **Positive control** (`--smoke`, on synthetic runs, without touching the data). Three scenarios:
  random genes → 25/60, sign p = 0.25, mean +0.03 pt. Genes from the high expression quartile in
  **both** cells, which is the "it knows which genes are usually high" confounder → 30/60, sign p = 1,
  mean +0.29 pt. Genes from A of their own cell → 60/60, p = 1.7e-18, +83.9 pt. The statistic
  separates what it says it separates, and in particular **it is not fooled by the confounder**.
  *The middle scenario was strengthened at 02:42, before seeing any real data: at first it used
  A(tahoe)∩A(k562), which is 3 genes, and that made it almost identical to random.*

When the GPU run finishes, the whole analysis is one command:

    .venv/Scripts/python.exe -I scripts/analysis_cell_swapped.py

## Appendix, 6 Dec at 03:10: what run length does to this Δ

After writing this it was measured that a response's length contaminates fraction statistics
(`length_and_discordant.py`,
[`findings/discordant-genes-result.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/discordant-genes-result.md)). How that affects
this analysis has to be said, **without touching the criterion**:

- **Δ is internal to each run**: `d_own − d_foreign` is computed over the **same** list of genes,
  with two pairs of sets of the same size (A(tahoe) 182 / B 161, A(k562) 179 / B 176). A long run
  raises both terms at once, so length cancels in the subtraction — which is exactly why the
  statistic was chosen this way.
- **Resolution does matter**, and here it is good: the identity study's runs name a **median of 483
  recognisable genes** (measured in `--dry-run` mode), against the 164 of the k562 runs where the
  problem appeared. The preregistered exclusion of runs with fewer than 50 recognisable genes
  protects the rest.
- **What will not be done**: cutting by length after seeing the result. If it needed looking at, it
  would be given as exploratory and labelled, as in the discordant report.
