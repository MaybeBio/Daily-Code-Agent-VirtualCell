# With a properly formed prompt, two runs of the same compound share 47 %, not 4 %

**6 Dec 2026.** Script `run_reproducibility.py`, outputs in
`findings/reproducibility-with-the-wrapper.txt`. CPU only, on text already generated.

## What is being corrected

On 5 Dec we measured that **two runs of the same compound share 3.5 % of the upregulated genes**
(median Jaccard 0.035, against 0.007 between different compounds) and wrote the obvious conclusion:
*no per-compound screen fits*. That measurement was made on the **78 usable 4-bit runs**, which
turned out to have been generated **without the turn wrapper** the model card requires
(`findings/the-prompt-without-the-wrapper.md`).

Repeated over the **100 runs of the identity study**, which do carry it (10 compounds × 6 `normal`
replicates in tahoe + 4 `cell_swapped` in k562, bf16):

| batch | prompt | same compound | different compounds | separation |
|---|---|---|---|---|
| 4-bit, 78 runs | **without** wrapper | 0.035 | 0.007 | +0.028 |
| bf16, 100 runs | **with** wrapper | **0.467** | 0.029 | **+0.438** |

**Thirteen times more.** Almost half of the upregulated gene list repeats across replicates of the
same compound, at the same temperature 0.7 as always.

**What that 0.467 pools.** It is the median over the **210** same-compound pairs of the 100 runs,
and those runs span two conditions: **150 pairs** from the 60 `normal` runs (tahoe decoder, the
compound's own cell) and **60 pairs** from the 40 `cell_swapped` ones (k562 decoder). Restricted to
the `normal` runs the figure is **higher**: median **0.639** within compound against **0.166**
between, separation **+0.472**, same permutation floor p = 5.0e-04 — the between-compound baseline
rises too once the comparison stays inside one condition. The pooled 0.467 is therefore the
conservative version; what drags it down is the `cell_swapped` half, and that is the section below.
Same command, pattern `r_*_normal_*.json`.

## Control: permutation null

Shuffling the compound label **within each condition** (the condition changes the cell and the
decoder, so mixing them would be cheating), 2,000 permutations:

- observed separation **+0.438**
- null median +0.110, null 95 % CI +0.085 to +0.143
- **p = 5.0e-04** (the floor of 2,000 permutations)

The null is not zero because shuffling within the condition preserves the condition's structure; the
observed value sits far above its 95 % CI.

## What changes

- The headline "two runs of the same compound share 4 %: no per-compound screen fits" **falls**. It
  was an artefact of the badly invoked prompt.
- It **fits** the preregistered compound-identity result (Success 0.903, p = 0.0001,
  `findings/compound-identity.md`): if a run did not reproduce, the compound could not be identified
  from its output. The two measurements say the same thing by two routes.
- **A per-compound screen does fit**, with replicates and over the head of the list. What is still
  needed is a *readout* that does not depend on the tail (see
  `findings/only-the-head-is-your-cell.md`: past rank 164 in tahoe and 59 in k562 the sign inverts).

## Exploratory observation, not preregistered

The `cell_swapped` runs reproduce **much worse** than the `normal` ones: internal Jaccard
0.10–0.51 (median ~0.20) against 0.25–0.93 per compound, 0.639 over all 150 `normal` pairs. But the two conditions do not differ only
in the cell: `normal` uses the **tahoe** decoder and `cell_swapped` the **k562** one, and there
are 6 replicates against 4. Nothing is read into it here. The cell question is answered by the
preregistered per-condition analysis (`identity_by_condition.py`).

## Check that there are no repeated runs

The 100 outputs are **different byte for byte** (100 distinct SHA-1 hashes), so the 0.467 does not
come from replicates duplicated by the batch generator. I checked because several replicates had the
same token count and the same alternation, and that smelled of duplication: they are not.

## Reproduce

    .venv/Scripts/python.exe -I scripts/run_reproducibility.py "results/identity/r_*.json"
    .venv/Scripts/python.exe -I scripts/run_reproducibility.py "results/identity/r_*_normal_*.json"
    .venv/Scripts/python.exe -I scripts/run_reproducibility.py   # the two 4-bit batches
