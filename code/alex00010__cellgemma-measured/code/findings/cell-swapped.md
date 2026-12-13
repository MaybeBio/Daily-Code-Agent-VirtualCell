# Cell swapped: the preregistered analysis comes out NEGATIVE, and knocks down the repo's only positive

**6 Dec 2026.** `analysis_cell_swapped.py`, run **once** over the 100 runs of the bf16
identity study. Preregistration `preregistrations/cell-swapped.md`, written with the
criterion, the exclusions and the statistic closed. Output in `findings/cell-swapped-output.txt`.

## The preregistered result

| | n | Δ>0 | sign | Wilcoxon | mean | 95 % CI |
|---|---|---|---|---|---|---|
| **all usable** | 100 | **33/100** | **p=0.00087** | 2.0e-05 | **−2.66 pt** | −3.70 to −1.63 |

All 100 runs are usable. **Δ is negative with sign p < 0.05**, and the preregistration says what to
do with that: *"a significant negative Δ is predicted by neither hypothesis; publish it as an
anomaly and do not interpret it without a mechanical explanation."* So: **anomaly**. Neither "the
model reads your cell" nor "it is general knowledge".

Broken down (preregistered as having no deciding power), the two conditions have **opposite signs**:

| condition | cell it was given | n | mean |
|---|---|---|---|
| `normal` | tahoe | 60 | **−5.44 pt** (5/60, p=1.0e-11) |
| `cell_swapped` | k562 | 40 | **+1.52 pt** (28/40, p=0.017) |

Both conditions score higher on the k562 profile than on tahoe's, and swapping the baseline to k562
*reduces* that preference — the opposite of what reading the cell would predict.

## What this does to the repo's only positive

The 40 `cell_swapped` runs are k562 runs with the same lists A(k562) and B(k562) (179 and 176
genes) and the same rule as `control_discordant_v2.py`. It is the discordant-gene test repeated on
runs generated elsewhere:

| runs | where and how | n | A>B | mean | sign |
|---|---|---|---|---|---|
| `results/k562_v2_112` | 4-bit, no wrapper, median 164 genes named | 92 | 62/92 | **+2.72 pt** | p=0.0011 |
| identity study, `cell_swapped` | bf16, wrapper, median 498 genes named | 40 | **13/40** | **−1.72 pt** | p=0.039 |

**The effect flips sign**, with p < 0.05 on both sides: it is not lack of power. The 60 `normal`
runs go the same negative way (−2.17 pt, 12/60, p=3.2e-06).

*(This contrast is **exploratory**, decided after seeing the main result.)*

**Honest conclusion: the discordant-gene positive does not reproduce on runs generated differently.**
The 112 were measured correctly; the claim just does not transfer, and until it is known why it
cannot be cited as a property of the model.

## What differs between the two batches: five things, not three

1. **The prompt is not the same.** The 4-bit batch sends the bare text; the bf16 one wraps it as a turn
   (`<bos><|turn>user\n…<turn|>\n<|turn>model\n`), which is what the model card documents. Most
   plausible cause of the list going from 178 to 498 genes.
2. Quantisation: 4-bit against bf16.
3. Drug name: `DMSO` against `PubChem CID 5281004`.
4. Concentration: 0.5 µM against 10 µM.
5. The compounds themselves.

(Equal: control cell `cells[0]`, ceiling 8,192, temperature 0.7, model revision.)

**It is not the length** (my first suspicion): truncating the bf16 runs to the first 178 genes
still gives **−1.27 pt** (7/40, p=4.2e-05), not +3.20. **Nor the degeneracy filter**: with the
correct criterion (repeated genes, not alternating signs) all 112 4-bit runs enter and the positive
does not move (+3.10 pt, 77/108, p=1.1e-05).

## What stands and what does not

**Falls, or is quarantined:** "when choosing which genes to name, CellGemma follows the control's
expression over its decoder's mean change".

**Does not fall:** anything measured about the apparatus (decoder blind to the gene, the 1 % of the
cell in the number, the pathway map, the prior inside the token) — none of those uses these runs.

**Before citing the discordant genes again:** the direct comparison, cheap once there is a GPU —
same compound, same prompt, same cell, 4-bit and bf16 — to see whether the sign depends on that.

## Exploratory appendix: the four fractions, and a mechanical explanation

Δ is a difference of four fractions (% of the set a run names, averaged over runs;
`findings/cell-swapped-four-fractions.txt`):

| condition | cell given | A(tahoe) | B(tahoe) | A(k562) | B(k562) |
|---|---|---|---|---|---|
| `normal` | tahoe | 5.30 | **7.47** | 7.66 | 4.39 |
| `cell_swapped` | k562 | 2.76 | 6.01 | 5.34 | **7.06** |

**1.** In both conditions the model names **more B than A** of the cell it was given. B is the genes
barely expressed in that cell but with a large mean change in the decoder: **when choosing genes,
the decoder's prior wins and the control's expression loses** — the opposite of the discordant-gene
headline, in both cells at once.

**2.** Something is read from the prompt: swapping the cell takes A(tahoe) from 5.30 to 2.76 and
B(k562) from 4.39 to 7.06. But the prompt changes the baseline *and* the mean-change line at once
(`identity_gpu.py` uses the same `ds` for `Source:` and `Mean Global prediction:`), so this
**does not separate** reading your cell from reading the prior written two lines below.

And the negative Δ needs no new hypothesis: with tahoe's prompt, A(k562) is named a lot (7.66)
because those are genes highly expressed in general, while B(k562) is not; that inflates the
"other" side and drags Δ to −5.44.

## Exploratory appendix: where the sign flip is

**The four fractions in the two k562 batches** (`two_batches_fractions.py`), same lists:

| batch | n | A(k562) | B(k562) | A−B | genes named |
|---|---|---|---|---|---|
| 4-bit, no wrapper | 81 | 5.53 | **2.33** | **+3.20** | 178 |
| bf16, wrapper | 40 | 5.34 | **7.06** | **−1.72** | 498 |

**A is named the same in both batches. The whole change is in B, which triples.** The extra genes
the bf16 runs name are on the prior's side, not the cell's.

**And within the same runs, head against tail** (`head_and_tail.py`, cut at 178 genes):

| condition | whole list | head (1–178) | tail (179–end) |
|---|---|---|---|
| `normal` (tahoe) | −2.17 pt | **+1.29 pt** (p=1.2e-05) | **−3.47 pt** (p=5.2e-09) |
| `cell_swapped` (k562) | −1.72 pt | −1.27 pt (p=4.2e-05) | −0.46 pt (p=0.64) |

**In tahoe the sign flips inside the same run: the head of the list follows the cell and the tail
follows the prior** — the cleanest confirmation of `findings/only-the-head-is-your-cell.md`. In k562
the head is already negative, so length explains tahoe's result and **not** the contradiction with
the 4-bit batch, which points back at the turn wrapper.

## Reproduce

    .venv/Scripts/python.exe -I scripts/analysis_cell_swapped.py --smoke   # positive control
    .venv/Scripts/python.exe -I scripts/analysis_cell_swapped.py            # the analysis
