# Does it read chemical structure? Second attempt, now with chemically close pairs

**Written 6 Dec 2026 at 06:00, BEFORE generating anything.** Compound list **frozen** in
`results/chemistry_pair_list.json`, seal `sha256 = 47598cef…4f2fabdb` over the 12 CIDs in order. If the
seal does not match, the batch is not this one.

## Why there is a second attempt

The first ([`chemistry-for-real.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/preregistrations/chemistry-for-real.md), measured at 05:56) came out **inside
the null** (ρ = −0.068, 95 % CI ±0.337, p = 0.73) **but has no power**: its 10 compounds were drawn
at random from Tahoe for another preregistration and turned out to be all disparate — Tanimoto from
0.063 to 0.253, **not one similar pair**. You cannot measure a correlation with chemical similarity
in a range where there is no similarity. Hence the fourth rule of
[`RESEARCH-LINE.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/RESEARCH-LINE.md): *a positive control has to cover the statistic's axis*.

## The question, which is the one that decides whether screening new compounds is feasible

Each compound's prompt carries **the PubChem CID and the SMILES**. If the model responds to the CID,
it recalls that compound from Tahoe-100M and predicts nothing about a new compound. If it responds
to the SMILES, it reads structure and **screening is possible**. Observable consequence: chemically
close pairs have to give more similar signatures.

## The design

**6 pairs, 12 compounds, no CID repeated**, drawn from the 800 of the ATXN2 sample
(`results/atxn2_sample.json`, already frozen on 5 Dec), fingerprint **Morgan radius 2, 2,048
bits**:

| pair | CID a | CID b | Tanimoto | active in the assay |
|---|---|---|---|---|
| A1 | 16192614 | 9549110 | 0.968 | yes / yes |
| A2 | 46902717 | 46902726 | 0.821 | yes / yes |
| A3 | 5462338 | 4917 | 0.820 | yes / yes |
| I1 | 46904112 | 46903441 | 0.573 | no / no |
| I2 | 2825992 | 2946011 | 0.556 | no / no |
| M1 | 2472289 | 2081692 | 0.569 | yes / no |

Three pairs of actives, two of inactives and one mixed **on purpose**, so that activity in the assay
does not run alongside chemical similarity (that is the obvious confounder: if the model knew the
activity, pairs of the same class would resemble each other without reading structure).

**Generation, identical to the identity study's** (which is the properly formed batch): **tahoe**
decoder, same baseline cell `cells[0]`, **with the turn wrapper**, `max_new_tokens=1024`,
`temperature=0.7`, bf16, revision `6212145e…`, dose **10 µM**, **6 replicates** per compound →
**72 runs**. It fits in one GPU session of the kind already run (the identity study's 100 took
~6 h).

## Controls, on BOTH axes, fixed beforehand

- **Chemical axis (the one missing last time), already checked without generating anything:**
  Tanimoto **within** pair, median **0.697** (0.556–0.968), against **between** pairs, median
  **0.110** (maximum 0.197; **no** between-pair pair exceeds 0.30). There is plenty of variation.
- **Signature axis:** Jaccard between replicates of the same compound against replicates of
  different compounds. It has to exceed a 0.10 difference. Reference from the equivalent runs: 0.639
  against 0.166.
- **Null:** shuffle the compound → signature assignment 10,000 times and recompute the statistic.
- **Confounders discounted:** signature size (partial Spearman) and **same activity class** (0/1
  indicator; partial Spearman on both). If raw and partial disagree in sign, **the partial governs**.

## Main statistic and reading, fixed beforehand

**Spearman between the 66 Tanimoto values and the 66 Jaccard values** of consensus signatures (genes
`+` in ≥ 4 of the 6 replicates, the same cut as last time; no others are tried).

- **ρ > 0 and outside the null's 95 % CI** → the model reads **chemical structure**. With that, a
  screen of new compounds has a basis, and it is the most useful result this repository can give.
- **ρ inside the null**, with both controls passed → **the model does not read structure**: the
  Success 0.903 of identity is CID memory, and **compounds that were not in Tahoe-100M cannot be
  screened**. This time a conclusion is possible, because the chemical axis has range.
- **ρ < 0 and outside the null** → an anomaly; published and not interpreted without a mechanism.

**Secondary, informative and declared here:** the same ρ over the 6 pairs alone (within-pair Jaccard
against the typical between-pair Jaccard). It is the same question with n = 6; if the two disagree,
the main one governs.

## If the batch falls short

The queue order is **interleaved by replicate** (r0 of all 12, then r1…), so that a cut-off
leaves the 12 columns equally full. With **4 replicates** per compound the analysis is still valid,
lowering the consensus cut to **≥ 3 of 4**; with fewer than 4, it is not analysed.

## Output

`findings/chemistry-pairs.md`, script `chemistry_for_real.py` with the new folder as the argument.
Generation: `notebooks/chemistry_pairs_gpu.py` (to be written; a copy of `notebooks/identity_gpu.py`
with the list and the seal changed).
