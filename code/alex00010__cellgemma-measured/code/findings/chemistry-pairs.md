> **⚠ RETRACTED 7 Dec 2026. Read [`chemistry-without-literature.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/chemistry-without-literature.md) instead.**
> The +0.382 below had **54 % power**, and the preregistered replication over 24 compounds (144
> runs, list sealed beforehand) gave **ρ = +0.093, inside its own null (p = 0.382)**. By the
> criterion written before anything was generated, **the chemistry headline is withdrawn**. This
> file is kept as the record of what was believed for 24 hours, and of why a ρ of 0.38 with 12
> independent units is not a result.

# Does it read chemical structure? With close pairs, yes — it comes out positive

**Measured 6 Dec 2026**, with `chemistry_pairs.py` over the 72 bf16 runs
(`results/chemistry_bf16/chemistry/`, 12 CIDs × 6 replicates, tahoe, bf16, turn wrapper, 1,024
tokens, temp 0.7). Preregistration: `preregistrations/chemistry-pairs.md`, **untouched**. List
seal `47598cef…4f2fabdb`: matches. All 72 runs are usable (none degenerate).

## The two controls

| control | asks for | result |
|---|---|---|
| signature axis: Jaccard same compound vs different | difference > 0.10 | **0.604 vs 0.051 (+0.554)** |
| chemical axis: Tanimoto within pair vs between pairs | that there be range | **0.697 vs 0.110** (max between 0.197) |

## The main statistic

**Spearman(Tanimoto, Jaccard of consensus signatures) = +0.382** over 66 pairs. Null of 10,000
shuffles: median −0.024, **95 % CI −0.233 to +0.353, p = 0.019**.

**Each partial against its own null** (`control_partial_nulls.py`, 10,000 shuffles; the
preregistration fixed only the raw null, and a partial is not distributed the same way):

| statistic | ρ | 95 % CI of its null | p |
|---|---|---|---|
| raw | **+0.382** | −0.233 to +0.353 | 0.019 |
| minus signature size | +0.415 | −0.277 to +0.288 | 0.0034 |
| minus activity class | +0.395 | −0.243 to +0.365 | 0.018 |
| minus both | +0.419 | −0.287 to +0.287 | 0.0044 |
| minus CID proximity | +0.401 | −0.236 to +0.363 | 0.017 |
| minus proximity to training | **+0.293** | −0.210 to +0.269 | 0.022 |
| **minus all four at once** | **+0.338** | −0.250 to +0.270 | **0.0094** |

All seven fall outside their null. The attack that bites hardest is proximity to training, which
takes ρ from 0.382 to 0.293 without knocking it down. Raw and partials share the sign, so the raw
one governs.

**Method fix, made mid-analysis:** `chemistry_for_real.py`'s `spearman` broke ties by array
position instead of averaging ranks. It makes no difference in the raw statistic (2 ties out of
66: +0.3812 vs +0.3822), but `signature size` is integers with many ties, and that partial moved
from +0.365 to +0.415 depending on the order. Fixed in `chemistry_pairs.py` and
`control_partial_nulls.py`, not just in this report. The numbers above are the corrected ones.
**Reading the preregistration: ρ positive and outside the null → the model reads chemical
structure, and a screen over novel compounds has a basis.** It is this repository's first result
in that direction, and the first attempt (10 disparate compounds, ρ = −0.068) does not contradict
it: that one had no chemical range.

## Secondary (n = 6, informative)

| pair | Tanimoto | Jaccard within | typical between | excess |
|---|---|---|---|---|
| A1 | 0.968 | 0.061 | 0.027 | +0.034 |
| A2 | 0.821 | 0.549 | 0.068 | +0.481 |
| A3 | 0.820 | 0.826 | 0.059 | +0.767 |
| I1 | 0.573 | 0.112 | 0.092 | +0.020 |
| I2 | 0.556 | 0.013 | 0.057 | −0.045 |
| M1 | 0.569 | 0.215 | 0.020 | +0.194 |

Spearman(Tanimoto, excess) = +0.486, same sign as the main statistic.

## None of the 12 was in the training set, and that breaks the preregistration's dichotomy

The preregistration framed the alternative as "reads the SMILES **or** remembers that compound
from Tahoe-100M". Checked afterwards (`control_were_in_tahoe.py`, against the 379 drugs in
`metadata/drug_metadata.parquet` of `tahoebio/Tahoe-100M`, CC0):

> **None of the 12 compounds is in Tahoe-100M. Not one.** The closest to anything in training
> reaches Tanimoto 0.424 (M1's, against mebendazole); the rest, 0.20–0.39. **Nor is any of the 10
> from the identity study** (Success 0.903).

Two consequences, and the second is uncomfortable:

1. **Good:** today's ρ is already over compounds **the model never saw being perturbed**, which
   was exactly the experiment that seemed to be missing. And identity's 0.903 was not recall of
   Tahoe perturbation data either.
2. **Bad:** the "remembers the Tahoe-100M CID" branch **was never available**, so the
   preregistration was not opposing two live hypotheses. Had ρ landed inside the null, the written
   reading ("it is CID memory") would have been just as wrong. The design was weaker than its
   author — me — thought.

A third hypothesis this design does **not** separate stays alive: **recognising the molecule from
pretraining text** (PubChem is on the web; A3 is prochlorperazine, a well-known antipsychotic)
rather than computing from structure. Separating it would need molecules with no textual presence,
which is another experiment.

**How much that bites, measured** (`control_close_to_training.py`): the two pairs that share
most signature, A3 (0.826) and M1 (0.215), are also the two closest to training (0.38 and 0.42
against 0.20–0.24 for the other four). Over the 6 pairs,
Spearman(proximity to training, Jaccard within) = **+0.543**, above Tanimoto's +0.486. With n = 6
neither means anything alone, but discounting proximity over the 66 pairs leaves ρ at +0.293
(still outside its null, p = 0.022).

## A confounder the preregistration did not foresee, and which does not hold

PubChem CIDs are assigned in blocks: two similar molecules deposited together get neighbouring
CIDs (A2 are 46902717 and 46902726, nine apart; I1, 671). If the model remembered the CID,
numerical proximity could produce similar signatures **without reading any chemistry**, and then
this design would not separate the two hypotheses. Measured post hoc
(`control_neighbouring_cid.py`), it does not happen:

| | ρ |
|---|---|
| CID proximity vs Jaccard | **−0.033** |
| CID proximity vs Tanimoto | +0.182 |
| Tanimoto vs Jaccard, minus CID proximity | **+0.402** |
| CID proximity vs Jaccard, minus Tanimoto | −0.120 |

CID proximity does not predict signature similarity, and discounting it leaves the result
unchanged. Stated here because it is post-hoc, not preregistered.

## What trims the headline (not preregistered; said so nobody finds it later)

1. **A3 is the same drug in two salts**: 5462338 is prochlorperazine with two butenedioic acids
   (maleate or fumarate; the SMILES gives no stereo) and 4917 is prochlorperazine base. Only the
   counter-ion lowers the 0.82 Tanimoto. Its Jaccard of 0.826 is "same active ingredient", not
   "similar chemistry". Even so, dropping A3 entirely does **not** sink the result (ρ = +0.425
   without its two compounds).
2. **The most similar pair, A1 (0.968, one-carbon homologues), barely shares signature (0.061).**
   If the model read the SMILES finely, A1 should be the best pair. It is not.
3. Leaving out one pair at a time (`control_drop_one_pair.py`), ρ runs from **+0.209 (without
   A1) to +0.489 (without I2)**: positive in all six cases, but dropping A1 halves it. Dropping
   only the within-pair row, it moves between +0.355 and +0.421. With 45 pairs no null was
   computed for each.
4. 60 of the 66 pairs are disparate compounds (Tanimoto 0.04–0.20): much of the ρ comes from
   ordering small similarities, not from the pairs.

**What can be said:** the signature CellGemma writes tracks chemical similarity more than chance
would give (ρ = +0.382, p = 0.019) **in compounds that were not in its perturbation training**,
and it survives all four discounts at once (+0.338, p = 0.0094).

**What cannot:** that this suffices to screen. The ordering is coarse (the closest pair, A1 at
Tanimoto 0.968, shares 0.061), the strongest example is the same drug with and without a
counter-ion, and what the pairs share tracks proximity to training as much as similarity to each
other. A screen over novel molecules is not demonstrated here; what is demonstrated is that this
is not memory of the perturbations it saw.

Number for `README.md` once approved: "ρ = +0.382, p = 0.019, 12 compounds in 6 pairs, **none in
Tahoe-100M**".

## The scripts behind this report

| what it supports | script |
|---|---|
| main statistic, controls and secondary | `chemistry_pairs.py` |
| each partial's own null | `control_partial_nulls.py` |
| none of the 22 compounds is in Tahoe-100M | `control_were_in_tahoe.py` |
| proximity to training does not explain it | `control_close_to_training.py` |
| nor does CID proximity | `control_neighbouring_cid.py` |
| 11 of 12 have no name; the ρ over those 55 pairs | `control_textual_presence.py`, `pubchem_names.py` |
| dropping a whole pair does not knock it down | `control_drop_one_pair.py` |
| power was 54 %, and why a replication was needed | `chemistry_power.py` |
| average-rank ties, shared by all of the above | `average_ranks.py` |
