# Gene spaces and "essential" — what the words mean here

Three different things have been called "the genes" in this project, and two
different things have been called "essential". Both conflations cost us
real time, so this file fixes the vocabulary and inventories what we hold.

## Three gene spaces, never the same set

**1. Readout space** — which genes are *measured* in a dataset.

| dataset | readout genes | ∩ challenge panel |
|---|---|---|
| challenge panel | 18,533 | — |
| DepMap (gene effect) | 18,531 | 17,533 |
| RPE1 bulk | 8,748 | 8,260 |
| K562 essential bulk | 8,561 | 7,940 |
| **K562 gwps bulk** | **8,246** | **7,681** |
| STATE's ST-SE eval | 2,000 | unknown (var carries no names) |

**2. Perturbation space** — which genes were *knocked down*.

| dataset | perturbed genes | ∩ the 300 targets |
|---|---|---|
| **K562 gwps** | **9,787** | **269** |
| K562 essential | 2,021 | 0 |
| RPE1 essential | 2,203 | 0 |
| challenge | 300 | 300 |

**3. Feature space** — what describes a gene to a model: curated set
membership (~11,000 binary columns), DepMap (5), signed network SVD (150),
two scalars. Unrelated to either of the above.

**Why the distinction is load-bearing.** A lookup needs the target in the
pool's *perturbation* space, and it can only fill the intersection of the
pool's *readout* space with the challenge's. Those are different constraints
and they failed differently: the essential screens have the right readout
coverage (7,940 of 18,533) and **zero** perturbation coverage of the targets.

## What the lookup can and cannot fill

Context A has 9,929 genes above 0.05 CP10k. Of those:

- **7,094 (71.4%)** are in the gwps readout space → predicted;
- 2,835 expressed genes are not → emitted unchanged from control.

But the uncovered genes are mostly lowly expressed: the gwps space carries
**86.3%** of the context's total control expression. So a quarter of the
expressed transcriptome gets no prediction while an eighth of the expression
mass does.

The 31 targets with no gwps measurement, which fall back to the model:
ABCD1 ANKRD52 CAPRIN2 DLAT EPHB2 HEATR6 KIF21B MAPK7 MLKL NICN1 PARP3 PBLD
PDK3 PHF11 PHF19 PSMB9 RAB11FIP5 SEMA4F SLC44A1 SNN SOCS5 SPATA20 TAF4
TBC1D19 TDRD7 TESK2 TMEM104 TMEM79 TTBK2 TXNDC16 ZC2HC1A.

## "Essential" means three things

1. **A screen's name.** Replogle's "essential" screens target a preselected
   list of ~2,000 common-essential genes. That is a curation decision made
   before any measurement in that experiment.
2. **A DepMap Chronos score.** Continuous, per gene per line; "common
   essential" conventionally means mean effect below about −0.5.
3. **Dropout in the screen itself.** Fewer cells recovered per perturbation —
   what we used as the "cells recovered" feature.

These do not coincide, and the gap is the whole story of Stage 15/16:

| gene set | DepMap mean effect, median | fraction below −0.5 |
|---|---|---|
| challenge targets | **+0.099** | **0.00** |
| RPE1 screen | −0.637 | 0.58 |
| K562 essential screen | (same design) | — |
| gwps pool | +0.072 | 0.14 |

Everything validated on RPE1 was validated on sense-1 essential genes, which
are also sense-2 essential. The challenge's targets are neither. The arrest
direction, which is gated on sense-2 essentiality, therefore doubles DE overlap
on RPE1 and does nearly nothing on the population we actually face.

## What we hold

| asset | shape | note |
|---|---|---|
| K562 gwps | 9,787 perts × 8,246 genes (bulk) | the workhorse; single-cell exists at 39 GB, unused |
| K562 essential | 2,021 × 8,561, single-cell 310k cells | wrong perturbation population for this task |
| RPE1 essential | 2,203 × 8,748, single-cell 248k cells | the only p53-competent line we have |
| DepMap 26Q1 | 18,531 genes × 1,208 lines | gene effect only |
| curated sets | Reactome, KEGG, WikiPathways, CORUM/hu.MAP, 7 MSigDB collections | |
| challenge controls | 18,400 cells × 18,533 genes × 3 contexts | the only data about the target lines |

## What would actually change the result, in order

1. **Genome-wide perturbation screens in a second and third cell line.** We
   have genome-wide coverage in exactly one line. Every cross-line quantity —
   the transfer scale (0.333), the profile correlation (0.121), the arrest
   direction — was estimated between a genome-wide screen and an
   *essential-gene* screen, i.e. on the wrong gene population, and then applied
   to non-essential targets. With genome-wide in two lines we could fit the
   transfer function where it is used.
2. **Readout coverage of the challenge panel.** 2,835 expressed genes per
   context are currently emitted unchanged. Any pool with a wider readout
   space directly converts into prediction.
3. **Checkpoint status of the three contexts**, or anything that measures how
   much they arrest. We infer it from p53-target expression in control cells,
   which is indirect; contexts B and C look competent, A does not.
4. **Single-cell gwps**, for the cell-level distribution rather than a Poisson
   fiction around a mean (roadmap B8).
5. **Replicates inside the pool**, to get a per-gene reliability and shrink
   unreliable genes rather than applying one global scale.
6. **Other perturbation atlases** (Tahoe and similar) — more lines and more
   chemistry, but different modality; value unmeasured.

## What is measurably *not* the bottleneck

More curated networks (the signed-network feature block contributes nothing:
r 0.06 against membership's 0.63), and bigger models (STATE's zero-shot is at
chance on the one p53-competent line we can test).
