# In human neurons, 170 of 184 perturbations have no reproducible response — but in K562, 185 of 236 do

> **Independent control, 6 Dec:** the Norman vector this finding uses passes the
> target-gene test in the activation direction (CRISPRa): 355 of 361 targets go up and their median
> percentile is 0.999 against 0.544 for a random gene (p = 2.9e-93).
> See `findings/control-activation-target.md`.

> **The result in one line.** CRISPRi lowers its target gene in **170 of 181** perturbations
> (p = 8.8e-38, the target lands at percentile 0.8 of its own experiment), but the response of **the
> rest of the transcriptome does not reproduce between two halves of the same cells**: median
> correlation **+0.002**. It is not that the measurement fails — it finds +0.83 in FRMD4A and +0.39
> in NTRK2 — it is that in the others there is nothing to find at this depth.
>
> **Consequence for the field**: in this data no model can be scored perturbation by perturbation,
> because **there is no reproducible specific signal to score against**. "It does not beat the mean
> change" largely describes the problem, not the model.

> **IMPORTANT CORRECTION THE SAME DAY — the scope of this is much narrower than what I wrote
>.** Repeating **the same analysis with the same script** over `NormanWeissman2019`
> (111,445 K562 cells, 236 CRISPRa perturbations) gives **the exact opposite**: median `r_tot`
> **+0.819** and median `r_esp` **+0.755**, with 236/236 positive. **And it is not the number of
> cells**: restricting both to perturbations of 100–250 cells, neurons give +0.003 and K562
> **+0.813**. So the sentence "on data like this no model can be scored" **does not hold in
> general**: it holds for **this neuron dataset**. New section at the end.

**6 Dec 2026.** Preregistration in `preregistrations/reproducibility-ceiling.md`,
written before computing any of this. Scripts `mean_change_ceiling.py` and
`control_knockdown_target.py`. Outputs in `findings/reproducibility-ceiling-output.txt`,
`findings/control-knockdown-target-output.txt` and `findings/reproducibility-ceiling-batches.txt`.
No GPU.

## Why this is measured

Four independent groups measured that CellGemma does not beat predicting the dataset's **mean
change**. It has always been measured by comparing models. The other half is missing: **how much
specific signal there is to win**, above the mean change and above the noise. That depends on no
model and can be measured with public data.

## The data

`TianKampmann2021_CRISPRi.h5ad` (scPerturb, Zenodo 13350497, CC BY 4.0): **32,300 human
iPSC-derived neurons**, 184 CRISPRi perturbations with a median of 165 cells each, and 437
non-targeting control cells. Normalisation `log1p(1e4·x/ncounts)`, 19,326 genes detected in more
than 0.1 % of cells. These are the same cohorts `raphaelhauser/cellgemma-brain` used.

## The design

The cells of each group — **control included** — are split into two random halves (seed 0), and
everything is estimated twice independently:

- **`r_tot` = corr(d_p^A, d_p^B)**: how much of perturbation p's response is reproducible.
- **`r_esp`**: the same after removing from both sides the mean change of the **other 183**
  (leave-one-out, so it does not predict itself).

The preregistration set `r_tot` as a **gate**: if its median does not reach 0.15, `r_esp` is not
interpreted.

## 1. The validity control: the data is alive

| | median delta | median percentile within its own experiment | goes down in |
|---|---|---|---|
| **the target gene** | **−0.0843** | **0.8** | **170/181** (p = 8.8e-38) |
| a random gene (control) | +0.0000 | 56.3 | 49/181 |

**And the same script detects the opposite sign where it should** (added, with the Norman
data already downloaded): in `NormanWeissman2019`, which is **CRISPRa** — activation, not silencing
— the target gene **goes up** in **100 of 102** single perturbations, with median delta **+0.3142**
and **percentile 100.0**, i.e. it is the gene that rises most in its own experiment. A random gene
stays at 61.3. Same function, same thresholds, opposite sign: the validity control is not a fluke
of Tian's data. (`findings/control-target-norman-output.txt`.)

The silenced gene lands among the most downregulated of its own experiment, and an arbitrary gene
stays in the middle. The strongest: ATP1A3 −0.70, KIFAP3 −0.67, MAPT −0.67, SOD1 −0.58,
CASP3 −0.56. **The experiment worked.** Whatever comes next cannot be blamed on bad data.

## 2. The gate closes: the global response does not reproduce

    r_tot: median +0.002 · >0 in 100/184 (chance would give 92) · min −0.205 · max +0.831

**By the preregistered criterion, `r_esp` is not interpreted.** (It is reported anyway: median
+0.009, positive in 113/184, sign test p = 0.0024 — a real but minuscule effect, and with the
crossed null at −0.003 ± 0.060 most perturbations are inside the noise.)

**The attempt to break the negative** (done after seeing it, labelled as subsequent): if the problem
were that 19,326 genes dilute it with noise, reproducibility should rise among the **best-measured
genes**. It does not:

| genes (the most expressed) | 200 | 500 | 1,000 | 2,000 | 5,000 | 10,000 | 19,326 |
|---|---|---|---|---|---|---|---|
| median `r_tot` | +0.008 | +0.010 | +0.013 | +0.012 | +0.012 | +0.007 | +0.002 |

And **there is no dose-response**: splitting by the strength of the knockdown at the target, the
strong ones (median |delta| 0.267) give median `r_tot` **−0.001**, the same as the weak ones.
Silencing the gene harder does not produce a more reproducible global response.

*Anticipated objection, answered*: a split-half `r` underestimates the reliability of the whole
dataset. The Spearman-Brown correction, `2r/(1+r)`, takes +0.002 to +0.004. It changes nothing.

## 3. But the measurement does work, and that is what makes this a result

If `r_tot` were ~0 for **all** of them, the suspicion would be that the statistic does not measure.
It is not so:

| perturbation | `r_tot` | `r_esp` | cells | batches |
|---|---|---|---|---|
| **FRMD4A** | **+0.831** | +0.887 | 241 | 65 / 57 / 57 / 62 |
| **NTRK2** | +0.319 | +0.388 | 178 | 46 / 34 / 43 / 55 |
| EEF2 | +0.137 | +0.204 | 194 | 55 / 45 / 37 / 57 |
| PRNP | +0.120 | +0.183 | 137 | — |

**They are not batch effects**: FRMD4A and NTRK2 are spread across the four batches in nearly equal
parts, like the control. When a perturbation really moves the transcriptome, this measurement sees
it, and sees it enormous. **14 of 184 pass the 95th percentile of the crossed null.**

Compare with what `cellgemma-brain` measured in its 24 cohorts: **151 of 513 targets with a
measurable response**. Here, with a reproducibility criterion instead of a magnitude one, it is **14
of 184**. The order of magnitude of the problem is the same and here it is measured with public
data.

## What this says, and what it does not

**It says** that in the most used human-neuron perturbation dataset, at ~165 cells per perturbation,
the **specific and reproducible** part of a perturbation is indistinguishable from zero for 92 % of
them, while the target knockdown is unmistakable. A benchmark built on that **cannot separate a good
model from one that always predicts the mean**: not because the models are equal, but because the
right answer they are asked to get is mostly sampling noise.

**It does not say** there is no biology: there is, and in the target gene it is overwhelmingly
clear. It says that **the whole transcriptome, at this depth and with this number of cells, does not
resolve it**. With 10 or 100 times more cells per perturbation the result could be different, and
that is checkable.

**It does not measure CellGemma.** It measures the problem. But it changes how "does not beat the
mean change" should be read: part of that tie is that, in this data, **there is nowhere to win**.

**It does not extrapolate** to drugs or other tissues: it is CRISPRi in iPSC neurons. In
Tahoe-100M, with tens of thousands of cells per compound, the sum could come out differently — and
that is the obvious check still pending.

## The same in K562 (Norman 2019): exactly the opposite — section of 6 Dec

With `NormanWeissman2019_filtered.h5ad` already downloaded to validate the pipeline
(`findings/validate-pipeline-norman.md`), repeating this cost one command. **Same script, same
seed, same filter.**

| | **Tian, iPSC neurons, CRISPRi** | **Norman, K562, CRISPRa** |
|---|---|---|
| cells | 32,300 | 111,445 |
| perturbations | 184 | 236 |
| cells per perturbation (median) | 165 | 352 |
| **median `r_tot`** | **+0.002** | **+0.819** |
| **median `r_esp`** | **+0.009** | **+0.755** |
| `r_esp` > 0 | 113/184 | **236/236** |
| above the crossed null | 14/184 | **185/236** |
| similarity to the mean change, r(d_p, m) | −0.008 | +0.629 |

**And it is not the number of cells.** Restricting both to perturbations of **100 to 250 cells**:

| | n | median cells | `r_tot` | `r_esp` |
|---|---|---|---|---|
| Tian, neurons | 164 | 161 | **+0.003** | +0.010 |
| Norman, K562 | 47 | 191 | **+0.813** | +0.654 |

In Norman, even the band with **fewer than 120 cells** gives `r_tot` +0.746. In Tian, the band with
**more** cells (up to 375) gives +0.001. The difference is three orders of magnitude at equal sample
size.

**What has to be said, then:**

- The correct claim is not "single-cell perturbation data has no specific signal". In K562 it has,
  and plenty.
- The correct claim is: **in this human iPSC-neuron dataset, with CRISPRi on neurodegeneration
  genes, there is none** — while the target knockdown is unmistakable (170/181). Either
  post-mitotic neurons respond little to these knockdowns, or the effect is in few genes and does
  not show in the transcriptome, or CRISPRi in neurons is weaker than CRISPRa in a dividing line.
- **And that is exactly the tissue where CellGemma is missing a decoder.** What began as a defence
  of the model ("the problem has no signal") becomes an aggravating factor in the specific case of
  neurology: not only is there no neural decoder, but **the public data one would be trained on
  has, perturbation by perturbation, far less signal than the cell-line data**.

What cannot be separated with these two datasets: CRISPRi against CRISPRa, neuron against dividing
line, and neurodegeneration genes against transcription factors chosen for their effect. Three
differences at once.

Output: `findings/reproducibility-ceiling-norman-output.txt` and
`findings/ceiling-tian-vs-norman.txt`.

## Sequencing depth does not explain it — section of 7 Dec, cold review

The preregistration left open the most obvious objection to "in neurons there is no reproducible
response": that the neurons were sequenced more shallowly than the K562 cells, and what is being
measured is depth and not biology. **Measured and ruled out**
(`control_ceiling_depth.py`):

| | cells | counts/cell (median) | genes detected (median) |
|---|---|---|---|
| Tian 2021, iPSC neurons | 32,300 | 13,609 | 4,521 |
| Norman 2019, K562 | 111,445 | 13,855 | 3,233 |

Depth ratio **1.02×**, and the neurons detect **more** genes per cell than the K562 cells, not
fewer. The only axis where K562 wins is the number of cells (3.4×), which is an argument about power
in K562's favour, not about depth; it is in "What this says, and what it does not". **The objection
closes: the difference is not technical in this direction.**

## Reproduce

    python -I scripts/mean_change_ceiling.py third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad
    python -I scripts/control_knockdown_target.py third_party_data/scperturb_tian/TianKampmann2021_CRISPRi.h5ad

Two minutes each, CPU only, with `h5py` and `numpy`. The file is downloaded from Zenodo (CC BY 4.0);
the command is in `findings/brain-decoder.md`.
