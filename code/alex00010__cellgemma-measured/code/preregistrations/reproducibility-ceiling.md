# Preregistration — how much of a perturbation is the mean change, in real human neurons?

**Written 6 Dec 2026 at 04:02 (clock checked), before computing any of this.** The data were already
downloaded (used at 03:40 for the brain vector), but **none of the quantities here has been looked
at**: the per-perturbation split has not been touched.

## Where the question comes from

The field's most repeated result about CellGemma — four independent groups, 5 Dec — is that it
**does not beat predicting the dataset's mean change**. That has always been measured by comparing
models. What has not been measured, as far as I know, is the other half: **how much
perturbation-specific signal there is to win**, above the mean change and above the noise.

If in real data the specific, reproducible part of a perturbation is close to nil, then "it does not
beat the mean change" stops being a defect of the model and becomes a property of the problem, and
that has to be said. If there is plenty of specific signal, the reproach to the model stands whole.
Both answers are publishable and I do not know which will come out.

## Data

The same as the brain vector's: `TianKampmann2021_CRISPRi.h5ad` (scPerturb, CC BY 4.0), 32,300 human
iPSC neurons, **184 CRISPRi perturbations** + 437 non-targeting control cells, median 165 cells per
perturbation. Normalisation `log1p(1e4·x/ncounts)`, and the main gene filter of the previous
preregistration: detected in > 0.1 % of cells → 19,326 genes.

## The split

For each perturbation p, its delta is `d_p = mean_p − mean_control`, and we write

    d_p = m + s_p + noise

where **m** is the global mean change (the mean of the other 183, *leaving p out*, so it does not
predict itself) and **s_p** is what is specific to that perturbation.

**Each group's cells, the control included, are split into two halves at random (seed 0)**, and
everything is estimated twice, A and B, independently. So:

- **`r_tot` = correlation between `d_p^A` and `d_p^B`**: how much of p's response is reproducible,
  specific or not. **This is the positive control for all of it**: if `r_tot` does not separate from
  0, there is nothing measurable in these data and no other figure means anything.
- **`r_esp` = correlation between `d_p^A − m^A` and `d_p^B − m^B`**: the same **after removing the
  mean change from both sides**. It is the reproducible specific part.

Main: Pearson over the 19,326 genes. Secondary: Spearman. Unit: the perturbation (184).

## The criterion, written beforehand

> **If the median `r_esp` over the 184 perturbations is ≥ 0.10 and positive in more than 60 % of
> them (sign test p < 0.05), there is reproducible specific signal**: the mean change is not the
> ceiling and the reproach to the model stands whole.
>
> **If the median `r_esp` is < 0.05 or does not separate from 0, the reproducible specific part is
> negligible in these data**, and then "it does not beat the mean change" describes mostly the
> problem, not the model. It will be said in those words.
>
> **Between 0.05 and 0.10, or with a low `r_tot`: it does not decide**, and that is what is said.

**And the check that the criterion can answer at all, which is where I failed three times last
night:** `r_tot` has to come out clearly positive. If the median `r_tot` is < 0.15, there is not
enough resolution and the `r_esp` result is **not interpreted**; it is reported as "not measurable
with 165 cells per perturbation". This is looked at **before** `r_esp`.

## Added controls

1. **Cross-pairing null**: `r` between `d_p^A − m^A` and `d_q^B − m^B` with q ≠ p (50 random pairs).
   It gives the noise plus whatever shared structure is left. `r_esp` has to be read against that
   null, not against 0.
2. **Size dependence**: `r_tot` and `r_esp` against the perturbation's cell count. If the whole
   effect lives in the large perturbations, it is resolution, and that is said.
3. **How many perturbations respond**: fraction with `r_tot` above the cross null.
   `cellgemma-brain` measured that only 151 of 513 targets had a measurable response; this is the
   same count on different data, and the two are compared.

## What this does NOT decide

- It does not measure CellGemma. It measures **the problem**: how much signal there is. The model
  does not enter here.
- It is one tissue (iPSC neurons) and one kind of perturbation (CRISPRi). It is not extrapolated to
  drugs or to other tissues without repeating it.
- A low `r_esp` may be lack of sequencing depth, not absence of biology. Hence `r_tot` is reported
  beside it, along with the size dependence.

Run once. Script: `mean_change_ceiling.py`.
