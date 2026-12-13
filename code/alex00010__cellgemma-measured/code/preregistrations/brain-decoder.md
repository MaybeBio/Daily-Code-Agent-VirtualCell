# Preregistration — does the neural information not exist, or does the decoder not exist?

**Written 6 Dec 2026 at 03:26 (clock checked with `date`), before opening the file and before
computing a single number.** The data download was launched at 03:25; nobody has read any matrix yet.

## The question, and why it is not rhetorical

The report [`findings/neurology-table.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/neurology-table.md) concluded that for asking
about brain the bottleneck is **not** the 1,000-gene window (with an HPA neuron baseline, SNAP25,
GFAP, AQP4, PLP1 and MBP all enter) but that **the number comes from a decoder that knows nothing
about brain**: the 13 the model ships are cell lines and LINCS, and the |mean_delta_global| percentile
of 16 neural markers passes 62 in none of them (dong 11 … l1000 62), against the 74–92 each decoder
gets with the markers of **its own** tissue.

There I wrote the falsifiable prediction, and it is dated before these data:

> **A brain-trained decoder would have to push the neural markers above the 90th percentile**, as
> k562 does for erythroid ones.

What was missing was checking whether that brain vector **can be built**, because until now the "no"
was an inference ("Google did not publish that decoder") and not a measurement. A
`mean_delta_global` is not a trained model: it is a per-gene average of the change the perturbations
produce. If there are public perturbation data in human neural cells, it can be computed and put
through **the same** percentile measure.

## The data, chosen before looking at them

**scPerturb** (Peidli et al.), Zenodo 13350497, licence **CC BY 4.0** checked in the API:

- **Main: `TianKampmann2021_CRISPRi.h5ad`** (276 MB, 185 perturbations), CROP-seq in human
  iPSC-derived neurons.
- Fallbacks, if the main one is unusable for a written reason:
  `TianKampmann2021_CRISPRa.h5ad` (101), `TianKampmann2019_day7neuron.h5ad` (27),
  `TianKampmann2019_iPSC.h5ad` (27).

These are the same Tian & Kampmann data that `raphaelhauser/cellgemma-brain` cites in its cohort
table, so no new source is being invented.

## How the vector is computed

1. **Normalisation, which has to match the model's.** The cells the model ships come normalised
   (tahoe max 2.0, sum 1,266; k562 max 5.7, sum 4,323: not integers), consistent with **log1p of
   counts per 10,000**. That is what is used: `log1p(1e4 * x / cell sum)`. It is checked first that
   the input matrix is raw counts, and if it is not, that is stated and adapted to, in writing.
2. **Control**: the cells whose target gene is a non-targeting control gene (the labels scPerturb
   uses for that, e.g. `control`), read from `adata.obs`.
3. For each perturbation p: `delta_g(p) = mean_g(cells of p) − mean_g(control)`.
4. **`mean_delta_global_g` = mean of `delta_g(p)` over the perturbations.** Signed, like the model's,
   whose mean is +0.0026 with sd 0.0267.

**Averaging decision, fixed here because it is the trap of the whole thing:** `cellgemma-brain`
measured that only 151 of 513 targets had a measurable response, and if most of them do nothing the
mean dilutes towards zero.

> **Main: ALL perturbations are averaged**, unfiltered, because that is how a `mean_delta_global` is
> built and because filtering by effect after seeing it is choosing the result.
>
> **Secondary, labelled as such and with no power to decide: only the perturbations with a
> response**, defined before looking as those whose L2 norm of `delta` is above the median of the
> 185. If the main one fails and the secondary passes, that is said exactly so, and the secondary is
> not presented as the result.

## The measure, which already exists

`decoder_coverage.percentil()`, untouched: |delta| percentile of the 16 markers in
`MARCADORES` within the vector's own distribution, and the median of those 16 percentiles. Same
genes, same function, same 13 decoders for comparison.

## The criterion

> **If the 16 neural markers come out at a median percentile > 90, the neural information EXISTS in
> public data and the bottleneck is only that Google did not publish that decoder.** Then
> neurology's "no" is an engineering no, not a biological one.
>
> **If they do not pass ~62 (the ceiling of the current 13 decoders), the "no" is demonstrated
> instead of inferred**: not even with perturbation data in human neurons are neural markers
> distinguishable from any other gene, and the idea is closed.
>
> **Intermediate zone (62–90): it decides nothing**, and that is what is said.

## Controls, because without them this measures nothing

1. **Mandatory positive control.** If the brain vector does not raise the neural markers, it has to
   be ruled out that the vector is badly built. A k562 vector from public K562 data would be computed
   with **the same pipeline** **only if needed**; the control that is always done is cheaper and more
   direct: the neural markers have to rise **more in this vector than in the model's 13**, and the
   erythroid markers of `CONTROLES['k562']` have to **fall** in the brain vector relative to what
   they are worth in the k562 decoder (92.2). If the erythroid ones rise too, the vector is not
   specific and the measure is worthless.
2. **Scale.** The brain vector's median |delta| is reported. If it is two orders of magnitude outside
   the single-cell decoders' range (0.0005–0.0067), it is the `l1000` artefact again and the
   percentile is the only comparable thing, not the value.
3. **Coverage.** How many of the 16 markers are in the vector. An absent marker does not count as a
   low percentile.

## The three risks, said in advance

1. **iPSC neurons are not an adult brain**, and a CRISPRi is not a drug. What is built is "mean
   response of iPSC neurons to silencing genes", comparable to the `norman`/`replogle` decoders, not
   to `tahoe`. That limits what can be concluded upwards (a positive result does not license saying
   "CellGemma is useful for neurology"), not downwards.
2. **Dilution by perturbations with no effect**, handled above with the averaging decision.
3. **The normalisation**, handled above. If it does not match, the percentile is not comparable.

## What this does NOT decide

- **It does not say CellGemma is right about brain.** The percentile measures whether the prior
  carries information about those genes, not whether the direction of change is correct. That is
  still measured against the literature and is still not done for brain.
- **It does not build a decoder.** A `mean_delta_global` is the part of the decoder that carries
  per-gene information, but the 2,699-parameter network is still blind to the gene
  ([`findings/decoder-blind-to-the-gene.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/decoder-blind-to-the-gene.md)), so even with
  the right vector the final number would not depend on the gene beyond its rank in the list.
- **It changes nothing already measured.** If it comes out positive, what changes is the verdict on
  the idea's *future*, not the neurology table.

## When and how many times

Once, as soon as the file is downloaded. Nothing in this preregistration is touched after seeing a
number; whatever comes later is dated and labelled as later.

## Appendix, 6 Dec at 03:32: the file's plumbing, fixed before computing a percentile

The h5ad opened (`--inspect`, which computes nothing). What is inside forces two decisions that
**depend on no result** and are written here before being touched:

- **32,300 cells × 33,538 genes, X in CSC, 143.1 M non-zero values, and they are raw counts**
  (values 1, 2, 3…, maximum 15 per entry). So the preregistration's normalisation applies as written.
  The per-cell total does not need recomputing: it is in `obs['ncounts']` (median 13,609, range
  506–82,442).
- **185 groups: 184 perturbations + `control` with 437 cells** (`obs['perturbation']`,
  `obs['nperts']` 0/1). All cells are `iPSC-induced neuron`, human, healthy, CRISPR, in 4 batches. So
  there is a non-targeting control of its own and none has to be invented.
- **Gene filter, decided here**: 27,045 of the 33,538 genes are detected in some cell, which would
  leave ~6,500 genes with delta exactly 0 inside the percentile distribution and falsify it. The cut
  used is **detected in more than 0.1 % of cells (> 33 cells) → 19,326 genes**, because it leaves a
  gene count comparable to the model's vectors (k562 18,238, tahoe 19,720), which is what it is
  compared against. **Since the cut is arbitrary, the other two are also reported** (all detected,
  27,045; and > 1 %, 14,401) as a sensitivity check, and if the three do not agree on the verdict it
  is said that the result depends on the filter.

None of this changes the criterion: median percentile of the 16 markers > 90 / ≤ 62 / intermediate.
