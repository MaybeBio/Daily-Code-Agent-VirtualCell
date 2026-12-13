# A brain `mean_delta_global` can be built — and building it knocks down the measurement meant to judge it

> **The result in two lines.** The brain vector **exists and is computed in two minutes of CPU**
> from public CC BY 4.0 data: that stops being a conjecture. But its neural percentile (79.5) **is
> exactly its expression percentile (79.6)**, and with expression controlled it drops to 65.6, which
> is the same as `tahoe` gets (66.7). By the preregistered criterion (> 90) it **does not decide**;
> from what was seen doing it, **the percentile measurement in the appendix of `neurology-table.md`
> mostly measures whether the gene is expressed in that tissue**, and what I said there has to be
> trimmed.

**6 Dec 2026.** Preregistration in `preregistrations/brain-decoder.md`, written before
opening the file. Scripts: `brain_decoder.py` and `brain_deflation.py`. Full outputs in
`findings/brain-decoder-output.txt`, `findings/brain-deflation-output.txt` and
`findings/brain-deflation-13-decoders.txt`. No GPU.

## The question

`findings/neurology-table.md` concluded that the obstacle to asking about brain is not the window of
1,000 genes — with a neuron baseline, SNAP25, GFAP, AQP4, PLP1, MBP all get in — but that **the
number comes out of a decoder that knows nothing about brain**: none of the 13 gets past percentile
62 with the neural markers, against the 74–92 each gets with its own tissue's. And I wrote down the
falsifiable prediction: *a decoder trained on brain would have to put the neural markers above
percentile 90*.

Until today that "the decoder is missing" was an **inference** ("Google did not publish a brain
one"). A `mean_delta_global` is not a trained model, it is a per-gene mean, so if there is public
perturbation data in human neurons it can be computed and put through the same measurement.

## The data and the vector

**scPerturb** (Peidli et al.), Zenodo 13350497, **CC BY 4.0**: `TianKampmann2021_CRISPRi.h5ad`, 289
MB, Tian & Kampmann's CROP-seq — the same cohorts `raphaelhauser/cellgemma-brain` cites.

**32,300 cells, all human `iPSC-induced neuron`, healthy, 184 CRISPRi perturbations + 437
non-targeting control cells**, 4 batches. Raw counts, normalised as the model does:
`log1p(1e4 · x / ncounts)`. Delta per perturbation against the control, and the mean of the 184.

Scale: **median |delta| 4.19e-03**, within the range of the single-cell decoders (0.0005–0.0067). It
is not `l1000`'s artefact, so the value itself is comparable, not only the percentile.

## What came out

| gene filter | genes | neural percentile (all) | (only responders) |
|---|---|---|---|
| **main, > 0.1 % of cells** | 19,326 | **79.5** (15/16 covered) | 73.4 |
| sensitivity, all detected | 27,045 | 74.1 (16/16) | 71.1 |
| sensitivity, > 1 % of cells | 14,401 | 82.6 (11/16) | 85.3 |

The verdict does not depend on the filter: all three fall in the 62–90 band, which the
preregistration declared **"does not decide"**. And the preregistered secondary (only the 92
perturbations with |delta| above the median) does not move it.

**The specificity control that does work:** K562's erythroid markers stay at percentile **38.0** in
this vector, against the 92.2 they get in the `k562` decoder. The vector does not raise everything:
it raises the neural and not the erythroid.

**And the gene-by-gene detail is biology:** NEFL 100, SNAP25 99, MAPT 97, SYN1 94, RBFOX3 93,
DLG4 87 — neuronal — against AQP4 21, GAD1 21, PLP1 23, MBP 47, OLIG2 48, and GFAP not detected at
all. These are iPSC excitatory neurons: astrocyte, oligodendrocyte and GABA interneuron **have to**
be at the bottom, and they are. (This was not preregistered; it came after and is labelled as such.)

## And here is where it breaks: the 79.5 is the expression percentile, not the perturbation one

The measurement uses |mean_delta_global|, and in log1p a highly expressed gene necessarily has
larger absolute deviations. The neural markers are **the most expressed genes in a neuron**. So it
had to be checked whether the 79.5 says anything about perturbations or only about expression.

- **Median |delta| percentile: 79.5. Median expression percentile: 79.6.** Equal.
- **Spearman |delta| vs expression over the 19,326 genes: +0.705.**
- **With the confounder controlled** (|delta| percentile **within each gene's expression decile**;
  null 50): the neural markers drop to **65.6**.

## The worst part: the confounder was in my positive control too, and partly invalidates it

If the measurement reads expression, K562's erythroid genes — the most expressed genes in K562 —
had to be inflated the same way. Checked with the control cells the model ships:

| | raw (what I published) | within its expression decile |
|---|---|---|
| k562, **own** markers (erythroid) | 92.2 | **66.3** |
| k562, neural markers | 25.2 | 38.0 |
| tahoe, **own** markers (A549) | 78.5 | **72.1** |
| tahoe, neural markers | 52.3 | **66.7** |
| **brain, neural markers** | **79.5** | **65.6** |

Spearman |delta| vs expression: +0.533 in k562, +0.571 in tahoe.

**Read together, this says three things, and two of them are against me:**

1. **The brain vector is indistinguishable from `tahoe` on the neural markers once expression is
   removed** (65.6 against 66.7). That is: I have not shown that bringing in neuron data adds neural
   information the model did not have.
2. **The "74–92 own against 11–62 neural" contrast I published is inflated by expression.** With the
   confounder controlled everything flattens to 38–72, and the separation between "its tissue" and
   "the neural" goes from ~40 points to ~0–28. The appendix's headline was stronger than the data.
3. **The only thing that does not move is k562's**: its neural markers are still the lowest of all
   (38.0), consistent with a leukaemia not transcribing neuron genes.

## The criterion, and why it was badly set

By the letter of the preregistration: **79.5 is in the 62–90 band, so it does not decide.** Said.

But the "> 90" criterion was also **badly calibrated, and by the same vice as twice more that
night: I did not check that the positive controls could meet it.** I set 90 by copying k562's 92.2,
when of the four own-tissue controls **only two exceed 90** — `tahoe` gets 78.5 and `jurkat` 74.2.
That is: I demanded of the brain vector a bar half my own references do not reach. With a calibrated
bar ("resemble what a decoder gets in its own tissue", 74–92), the 79.5 **meets it**. Both readings
are defensible and that is why the result cannot decide: **the problem is not the number, it is the
measurement.**

Third time that I fixed a criterion without first checking whether it could answer. That is the lesson I take, not the 79.5.

## What stands

1. **The brain vector can be built, and is built**: `results/mean_delta_global_brain.json`, 19,326
   genes, from public CC BY 4.0 data, in two minutes of CPU. That turns "the brain decoder is
   missing" from an inference into a checkable fact, and anyone can repeat it.
2. **Neurology's "no" did not rest on this measurement alone**, and so it does not change: it still
   stands that the decoder is blind to the gene (`findings/decoder-blind-to-the-gene.md`), that the
   number is 85–91 % the rank in the list and 1 % your cell (`findings/how-much-is-your-cell.md`; a
   split over a **counterfactual grid**, whose preregistered criterion is met in tahoe, interaction
   7.2 %, and **not in k562**, ~14 %, where only the delta-units statement holds — rank moves the
   number 17–23 times more than the cell, 7 Dec), and that four independent groups measured that the
   model does not beat the mean change. (⚠ **Corrected on 7 Dec:** there was a third leg here, "two
   runs of the same compound share 4 % of the genes". It fell on 6 Dec — the prompt went without the
   wrapper; properly formed it is **47 %**, `findings/reproducibility-with-the-wrapper.md` — so it
   does not count. The other two do, and the conclusion does not change.) What falls is **one leg of
   the explanation** ("it is that the decoder knows nothing about brain"), not the conclusion.
3. **What can no longer be said**: that the model's decoders "have no information" about the neural
   genes *because* their percentile is ~50. That percentile is largely the expression percentile of
   those genes in those cells. The defensible sentence is the descriptive one: in A549 and K562 the
   neural genes are barely expressed and their mean change is small, and that is almost the same
   thing said twice.

## Appendix, 6 Dec: the brain vector is a legitimate decoder

It was still to be checked that our way of building it is Google's. It is: redoing Norman & Weissman
2019's `mean_delta_global` with the same code from scPerturb's public data gives **ρ = +0.935** with
the `norman` that ships with the model — and the vector against itself, with half the perturbations,
gives +0.940. No room is left for a difference of method.
`findings/validate-pipeline-norman.md`.

Two consequences for this finding: the brain vector **is** comparable to the 13, and any decoder's
`mean_delta_global` **can be audited and redone** with numpy.

## Reproduce

    curl -sL -o TianKampmann2021_CRISPRi.h5ad \
      https://zenodo.org/api/records/13350497/files/TianKampmann2021_CRISPRi.h5ad/content
    python -I scripts/brain_decoder.py --inspect TianKampmann2021_CRISPRi.h5ad
    python -I scripts/brain_decoder.py TianKampmann2021_CRISPRi.h5ad
    python -I scripts/brain_deflation.py TianKampmann2021_CRISPRi.h5ad

The repo's only new dependency: `h5py`. Nothing in the data folder is executed; the path is passed
as an argument.
