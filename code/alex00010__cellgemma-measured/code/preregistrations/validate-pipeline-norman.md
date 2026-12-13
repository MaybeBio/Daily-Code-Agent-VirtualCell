# Preregistration — does our pipeline reproduce one of the model's `mean_delta_global`?

**Written 6 Dec 2026 at 04:10 (clock checked), with the file downloading and before opening it.**
None of this has been computed.

## The hole it plugs

We have built a brain `mean_delta_global` with our code and compared it with the model's 13
([`findings/are-the-decoders-alike.md`](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/are-the-decoders-alike.md)). That whole
comparison rests on an assumption that is **not checked**: that our way of building the vector —
`log1p(1e4·x/ncounts)`, mean per perturbation minus mean of the control, mean of the perturbations —
produces the same kind of object as theirs. If it did not, the brain vector correlating with none of
them could be a method artefact rather than a fact about biology.

**The check exists and is cheap**, because one of the 13 decoders is called `norman` and the Norman,
Weissman 2019 dataset is published in scPerturb (CC BY 4.0, 666 MB): the vector is rebuilt **with our
code, over the same data**, and compared with theirs.

## What is done

1. Download `NormanWeissman2019_filtered.h5ad` (Zenodo 13350497) into its own folder.
2. Build its vector with **exactly** `brain_decoder.medias_por_grupo`, without touching a
   line, and the same gene filter (> 0.1 % of cells).
3. Spearman against the 14 vectors (the model's 13 and our brain one), over common genes.

## The criterion, before the data

> **If our Norman vector correlates with the model's `norman` at Spearman ≥ +0.50 and that is also
> the HIGHEST of the 13, the pipeline reproduces theirs**, and the decoder report's comparison
> stands.
>
> **If it lands between +0.20 and +0.50, or correlates more with another than with `norman`, it
> reproduces it only in part**: it is reported that way and a warning is added to the two reports
> that depend on it.
>
> **If it lands below +0.20, our construction is NOT theirs**, and then the sentence "the brain
> vector resembles none of the 13" has to be withdrawn until we understand why, because it could be
> the method and not the tissue.

**The positive control, measured beforehand:** the model's `norman` correlates +0.51 with its `k562`
and +0.34 with `jurkat`, so a vector built over Norman's data **has** to resemble `norman` more than
`tahoe` or `sciplex` (±0.02). If our vector does not tell them apart, it measures nothing and the
criterion is not interpreted.

## What can go wrong, said in advance

- **Norman's labels are not single genes**: there are double perturbations (`A+B`) and the control
  label may be named differently. It will be inspected with the `--inspect` mode, which computes
  nothing, and which label was taken as the control will be written down **before** correlating.
- Google may have computed their vector **in their own normalisation** or over a subset of cells. An
  intermediate correlation would not prove we are wrong, only that it is not the same computation;
  that is why the 0.20–0.50 band is foreseen and nothing is forced into black or white.
- Norman is CRISPRa (activation) mixed with doubles; brain is CRISPRi. That does not affect this
  check, which is about method.

Run once.
