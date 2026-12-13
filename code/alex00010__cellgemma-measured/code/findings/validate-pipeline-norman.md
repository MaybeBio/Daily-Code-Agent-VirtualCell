# Our code reconstructs one of CellGemma's decoders with ρ = +0.935

> **Independent control, 6 Dec:** the Norman vector this finding uses passes the
> target-gene test in the activation direction (CRISPRa): 355 of 361 targets go up and their median
> percentile is 0.999 against 0.544 for a random gene (p = 2.9e-93).
> See `findings/control-activation-target.md`.

> **The result.** Reconstructing the `mean_delta_global` of Norman & Weissman 2019 **with our code
> and from the public data** gives a vector that correlates **+0.935** (Spearman) with the one Google
> ships with the model under the name `norman`. The second most similar is `k562` (+0.542, same cell
> line, different screen) and the last is `tahoe` (−0.114).
>
> **What it validates:** that CellGemma's `mean_delta_global` **is exactly what it looks like** — the
> per-gene mean of each perturbation's change against the control, in `log1p(CP10K)` — and that our
> pipeline produces the same class of object. With that, the brain vector we built is a legitimate
> decoder number 14, and everything resting on it stands.

**6 Dec 2026.** Preregistration in `preregistrations/validate-pipeline-norman.md`, written
while the file was downloading and before it was opened. Script `validate_pipeline_norman.py`, output
in `findings/validate-pipeline-norman-output.txt`. CPU only, five minutes.

## The hole it plugs

The whole comparison in `findings/are-the-decoders-alike.md` rested on an **unchecked** assumption:
that our way of building a vector produces the same class of object as theirs. If it did not, the
brain vector failing to correlate with any of the 13 could be an artefact of method rather than a
fact about the tissue.

The check is possible because **one of the 13 decoders is called `norman`** and the Norman dataset is
published on scPerturb (CC BY 4.0, 666 MB). It is reconstructed over the same data and compared.

## The data and the calculation

`NormanWeissman2019_filtered.h5ad`: **111,445 K562 cells**, 237 groups (236 CRISPRa perturbations, of
which 131 are doubles like `AHR_FEV`, plus **11,855 control cells**), 33,694 genes, raw counts. Same
calculation as the brain one, **without touching a line**
(`brain_decoder.medias_por_grupo`): `log1p(1e4·x/ncounts)`, mean of each perturbation
minus mean of the control, mean over the perturbations, and the > 0.1 % of cells filter → 15,959
genes.

## The result

| against | Spearman | shared genes |
|---|---|---|
| **`norman`** (theirs, from the same dataset) | **+0.935** | 11,455 |
| `k562` (same cell line, different screen) | +0.542 | 11,440 |
| `rpe1` | +0.376 | 11,440 |
| `jurkat` | +0.363 | 11,440 |
| `vcc` | +0.324 | 11,809 |
| `hepg2` | +0.286 | 11,440 |
| `tisch` | +0.209 | 12,129 |
| `l1000` | +0.108 | 8,719 |
| `sciplex` | +0.022 | 12,134 |
| **brain** (ours) | +0.017 | 12,339 |
| `parse` | +0.012 | 12,063 |
| `emeraldbay` | −0.018 | 12,135 |
| `dong` | −0.030 | 11,622 |
| `tahoe` | **−0.114** | 12,134 |

**Positive control on the vector itself**: two independent halves of the 236 perturbations give
+0.940. That is, our vector is almost as similar to Google's (+0.935) as to itself measured with half
the data (+0.940). **There is no room left for a difference of method.**

And the ordering makes biological sense without anyone imposing it: the same dataset at the top, the
same cell line with a different screen next, the other cell-line Perturb-seqs in the middle, and the
drug screen in A549 at the bottom and negative.

## What is demonstrated

1. **`mean_delta_global` is not a trained black box**: it is a mean, and it can be reconstructed from
   scratch with numpy and public data. Anyone can audit them, and anyone can build one for their own
   tissue. That is what we did with the brain one.
2. **The brain vector is comparable to the 13.** The sentence "it looks like none of them" in
   `findings/are-the-decoders-alike.md` **is not an artefact of method**: the same pipeline, applied
   to a dataset the model does ship, gives +0.935 with theirs.
3. **`tahoe` is the odd one.** It correlates −0.114 with a CRISPR screen in K562: the mean response
   to drugs in A549 runs, if anything, in the opposite direction to the mean response to a knockdown
   in leukaemia. Choosing a decoder is not a detail.

## What it does not say

- **It does not validate the model**, only this piece of it and our way of reconstructing it.
- **It does not prove Google computed theirs exactly that way.** It proves the result is
  indistinguishable with the public data; the missing 0.065 could be cell filtering, dataset version
  or internal normalisation.
- Norman is CRISPRa with many double perturbations. The check is about **method**, and that is why it
  does not matter here.

## Reproduce

    curl -sL -o NormanWeissman2019_filtered.h5ad \
      https://zenodo.org/api/records/13350497/files/NormanWeissman2019_filtered.h5ad/content
    python -I scripts/validate_pipeline_norman.py NormanWeissman2019_filtered.h5ad
