# The 86 % is agreement with a cell line's average, not with the perturbation's response

**7 Dec 2026.** Script `reference_is_a_mean.py`, output in `findings/reference-is-a-mean.txt`.
Needs the Norman h5ad (not redistributed); no GPU.

Every sign result here compares the emitted direction with
`results/mean_delta_global_norman_ours.json`, a per-gene **mean over 236 CRISPRa perturbations**.
That was listed as a limitation. One perturbation can be matched exactly with stored data: **KLF1**
is one of the four fetal-globin knockdowns of B3 and also a single CRISPRa perturbation in Norman
(1,960 cells against 11,855 controls).

Over the 2,575 genes named in at least 3 of the 16 KLF1 runs:

| reference | agreement |
|---|---|
| global mean over 236 CRISPRa perturbations | **82.6 %** |
| the measured **KLF1-specific** direction | **50.2 %** |
| that direction negated (what a knockdown should give) | 49.8 % |
| 30 other single perturbations of Norman | median 67.1 % (34.5–75.8) |

The matched perturbation ranks **28th of 31** by agreement. Neither the direction nor its inverse
is recovered: against the response to the thing that was actually prompted, the emission is at
chance.

The reading is uncomfortable but simple: the 86–90 % figures measure how well the model writes the
**average direction of the cell line**, which is also what the shipped `mean_delta_global.json`
contains. They are not evidence that the model predicts a perturbation's own response. This does
not touch result 5 (which compound a signature belongs to), where no external reference is used.

Caveats: one perturbation, CRISPRa against a knockdown prompt, and a per-perturbation reference is
itself noisier than a mean over 236. The comparison against the other 30 perturbations is also
contaminated by the shared component every perturbation carries, which is why their median sits at
67 % rather than 50 %.
