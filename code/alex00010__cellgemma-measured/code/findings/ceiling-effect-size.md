# The Tian ceiling is not just "smaller effects": at matched response size the noise is half

**7 Dec 2026.** Script `ceiling_effect_size.py`, output in `findings/ceiling-effect-size.txt`,
numbers in `results/ceiling_effect_size.json`. Needs the two h5ad files (not redistributed).

The ceiling result (median split-half `r_tot` +0.002 in Tian iPSC neurons against +0.819 in Norman
K562) had cell number and depth matched but not **effect size**: a small true response gives a low
split-half correlation even in perfect data, so the finding could be "the responses are small"
rather than "the data has no reproducible specific signal".

Measured directly, as RMS per gene of the pseudobulk response and of the split-half difference:

| dataset | response | split-half noise | response / noise | r_tot |
|---|---|---|---|---|
| Tian, 184 perturbations | 0.0251 | 0.0251 | **1.00** | +0.002 |
| Norman, 236 perturbations | 0.0442 | 0.0132 | **3.15** | +0.819 |

In Tian the apparent response of a perturbation is the same size as the disagreement between two
halves of its own cells. The difference survives matching:

- Norman perturbations whose response is at or below Tian's 90th percentile: 54 of 236, median
  `r_tot` **+0.567**; at or below Tian's median: 38, **+0.533**; weakest decile of Norman: +0.522.
- In the band both datasets share (0.02–0.04): Tian +0.002 over 181 perturbations against Norman
  **+0.780** over 84, with noise 0.0252 against 0.0110.
- Strongest decile of Tian: +0.015. The only Tian perturbation above 0.04 reaches +0.831, which is
  what a real response looks like in this pipeline.

So the gap is in reproducible signal per unit of noise, not only in effect magnitude. The caveat
that remains is that an "effect size" estimated from noisy data is itself inflated by that noise,
so the matched bands are approximate in Tian's direction; and the two datasets still differ in
three ways at once (CRISPRi/CRISPRa, post-mitotic neurons/dividing line, gene panels).
