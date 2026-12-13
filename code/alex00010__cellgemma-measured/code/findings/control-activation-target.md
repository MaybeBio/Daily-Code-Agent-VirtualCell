# Norman's CRISPRa raises its own target gene: 355 of 361

**6 Dec 2026.** `control_activation_target.py`, preregistration in
`preregistrations/control-activation-target.md` (with the criterion calibrated **against the
random control** and not against a made-up number). Full output in
`findings/control-activation-target-output.txt`. No GPU, ~3 min of CPU.

## What it is for

Three results from that day rest on the same vector, built by us from Norman 2019 with
`brain_decoder.medias_por_grupo`:

- the per-perturbation reproducibility ceiling (median r_tot **+0.819**,
  `findings/reproducibility-ceiling.md`),
- the validation of the pipeline against Google's `norman` decoder (**rho = +0.935**,
  `findings/validate-pipeline-norman.md`),
- the judgement of the sign the model emits (**71 %** against **79 %** for its prior,
  `findings/prior-vs-emitted.md`).

If the vector were built wrong, all three fall together. The independent arbiter is the target gene,
**in the opposite direction to the control already done in Tian**: Norman is CRISPRa (activation), so
each perturbation has to **raise** the gene it activates.

## The result

| | median percentile | mean |
|---|---|---|
| **target gene** | **0.999** | 0.977 |
| random gene (control of the control) | 0.544 | 0.529 |

- **The target beats the random gene in 353 of 361** (sign test p = 2.9e-93).
- **355 of 361 targets go up** (delta > 0): 98.3 %.
- 3 perturbations of 236 have no recognisable target in the gene list (`C19orf26`, `C3orf72`,
  `KIAA1804`) and are left out; the combined `A_B` ones contribute both of their genes.

**The preregistered criterion is met**, and not narrowly: the target is almost always **the gene
that rises most of the 21,007 expressed**.

## What this closes and what it does not

**It closes:** the group-means pipeline does what it says, in both directions. It had already been
checked against Google (rho = +0.935) and against a perturbation that lowers (Tian, CRISPRi); now
also against one that raises, and over the specific dataset the cited numbers come from.

**It does not close** that every perturbation has a broad transcriptomic response: that is what
`mean_change_ceiling.py` measures, and in Norman there is one (median r_esp +0.755, 185 of 236
above the crossed null) while in Tian's neurons there is not (r_tot +0.002 with the target lowered
all the same). The two things are independent and that is why both measurements are needed.

**The 5 worst-placed targets**, in case anyone wants to look: CKS1B (0.015), CELF2 (0.095), ZBTB25
in `IGDCC3_ZBTB25` (0.180), PLK4 in `PLK4_STIL` (0.233), UBASH3B in `UBASH3B_ZBTB25` (0.285). Note:
`ZBTB25` on its own lands at 1.000, so the failure is in the combination, not in the gene. Nothing
more is read into it: it is 5 of 361.

## Reproduce

    .venv/Scripts/python.exe -I scripts/control_activation_target.py

Needs `third_party_data/scperturb_tian/NormanWeissman2019_filtered.h5ad` (scPerturb, CC BY 4.0).
