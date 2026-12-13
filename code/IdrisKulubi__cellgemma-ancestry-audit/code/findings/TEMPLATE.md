# F000 — short claim, stated as a sentence

- **Status:** active | RETRACTED
- **Type:** preregistered (H_) | exploratory
- **Script:** `scripts/__.py`
- **Model revision:** `google/cellgemma-e4b` @ `<commit sha>`
- **Data:** `<dataset, accession, n donors, n cells>`
- **Date:** YYYY-MM-DD

## Claim

One sentence. The thing a reader should take away.

## Number

The estimate, its interval, and the test.

| Arm | Metric | Estimate | 95% CI | n runs |
|-----|--------|----------|--------|--------|
|     |        |          |        |        |

Contrast: _(e.g. A − A0 = +0.02, 95% CI −0.01 to 0.05, p = 0.27, Holm-corrected)_

## How to reproduce

```bash
python scripts/__.py --config configs/__.yaml
```

## What this does not show

The honest limits. Scope to the revision and the dataset. Name the confounds that remain.
State plainly if the result does not generalise beyond what was measured.
