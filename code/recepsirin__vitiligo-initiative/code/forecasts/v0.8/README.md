# Scenario model v0.8 (phototherapy T50 + week-24-saturated placebo drift): evaluation artifacts (2026-12-06)

- **Pre-registration:** [`docs/model-v0.8-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/model-v0.8-preregistration.md) (sealed in [`forecasts/v0.8-preregistration.sha256`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.8-preregistration.sha256))
- **Full write-up:** [`docs/model-v0.8-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/model-v0.8-result.md)
- **Decision:** **Not qualified (`qualify_v08: false`). No `v0.8` prospective forecasts are sealed; `v0.2` remains the default model.**

Files:

- `decision.json` — mechanical evaluation of the pre-registered criteria `(a)`, `(b)`, `(c)`.
- `evaluation.json` — full-data posteriors (`T50`, `T50_photo`, `π`, `φ`), B1 TRuE-V week-52 Manski bounds checks (`8/8` F-VASI inside, `4/8` T-VASI inside), E1 unseen-trial LOTO, E2 control-kept LOTO, and time extrapolation for both matched `v0.2` and `v0.8`.
