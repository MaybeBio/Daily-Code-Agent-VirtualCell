# Scenario model v0.7 (phototherapy T50 separation): evaluation artifacts (2026-12-06)

- **Pre-registration:** [`docs/model-v0.7-preregistration.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/model-v0.7-preregistration.md) (sealed in [`forecasts/v0.7-preregistration.sha256`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.7-preregistration.sha256))
- **Full write-up:** [`docs/model-v0.7-result.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/model-v0.7-result.md)
- **Decision:** **Not adopted (`adopt_v07: false`). `v0.2` remains the default model.**

Files:

- `decision.json` — mechanical evaluation of the pre-registered criteria `(a)`, `(b)`, `(c)`.
- `evaluation.json` — full-data posteriors (`T50`, `T50_photo`, `π`, `φ`), B1 TRuE-V week-52 Manski bounds checks, E1 unseen-trial LOTO (all controlled trials), E2 control-kept LOTO, and time extrapolation for both matched `v0.2` and `v0.7`.
