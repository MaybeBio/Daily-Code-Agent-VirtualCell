# Forecasts

Sealed forecasts of unreported JAK-inhibitor trials. [`ledger-export.json`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/ledger-export.json) mirrors the discovery ledger, which is otherwise gitignored and on one disk: the hypotheses, the tests with the error budget each one spent, the policy events and the disclosures. Losing it would not cost work that can be redone — it would end the false-discovery guarantee, since controlling the rate across an open-ended stream needs the record of what has already been spent. Refresh with `python scripts/discovery/export_ledger.py`. Each `.json` carries a SHA-256 of its content; predictive draws (`.npz`) are hash-sealed inside it. `vitiligo discover check-forecasts forecasts` re-verifies every seal and scores the forecasts against ClinicalTrials.gov results. A weekly workflow runs it, together with `vitiligo discover watch`, which ranks pending results by how much they would tell us and lists new papers, trials and SEC filings.

| Folder | Contents |
|---|---|
| [`2026-10-14-tranquillo/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/2026-10-14-tranquillo/README.md) | v0.2, ritlecitinib Tranquillo (4); not prospective |
| [`2026-10-14-auto/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/2026-10-14-auto/README.md) | v0.2, every other unreported trial the registry describes well enough (11) |
| [`TOPLINE-CHECK-2026-10-14.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/TOPLINE-CHECK-2026-10-14.md) | Which forecasts were really prospective, and how the others scored against public toplines |
| [`v0.3/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.3/README.md) | Pre-registered evaluation of model v0.3 (not adopted) |
| [`v0.4/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.4/README.md), [`v0.5/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.5/README.md) | Challenger models, sealed for the same 7 targets as v0.2 |
| [`v0.6/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.6/README.md) | Pre-registered evaluation of model v0.6 (baseline severity; not adopted, `−2.79` nats vs. `v0.2`) |
| [`v0.7/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.7/README.md) | Pre-registered evaluation of model v0.7 (separate `T50_photo`; not adopted, cut facial week-52 overshoot 76% to `+2.37 pp` [`2/8` inside] and exposed residual `π` drift) |
| [`v0.8/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/v0.8/README.md) | Pre-registered evaluation of model v0.8 (`T50_photo` + week-24-saturated `π`; not qualified: fixed facial bounds **`8/8` inside** and `+1.64` nats T-VASI E1, but undershot 4/8 T-VASI brackets by `−0.9` to `−2.8 pp`) |
| [`povorcitinib-phase3/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/povorcitinib-phase3/README.md) | Out-of-sample check of v0.2, v0.4 and v0.5 against povorcitinib's phase 3 F-VASI75 (post-hoc), and sealed T-VASI50 forecasts |
| [`2026-10-22-new-trials/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/2026-10-22-new-trials) | v0.2, v0.4, v0.5 for new trials found by the weekly watch: povorcitinib phase 3 in China (2 targets) |
| [`baseline-pooled/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/baseline-pooled), [`baseline-effect/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/baseline-effect) | Prospective simple log-odds baselines (Roadmap 0.1; [pre-registration](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/baseline-prospective-preregistration.md)) sealed 2026-12-04 for all 9 unreported targets |
| [`durability/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/durability) | Durability forecasts: stopping ritlecitinib in Tranquillo LTE ([plan](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability-forecast-preregistration.md), [evidence](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/durability/README.md)) |
| [`watch-triage.md`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/watch-triage.md) | What was decided about each lead from the weekly watch, and why |
| [`voi/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/voi/README.md) | Value-of-information engine: pre-registered gate (passed narrowly), how much each pending result can tell, and the pre-registered [ranking of pending evidence](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/voi/ranking/README.md) |
| `*.sha256` (29 files here + 1 in `lab/simulator/results/`) | **`30/30` verified SHA-256 pre-registration seals** covering `v0.3`–`v0.8`, prospective baselines, VoI, durability, simulator, `14` Apache-2.0/CC-BY omics/proteomics/repertoire/perturbation/deconvolution/spatial-L–R validations, `4` segregated `CC BY-NC 4.0` AlphaFold Kinome × ChEMBL 37 audits, and `1` segregated `HAI-DEF` EmbeddingGemma multimodal audit (`python scripts/model/verify_preregistrations.py`) |

## Scoreboard

The 7 targets whose results were not public at sealing. F-VASI75 unless noted; active arm, median with 80% interval, then placebo.

| Target | v0.2 (default) | v0.4 | v0.5 | `baseline-pooled` | `baseline-effect` |
|---|---|---|---|---|---|
| Ruxolitinib 1.5% cream, children, wk 24 (NCT06548360) | 24.0% (6–57) / 2.8% | 12.8% (3–34) / 1.9% | 20.3% (6–44) / 4.2% | 34.6% (22–51) / 9.4% | 30.3% (5–79) / 9.4% |
| Ruxolitinib 0.75% cream, children, wk 24 (NCT06804811) | 20.3% (5–53) / 2.8% | 9.8% (2–29) / 1.9% | 16.0% (5–38) / 4.2% | 34.5% (21–50) / 9.4% | 30.6% (5–80) / 9.4% |
| Ruxolitinib 1.5% cream, children, wk 24 (NCT06804811) | 24.0% (6–57) / 2.8% | 12.8% (3–34) / 1.9% | 20.3% (6–44) / 4.2% | 34.5% (21–50) / 9.3% | 30.3% (4–76) / 9.3% |
| Ritlecitinib 50 mg, wk 24 (Tranquillo) | 16.6% (3–49) / 2.9%* | 8.0% (2–25) / 1.9% | 5.4% (1–17) / 1.2% | 7.6% (4–15) / 5.8% | 5.0% (1–30) / 5.8% |
| Ritlecitinib 50 mg, T-VASI50 wk 24 (Tranquillo) | 5.0% (1–18) / 6.9%* | 7.9% (2–23) / 3.7% | 6.7% (1–20) / 2.9% | 7.5% (5–12) / 4.8% | 6.8% (2–25) / 4.8% |
| Ritlecitinib 50 mg, wk 52 (Tranquillo 2) | 45.8% (14–84) / 9.5% | 22.7% (7–51) / 5.6% | 18.1% (6–42) / 4.0% | 8.6% (4–20) / 5.7% | 4.9% (1–29) / 5.7% |
| Ritlecitinib 50 mg, T-VASI50 wk 52 (Tranquillo 2) | 11.2% (2–41) / 15.5% | 14.4% (4–38) / 6.3% | 12.4% (3–35) / 5.1% | 8.6% (4–16) / 4.6% | 6.7% (1–25) / 4.6% |

\* Sealed without draws, so not scored.

**Rule** (pre-registered): once at least 4 of these 7 targets, scored by every compared model, have resolved, the model with the highest summed log score becomes the default. Forecasts sealed later are scored too, but do not enter this rule.

**These forecasts were sealed on a dataset since corrected (2026-10-25).** The model's pre-registered rule against mixing analysis populations had never applied to registry rows, because no registry row carried the population the registry stated; two data rules now enforce it and arm retention ([pre-registration amendment](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/model-v0.3-preregistration.md#amendments), [data rules](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/docs/jak-scenario-model.md#data-rules)). The F-VASI fit went from 55 observations to 46. The seals and the sealed predictive draws are unchanged and remain what was predicted on the day, which is what they are for; scoring them against results is unaffected. But re-fitting today does not reproduce the numbers in the table above, and the `data_sha256` each record carries no longer describes the current corpus. Five of the seven targets are topical ruxolitinib or ritlecitinib, whose predictions the correction moves, so a model comparison that mixes forecasts sealed before and after this date is not comparing models.

**How much one result can tell us** (`vitiligo discover watch`, weekly; [`voi/discrimination.json`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/voi/discrimination.json) for the original 7): little. The models' medians differ, but their intervals overlap, so no single target is decisive. The most informative, Tranquillo 2's T-VASI50, carries 0.30 of a possible 1.10 nats about which model is right; each pediatric trial carries about 0.09. The comparison will take several results.

### Sealed later (scored, not part of the rule)

Povorcitinib 30 mg vs placebo at week 52, active arm then placebo.

| Target | Sealed | v0.2 (default) | v0.4 | v0.5 |
|---|---|---|---|---|
| T-VASI50, STOP-V1 and STOP-V2 ([details](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/povorcitinib-phase3/README.md)) | 2026-10-21; **resolved 2026-11-02** (v0.5 wins by +4.19 nats) | 16.7% (3–52) / 15.7% [log: −19.00] | 21.5% (5–54) / 6.3% [log: −15.04] | **19.8% (4–50) / 5.1% [log: −14.81]** |
| F-VASI75, China phase 3 (NCT07865312) | 2026-10-22, before recruitment | 46.6% (9–88) / 9.4% | 29.6% (7–66) / 5.5% | 25.9% (6–59) / 4.0% |
| T-VASI50, China phase 3 (NCT07865312) | 2026-10-22, before recruitment | 16.7% (3–52) / 15.7% | 21.5% (5–54) / 6.3% | 19.8% (4–50) / 5.1% |

- **The China forecasts equal the STOP-V ones.** The models have no term for population or region, so a new povorcitinib phase 3 trial gets the same forecast anywhere. The China result (primary completion estimated 2028-05) will test that.
- **STOP-V's F-VASI75 is already public:** 18.9% vs 6.8% and 3.1%. None of the models has it, so all three China F-VASI75 forecasts are made without it ([triage](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/watch-triage.md)).

## Reproducibility

The 2026-10-14 forecasts were sealed before their code was committed. Refitting them with the committed code ([`scripts/model/reproduce_sealed.py`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/scripts/model/reproduce_sealed.py), [`reproducibility-2026-10-21.json`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/reproducibility-2026-10-21.json)) gives the same data hashes and these differences:

| Model | Targets | Largest shift of a median | Largest shift of a 10% or 90% point |
|---|---|---|---|
| v0.2 | 11 | 0.6 points | 1.4 points |
| v0.4 | 7 | 0.4 points | 1.2 points |
| v0.5 | 7 | none | none |

v0.5 was sealed last, on the code that was committed; v0.2 and v0.4 were sealed on earlier versions of it. The differences are far smaller than the forecasts' intervals, so no sealed forecast changes meaning. Since 2026-10-21, sealing records the git commit and refuses to run while the model code has uncommitted changes.
