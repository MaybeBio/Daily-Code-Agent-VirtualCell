# Watch triage

What we decided about each lead from `vitiligo discover watch`, so that a lead that was read and set aside is on record. Newest first.

**What counts as model data:** arm-level F-VASI or T-VASI responder rates from a randomized trial of a JAK-family drug with a placebo arm. Paper rows must come from open-access tables whose cells can be verified ([`curation/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/curation/README.md)).

**What can be sealed:** a randomized active arm with a placebo arm, a registered dose, and a VASI responder endpoint.

## Standing items

- **Povorcitinib phase 3 details (STOP-V1, STOP-V2).** Incyte plans more phase 3 data in the second half of 2026. When the arm sizes, analysis population and T-VASI50 numbers are public: score the sealed T-VASI50 forecasts ([`povorcitinib-phase3/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/povorcitinib-phase3/README.md)), then pre-register a model version that fits these toplines, from a new curation file (`curation/topline-results.json` is frozen: it defines v0.4, v0.5 and the ranking's base model). Nothing that version would be tested on resolves before then, so the pre-registration waits for the data rather than guessing them.
- **Zasocitinib doses (NCT07108283).** Seal when the doses are public.
- **Tranquillo LTE (NCT06163326), durability forecast 1.** When results are public: score the hazard ratio with `vitiligo.discovery.durability` as pre-registered.
- **Tranquillo 2 Part Ia (NCT06072183), 50 vs 100 mg.** When public, and before Part Ib results: pre-register and seal durability forecast 2 (tapering).
- **Evidence ranking items** (the watch marks them). When one's result is public: curate it into [`voi/ranking/resolved.json`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/voi/ranking/README.md#prospective-test) and run `python scripts/model/voi_core.py rank-score`.

## 2026-12-20 (weekly live watch sweep)

- **Sealed forecast registry check (`vitiligo discover check-forecasts forecasts`):** **`0 of 59`** sealed response-rate forecasts have posted results on ClinicalTrials.gov; all seals pass integrity checks.
- **Evidence watch (`vitiligo discover watch`):** Two new observational Europe PMC papers since `2026-12-12`, zero new ClinicalTrials.gov vitiligo trials, zero new NCBI GEO series. Also verified Tang et al. (*Nat. Commun.* 2026, `10.1038/s41467-026-68993-1`, porcine intradermal lipophilic `JAK1` siRNA) deposits Source Data only (no GEO RNA-seq accession).

| Source & Lead | Decision | Reason |
|---|---|---|
| [Topical Ruxolitinib for Scalp Lichen Planopilaris in Patients Treated for Vitiligo: A Six-Patient 12-Week Observational Case Series](https://doi.org/10.1111/ijd.70820) (*Int J Dermatol*, 2026-12-14) | Not model data | 6-patient observational case series (`LPP` + vitiligo); no randomized placebo arm |
| [Results of a real-world, multicenter, retrospective, observational study in patients affected by non-segmental vitiligo treated with ruxolitinib in the Lazio region (VIOLA-study)](https://doi.org/10.1080/09546634.2026.2770430) (*J Dermatolog Treat*, 2026-12-13) | Not model data | Retrospective real-world observational study; no randomized placebo arm |
| [Intradermal delivery of lipophilic siRNAs enables prolonged skin retention and sustained gene silencing in a porcine model](https://doi.org/10.1038/s41467-026-68993-1) (*Nat. Commun.* 17:2292, 2026) | Cited in preprints; no GEO dataset | Porcine preclinical `JAK1` siRNA durability study (8-week skin retention, ≥1-month silencing); Source Data only, no GEO RNA-seq accession |

## 2026-12-13 (weekly live watch sweep)

- **Sealed forecast registry check (`vitiligo discover check-forecasts forecasts`):** **`0 of 59`** sealed response-rate forecasts have posted results on ClinicalTrials.gov; all seals pass integrity checks (`NCT05583526` Tranquillo remains `COMPLETED`, `hasResults=False`; `NCT06072183` Tranquillo 2, `NCT06163326` Tranquillo LTE, `NCT06113445` STOP-V1, `NCT06113471` STOP-V2, `NCT06118411` Viti-Up, and `NCT07108283` zasocitinib [still Low/Medium/High only] all remain `ACTIVE_NOT_RECRUITING`, `hasResults=False`).
- **Evidence watch (`vitiligo discover watch --days 14`):** Two new leads since `2026-12-06` (zero new NCBI GEO series):

| Source & Lead | Decision | Reason |
|---|---|---|
| [NCT06719024](https://clinicaltrials.gov/study/NCT06719024) (Ruxolitinib 1.5% cream vs aqueous cream, Chinese TCI-refractory face/neck vitiligo, n = 19, updated 2026-12-09) | Not sealed | Updated to `ACTIVE_NOT_RECRUITING`, `hasResults=False`; open-label (`mask=NONE`) randomized **crossover** design (`n = 19`) with primary endpoint `"Degree of repigmentation at week 24"` rather than a VASI responder endpoint (F-VASI75 / T-VASI50) |
| [Delgocitinib in dermatology: clinical pharmacology, therapeutic evidence and future directions for topical pan-JAK inhibition](https://doi.org/10.1080/17512433.2026.2774211) (*Expert Rev Clin Pharmacol*, 2026-12-07) | Not model data | Pharmacology review article (`pubType = review`); no new randomized placebo-controlled vitiligo responder arms |

## 2026-12-06 (live verification sweep — `v1.2.0` release check)

- **Sealed forecast registry check (`vitiligo discover check-forecasts forecasts`):** **`0 of 59`** sealed response-rate forecasts have posted results on ClinicalTrials.gov; all seals pass integrity checks.
- **Evidence watch (`vitiligo discover watch --days 14`):** Zero new vitiligo trials, Europe PMC papers, or NCBI GEO series beyond the `2026-12-02` items already triaged below (`NCT06072183`, `NCT07968519`, `10.1007/s13555-026-02006-3`). Across all 5 sealed models (`v0.2`, `v0.4`, `v0.5`, `baseline-pooled`, `baseline-effect`), **Tranquillo 2 (`NCT06072183`) F-VASI75 wk 52 (50 mg)** leads pending model discrimination at `0.41 / 1.61` nats, followed by Tranquillo (`NCT05583526`) F-VASI75 wk 24 (`0.35 / 1.39` nats) and pediatric ruxolitinib `NCT06548360` (`0.32 / 1.61` nats).

## 2026-12-04 (leads since 2026-11-20)

### Trials (ClinicalTrials.gov)

| Lead | Decision | Reason |
|---|---|---|
| [NCT06072183](https://clinicaltrials.gov/study/NCT06072183) (Tranquillo 2, ritlecitinib 50/100 mg, phase 3) | No action; sealed forecasts pending | Updated 2026-12-02 to `ACTIVE_NOT_RECRUITING`, `hasResults=False`. Stabilization secondary outcome still does not state the operational threshold (e.g. VSAS = 0), so Roadmap 1.1 remains waiting on public protocol details |
| [NCT05583526](https://clinicaltrials.gov/study/NCT05583526) (Tranquillo, ritlecitinib 50 mg, phase 3) | No action; sealed forecasts pending | `COMPLETED` (2026-02-05, n = 607), `hasResults=False` on ClinicalTrials.gov; FDA PDUFA H2 2027 / EMA validated. Week-24 F-VASI75 and T-VASI50 numbers remain unpublished |
| [NCT07968519](https://clinicaltrials.gov/study/NCT07968519) (German Registry for Vitiligo, n = 1,000 planned) | Not sealed | Observational registry (VASI/F-VASI at 6/18/30 months); not randomized against placebo |

### Papers (Europe PMC)

| Lead | Decision | Reason |
|---|---|---|
| [From Repigmentation to Disease Control in Vitiligo](https://doi.org/10.1007/s13555-026-02006-3) (*Dermatol Ther (Heidelb)*, 2026-12-02) | Not model data; durability context | Review integrating phototherapy, targeted therapies, and maintenance strategies (Outcome 3 context, no new randomized responder arms) |
| [Treatment of vitiligo with narrowband ultraviolet B phototherapy](https://doi.org/10.1016/j.annder.2026.103543) (*Ann Dermatol Venereol*, 2026-11-21) | Not model data | Review of NB-UVB phototherapy |

### NCBI GEO

- Nothing new since 2026-11-20.

## 2026-10-22 (leads since 2026-09-01)

### Trials (ClinicalTrials.gov)

| Lead | Decision | Reason |
|---|---|---|
| [NCT07865312](https://clinicaltrials.gov/study/NCT07865312), povorcitinib 30 mg QD vs placebo, phase 3, China, 174 planned | **Sealed** F-VASI75 and T-VASI50 at week 52 under v0.2, v0.4, v0.5 ([`2026-10-22-new-trials/`](https://github.com/recepsirin/vitiligo-initiative/blob/HEAD/forecasts/2026-10-22-new-trials)) | Not yet recruiting, so no results can exist. The registry gives the dose only on the intervention; the parser now reads it there when that intervention belongs to this arm alone |
| [NCT07108283](https://clinicaltrials.gov/study/NCT07108283), zasocitinib (TYK2), phase 2, 3 doses vs placebo | Not sealed; revisit when doses are public | Doses are "low/medium/high" in both ClinicalTrials.gov and EU CTIS 2025-522309-40-00. No model has zasocitinib data, so every dose would get the same forecast |
| [NCT07820098](https://clinicaltrials.gov/study/NCT07820098), delgocitinib 2% cream, face, 12 patients | Not sealed | Open-label single arm: no control arm to forecast against |
| NCT06548360, NCT06804811 (ruxolitinib cream, children) | No action | Registry updates; sealed forecasts pending, no results posted |
| NCT06163326 (ritlecitinib, 52-week safety study), NCT07673640 (ruxolitinib with corticosteroids, real-world) | No action | Not randomized against placebo |

### Papers (Europe PMC)

| Lead | Decision | Reason |
|---|---|---|
| [TRuE-V mechanism-of-action trial](https://doi.org/10.1016/j.jid.2026.09.857) (ruxolitinib 1.5% BID vs vehicle, 2:1, n = 60; NCT04896385) | Candidate for a future model version, if open access | Randomized with a vehicle arm, but the registry posts only biomarkers and the paper is not open access; responder rates, if reported, cannot be verified yet |
| [Tofacitinib vs corticosteroid mini-pulse RCT](https://doi.org/10.1016/j.jaad.2026.08.061) | Not model data | Active comparator, no placebo; disease stabilization endpoint |
| [Ritlecitinib program synthesis](https://doi.org/10.1177/10600280261493131) | Not model data | Phase 2b only, percent change rather than responder rates; no Tranquillo phase 3 numbers, so the pending forecasts stay unpublished |
| [Ruxolitinib vs tacrolimus](https://doi.org/10.1016/j.jaad.2026.09.062), [upadacitinib + NB-UVB](https://doi.org/10.1093/ced/llag437) | Not model data | Not randomized against placebo |
| 2 case reports or letters, 5 reviews or bibliometric and Delphi studies, 1 ethics paper, 1 graft-versus-host trial | Not model data | No new trial results in vitiligo |
