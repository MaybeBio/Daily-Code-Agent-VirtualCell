# cellgemma-ancestry-audit

**Does Google's CellGemma add predictive signal over its own mean-shift prior, and does the answer depend on donor ancestry?**

This repository is a public, preregistered audit of [`google/cellgemma-e4b`](https://huggingface.co/google/cellgemma-e4b)
on single-cell data from African-ancestry donors. Every finding here ships with the script that produced it.

## Why this exists

CellGemma predicts transcriptional responses to perturbations. Its design hands the model a
*dataset-wide mean shift* as part of the prompt, and asks it to predict only the residual —
the deviation from that average. That is a clever design, and it means the prior is doing an
unknown share of the work by construction.

Two things follow, and neither has been measured:

1. **How much does Stage 1 add over its own prior?** An [independent re-measurement](https://github.com/alex00010/cellgemma-measured)
   found that on K562, emitted sign agreed with reality 86.4% of the time while the prior alone
   managed 88.0% — a gap that was not significant. That author scopes the claim narrowly and does not
   claim it generalises. Nobody has checked it on other data.
2. **Does the answer differ by ancestry?** The prior was computed on cohorts that are overwhelmingly
   European. African populations hold the world's greatest human genetic diversity and are the least
   represented in genomic research. If baseline immune state differs systematically by population,
   a prior fitted elsewhere is being added to a baseline it does not describe.

This repo answers both, and publishes the answer whichever way it falls.

## The design: five arms

Stage 1 (the 4.5B-effective-parameter language model) is **frozen throughout**. Only the mean-shift
prior and the Stage 2 decoder vary.

| Arm | Stage 1 | Mean-shift prior | Decoder | Purpose |
|-----|---------|------------------|---------|---------|
| `A`  | frozen | Western | Western   | the published setting |
| `A0` | **off** | Western | Western  | no GPU — the bar to beat |
| `B`  | frozen | African | Western   | isolates prior mismatch |
| `B0` | **off** | African | Western  | no GPU — recalibrated bar |
| `C`  | frozen | African | retrained | full Stage 2 adaptation |

Three contrasts carry the result:

- **A vs A0** — does Stage 1 add signal over its own prior?
- **B vs A** — how much cross-ancestry error is pure prior mismatch?
- **C vs B** — does retraining the decoder add anything beyond fixing the prior?

See [`docs/design.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/docs/design.md) for the full rationale and [`PREREGISTRATION.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/PREREGISTRATION.md)
for the hypotheses and decision rules, committed before any results were produced.

## Three publishable outcomes

This project reports whichever of these it finds. That commitment is the point of preregistering.

1. Calibration substantially improves predictions on African cohorts.
2. Calibration helps little — the Western prior was already adequate here. A useful negative result,
   and a reassuring one.
3. The model adds nothing over its prior, calibrated or not. The most important outcome and the
   hardest to publish.

## Status

Nothing has been run yet. See [`LOG.md`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/LOG.md) for the running record and
[`findings/`](https://github.com/IdrisKulubi/cellgemma-ancestry-audit/blob/HEAD/findings) for results as they land.

## Repository layout

```
PREREGISTRATION.md     hypotheses, arms, metrics, decision rules — written before results
LOG.md                 dated research log: what was tried, what broke, what was learned
docs/design.md         the design and its rationale in full
findings/              one file per finding, each naming the script that produced it
src/cellgemma_audit/   the library
scripts/               numbered, run in order
data/                  gitignored — nothing here is committed
results/               gitignored — regenerate from scripts
tests/                 unit tests for the metrics and splitting code
```

## Running order

```bash
python scripts/00_verify_reproduction.py   # reproduce the model card's own examples. Nothing proceeds until this passes.
python scripts/01_baseline_audit.py        # top-1,000 overlap and pathway skew. No GPU, no Stage 1.
python scripts/02_generate_stage1.py       # the only GPU step. Caches +GENE/-GENE sequences.
python scripts/03_run_arms.py              # all five arms off the cache. CPU.
python scripts/04_report.py                # tables, figures, confidence intervals.
```

Only step 02 needs a GPU. Everything else, both prior-only arms included, runs on a laptop.

## Setup

```bash
conda env create -f environment.yml
conda activate cellgemma-audit
pip install -e .
```

## A note on method

Four of the independent re-measurement's own retractions traced to a single cause: prompts not
wrapped exactly as the model card requires. `scripts/00_verify_reproduction.py` exists because of
that. If it does not pass, nothing downstream means anything.

Likewise: Stage 1 generates at temperature 0.7. A single cached run is one sample from a
distribution, not a prediction. We cache several samples per prompt and report rank stability.

## Licence

MIT for the code in this repository. CellGemma itself is Apache 2.0 and is not redistributed here.
