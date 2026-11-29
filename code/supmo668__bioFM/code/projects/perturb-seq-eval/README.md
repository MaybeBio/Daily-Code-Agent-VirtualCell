# perturb-seq-eval — a pre-registered test of multi-agent confidence as a task-difficulty signal

Code, run files and pre-registration for the paper [`paper/paper.tex`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/paper/paper.tex)
(and its longer argument, [`docs/THESIS.md`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/docs/THESIS.md)):
**"Does Multi-Agent Confidence Predict Task Difficulty, or Only React to It?
A Pre-registered Test on Perturb-seq."**

The paper asks whether the confidences that a group of large-language-model agents
state while they work on a task indicate how hard the task is. The tasks are predictions of
the gene-expression response to a genetic perturbation in Perturb-seq data (pooled CRISPR
screens read out by single-cell RNA sequencing).

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.19716140.svg)](https://doi.org/10.5281/zenodo.19716140)

**Published:** Zenodo, concept DOI <https://doi.org/10.5281/zenodo.19716140> — always resolves to the
latest published version, which is 0.6.3 (`10.5281/zenodo.24519260`, 2026-11-25). Also on Figshare as
`10.6084/m9.figshare.32086920.v9` (same files; the Zenodo 0.6.3 record carries `isIdenticalTo`
the Figshare v9 DOI). The 0.6.3 records hold the manuscript in this repository, under
the title above, given by the sixth amendment to the pre-registration. The superseded 0.6.2 records
(`10.5281/zenodo.24518637`, Figshare v8) hold the same manuscript, title, run and results in the
wording it had before the hypotheses and amendments were named in words throughout. The superseded
0.6.1 records (`10.5281/zenodo.24430429`, Figshare v7) hold the manuscript under the title it was
given by the fifth amendment, *Does a Multi-Agent Group's Confidence Distribution Predict Task
Difficulty? A Pre-registered, Provenance-Complete Test on Perturb-seq Response Prediction in Which
Entropy Fails Its Criterion and the Confidence Drop Passes*. The amendments are listed in
[`paper/PREREGISTRATION.md`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/paper/PREREGISTRATION.md) and in the manuscript's table of amendments.

**How to cite:** cite the Zenodo concept DOI above; the citation metadata, including every
superseded version DOI, is in [`CITATION.cff`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/CITATION.cff).

The five hypotheses, their pre-registered criteria and the analysis plan are in
[`paper/PREREGISTRATION.md`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/paper/PREREGISTRATION.md).
The results come from the v0.6.0 sweep, run `20260929T035447Z-ce5f237` at git revision `ce5f237`
(`artifacts/v0.6.0/`). Four of the five pre-registered hypotheses are supported: a sweep of
trained models can attain low error (best configuration per task, an oracle bound) on each of
the two datasets (two hypotheses), the agent that selects the prediction model varies its
choice, and a feature of the agents' stated confidences ranks tasks by held-out error within
each dataset. The fifth, that an index fitted on one dataset
transfers to the other, is not supported. Every manuscript
value is a generated macro (`scripts/paper/fill_v060_numbers.py` for the pre-registered and
run-record values, `scripts/paper/fill_v060_exploratory.py` for the exploratory ones, which were
added after the outcome under the sixth amendment). All values of the earlier release v0.5.0 are
superseded (see the paper's appendix "Corrections relative to v0.5.0").

## Question in one sentence

Does the distribution of stated confidences and critiques across a
[five-agent team modelled on the CellForge system](https://github.com/supmo668/bioFM/blob/HEAD/libs/cellforge-agents) predict
how hard a task is, or does it only react to an error the agents have been shown? The paper tests
this under five pre-registered criteria. The features that meet the ranking criterion
(the drop in confidence across rounds and the composite that includes it) are stated after
every role has been shown the
previous round's held-out error; in an exploratory analysis the mean confidence stated
before any feedback does not rank tasks. The preflight probe and the recommender for
team size, round count and backbone are specified and released, not fitted or
evaluated.

Read [`docs/THESIS.md`](https://github.com/supmo668/bioFM/blob/HEAD/projects/perturb-seq-eval/docs/THESIS.md) for the full argument.

## What this project delivers

1. **Metrics** — `ACE` (Agent Confidence Entropy), `CSD` (Critique Severity
   Dispersion), `ΔACE`, `ΔC`, `WFR` (Winner Flip Rate), `CST` (Consensus-Score
   Trajectory), and a composite `TDI` (Task Difficulty Index). All immutable,
   all unit-tested.
2. **Instrumentation** — non-invasive hook into the CellForge orchestrator
   that emits a `RoundTrace` per round without changing agent code.
3. **Preflight probe** — runs one shallow round, extracts a 4-d signature.
   Specified and released; no shallow round was run for the paper.
4. **Recommender** (class `BayesianRecommender`) — maps probe signature → recommended
   `(n_agents, n_rounds, backbone)` configuration under a unitless compute-cost budget.
   It is a cost-penalised plug-in Gaussian rule that returns one configuration and no
   posterior; it is specified, not fitted or evaluated in the paper.
5. **Calibration harness** — fits TDI coefficients (ridge regression against held-out
   error) and the recommender's per-configuration Gaussian parameters from logged runs
   on a labelled calibration set. "Calibrated" here means fitted, not probabilistically
   calibrated.
6. **Perturb-seq data + model adapters** — `PerturbSeqDataset` protocol,
   Norman/Adamson loaders with a recorded label contract; `PerturbationPredictor`
   protocol with `ScGPTPredictor` (adapter over the public scGPT release; not
   used by the paper's sweep) and `MockPredictor` (deterministic, CPU-only,
   used by tests).
7. **MassGen adapter** — expose the whole thing as a MassGen evaluation skill.

## Layout

```text
perturb-seq-eval/
├── README.md                (you are here)
├── docs/
│   └── THESIS.md            the thesis — start here
├── artifacts/v0.6.0/        the pre-registered run: trainer_runs.jsonl, lifecycle_runs.jsonl, provenance.json, summary.json
├── paper/
│   ├── paper.tex            the manuscript
│   ├── sections/generated_numbers.tex      GENERATED `\res...` result macros (fill_v060_numbers.py)
│   ├── sections/generated_exploratory.tex  GENERATED `\expl...` exploratory macros (fill_v060_exploratory.py)
│   ├── data/exploratory_v060.json          GENERATED exploratory record: every value, inputs' sha256
│   ├── figures/fig_h4_scatter.pdf, fig_confidence_by_round.pdf  drawn from that JSON (make_v060_figures.py)
│   └── PREREGISTRATION.md   hypotheses, criteria, analysis plan, amendments 1-6 (5 and 6 after the outcome)
├── pyproject.toml
├── requirements.txt
├── src/perturb_eval/
│   ├── __init__.py
│   ├── types.py             RoundTrace, RunTrace, ProbeSignature, Config
│   ├── metrics.py           ACE, CSD, ΔACE, ΔC, WFR, CST, TDI
│   ├── instrumentation.py   orchestrator hook → RoundTrace emitter
│   ├── probe.py             preflight probe → ProbeSignature
│   ├── bayesian.py          the recommender (class `BayesianRecommender`): cost-penalised plug-in Gaussian rule; specified, not evaluated
│   ├── calibration.py       fit TDI weights + the recommender's Gaussian parameters from logged runs
│   ├── data/protocol.py     PerturbSeqDataset protocol + loaders + stub
│   ├── model.py             PerturbationPredictor + ScGPT/Mock implementations
│   ├── massgen_adapter.py   MassGen skill entrypoint
│   ├── llm/anthropic_client.py  the amendment-4 client (roster, ceilings, retry, spend); openrouter_client.py is legacy (shared types)
│   ├── experiments/         sweep task plan, provenance, analyser (e_v05_real_traces.py), pre-registered estimators
│   └── cli.py               preflight | evaluate
├── tests/                   pytest suite (stdlib + numpy only)
├── examples/
│   └── end_to_end.py        toy-trace demo (hand-written RoundTraces)
└── scripts/
    ├── modal/app_v05.py     the sweep: preflight + trainer + lifecycle, one process
    ├── paper/fill_v060_numbers.py  v0.6.0 result macros from artifacts/v0.6.0 (`--check` in the tests)
    ├── paper/fill_v060_exploratory.py  exploratory JSON + `\expl...` macros from artifacts/v0.6.0 (`--check` in the tests)
    ├── paper/make_v060_figures.py  the two figures, from paper/data/exploratory_v060.json (needs matplotlib)
    └── paper/fill_v050_numbers.py  v0.5.0 number filler (targets a file the paper no longer inputs)
```

## Quick start

```bash
cd projects/perturb-seq-eval
pip install -r requirements.txt
pip install -e .

pytest -q                                                    # framework tests

# Toy-trace demo — hand-written RoundTraces, no downloads, no GPU
python examples/end_to_end.py

# Recommendation from a probe signature (unfitted: returns the cheapest configuration in budget)
perturb-eval preflight --ace-norm 0.6 --mean-conf 0.5 --max-conf 0.7 --csd 0.05
```

`tests/test_no_synthetic_generators.py` is a repository guardrail: it fails if a
synthetic-cell generator is reintroduced under `src/`, `scripts/` or `paper/`.

## Reproducing the sweep

```bash
# From projects/perturb-seq-eval. ANTHROPIC_API_KEY is injected by Infisical at
# run time (never written to disk); the run records nothing about where it is
# stored (LLM_KEY_SOURCE retired 2026-10-10, RR-1). Preflight refuses the whole
# run without the key, and also requires the pinned pre-registration: paper/PREREGISTRATION.md tracked and committed with
# no local edits. Spend: stop-and-report above $12, hard kill at $28.
infisical run \
    --projectId <INFISICAL_PROJECT_ID> --env <ENV> -- \
    modal run scripts/modal/app_v05.py::entrypoint --version v0.6.0 \
    --norman-n-singletons 15 --norman-n-doublets 5 --seeds 3 --prior-spend-usd 1.3548

# Modal client: the recorded run launched with modal 1.5.5, the client in its provenance
# (artifacts/v0.6.0/provenance.json lib_versions.modal); for v0.6.0 the entrypoint refuses any
# other client. poetry.lock (modal 1.4.2, last regenerated at v0.3.0) has drifted and is not
# the authority for this release; a fresh resolve gives a newer modal.
# If the check refuses your client (a fresh venv resolves a newer modal), install exactly the
# recorded client named above (pip install "modal==<that version>") before re-running.
# Known gap (declared, fixed after the deposit): the pre-registered version is held twice,
# v05_sweep.PREREGISTERED_VERSION and v05_preflight.PREREGISTERED_VERSIONS; they agree as of
# this commit, and neither is authoritative over the other.
# Known gap (declared): two published releases are not documented here. The CHANGELOG stops at
# 0.5.0 while Zenodo v0.5.1 (10.5281/zenodo.20060974) and v0.5.2 (10.5281/zenodo.20074427) are
# public (see CHANGELOG). v0.5.2's record has empty notes and repeats the v0.5.0 abstract; by
# md5 comparison only its paper.pdf differs from v0.5.1 (identical to Figshare 32086920 v5's).
# What changed inside the PDF is not recorded.
# Declared (2026-10-16): on Figshare the author comes from the depositing account's profile
# (Figshare adds the owner automatically; the script sends no authors), so this repository cannot
# set it; a publish run checks it against publish.yml expected_author and refuses otherwise. The
# venues show different name forms ON PURPOSE: Zenodo "Mo, Mang-yin" (Family, Given, from
# publish.yml) and Figshare "Mang-yin Mo" (the profile name, once the profile is renamed).
# Do not "fix" one to match the other, and do not re-add authors to the Figshare payload: that
# lists the author twice.
# Analyse the downloaded run files (refuses mismatched (dataset, task) sets,
# fallback steps, unfinished or unpinned runs); defaults to artifacts/v0.6.0
# Bit-exact on Python 3.12: float sum() is compensated from 3.12, so on 3.10/3.11 the
# backbone entropy (five summary.json keys) differs by one ulp; the run itself ran on 3.11.0.
# Across numpy/BLAS builds, preregistered.H5.weights.one_minus_delta_c and
# preregistered.H5.norman_tdi match within 4 ulp, not exactly; every reported value is identical.
python -m perturb_eval.experiments.e_v05_real_traces artifacts/v0.6.0
```

## Relationship to the other projects

```text
research/test-time-compute-guide/       theory of TTC + taxonomy
libs/test-time-compute/             TTC applied to a single BioFM (BioFM-265M)
libs/cellforge-agents/              5-agent orchestration — the thing under study here
projects/perturb-seq-eval/  ──────────► evaluation of the above; a specified, unevaluated recommender
```

This project is the **evaluation layer** on top of `cellforge-agents`.
`cellforge-agents` produces the dynamics; `perturb-seq-eval` measures them and tests
whether they carry a difficulty signal. The adaptive-allocation part (probe and
recommender) is specified and released, not evaluated.

## Sources

- CellForge, [arXiv:2508.02276](https://arxiv.org/abs/2508.02276)
- Snell et al. 2024, [arXiv:2408.03314](https://arxiv.org/abs/2408.03314)
- Norman et al. 2019 Perturb-seq, [Cell](https://doi.org/10.1016/j.cell.2019.05.031), [GSE133344](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE133344)
- Adamson et al. 2016 UPR Perturb-seq, [Cell](https://doi.org/10.1016/j.cell.2016.11.048), [GSE90546](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE90546)
- scGPT, [Cui et al. 2024, Nature Methods](https://www.nature.com/articles/s41592-024-02201-0) · [bowang-lab/scGPT](https://github.com/bowang-lab/scGPT)
- MassGen, [Leezekun/MassGen](https://github.com/Leezekun/MassGen)
