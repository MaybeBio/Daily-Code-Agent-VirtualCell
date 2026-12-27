# PREREG — does vocab-swap + CPT transfer? (draft v1, 2026-12-21)

> **Note.** Filenames cited below (the landscape, transfer, and dataset-availability
> notes) refer to internal research notes. Public versions are landing under `docs/`.

Authored by the orchestrator, frozen before any data is pulled.
Amendments: append a dated addendum stating what changed and that it changed
after seeing a result. Never silently swap a field.

---

## Hypothesis

**H1** — A base LM whose tokenizer is extended with N domain entity tokens and
continued-pretrained on rank-ordered entity sequences yields a representation
that beats comparison baselines on a held-out target.

**H0** — It does not. The baselines win, or the win is not attributable to the
serialization.

## Prior on H1: LOW (stated before running)

Three independent lines of evidence against:

1. Six independent evaluations of the single-cell foundation-model family find
   zero-shot embeddings match PCA or lose to simple baselines
   (`cell-as-sentence-landscape.md` §3).
2. No head-to-head ablation anywhere reports a bag-of-features model beating a
   serialized-row LM on the same split — the transfer answer rests on indirect
   evidence only (`serialization-template-transfer.md` §6).
3. Tokenizer design "primarily governs the representational capacity and
   stability" and misaligned tokenization "can diminish or even invert the
   benefits of pretraining" (arXiv 2511.11622).

The experiment is worth running *because* the answer is unknown, not because a
positive is expected. A null is a result.

## Arms — five, one split, one metric

| # | Arm | What it controls for |
|---|---|---|
| 1 | Majority-class / trivial | does anything beat "guess the common case"? |
| 2 | Gradient boosting on the raw sparse vector | strong non-linear supervised baseline |
| 3 | Ridge / logistic on the raw sparse vector | strong linear supervised baseline |
| 4 | **Serialized-row LM**: vocab-swap + CPT, pooled hidden state → linear probe | the thing under test |
| 5 | **Shuffled-order arm**: identical tokens, order permuted, same CPT budget | attribution — is any win from *order*, or just from touching the data? |

Arm 5 is mandatory. Without it a win in arm 4 is not attributable.

## PASS bar — all four must hold

- **P1** arm 4 > arm 3 on held-out, by more than seed std across 5 seeds
- **P2** arm 4 > arm 1
- **P3** arm 4 > arm 5 — the win is attributable to sequencing, not just CPT
- **P4** leakage audit clean (below)

## FAIL conditions — any one ends the run as a null result

- arm 3 or arm 2 wins → the baseline was the answer
- arm 4 ≈ arm 5 → the vocab-swap did nothing that shuffling didn't
- arm 1 within noise of everything → the task has no signal
- leakage audit dirty → the number is void, not merely weak

## Leakage audit (mandatory, BEFORE any number is reported)

- pretraining-overlap check against the eval set, scContam shape
  (arXiv 2607.20572 — 80.4% PBMC-3k / 77.0% islet overlap was found in this
  family's standard benchmarks; AIDA v2 / Tahoe-100M scored 0%)
- complete train/test overlap check, Tabula-8B shape (best datasets had
  complete overlap; 92.2% recovery from instruction-tuning with no tabular
  exposure)
- report the audit result even when it is clean

## Dataset — OPERATOR DECISION, not yet made

Candidate costs, from `dataset-availability-audit.md` (all accessed 2026-12-21):

| candidate | size | gate | vocab-swap meaningful? |
|---|---|---|---|
| OTTO sessions | 12.06 GB | none (CC BY 4.0) | **yes** — item IDs, purest ordered-sequence shape |
| ClinVar GRCh38 | 202 MB | none | yes — variant vocabulary |
| ProteinGym v1.3 | 43.0 MB | none | **no** — 20 amino acids, already single tokens |
| GDSC | 21.3 MB | none; page 410 | yes — 20k gene symbols, but eval says LLM ≈ chance |

## Explicitly out of scope

- no claim of novelty — this pattern is in ≥8 domains by 2026
- no architectures, no implementation, until P1–P4 are defined against a named
  dataset and a measured manifest
- no number enters the writeup without a PROVENANCE row

---

## Addendum 1 — 2026-12-21 — the eval target changed, after seeing two results

**What changed.** The dataset row above listed four candidates (OTTO, ClinVar,
ProteinGym, GDSC) and no named eval set. That was written when the question was
"does the recipe transfer to a new domain". It is not any more: the question is
"does CellGemma's design hold up, and can it be beaten".

**Why, and what was seen first.** Two documents landed in this repo after the
table above was written:

1. `docs/clean-eval-protocol.md` — **Tahoe-100M is one of CellGemma's own
   perturbation fine-tuning datasets** (model card, line 367, plus the `tahoe`
   ExpressionDecoder shipped in the repo). AIDA v2 is a CELLxGENE + HCA
   deposit, and the card names CELLxGENE, HCA and scBaseCount as pretraining
   sources. The earlier "these two datasets are 0% contaminated" figure was
   scContam's, measured against **Geneformer's** Genecorpus-30M — it does not
   transfer to CellGemma.
2. `docs/eval-audit.md` — the released artefacts contain **no split manifest
   and no evaluation script**, so the 48.9% headline cannot be independently
   reproduced from the released weights by anyone. Separately, the mean-shift
   baseline is also supplied *to* CellGemma inside its prompt.

**New eval target.** A post-release CELLxGENE collection:

> *A Single-Nucleus Transcriptomic Atlas of Parkinson's Disease Progression
> Across Human Brain Regions* — Nature Genetics, 2026-12-07,
> DOI `10.1038/s41588-026-02834-1`, collection `b2169d1b-8c25-4e86-b03e-7eb425478379`

Chosen because its publication date (2026-12-07) post-dates CellGemma's release
(2026-12-01). Size measured from the curation API: **2,092,520 cells**,
H5AD asset **30,649,220,206 bytes** (30.6 GB), ungated.
Task: 27-way cell-type annotation from the top-1,000 ranked genes. Metric:
macro-F1, donor-disjoint 5-fold, seeds 0–4. Arms: majority / GBM /
ridge-logistic / CellGemma probe / shuffled-order.

**Two corrections to the source document, found by re-checking it:**

- It claimed the Parkinson's atlas was the *only* post-release collection in the
  415-collection API. There are **six** with `published_at` ≥ 2026-12-01.
- The gene count (17,266) is **UNVERIFIED** — the curation API returns `null`
  for that field.

**Hard gate still open:** a *preprint* of the atlas before 2026-12-01 would make
it training data. The paper date is not the preprint date. This must be
resolved before the protocol is valid.

---

## Addendum 2 — 2026-12-21 — the gate closed and the target changed again

**The gate resolved against the target.** The Parkinson's atlas has a medRxiv
preprint, `10.1101/2025.07.30.25332436`, **posted 2025-07-30** (v1,
`published: NA`) — 17 months before the CellGemma release. Confirmed on the
medRxiv API and Crossref. OpenAlex merges that preprint into the Nature Genetics
record and reports 2026-12-14, which reads clean; the records of record do not.

**All six post-release collections were checked** (`docs/eval-target-gate.md`):
five fail. macaque (not human), Danio rerio (not human), 5XFAD (mouse, and a
2026-11-25 preprint), Crohn (eLife 91792, Crossref created **2023-11-23**), and
the Parkinson's atlas (above).

**New eval target:**

> *Coupled MAPK output and lineage identity define modes of osimertinib
> resistance in EGFR-mutant lung adenocarcinoma* — Cancer Cell,
> `10.1016/j.ccell.2026.11.005`, article dated 2026-12-04, no preprint found in
> Crossref or Europe PMC. *Homo sapiens*, lung adenocarcinoma, 3 datasets,
> **821,410 cells**, collection `df8ef04c-7a87-49d4-a127-f8d653d89d91`.

**Still UNVERIFIED before this target is usable:**

- absence of a found preprint is not absence of a preprint (unindexed
  repository, or a different title, would be missed)
- the collection's `cell_type` label set and class balance — the 27-way
  annotation task needs it, and the curation API does not return labels
- CellGemma's training **cutoff date** is not published: the gate assumes its
  corpus snapshot predates 2026-12-01
