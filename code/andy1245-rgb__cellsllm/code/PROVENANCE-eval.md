# PROVENANCE — eval-audit.md

Every number in [docs/eval-audit.md](https://github.com/andy1245-rgb/cellsllm/blob/HEAD/docs/eval-audit.md) traces to one of the rows below.
**All sources accessed 2026-12-21** (UTC). "computed" = derived this session from values printed in
the cited source, with the derivation given in the audit document; not quoted from any source.

| # | number | value | source URL | date accessed |
|---|---|---|---|---|
| 1 | Report PDF, size | 18,031,525 bytes, HTTP 200 | <https://storage.googleapis.com/deepmind-media/gemma/cellgemma-report.pdf> | 2026-12-21 |
| 2 | Eq. M.13 (Normalized Recovery) | per-setting rescale, averaged over \|S_m\| | report p. 38 (§M.3.3), same PDF | 2026-12-21 |
| 3 | CellGemma Pearson Δ Normalized Recovery | 48.9% | report §1 p. 6; Table A.9 p. 66 | 2026-12-21 |
| 4 | Mean-shift Pearson Δ Normalized Recovery | 32.7% | report §1 p. 6; Figure 1b p. 4 | 2026-12-21 |
| 5 | TxPert Pearson Δ Normalized Recovery | 30.8% across 30 applicable settings | report §1 p. 6; Figure 1b p. 4 | 2026-12-21 |
| 6 | Number of settings | 32 (`N_settings = 32`) | report §M.3.3 p. 38; Table A.9 p. 66 | 2026-12-21 |
| 7 | **Recomputed** per-setting NR, CellGemma | 0.4892 | computed from Table A.9 p. 66 | 2026-12-21 |
| 8 | **Recomputed** per-setting NR, mean shift | 0.3271 | computed from Table A.9 p. 66 | 2026-12-21 |
| 9 | **Recomputed** global-constant NR, CellGemma / MS | 0.4977 / 0.3351 | computed from Table A.9 p. 66 | 2026-12-21 |
| 10 | **Recomputed** `mean CG / mean UB` | 0.4946 / 0.3310 | computed from Table A.9 p. 66 | 2026-12-21 |
| 11 | **Recomputed** TxPert NR over its 30 settings | 0.3082 | computed from Table A.9 p. 66 | 2026-12-21 |
| 12 | **Recomputed** CellGemma NR restricted to those same 30 settings | 0.4909; CG > TxPert in 30 of 30 | computed from Table A.9 p. 66 | 2026-12-21 |
| 13 | **Recomputed** denominator `v_upper − v_ctrl` range | 0.605 (LINCS unseen cell line) to 1.024; ratio 1.69×; mean 0.866, sd 0.078 | computed from Table A.9 p. 66 | 2026-12-21 |
| 14 | **Recomputed** single-setting weight share in the average | 2.6%–4.4% | computed from Table A.9 p. 66 | 2026-12-21 |
| 15 | **Recomputed** `CC` column nonzero in / range | 31 of 32 settings; −0.109 to 0.048 | computed from Table A.9 p. 66 | 2026-12-21 |
| 16 | **Recomputed** raw macro over 32 settings, CellGemma / MS | 0.4257 / 0.2849 (matches published Benchmark Score 0.426 / 0.285) | computed from Table A.9 p. 66; Figure 1b p. 4 | 2026-12-21 |
| 17 | Independent arithmetic check on Eq. M.13 | 48.92% CG, 32.71% MS; with CC set to 0 → 48.59%, 32.35% | <https://huggingface.co/google/cellgemma-e4b/discussions/15> (rpinho1, 2026-12-03) | 2026-12-21 |
| 18 | Published Normalized Recovery ranking, Pearson Δ | CG 0.489 · Rhaister 0.429 · MS 0.327 · TxPert 0.308 · SE600M 0.269 · Tx1-3B 0.267 · GEARS 0.259 · MLP 0.205 · C2S 0.162 · scGPT 0.128 | report Figure 1b p. 4 | 2026-12-21 |
| 19 | Competitor applicability \|S_m\| | 11–32; counted: TxPert 30, GEARS 16, scGPT 16, Rhaister 13, Tx1-3B 11, SE600M 11, MLP 32, C2S 32 | report §M.3.3 p. 38; Table A.9 p. 66 | 2026-12-21 |
| 20 | Shared gene vocabulary | G = 19,881 canonical HGNC genes, no HVG filtering | report §1 p. 6; §M.3.2 p. 34 | 2026-12-21 |
| 21 | Retraining statement, verbatim | "all models were retrained within a standardized framework … evaluated on identical splits" | report §1 p. 6 | 2026-12-21 |
| 22 | Baseline tuning statement, verbatim | "with hyperparameters tuned per model and dataset" | report §M.3.2 p. 34 | 2026-12-21 |
| 23 | CellGemma fine-tuning: steps / batch / seed count | 13,000 steps; batch 256 sequences (~4.19 × 10⁶ tokens/step); no seeds stated anywhere | report §M.1.2 pp. 25–26 | 2026-12-21 |
| 24 | CellGemma compute | TPU v5p, 8x8x8 torus, 512 chips | report §M.1.2 p. 26 | 2026-12-21 |
| 25 | CellGemma inference sampling | temperature T = 0.7 | report §M.1.2 p. 26 | 2026-12-21 |
| 26 | Training scale | > 564 million single-cell profiles; 500 billion tokens; 10 datasets; 15,905 perturbations | bioRxiv abstract <https://api.biorxiv.org/details/biorxiv/10.64898/2026.12.02.770332> | 2026-12-21 |
| 27 | Prior-fields supplied in-prompt | Mean Perturbation / Mean Cell Line / Mean Global prediction; residual target | report Table M.2 pp. 26–27; §M.1.1 | 2026-12-21 |
| 28 | Residual-prior ablation | MLP Pearson Δ 0.164 → 0.352 when given empirical residual priors | report §A.3.2 | 2026-12-21 |
| 29 | TxPert knowledge-graph caveat, verbatim | "proprietary … PxMap and TxMap … our benchmark evaluates the open-source implementation over public GO and STRING PPI networks, which may influence predictive performance" | report §M.3.2 p. 35 | 2026-12-21 |
| 30 | Coverage disclosure, verbatim | "eight baselines overlap simultaneously on only six cytokine settings … Averaging across differing subsets compares non-equivalent tasks" | report §2.1 p. 6 | 2026-12-21 |
| 31 | Two conflicting Pearson Δ definitions | §2.2: "on differentially expressed genes (DEGs; Pearson Δ)" vs §M.3.3.2: "across all G measured genes" | report pp. 6 and 37 | 2026-12-21 |
| 32 | `pearson_delta` implementation | `pearsonr` on `perturbation_effect(which)` = `pert − ctrl`, `abs=False`; no DEG subsetting in that path | <https://github.com/ArcInstitute/cell-eval> `src/cell_eval/metrics/_anndata.py`, `_types/_anndata.py` | 2026-12-21 |
| 33 | `cell-eval` repo identity / licence | MIT, created 2025-05-04, pushed 2026-07-27; PyPI JSON HTTP 200 | <https://api.github.com/repos/ArcInstitute/cell-eval> | 2026-12-21 |
| 34 | All-gene vs DEG sensitivity (VCC, 50 targets) | all 18,080 genes: CG 0.16371 vs MS 0.16279 (Δ +0.00092, CI −0.00064…+0.00258); top-100 shifts: 0.26765 vs 0.25187 (Δ +0.01577, CI +0.00817…+0.02444) | <https://huggingface.co/google/cellgemma-e4b/discussions/13> | 2026-12-21 |
| 35 | Settings table, per dataset | Tahoe 4 · EmeraldBay 4 · SciPlex 3 · L1000 3 · Nadig/Repl 4 · VCC 1 · Norman 3 · Parse 4 · Dong 4 · TISCH2 2 = 32 | report Table A.9 p. 66 | 2026-12-21 |
| 36 | Code availability, released objects | inference code, weights, tokenizer, expression reconstruction decoders only | report p. 17 | 2026-12-21 |
| 37 | HF repo top level | 13 entries: `.gitattributes`, `config.json`, `tokenizer.json`, `tokenizer_config.json`, `generation_config.json`, `model-0000{1,2,3}-of-00003.safetensors`, `model.safetensors.index.json`, `README.md`, `controls_sample.json`, `kg_sentences.json`, `decoders/` — **no splits, no eval script** | <https://huggingface.co/api/models/google/cellgemma-e4b/tree/main> | 2026-12-21 |
| 38 | Unperturbed Control Baseline, verbatim | "assumes zero perturbation effect (Δ̄ = 0), outputs the paired control cell's unperturbed expression" | report §M.3.1 p. 33 | 2026-12-21 |
| 39 | Mean-Shift Baseline, verbatim | "ŷ = x_ctrl + Δ̄ (M.12)", with perturbation-specific / cell-line / global / linear-additive shift formulations | report §M.3.1 p. 34 | 2026-12-21 |
| 40 | Pretraining overlap check, scope | n-gram (13-/11-gram) comparison of authors' training data vs the **Gemma 4 pretraining corpus** → zero overlap; Gemma 4 cutoff January 2025 | report §M.2.3 p. 33 | 2026-12-21 |
| 41 | CPT corpora | CZ CELLxGENE & HCA "717 curated public scRNA-seq datasets"; scBaseCount "24 species and 10 single-cell task distributions" | report §M.2.1 p. 29 | 2026-12-21 |
| 42 | Split-manifest request | 2 asks (2026-12-01 rpowalski; 2026-12-08 ShaWonandYan); no author reply | <https://huggingface.co/google/cellgemma-e4b/discussions/1> | 2026-12-21 |
| 43 | Leakage question | asked 2026-12-03 (Crollo00); no author reply | <https://huggingface.co/google/cellgemma-e4b/discussions/17> | 2026-12-21 |
| 44 | Norman one-gene-seen tier | 89 conditions stated; max constructible 104; random split reaches 89 ~1 in 100,000 draws at 73 pair-forming genes; public GEARS default split gives 43 | HF #1 (rciccone, 2026-12-09) | 2026-12-21 |
| 45 | Model card vs Table A.9 mean-shift column | differs beyond rounding in 19 rows (11 means, 14 s.e.m.); all 32 CellGemma values agree | <https://huggingface.co/google/cellgemma-e4b/discussions/10> (rpinho1, 2026-12-03) | 2026-12-21 |
| 46 | Norman additive-prior reconstruction | 0.927 on DEGs / 0.827 all genes, ceiling 0.934 / 0.745, published MS row 0.529, global shift 0.664 / 0.557 | <https://huggingface.co/google/cellgemma-e4b/discussions/26> (rciccone, 2026-12-06) | 2026-12-21 |
| 47 | Oracle-list length sweep | 0.931 (100 genes), 0.887 (300), 0.786 (1,000), 0.643 (3,000) vs additive prior 0.927; median run names 1,535 genes | same thread (rciccone, 2026-12-09) | 2026-12-21 |
| 48 | Direction vs shipped no-model baseline (K562) | model 86.4% vs `mean_delta_global` 88.0%; 20-pair gold standard: always-"up" 13/20 vs CellGemma 11/20 | <https://huggingface.co/google/cellgemma-e4b/discussions/30> (alex000100, 2026-12-07) | 2026-12-21 |
| 49 | same audit, quoted from the repo README | "rank takes 85–91 % of the variance and the cell 1 %"; "86.4 % … 88.0 %"; "13/20 and CellGemma 11/20" | <https://raw.githubusercontent.com/alex00010/cellgemma-measured/main/README.md> | 2026-12-21 |
| 50 | Zenodo DOIs of that audit | `10.5281/zenodo.24933554` (artefact), `10.5281/zenodo.24943842` (preprint) | linked from the same README / discussion #30 | 2026-12-21 |
| 51 | ingenix reproduction provenance tiers | 7 `exact`, 9 `eqm6_locked`, 9 `eqm6_partial`, 7 `proxy` = 32 | <https://huggingface.co/ingenix/cellgemma-reproduction> README §2 | 2026-12-21 |
| 52 | ingenix all-32 macro, CellGemma | 0.285 (vs its prompt prior 0.254) | same README, "By Modality (All 32 Settings)" | 2026-12-21 |
| 53 | ingenix paper-reference columns | *Paper MS* 0.285, *Paper CG* 0.426 | same README | 2026-12-21 |
| 54 | ingenix exact-tier result | CellGemma 0.235 vs paper MS 0.268 (7 settings) | same README, provenance-tier table | 2026-12-21 |
| 55 | ingenix decoder wrong-sign rate | 35.2% overall; 42–45% on Norman/Parse/EmeraldBay | same README, key findings | 2026-12-21 |
| 56 | HF discussion thread counts | 41 threads, 132 comments, `repoOwner.isParticipating` false on all 41 | <https://huggingface.co/api/models/google/cellgemma-e4b/discussions?p=0> + all 41 `…/discussions/{n}` | 2026-12-21 |
| 57 | `emailfrom` identity | community user (`isPro: false`), not the google org | <https://huggingface.co/api/users/emailfrom/overview> | 2026-12-21 |
| 58 | bioRxiv preprint (primary claim) | `10.64898/2026.12.02.770332`, v1, 2026-12-07, `"published": "NA"` | <https://api.biorxiv.org/details/biorxiv/10.64898/2026.12.02.770332> | 2026-12-21 |
| 59 | audit preprint 1 | `10.64898/2026.12.06.771668`, 2026-12-08, Pham / Nguyen / Dang Dinh | <https://api.biorxiv.org/details/biorxiv/10.64898/2026.12.06.771668> | 2026-12-21 |
| 60 | audit preprint 2 | `10.64898/2026.12.11.773294`, 2026-12-14, Chai & Karniadakis | <https://api.biorxiv.org/details/biorxiv/10.64898/2026.12.11.773294> | 2026-12-21 |
| 61 | Split-half ceiling, gene-set dependence | Norman K562 pairs: 0.745 all genes vs 0.934 DEGs only | HF #30 / #33 (rciccone, alex000100) | 2026-12-21 |
| 62 | Family zero-shot evaluation (fmaudit) | "Within a species, FM embeddings annotated cells as accurately as principal components" | <https://www.biorxiv.org/content/10.64898/2026.11.03.763968v1> (as recorded in the earlier landscape note §3a) | 2026-12-21 |
| 63 | y12uc231/cellgemma-analysis | created 2026-12-02; self-declared Claude-Code synthesis, not an evaluation | <https://api.github.com/repos/y12uc231/cellgemma-analysis> | 2026-12-21 |

## Rows that are NOT numbers but drives the audit

- **Eq. M.13 page reference** — report p. 38 (confirmed by the page anchor used in HF #15, which
  links `cellgemma-report.pdf#page=38`).
- **Table A.9 page** — p. 66 (HF #10 and #13 link `#page=66`).
- **§M.3.2 page** — pp. 34–36; **§M.2.3** — pp. 32–33; **§M.2.1** — p. 29; **Code availability** — p. 17.

## Provenance of the audit's own method statements

- Recomputation rows 7–16 were produced this session in-shell from the per-setting values printed in
  Table A.9 (self-contained Python, no files written). The `CG`/`TxPert`/`UB`/`CC`/`MS` columns were
  transcribed from the report's own Table A.9 text extraction; the 32-setting count was verified by
  counting the transcribed rows and matching it to the report's stated `N_settings = 32`.
- Row 17 (independent check of the same arithmetic, and the CC→0 counterfactual) was found after my
  own computation and agrees with it. I record it as corroboration, not as the source of my figure.
- The thread counts in row 56 were produced by fetching all 41 discussion endpoints and counting
  comments and authors; no thread was summarised without being opened.
- Free-search queries: 3, all `VERDICT: ok`, source piles saved under
  `~/tools/web-search/.runs/free-search/20261221T095208Z`, `…20261221T095218Z` and
  `…20261221T095236Z`. None of the three queries surfaced any additional independent evaluation
  beyond the ones already listed.

## What I did NOT verify, and could not

- **48.9% from the released weights** — not reproducible without the harness and split IDs (audit
  §3b). No attempt made; would require the withheld manifest.
- **The third-party suites' own numbers, other than those quoted directly from their READMEs and
  threads** — the six bioRxiv/ChemRxiv/engrXiv/preprints.org audits listed in the earlier identity
  note were not read this session (title/DOI only, two of them via a live bioRxiv API call).
- **Whether the CPT corpora contain any of the 32 held-out screens** — no document states it; I did
  not attempt to intersect them.
- **Model-card-vs-table mean-shift discrepancy cause** — not investigated beyond confirming the
  report of it in HF #10; I did not re-extract the model-card benchmark table myself.
