# Biological Foundation Models discovery audit — 2026-12-04

## Local preview and result

This is an unpublished **2.5.0 preview** on branch `agent/v2.5.0-2026-12-refresh`, derived from commit `ccf5b8b` (the published 2.4.0 release; full SHA in `refresh-2026-12-04/reviewed_changes.json`). `release_ref` remains null. No push, release, tag or remote write was performed.

- Baseline: 538 displayed records, 77 under review.
- Added: 55 displayed records (42 from this cycle's discovery lanes, 13 from the re-review of November's discovery leads).
- Promoted from the under-review register: 8 (Thalamus-Reasoning, formerly OmicsLM; scPMMI; CerS-Path; PhaGen; Chemical Dice Integrator; S2F-Agent; mRNAutilus; and the 2025 Virtual Cell Challenge data, split from the 2026 edition, which stays held).
- Retired from the register: 2 (Atlas, the RudolfV successor, after a third review found no reusable access route; BioReason, whose authors stated they will not release the checkpoints).
- Placed on the under-review register: 43.
- Corrected existing records: 20.
- Current catalog: **601 displayed records**, **110 under review**.

| Modality | Added this cycle |
|---|---|
| DNA (7) | Apicomplexan GPN, Brieno, BryoCAD, CreatiPhage, FunDLM, GenNA, Nammu |
| RNA (6) | 3UTRBERT (Yang et al.), B-RANKO, LncRFM, LUNA-FM, RNA-X, RNAtomy |
| Protein (7) | APCyc, HyInv, HyPLM-Flash, LEMON-ZEST, Pallatom, ProTEUS (mutation-resolved world model), ProtScribe |
| Complex (4) | BioEmu2, Mol-1, OriDynamics, PartiDesign |
| Molecule (9) | ANI, ECENet, ILMlip, MHG-GED, Nahual, OMNI-P3x, PET-rho-OMol25, SELFIES-TED, UltraMS |
| Single cell (6) | Bloom (Allen Institute), CellScribe, EMBER, GPCT, scOntoFM, scUNVEIL |
| Spatial / imaging (7) | C-LiTE, MorphEm (CHAMMI-75), SciCore-Omics, STED-FM, THREADS, VirTues-M2, μSAM |
| Multimodal (2) | OmniBioTE, OmniGene-4 |
| Platform (3) | NVIDIA BioNeMo Inference Runtime, Ovo, ProteinDJ |
| Benchmark (4) | DGEB, eva (kaiko.ai), PRETZEL, ProteinWorkshop |

Some names collide with displayed records that are different models: ProTEUS is not the ICML 2024 Proteus structure generator (`bfm-proteus`), eva (kaiko.ai's evaluation framework) is not the EVA RNA model (`bfm-eva`), and Nahual (a language-and-atoms sequence model) is unrelated to the Nahual framework mentioned in `bfm-jump-lite`. Each new record carries a distinguishing name.

All 63 new or promoted records carry `verified: 2026-12-04` and `verified_with_limits`; 21 carry non-commercial terms on at least one artifact or access route. Corrected records carry `date_modified: 2026-12-04` and keep their earlier verification date.

## Method

Twelve independent lanes ran: one per modality, a calibrated-uncertainty lane, and a lane for the bio.rodeo feed, the watchlist and a rename/new-version sweep. Each lane checked candidates against a normalized identity baseline of the 538 displayed records, the 77 held records and November's 93 discovery leads (names, aliases, URLs). The main window was 2026-11-06 to 2026-12-04, with a back-sweep to 2026-10-10. Lanes report about 118,000 screened metadata items; queries overlap, so this is not a count of distinct papers.

Every proposed addition and promotion went to a separate agent instructed to refute it, which re-fetched the primary sources and checked identity (including same-name collisions), scope, released artifact, exact terms for code, weights, data and API, every URL, and the wording. Of 49 discovery proposals, 48 survived (45 with corrections, which were applied) and one was rejected on scope (CUBE, a study-specific supervised model; October rejected it as well). Of 14 lead acceptances, 13 survived and one was sent back to hold. All 8 promotions survived.

Six discovery proposals that survived their refuter are held rather than added, because another lane or the catalog's rules raised a point the refuter did not settle: Carbon-X has no paper or technical report of its own; Vermeer's checkpoints mostly carry no licence; RumiFold (a LoRA adapter set over a general-purpose LLM), CellGemma (a perturbation-response predictor), scvi-hub (a hub of task-specific reference models) and AUTOENCODIX (an autoencoder framework with small pretrained models) wait for an owner ruling on whether their class is in scope. Each is recorded with its reason and `reconsider_when`.

Every addition was also matched against all earlier evidence in this repository, back to July 2026, not only against November's baseline. scUNVEIL, rejected in August as a training pipeline without a released model, now has released weights. Apart from November leads and held records, which are re-reviewed by design, no other addition had an earlier decision.

The refuters were tested with ten planted controls across the three catalogs: real models or tools whose records were correct except for one field. The three FM controls carried a subtle licence error each (a dropped no-derivatives term, a code licence named where the repository has none, a permissive weights licence swapped for another). All three were caught with the correct value. The controls are not in any payload.

After review, every arXiv and bioRxiv identifier, GitHub repository and Hugging Face model cited by an addition or promotion was resolved again at the source by a script: all resolve, and the resolved titles match the records.

November's 93 discovery leads were each re-checked by a second agent: 13 accepted (each then adversarially reviewed), 35 placed on the register, 34 kept as leads, 9 rejected and 1 matched an existing record.

All 77 held records were re-reviewed against their recorded `reconsider_when` conditions: 67 stay held, 7 were promoted, 1 was split and 2 were retired. No weights were downloaded or run.

Machine-readable decisions: [`candidate_decisions.json`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/refresh-2026-12-04/candidate_decisions.json), [`hold_reviews.json`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/refresh-2026-12-04/hold_reviews.json) and [`reviewed_changes.json`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/refresh-2026-12-04/reviewed_changes.json) (the migration payload).

## Gaps carried from earlier cycles

- **Calibrated uncertainty.** The lane proposed ANI (each published model is an eight-network ensemble, and TorchANI returns the ensemble spread as a per-prediction uncertainty signal) and scvi-hub (held on scope). It rejected 29 candidates, mostly single-task predictors or methods without a pretrained artifact. Calibrated uncertainty remains rare among released biological foundation models.
- **bio.rodeo feed.** The feed resumed once: a single batch on 19 November added 57 newly dated entries and back-filled 92 older models. The newly dated entries were checked against the baseline; the back-fill was screened by name, which surfaced two IBM FM4M family members the index lacked (SELFIES-TED and MHG-GED). About 2,160 older name-level feed entries from October remain unscreened.
- **Watchlist.** NeuralPLexer3 still has no released artifact and stays held. Vilya has no new code, weights or paper.

## Held records

- **Kept on hold (67),** with refreshed reasons.
- **New on the register (43):** 35 leads that a second agent judged substantive and in scope, one lead sent back by its refuter (mdRNAcat), the six discovery proposals above, and the 2026 edition of the Virtual Cell Challenge, which has no post-challenge data release with an explicit licence yet.

Discovery candidates that a lane held this cycle, and that no second agent examined, stay in `candidate_decisions.json` as leads and are not placed on the public register.

## Corrections to existing records

Each correction proposed by a lane went to a further agent per record. It corrected 19 records, made no change to 4, and rejected what it could not confirm. A twentieth correction came from the post-change link re-check: OMNI's largest model (OMNI-L) is no longer public, and the three remaining sizes are now CC BY-NC-ND 4.0 behind an automatic access request rather than CC BY-NC 4.0 and ungated; the record was corrected from the Hugging Face Hub API, without a separate agent. Examples: new versions and family members (ESMFold2.1 and its Fast variant, CodonFM-Encodon 5B checkpoints, UBio-MolFM V1.5, K-Fold 1.1 and 1.2, Rosetta Foundry 1.0, the ProteinGym framework preprint); journal versions (structRFM in Nature) and new preprints (RudolfV 2 on medRxiv, mRNABench v2, whose article licence changed); access and licence wording (Cell-DINO weights are non-commercial and request-gated, AlphaGenome's paid Google Cloud and Hugging Face routes, HelixFold3's non-commercial code and parameters, MGM2's new MIT code licence, HydraRNA's MIT Zenodo release, MarinDNA's training-data scope); moved repositories (ESM-2 now at the archived Biohub repository) and dead links (S-PLM V3 weights no longer public; Monroe's checkpoints moved to `checkpoints/`). The two links that the weekly CI audit reported as 404 (Monroe's checkpoint folder and two MGM2 script folders) are fixed.

## Coverage limits

This is a bounded discovery sweep with adversarial verification of every admission. It is **not a systematic literature review and does not assure that every release was found**. bioRxiv and medRxiv landing pages and full texts returned HTTP 403 to scripted access in every lane, so code- and data-availability statements of bioRxiv-only preprints were not read; artifact checks for those rest on the bioRxiv API, official repositories and model hubs. OpenAlex was unavailable to several lanes (shared quota), GitHub repository search hit its rate limit in some lanes, and the arXiv API throttled some lanes, which then fell back to listing pages screened at title level. Only records with a proposed correction were re-verified; the other displayed records keep their earlier verification dates.

## Local checks

- The dated migration (`scripts/apply_2026_12_04_refresh.py`) is idempotent: a second run left every canonical JSON file, including the resource metadata, byte-identical.
- `build.py`: generated artifacts byte-stable. `validate_catalog.py`: pass after the link audit (one expected warning, null release reference). `git diff --check`: clean.
- Link audit: 2,540 unique URLs across 4,529 occurrences: 3,206 occurrences reachable, 1,313 restricted, 0 missing, 8 network errors and 2 HTTP errors. Hugging Face answered most audit requests with 429, so every non-reachable Hugging Face URL was re-checked slowly through the Hub API: all 326 repositories, collections and paper pages resolve; the one exception, OMNI-L (401), led to the OMNI correction above and is no longer cited. Re-fetched with curl, the PLOS page and the Europe PMC records answer 200 (one Europe PMC record that answered 200 earlier the same day timed out again); the AIP DOI for the ANI-1x paper returns 403 to scripts (publisher bot block); ODesign's web server has been unreachable since November and is marked unverified in its record. Restricted bioRxiv and publisher pages were not re-checked and are not counted as verified. Two pre-change 404s reported by the weekly CI audit (Monroe's checkpoint folder, two MGM2 script folders) are fixed, and a cited Hugging Face file that does not exist (LEMON-ZEST's config.json, used to show its absence) was removed. Details: [`refresh-2026-12-04/link_recheck.json`](https://github.com/MichaLie/bio-foundation-models-wiki/blob/HEAD/evidence/refresh-2026-12-04/link_recheck.json).
- Maintenance harness (`maintenance/run_maintenance.py --mode release --skip-links`, the CI gate): every check passes except the release build's expected stop on the null release reference.
- `validate_catalog.py --release` is expected to fail only on the null release reference. Governance was not weakened.

Publication remains a separate step that needs the owner's explicit approval.
