# AGENTS.md — Imperial BioHack (Helical track)

> Every AI agent on this team (Claude Code, Cursor, Codex, ChatGPT, etc.) reads this file first.
> It lives in the repo root and is the single source of truth. Don't paste context between agents. Point them here.
> Claude Code reads `CLAUDE.md` automatically, so create one containing only `@AGENTS.md`.

---

## 1. Project (edit rarely)
- **What we're building:** a ranked CSV of 100 Crohn's disease drug targets (focus cells: fibroblasts
  and macrophages) from the IBDverse terminal-ileum single-cell atlas, plus a half-page rationale.
- **Track / judging criteria:** Helical track. Scored out of 100: hit recovery against a hidden list
  built from genetic / clinical / experimental evidence (35 overlap + 15 ranking quality), functional
  coverage of IBD biology (25), rationale (25). Must beat the DE baseline on the leaderboard. Two
  submissions; the best counts.
- **Demo must show:** <TODO> (build plan: a presentation only if we make the top three; keep
  `out/submission_annotated.csv` for answering questions)
- **Deadline:** Submission 1 by 20:00 Sat 28 Nov (aim 19:55); Submission 2 by 11:00 Sun 29 Nov;
  hackathon closes 12:00 Sun.
- **Stack:** Python 3 (pandas, numpy, scipy, scanpy / anndata, pyarrow, gseapy; `requirements.txt`).
  Helical `helical` package: Geneformer fine-tuned (healthy vs CD inflamed) + in-silico knockout, run
  on Modal (A10G). Data: IBDverse TI atlas (E-MTAB-16999, Helical S3), Open Targets Platform GraphQL
  (MONDO disease IDs), HGNC gene set, MSigDB Hallmark 2020.
- **Pipeline:** pseudobulk by cell type × donor → 5 channels (specificity, disease, trend, genetics,
  clinical; + perturbation for Sub 2), each rank-normalised 0–1 → weighted sum × tractability → top 100.
  Full rules, weights and timeline: `docs/team_rules.md`.
- **Repo layout:**
  - `/src/00_recon.py`–`30_expression_scores.py`, `merge.py`, `compare_variants.py`, `sanity_checks.py`:
    atlas recon, gene map, pseudobulk, expression scores, merge, checks (owner: Zaki)
  - `/src/40_priors.py`, `41_blacklist.py`: Open Targets genetics, clinical, tractability, blacklist (owner: Avani)
  - `/src/modal_app.py`, `50_finetune.py`, `60_insilico_ko.py`: Modal app, Geneformer fine-tune, knockout (owner: Finn)
  - `/src/check_contract.py`: validates every handover file (shared; change only via Decisions log)
  - `/scores`: handover CSVs between parts (each file owned by its producer, see section 4)
  - `/ref`: small shared reference lists (owner: whoever produces each file, see section 4)
  - `/out`: submission, annotated submission, variants, rationale (owner: Zaki; `rationale_B_notes.md`: Avani; `model_report.md`: Finn)
  - `/docs`: team rules, packets A/B/C, decisions, recon, sanity report, rationale skeleton (owner: Zaki)
  - `/status/<name>`: per-person status files (each person only)
  - `/data`: atlas and caches, gitignored, never committed

## 2. Rules for agents
0. **At the start of every prompt: `git pull --rebase`, then read `INSTRUCTIONS.md` and do any open `[ ]` order in your person's section.** Only Zaki edits that file.
1. Read this whole file before doing anything.
2. Only touch files in your owner's area (section 3). If you need a change elsewhere, add it to **Blockers / requests** instead.
3. Don't change shared interfaces (section 4) without logging it in the **Decisions** log.
4. When you finish a task, update `status/<name>/LATEST.md` + `status/<name>/log.md` (format in `docs/team_rules.md` rule 9) and commit with a clear message. Section 5 below is only a one-line pointer + Avani's handover. Don't duplicate status there (it causes merge conflicts).
5. Keep entries short: bullets, no essays.
6. If anything here contradicts what you're told in chat, flag it. Don't silently pick one.

## 3. Owners
| Person | Area | Agent(s) they use |
|---|---|---|
| Zaki (lead) | Packet A: recon, gene map, pseudobulk, expression scores, merge, submissions, rationale | Claude Code |
| Finn | Packet C: Modal / Geneformer fine-tune + in-silico knockout | Claude Code |
| Avani | Packet B: Open Targets genetics, clinical precedence, tractability, blacklist, rationale notes (leaves ~20:00 Sat) | Claude Code |

## 4. Shared interfaces (the contracts between our parts)
Authoritative contracts: `docs/team_rules.md` ("File contracts"). Gene key everywhere = Ensembl ID
(`ENSG` + 11 digits, no version), with `symbol` alongside. Scores are in [0, 1]; no evidence = 0.
- `python3 src/check_contract.py <file>`: CSV → prints `OK`, or `FAIL` + problems (exit 1). Contract chosen by file name. Run before every push.
- `python3 src/merge.py [--variant A|B|C] [--no-trend]`: `scores/*` + `ref/soft_downweight.txt` → `out/submission.csv` (or `out/variants/submission_<V>.csv`) + `_annotated.csv`; full ranking in `data/`.
- Data file: `data/IBDverse_TI_atlas_300k_cells.h5ad` (gitignored). `X` = raw UMI counts; obs `individual_id` (donor = sample), `condition` ∈ {Healthy, CD_uninflamed, CD_inflamed}, `label`, `category`; var `gene_ids` = Ensembl. See `docs/recon.md`.
- Data file: `ref/celltype_groups.csv` (Zaki), columns: group, category, label, n_cells (12 groups).
- Data file: `scores/scores_expression.csv` (Zaki), one row per gene × cell type (fibroblast, macrophage), columns: ensembl_id, symbol, cell_type, pct_expressing, log2fc, pval, rho_trend, score_specificity, score_disease, score_trend.
- Data file: `ref/candidates_for_ko.txt` (Zaki → Finn): 2,500 Ensembl IDs, one per line, best first.
- Data file: `scores/scores_priors.csv` (Avani), one row per gene, columns: ensembl_id, symbol, gen_IBD, gen_CD, gen_UC, l2g_IBD, l2g_CD, l2g_UC, twas_hit, score_genetic, clin_max_phase, clin_ibd, score_clinical, tract_class, tract_multiplier.
- Data file: `scores/blacklist.txt` (Avani): one Ensembl ID per line, hard removal. `scores/blacklist_counts.csv`: class, pattern, n_removed. `ref/soft_downweight.txt`: Ensembl IDs × 0.85.
- Data file: `ref/clinical_overrides.csv` (Avani), columns: symbol, ensembl_id, clin_max_phase, clin_ibd, drug, source_note (cited raises only).
- Data file: `scores/scores_perturbation.csv` (Finn), columns: ensembl_id, symbol, cell_type, shift, null_z, score_perturbation; plus `out/model_report.md`.
- Data file: `out/submission.csv` (Zaki), columns: rank, gene (exactly 100 rows, ranks 1–100, HGNC symbols).
- Modal (Finn): `src/modal_app.py`, volume `biohack`, atlas at `/vol/atlas/IBDverse_TI_atlas_300k_cells.h5ad`.

## 5. Status (each person / their agent updates ONLY their own block)

### Zaki
- Live status: `status/zaki/LATEST.md`

### Finn
- **Status:** 
- **Done:** 
- **Next:** 

### Avani
- Status: see `status/avani/LATEST.md`
- **Handover:** Finished: `scores/scores_priors.csv` (contract OK), blacklist, soft down-weight, `ref/clinical_overrides.csv`, `out/rationale_B_notes.md` (a–d). Rebuild priors offline: `python3 src/40_priors.py --from-cache` (~5 s, reads `ref/opentargets/`). **TWAS: SCRAPPED entirely** (Zaki, 19:35) — not half-done, not pending, no owner needed. All `twas_hit = 0` and they stay 0; the code handles the missing `ref/twas_devall2022.csv` by design. Half-done instead: **the `clin_ibd` co-medication fix** (22 of B's 63 anchors are co-medications that inherited the trial's IBD indication) — see `docs/clin_ibd_fix.md` and `status/avani/LATEST.md`.

## 6. Blockers / requests
- [ ] <who> needs <what> from <whom>

## 7. Decisions log (append only, newest at bottom)
- <time> <decision> (<who>)
- **Sub 1 SUBMITTED — variant B.** `out/submission.csv` (a568ef5): 100 rows, `check_contract.py` OK, smoke 8/9 (IL12B IL23A IL6ST ITGA4 JAK1 OSMR TNF TNFSF15; IL11 absent), 63 anchors in the top 100, rationale 324 words. Perturbation channel carried no weight. Leaderboard score vs DE baseline: TBC. Closes Z5 (Zaki; confirmed in chat 22:06)
- 19:35 **TWAS scrapped entirely** (Sub 1 and Sub 2), reversing the TWAS decision (item 3) in `docs/decisions.md`. It's an IBD-wide list against a Crohn's-only atlas, acts only as a 0.5 floor so it can lift nothing already scoring above that, over-calls via correlated neighbouring genes, and the anchors already carry the 6 known targets with zero OT genetics. `twas_hit` stays 0; the missing ref file is handled by design. For Sub 2 the rationale states it as a deliberate exclusion, not a retrieval failure (Zaki)
- 19:15 Added `INSTRUCTIONS.md` (Zaki-only orders file; agents pull + read it every prompt). Live status lives in `status/<name>/LATEST.md`, not section 5 (Zaki)
- 19:10 CLAUDE.md now contains only `@AGENTS.md`; the previous shared rules, contracts and timeline moved unchanged to `docs/team_rules.md` (Zaki)
- 22:45 **Sub 2 plan agreed.** Sub 1 scored 53.63 (3rd of 14; overlap 21.00 = 60 hits, ranking 9.35, functional 14.29, rationale 9). Organisers' general comment: too much Open Targets prior, not enough added on top. Sub 2 adds three new things — a cell-cell signalling circuit channel (Finn, `src/70_circuit.py`, weight 0.15), in-silico overexpression for a block/activate direction label (Finn, `scores/scores_direction.csv`), and the knockout extended to all 100 submitted genes (only 44 were ever tested). Perturbation enters at 0.10. Drugability v2 adopted. The top 100 is re-ordered by confidence tier. The "already raised before inflammation" channel was proposed and dropped. (Zaki)
- 22:45 **Sub 2 weights fund the new channels from the atlas side, not Open Targets.** specificity 0.10, disease 0.10, trend 0.05, knockout 0.10, circuit 0.15 (atlas+model 0.50); genetics 0.30, clinical 0.20 (OT 0.50, unchanged from Sub 1). Genetics and clinical are what produce hits and Sub 1 leads the board on hits, so their weight is held constant. Starting point — re-measure with `src/drugability_eval.py` before submitting. (Zaki)
- 23:00 **18 co-medication anchors dropped; anchors go 63 -> 45.** ATP4A ATP4B CRBN CUL4A DDB1 GHR GIPR GLP1R HMGCR MC2R NCBP1 NCBP2 PPARA RBX1 SLC5A2 SLC6A2 SLC6A3 XDH. All 18 have Crohn's genetic score exactly 0; 9 have no atlas signal at all; on pure score the best of them ranks 125th of 16,685, so none would be in the top 100 on merit. The freed slots go to genetics-backed genes led by NOD2 (CD 0.92), which was absent from Sub 1 entirely. Sub 1 also contained 0 of 10 autophagy / bacterial-sensing genes, the likeliest missing functional theme. Accepted risk: if the hidden list is a raw Open Targets clinical query, this costs up to 6 points of overlap. The cut happens in src/merge.py: genes flagged in ref/direction_flags.csv (via drugability v2's direction_factor) are excluded from the anchor set. Measured under Sub 2 weights, removing anchor status alone is sufficient - the best of the 18 then ranks 213 (RBX1), 305 (HMGCR), 479 (CUL4A). The direction_factor 0.5 is a backstop only. (Zaki)
- 23:00 **Packet B closed, no new owner needed.** Drugability v2 demotes the same genes the `clin_ibd` co-medication fix was meant to remove, so that fix is redundant. (Zaki)

- 23:40 `check_contract.py`: added contracts `scores_circuit` (ensembl_id, symbol, cell_type, partner_symbol, direction, score_circuit; key gene x cell_type; direction in {macrophage->fibroblast, fibroblast->macrophage}) and `scores_direction` (ensembl_id, symbol, cell_type, shift_ko, shift_oe, direction; direction in {block, activate, unclear}). Additive only; existing contracts unchanged and still pass. (Finn)
- 00:55 **Circuit channel: monocytes added as SENDERS ONLY** (option a). `scores_circuit` contract `direction` now also allows `monocyte->fibroblast`, `monocyte->macrophage`; `cell_type` stays {fibroblast, macrophage}: monocyte genes are never scored as targets and are not merged into the macrophage group. Tested against (b) % of inflamed cells and a matched loosening control (`src/72_circuit_experiments.py`): (a) +26 pairs, 24 not OSM, 77% of added ligands Hallmark-inflammatory vs 33% baseline / 20% control; (b) was indistinguishable from the control. (Finn, approved by Finn; Zaki informed via status)
