# INSTRUCTIONS.md — orders from Zaki to each agent

> **Only Zaki edits this file.** Agents read it, never write to it.
> Every agent: at the start of EVERY prompt, run `git pull --rebase` and re-read this file.
> If your section has an open `[ ]` order, do it (it outranks your packet's default plan, but not
> the rules in AGENTS.md). When done, say so in your `status/<name>/LATEST.md` under "Done since
> last update", quoting the order ID. Don't tick the box here; Zaki ticks it.
> If an order is unclear or conflicts with AGENTS.md / your packet, put a question in your
> LATEST.md "Questions for Zaki" and carry on with the rest.

Last edited: 22:45 Sat. **The team is now two people: Zaki (Packet A) and Finn (Packets B + C).**
Avani left at 20:00; her handover is `docs/handover_B.md`. Packet B needs no new work — see S4.

---

## Why Sub 2 looks like this (read once, both agents)

Sub 1 scored **53.63, 3rd of 14**. Breakdown: overlap 21.00/35 (= **60 hits, the most on the
board**), ranking quality 9.35/15, functional 14.29/25, rationale **9/25**.

The organisers' general comment: *"Seeing a lot of opentarget priors — the scoring on biological
rationale is going to be low — your method doesn't offer much on top of what Open Targets gives
you, which is not what we're looking for per se."*

Measured against our own Sub 1: 63 of the 100 genes are anchors placed by Open Targets clinical
phase alone, 27 have no RNA evidence at all, 48 take at least half their score from the two Open
Targets channels, and only 12 would make an RNA-only top 100. The criticism is correct.

**But hit recovery still rewards Open Targets-like lists, and we lead on it.** The two teams with
strong rationale marks have 2 and 4 hits and sit near the bottom. So Sub 2 **keeps the hits** and
changes **what the atlas and the model are visibly doing**. Nobody is pivoting to a model-only list.

Best of the two submissions counts and the rationale is re-marked, so Sub 2 carries no downside
risk. Full detail: `BioHack_status_Sub2_plan.xlsx`, tabs "Overview", "To come tonight", "Weightings".

## Sub 2 shape (settled, 22:45)

| Channel | Sub 1 | Sub 2 | Source |
|---|---|---|---|
| Cell-type specificity | 0.20 | 0.10 | atlas |
| Disease specificity | 0.20 | 0.10 | atlas |
| Monotonic trend | 0.10 | 0.05 | atlas |
| Geneformer knockout | — | **0.10** | model |
| **Signalling circuit (NEW)** | — | **0.15** | atlas |
| *atlas + model subtotal* | *0.50* | *0.50* | |
| Genetics (Open Targets) | 0.30 | 0.30 | OT |
| Clinical precedence (Open Targets) | 0.20 | 0.20 | OT |
| *Open Targets subtotal* | *0.50* | *0.50* | |

**The two new channels are funded out of the atlas side, not the Open Targets side.** Genetics and
clinical precedence keep exactly their Sub 1 weight, because those two channels are what produce
hits and Sub 1's 60 hits are the best score on the board. The circuit channel reads the same atlas
as specificity/disease/trend and does the same job better, so it takes weight from them.

`tract_multiplier` is replaced by drugability v2's `drug_multiplier × direction_factor`.
These weights are a **starting point and must be re-measured** before submitting.

Three new things, in priority order: **S1** the signalling circuit channel, **S2** in-silico
overexpression for block-or-activate direction, **S3** the knockout extended to all 100 submitted
genes. Plus **re-ordering** the final 100 and a **rewritten rationale**.

Dropped: the "already raised before inflammation" channel (healthy vs CD-uninflamed). Zaki's call.


## The anchor rule changes for Sub 2 (settled 23:00, Zaki)

Sub 1 forced **63** genes into the top 100 on the strength of an IBD drug at phase >= 3. Open
Targets attaches a trial's indication to every drug in that trial, so trial co-medications inherited
an "IBD phase 4" record and took anchor slots. **18 of the 63 are such artefacts and they are
dropped from the anchor set for Sub 2, leaving 45 anchors and 55 earned slots.**

Dropped: `ATP4A ATP4B CRBN CUL4A DDB1 GHR GIPR GLP1R HMGCR MC2R NCBP1 NCBP2 PPARA RBX1 SLC5A2
SLC6A2 SLC6A3 XDH`

The evidence for dropping them, measured on our own score files:
- All 18 have a Crohn's genetic association score of **exactly 0**.
- 9 of the 18 have **no atlas signal at all** (specificity, disease and trend all 0). ATP4B, GLP1R
  and SLC6A3 appear in 0.0% of fibroblasts and macrophages.
- The remaining 9 are general cellular machinery (ubiquitin ligase parts, mRNA cap-binding) that
  every cell makes and that rises in inflamed tissue because everything does.
- **On pure score with no anchor rule, the best of the 18 ranks 125th of 16,685. None would be in
  the top 100 on merit.**
- The 18 freed slots go to genes our own genetics channel ranks highly: NOD2 (CD genetics 0.92),
  PTPN22 (0.86), CCL2 (0.72), SNX20 (0.70), IKZF1 (0.62), ERAP1, ERAP2, CCR2, VCAM1, ITGAL, C3,
  APOE, SHC1 and others.
- **NOD2 is not in the Sub 1 top 100.** It is the first and best-known Crohn's susceptibility gene
  and has the maximum Open Targets genetic score. It was crowded out by the artefacts.
- Our Sub 1 list contains **0 of 10** autophagy / bacterial-sensing genes (NOD2, ATG16L1, IRGM,
  LRRK2, CARD9, RIPK2 ...), against 6/8 for trafficking and 4/9 for IL-23/Th17. That missing pillar
  is the best candidate for the functional theme we are short on (functional scored 4 of 7 steps).

Known risk, accepted: if Helical built the hidden list by querying Open Targets clinical evidence
mechanically, their list carries the same contamination, those 18 were hits, and we lose up to 6
points of overlap. The brief names genetic evidence first and the organisers' comment criticises
reliance on Open Targets priors, so the list is unlikely to be a raw Open Targets clinical query.

**Where the cut actually happens — three files:**
1. `ref/direction_flags.csv` — Avani's curated hand-check of the Sub 1 top 100. All 18 are named
   there with a reason each. This is a hand-checked exclusion list, not a rule; say so in the
   rationale (decision 21).
2. `src/drugability.py` (branch `drugability`, artefact mode) — sets `direction_factor = 0.5` for a
   flagged gene only when the concern is artefact / not-a-real-target **and** the gene has no human
   genetic evidence. All 18 qualify. Output: `out/drugability/drugability_scores.csv`.
3. `src/merge.py` (order Z12) — **this is where they leave the list.** Genes with
   `direction_factor < 1` are excluded from the anchor set, so they never get the forced slot.

Measured under the Sub 2 weights: with anchor status removed and **no** `direction_factor` applied,
the best of the 18 is RBX1 at **rank 213**, then HMGCR 305, CUL4A 479. **None is near the top 100.**
So the anchor rule was the only thing putting them there, and removing anchor status alone is
sufficient. The `direction_factor` of 0.5 is a backstop, not the mechanism: it moves RBX1 from 213
to 1,846. Keep it, but do not rely on it — the assertion to write is on the anchor set.

---

## Sub 2 as built tonight (Z14, 23:28 — written by Zaki's agent, authorised for Z14 only)

**Candidate:** `out/variants/submission_S2.csv` (+ `_annotated.csv`), commit 817fbb2, approved by Zaki.
Rebuild: `python3 src/merge.py --variant S2` (writes `out/variants/` + `data/ranking_S2.csv`; the
default `python3 src/merge.py` is still Sub 1). It is **not** `out/submission.csv` yet: at 10:30 copy
the final `out/variants/submission_S2.csv` over it.

**Shape, exactly as coded (`WEIGHTS_S2` in `src/merge.py`):** the 22:45 table above, unchanged.
- Circuit (0.15) reads `scores/scores_circuit.csv` if it exists, joined on ensembl_id + cell_type;
  **today it is absent, so it scores 0** and ranks nothing. Missing circuit = ship without it, no code change.
- Knockout (0.10) = `scores/scores_perturbation.csv` (still the old 2,500-gene run; 4,732 rows scored).
  **Knockout credit is zeroed for 14 dissociation-stress genes** (`DISSOCIATION_IEG`, van den Brink 2017):
  FOS was the top knockout hit (z 14.8) on a technical signal. FOS 51 -> 156, IL7R in at 100.
- Multiplier = drugability v2 `drug_multiplier x direction_factor` (`out/drugability/drugability_scores.csv`).
- Anchors: B's rule minus direction-flagged genes. **Hard checks (script exits on failure): exactly 45
  anchors, all in the top 100, none of the 18 co-medication genes in the top 100** (best is RBX1, 1,854).
- **Order (Z13):** top 100 sorted by confidence tier, then score. T1 clinical >= 0.75 AND (RNA signal OR
  genetics >= 0.3); T2 genetics >= 0.9 AND RNA signal; T3 clinical, no RNA; T4 the rest. Counts 30/22/15/33.
  Picked by AP@100 sweep (`src/tier_eval.py`): mean proxy AP 0.342 (score order) -> 0.424; pursued AP
  0.349 -> 0.544. Sub 1 as submitted: 0.326 / 0.320.

**vs Sub 1:** 78 kept, 22 out (the 18 co-medication genes, UBE2L3 essential-gene rule, PRDM1, DCBLD1,
RPS6KA2), 22 in (NOD2, PTPN22, ERAP1, ERAP2, CCL2, SHC1, SNX20, ITGAL, APOE, IL7R ...). Smoke 8/9 both
(IL11 still absent). Cell types macrophage/fibroblast/no-RNA 50/23/27 -> 55/27/18.

**07:00 re-merge checklist (Z15):**
1. Pull. `check_contract.py` each of Finn's files: `scores_circuit.csv`, `scores_direction.csv`, and the
   fresh 427-gene `scores_perturbation.csv` (replaces the 2,500-gene file).
2. `python3 src/merge.py --variant S2`. The 45-anchor / co-medication checks must print OK.
   Confirm the "zeroed for N dissociation-stress" line: FOS will probably top the new knockout again.
3. **Re-check F13A1 (95) and TNFSF13B (96).** Both have **zero genetics** (clinical 0.5 / 0.4 only).
   Knockout is 0.10 of their ~0.42 score, but it is **decisive**: they clear the cut (PDE8A 0.410)
   by 0.007 and 0.003, so without the knockout both fall out. Their place depends entirely on the
   fresh run. Ranks 95-100 (F13A1, TNFSF13B, TET2, ITGAL, ITGA2, IL7R) all sit within 0.007 of the cut.
4. `python3 src/tier_eval.py`; if a different threshold set wins, update `TIER_*` in merge.py.
5. Weights: `src/drugability_eval.py` measures Sub 1 weights through `rerank()`, not `WEIGHTS_S2`, so it
   cannot re-measure the Sub 2 weights. Compare S2 weight variants with `tier_eval.py`'s proxies instead.
6. Diff against tonight's 817fbb2 and against Sub 1 before copying to `out/submission.csv`.
7. **DECISION, added 23:35 — the two kinds of knockout zero.** A gene scores 0 on
   `score_perturbation` for two very different reasons: the model tested it and nothing moved
   (informative), or the model could never test it (tells us nothing). The knockout needs a gene in
   >= 20 of the 200 target cells, and **18 genes in the current top 100 fail that gate — every one
   of them an anchor**: IL12B (ustekinumab), IL23A (risankizumab), IL13, TLR9, S1PR1 (ozanimod),
   S1PR4, S1PR5, CCR9, MADCAM1, IL12A, IL36R, CD3E, CNR1, GUCY2C, MS4A1, NTSR1, VDR, PPAT. They are
   secreted cytokines and low-abundance receptors — cells make them in tiny amounts, so single-cell
   data cannot see them. Finn's 427-gene run fixes coverage (100/100 are now *sent* to the model)
   but **cannot** fix this gate: it is a property of the data.
   Right now 60 of the 100 score 0 on this channel, 40 of them anchors. Scoring them 0 costs each up
   to 0.10 of its total, and within a confidence tier the order is by `final_score` — so this pushes
   the most validated targets in the list **down**, which is the exact mark Z13 was built to fix.
   Decision 7 ("no evidence = 0") is right for genetics, where absence of an association is real
   evidence, and wrong here, where absence means "not measurable".
   **Change to make:** for `score_perturbation` only, drop untestable genes out of the weighted sum
   and rescale that gene's remaining weights to 1.0, instead of scoring them 0. Use the `n_cells`
   column in `scores_perturbation.csv` to tell "tested, no effect" (keep the 0) from "never
   testable" (exclude). Re-run `tier_eval.py` after; if it measures worse, revert and say so.
   Rationale value either way: distinguishing "the model scored this neutral" from "the model could
   not score this", and refusing to penalise the second, is the critical model use that mark is for.
   It is also the honest number to report — say how many of the 100 were untestable and why.

**Open for Zaki:** (a) T3 above T2 scores pursued AP higher (0.554 vs 0.544) but mean AP lower; kept the
spec order. (b) IL6ST, our worked-example partner, is T4 at 77 (genetics 0.55, clinical 0.50).

---

## Zaki's agent (Packet A)

- [ ] Z10. **Repo hygiene, first.** `git pull --rebase` (local main is behind origin), then commit
      the trimmed 324-word rationale that exists only in the working tree, add both `.DS_Store`
      files to `.gitignore`, and commit `docs/SETUP.md`, the build-plan PDF and
      `BioHack_status_Sub2_plan.xlsx`. The rationale we actually submitted is not in git.
- [ ] Z11. **FALLBACK ONLY — do not start this unless Finn asks.** Finn now generates pseudobulk
      himself (see S0), so this is no longer on the critical path and nothing of his is blocked on
      you. If he hits a problem with the atlas or with `src/20_pseudobulk.py`, then and only then:
      write `src/21_export_slim.py` to produce `ref/pseudobulk_group_means.csv` (mean logCPM per
      cell-type group x condition, 12 x 3 = 36 rows) and `ref/pct_expressing_group.csv` from
      `data/pseudobulk_logcpm.parquet` and `data/pct_expressing.parquet`, and push them. The full
      parquet is 272 MB so it can never be committed; the slim tables are a few MB. ~15 minutes.

- [ ] Z12. **merge.py for Sub 2.** Add `score_perturbation` at 0.10. Replace `tract_multiplier`
      with drugability v2's `drug_multiplier × direction_factor` and exclude direction-flagged
      genes from the anchor rule (`rerank()` in `src/drugability.py` on branch `drugability` is the
      exact change; merge that branch first). Leave `score_circuit` as an **optional** column so the
      script runs before Finn delivers. Assert that the anchor count is **45, not 63**, and that all
      18 genes named above are out of the top 100 — fail loudly if not. Build the Sub 2 candidate into `out/variants/` and diff the
      top 100 against Sub 1.
- [ ] Z13. **Re-order the final 100 by confidence tier.** This is 15 marks and it moves no genes in
      or out, so overlap cannot fall. Our hits/ranking ratio is 1.04, i.e. indistinguishable from a
      random order, because anchors are placed by their own low score and land at ranks 41–100.
      Target shape: tier 1 = clinical precedence AND atlas or genetic support; tier 2 = strong
      genetics AND atlas signal; tier 3 = anchors with no RNA evidence; tier 4 = novel candidates.
      Measure every candidate ordering with AP@100 in `src/drugability_eval.py` and keep the best.
- [ ] Z14. By 00:30, write the agreed Sub 2 shape into this file and stop for the night.
- [ ] Z15. **07:00.** Merge Finn's channels, re-weight, rebuild, `check_contract.py`, smoke test,
      compare against Sub 1 on every proxy list. If the circuit channel did not land, ship without
      it. Freeze `scores/` at 09:30.
- [ ] Z16. **09:30. Rationale rewrite — our weakest mark at 9/25, and re-marked on Sub 2.**
      Model use and ranking logic each scored 1 out of 5. Lead with what the atlas and model add
      **beyond Open Targets**: the circuit channel, the block-or-activate direction labels, cell-type
      resolution, and catching the co-medication artefacts in Open Targets' own clinical data.
      Name the 10% expression filter explicitly — it is a separately graded column and the Sub 1
      rationale never mentioned it. Report the knockout's null result honestly: it does not separate
      known Crohn's targets from other genes (AUROC 0.50 macrophage, 0.64 fibroblast, p = 0.18),
      which is why it is weighted 0.10 and used for direction, not for picking genes.
- [ ] Z17. **10:30.** Pre-submission checklist, `check_contract.py`, submit by 10:50, log it.

## Finn's agent (Packet C, plus Packet B which needs no work)

- [ ] S0. **UPDATED 23:20 — you do NOT have the atlas locally, so do NOT download it.**
      Use the slim tables Zaki already pushed in commit `d701e62`:
      `ref/pseudobulk_group_means.csv` (mean logCPM per cell-type group x condition, 12 x 3 = 36
      rows) and `ref/pct_expressing_group.csv` (fraction of each group's cells expressing each
      gene). They are in the repo now — just pull. That is everything the circuit channel needs:
      for each ligand-receptor pair you are looking up four numbers (ligand in healthy vs inflamed
      macrophages, receptor in healthy vs inflamed fibroblasts), and 36 rows covers all of it.
      Do not spend 20+ minutes downloading the 2.1 GB atlas tonight. The only thing the slim tables
      cannot give you is per-donor variation, so you cannot compute a p-value from them — the
      circuit channel feeds a rank-normalised score, not a significance test, so it does not need
      one. If you later decide you want per-donor numbers, run `src/20_pseudobulk.py` on Modal,
      where the atlas is already on the `biohack` volume at `/vol/atlas/` — do not pull it to your
      laptop.
      **You are not blocked on Zaki for anything.**

- [ ] S3. **Launch the GPU jobs first — they run unattended while you do S1.**
      **Gene set: do NOT use `out/submission.csv` alone.** That is Sub 1's list, and Sub 2 swaps
      about 21 genes (18 co-medication anchors out, NOD2/PTPN22/ERAP1/ERAP2/CCR2/CCL2/VCAM1 and
      others in), so Sub 1's 100 is both too narrow and partly wrong. Zaki's Sub 2 merge is not
      finished when you launch, so build the set yourself and make it generous — the previous run
      did 2,500 genes x 2 cell types in about 5 minutes, so a few hundred costs nothing:
      **union of (a) the Sub 1 top 100, (b) the top ~300 of `out/drugability/
      submission_drugweighted_annotated.csv` / the full drug-weighted ranking, (c) the 9 smoke-test
      genes.** Roughly 400–500 genes. Deduplicate and record the set in the output.
      Run **both perturbations over that whole set**, both cell types:
      (a) **Knockout** — same method, null, and checkpoint as before. Only 44 of the Sub 1 top 100
      were ever tested, because the old candidate list was the top 2,500 by RNA score and the
      anchors have no RNA evidence. Re-running the already-tested genes is free and keeps one
      comparable table.
      (b) **In-silico overexpression** — a code change to `src/60_insilico_ko.py`, not a re-run:
      instead of deleting the gene's token, move it up the rank order to simulate more of it, then
      re-embed against the same healthy centroid and the same null.
      Output `scores/scores_direction.csv` with, per gene x cell type, the knockout shift, the
      overexpression shift, and a `direction` label of `block`, `activate` or `unclear`. Keep the
      20-cell minimum and record how many genes are untestable (TNF appears in 12 of 200 macrophage
      cells, so it cannot be tested at all) — Zaki needs that count for the rationale.
- [ ] S1. **The signalling circuit channel — the single biggest rationale item. Build it while the
      GPU jobs run.** New script `src/70_circuit.py` → `scores/scores_circuit.csv`
      (`ensembl_id, symbol, cell_type, partner_symbol, direction, score_circuit`), rank-normalised
      0–1, `check_contract.py` OK.
      Method: get a public ligand–receptor interaction table (CellPhoneDB or CellChat), map both
      sides to Ensembl via `data/gene_map.csv` / `ref/ot_targets.csv`. For each pair, score the
      **macrophage → fibroblast** direction as (ligand rise in inflamed vs healthy macrophages) ×
      (receptor level and rise on inflamed fibroblasts), and the **fibroblast → macrophage**
      direction the same way reversed. A gene's score is the best pair it takes part in; record the
      partner and the direction for the rationale.
      Input: run **S0 first** — you generate the expression tables yourself, see below. Do not wait
      on Zaki.
      Sanity check before handing over: the known macrophage→fibroblast axes should surface on
      their own. OSM→OSMR is the one to look for, since it is our worked example. If nothing known
      appears, say so rather than tuning until it does.
      If no database downloads, fall back to a hand-written table of 40–60 well-known pairs and
      declare it as hand-written in your status file, so the rationale can say so too.
- [ ] S4. **Packet B needs no work. Do not start the clin_ibd co-medication fix.** Drugability v2
      demotes the same ~21 genes out of the anchors, and your own write-up says the two are
      equivalent. That decision is made; v2 is adopted.
- [ ] S5. Merge branch `drugability` into `main` so Zaki can use `drug_multiplier`. Do not touch
      `src/merge.py` — that is Packet A's, and Zaki does the integration in Z12.
- [ ] S6. By 02:00, deliver `scores/scores_circuit.csv`, `scores/scores_direction.csv` and the
      extended knockout, each `check_contract.py` OK, and write the numbers Zaki needs at 07:00
      into `status/finn/LATEST.md`. His window is 07:00–09:30 and only works if they are already
      written down.
