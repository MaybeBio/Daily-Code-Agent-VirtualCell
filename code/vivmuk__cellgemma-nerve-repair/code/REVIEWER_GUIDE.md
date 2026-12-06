# Reviewer & Agent Evaluation Guide — CellGemma Peripheral Nerve Repair Study

Welcome, reviewer (AI agent or human scientist). This workspace contains a complete retrospective wet-lab validation and prospective *in silico* perturbation study using Google DeepMind's **CellGemma** (`google/cellgemma-e4b`) benchmarked against Vivek J. Mukhatyar's 2011 Georgia Tech PhD thesis (`Vivek PhD Thesis.pdf`) and 2008–2015 Bellamkonda Lab publications.

This guide gives you a fast, rigorous, adversarial workflow to **independently verify every claim, number, statistical test, pathway, figure, citation, and cloud cost** from primary files—without taking any summary on faith.

---

## 1. Quick Start: 5-Second Deterministic Verification

Run the automated ground-truth check first:

```bash
python study_data/verify_manuscript_claims.py
```

This checks all 90 condition JSONs (900 virtual single cells, zero NaNs), HPA baseline values, headline Arm 1–4 statistics, Spearman trade-off, LaTeX citation/figure integrity, and Modal cost figures.

---

## 2. Canonical File Map (Where Primary Evidence Lives)

> **Important Directory Distinction:**
> - **CANONICAL dataset:** `study_data/results_uncond/` (all 90 conditions × 10 repeats = **900 virtual cells**, run in Unconditioned Control mode $\bar{\Delta}=0$).
> - **SUPERSEDED diagnostic artifact:** `study_data/results/` contains only a single early `Mean Global` test (`arm1_crispra_NTF3.json`) that demonstrated the K562 erythroid prior leakage bug; do **not** mix it into analyses.

### A. Manuscript & Peer Review Outputs
| File | Contents |
| :--- | :--- |
| `paper_orchestra_bundle/manuscript/main.tex` | Full LaTeX manuscript (source of truth for all claims) |
| `paper_orchestra_bundle/manuscript/main.pdf` | Compiled 17-page PDF (0 LaTeX/BibTeX warnings) |
| `paper_orchestra_bundle/manuscript/references.bib` | 69 verified BibTeX references (PubMed-fetched + 6 core works) |
| `paper_orchestra_bundle/figures/fig1..fig6.png` | All 6 publication figures (Figs 1, 2, 6 Venice schematics; Figs 3, 4, 5 matplotlib data plots) |
| `paper_orchestra_bundle/raw_materials/` | PaperOrchestra inputs (`idea_and_hypothesis.md`, `experimental_logs.md`, `literature_synthesis.md`, `cost_audit.md`) |
| `paper_orchestra_bundle/peer_reviews/` | Saved independent peer reviews (Fable `claude-fable-5-2`, Astra `openai-gpt-62-astra-pro`, local audit) |

### B. Primary Experimental & Computational Ground Truth
| File | Contents |
| :--- | :--- |
| `Vivek PhD Thesis.pdf` | Primary wet-lab source (Ch. 3 FN/integrin, Ch. 4 Day 5 cytokines & Week 3 qRT-PCR, Appendix D NT-3 in vivo) |
| `cellgemma-report.pdf` | CellGemma technical report (Table M.2 prompt schemas, Table M.4 library depth normalization, Stage 2 `ExpressionDecoder`) |
| `study_data/study_design.json` | **Pre-registered** 90-condition design & 5 biological gene modules (frozen before GPU execution) |
| `study_data/baselines/*.json` | Authentic Human Protein Atlas Single-Cell Type baselines (`schwann_cells_ncpm.json`, `macrophages_ncpm.json`, etc.) |
| `study_data/compounds.json` | 26 PubChem-verified canonical SMILES (Arm 4 unbiased drug screen) |
| `study_data/pilot_prompt_diagnostic.json` | 11-condition × 2-mode ablation proving `Mean Global` K562 prior leakage vs. Unconditioned Control ($\bar{\Delta}=0$) |
| `study_nerve_repair_modal.py` | Exact Modal GPU inference code (prompt assembly, deterministic seeds, decoder channel 0 reconstruction) |
| `study_data/results_uncond/all_conditions_summary.json` | Summary of all 90 conditions (module scores, per-repeat `run_meta`, top up/down genes, exact `elapsed_sec`) |
| `study_data/results_uncond/<condition_id>.json` | Full per-condition outputs including 19,881-gene `genome_wide_lfc` vectors |
| `study_data/analysis/analysis_summary.json` | Recomputed Z-scores, Cohen's d, Mann-Whitney U, BH-FDR, 5,000-resample bootstrap $P(\text{Mig})/P(\text{Myel})/P(\text{Both})$, combinatorial synergy, concordance |
| `study_data/analysis/deep_dive_mechanisms.json` | Gene-level module/genome-wide drivers, strict inert-null (`ALB+HBB`) & head-to-head `NTF3` tests, Enrichr GO/Reactome results |
| `study_data/literature/pubmed_corpus_full.json` | Raw NCBI E-utilities metadata & abstracts for 63 verified PubMed PMIDs |
| `study_data/analysis/cost_audit.json` | Reconciled Modal billing ledger (`modal billing summary`/`report`/`rates`) + Venice model pricing |

---

## 3. Six-Domain Adversarial Evaluation Checklist

When auditing this project, systematically inspect all six pillars:

### Pillar 1 — Wet-Lab Fidelity & Historical Accuracy
- [ ] Open `Vivek PhD Thesis.pdf` (especially **Ch. 3**, **Ch. 4**, and **Appendix D**) and verify every quoted wet-lab number in `main.tex` (`566 vs. 401 um` scratch assay, `2,109 vs. 956 um` DRG migration, `3,965 +/- 106 vs. 1,928 +/- 610 um` Day 16 Schwann migration, `3,172 +/- 533 vs. 1,511 +/- 701 um` Day 16 axonal growth, `19.9 +/- 2.3 vs. 19.9 +/- 2.4 m/s` Week 20 NCV vs. `29.1 m/s` autograft, `0.572 vs. 0.479 um, p=0.09` myelin thickness, Day 5 TNF-$\alpha$/IL-1$\alpha$/IL-6, Week 3 `BDNF`/`NGFR` up, `ERBB2/3` down, `NTF3` $C_T > 35$).
- [ ] Verify all 8 Mukhatyar / Bellamkonda citations in `references.bib` against `pubmed_corpus_full.json` (PMIDs `21377726`, `24356852`, `22979988`, `21480281`, `21277505`, `23033438`, `24531400`, `25522974`).

### Pillar 2 — CellGemma Methodological Rigor
- [ ] Audit `study_nerve_repair_modal.py` against `cellgemma-report.pdf` (Table M.2 #1 Unconditioned Control Prediction, Table M.4 target library depths `norman=12441`, `rpe1=12142`, `parse=52998`, `tahoe=1543`).
- [ ] Verify the `pilot_prompt_diagnostic.json` evidence showing K562 erythroid hemoglobin leakage under `Mean Global` mode vs. clean behavior under Unconditioned Control + `ExpressionDecoder` channel 0 (`[1,0,0,0,0,0,0,0]`).
- [ ] Verify Arm 4 prompts in `study_nerve_repair_modal.py` contain **only** drug name, canonical SMILES, and concentration (zero mechanism leakage).

### Pillar 3 — Statistical & Analytical Validity
- [ ] Re-run or inspect `study_data/analyze_study.py` and `study_data/deep_dive_mechanisms.py` directly against `study_data/results_uncond/`.
- [ ] Scrutinize **pseudo-replication**: Are $M=10$ stochastic model repeats at $T=0.7$ clearly distinguished from biological replicates (different donors/animals)?
- [ ] Scrutinize **multiple testing**: Are Benjamini–Hochberg FDR $q$-values clearly distinguished from unadjusted one-sided Mann–Whitney $p$-values?
- [ ] Scrutinize **negative controls**: Check `MYOD1` (myogenic TF active on cytoskeleton) and `ALB` (`P(Mig)=0.78`, `P(Both)=0.76` in Table 1!) vs. `HBB` and `Acetaminophen`/`Amoxicillin`. Is the null variance honestly represented?
- [ ] Check whether any ranking depends sensitively on gene-module membership (`study_design.json`) vs. unbiased genome-wide Enrichr enrichment (`deep_dive_mechanisms.json`).

### Pillar 4 — Biological & Mechanistic Accuracy
- [ ] Check every receptor–ligand and pathway link in `main.tex` AND `fig2_cellular_mechanisms.png` / `fig6_sequential_conduit_design.png`:
  - Example critical audit target: Does `main.tex` or `fig2` inaccurately imply **GDNF directly binds GPR56 (`ADGRG1`)** (which actually binds collagen III / laminin-211 in Schwann cells, whereas GDNF signals through GFR$\alpha$1/RET or NCAM and *transcriptionally upregulates* `ADGRG1`)? Flag any conflation of transcriptional induction with direct receptor binding!
  - Check NT-3/TrkC, BDNF/TrkB, N-cadherin (`CDH2`), EphB2/`QKI`, `ERBB2`/SREBP, `PTK2` (FAK)/`STMN1`/`MAP1B`, and Arm 4 drug targets (`Fasudil`/ROCK, `Miconazole`/CYP51/MAPK, `LM22B-10`/TrkB+TrkC, `Clemastine`/M1R, `Tideglusib`/GSK3$\beta$, `Cilengitide`/$\alpha_v\beta_3/\alpha_v\beta_5$).
- [ ] Verify whether rat-to-human species translation and zero-shot Schwann cell out-of-distribution generalization are appropriately caveated rather than overclaimed.

### Pillar 5 — Figure & Visual Integrity
- [ ] Visually inspect all 6 PNGs in `paper_orchestra_bundle/figures/` (`fig1`–`fig6`):
  - Check scientific accuracy of every schematic arrow, cell morphology, receptor label, and spelling in Figs 1, 2, and 6.
  - Check axis labels, legends, p-value annotations, and numerical agreement between Figs 3, 4, 5 and Tables 1–3 / JSON ground truth.

### Pillar 6 — Reproducibility & Cost Transparency
- [ ] Audit `study_data/analysis/cost_audit.json` and `paper_orchestra_bundle/raw_materials/cost_audit.md` against `all_conditions_summary.json` (`elapsed_sec`) and Modal/Venice pricing.
- [ ] Check whether any LinkedIn / translational claims properly separate *metered compute cost* (`$3.70` main study / `$4.74` total Modal / `$1.23` Venice) from wet-lab validation costs that are still required before clinical translation.

---

## 4. Ready-to-Paste Prompt for Incoming AI Reviewer Agents

If you open this workspace with another AI agent (e.g., Claude, GPT, Gemini, Fable, Astra), paste this prompt:

> Read `REVIEWER_GUIDE.md` first, run `python study_data/verify_manuscript_claims.py`, and then conduct an independent, adversarial peer review of `paper_orchestra_bundle/manuscript/main.tex` and all 6 figures in `paper_orchestra_bundle/figures/` against the primary ground-truth files in `study_data/` and `Vivek PhD Thesis.pdf`. Follow all 6 pillars in `REVIEWER_GUIDE.md`. Report: (1) Verified matches, (2) Critical/Major issues with exact line numbers and fixes, (3) Biological/mechanistic precision issues (especially separating transcriptional induction from direct ligand–receptor binding), (4) Statistical caveats (stochastic repeats, multiple testing, negative control variance), and (5) Concrete recommendations to strengthen the manuscript before submission.
