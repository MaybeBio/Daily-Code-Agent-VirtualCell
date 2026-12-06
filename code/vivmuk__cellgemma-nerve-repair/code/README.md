# CellGemma Peripheral Nerve Repair: Retrospective Wet-Lab Benchmark & Zero-Shot Virtual-Cell Calibration Audit

[![License: MIT / CC-BY 4.0](https://img.shields.io/badge/License-MIT%20%2F%20CC--BY%204.0-blue.svg)](LICENSE)
[![Model: google/cellgemma-e4b](https://img.shields.io/badge/Model-google%2Fcellgemma--e4b-teal.svg)](https://huggingface.co/google/cellgemma-e4b)
[![Compute: Modal 10x L40S](https://img.shields.io/badge/Modal%20Run-%243.70%20%7C%2010.9%20min-orange.svg)](paper_orchestra_bundle/raw_materials/cost_audit.md)

Complete code, pre-registered study design, 900 stochastic virtual single-cell perturbation outputs, hardened statistical & Enrichr pathway pipelines, publication figures, independent multi-model peer-review logs, and compiled manuscript for:

> **Evaluating the Migration–Myelination Trade-Off Hypothesis and Zero-Shot Calibration Boundaries in Peripheral Nerve Repair with CellGemma**  
> Vivek J. Mukhatyar (2026) · [ORCID: 0009-0009-2597-0656](https://orcid.org/0009-0009-2597-0656)  
> 📄 **Compiled Manuscript PDF:** [`paper_orchestra_bundle/manuscript/main.pdf`](https://github.com/vivmuk/cellgemma-nerve-repair/blob/HEAD/paper_orchestra_bundle/manuscript/main.pdf)  
> 🔍 **Independent Reviewer & Replication Playbook:** [`REVIEWER_GUIDE.md`](https://github.com/vivmuk/cellgemma-nerve-repair/blob/HEAD/REVIEWER_GUIDE.md)

---

## Study Overview

In 2011–2014 wet-lab studies at Georgia Tech (Bellamkonda Laboratory), aligned electrospun PAN-MA nanofiber conduits delivering sustained-release **NT-3** across 15 mm rat tibial nerve gaps approximately doubled Day 16 Schwann cell infiltration (`3,965 ± 106` vs. `1,928 ± 610 µm`) and axonal elongation (`3,172 ± 533` vs. `1,511 ± 701 µm`), yet yielded equal Week 20 mean nerve conduction velocity (`19.9 ± 2.3` vs. `19.9 ± 2.4 m/s`; autograft `29.1 ± 2.2 m/s`) and no significant overall three-group myelin thickness difference (`p = 0.09`).

This repository deploys Google DeepMind's open-weight virtual-cell foundation model **CellGemma (`google/cellgemma-e4b`)** across authentic Human Protein Atlas primary human Schwann cell and macrophage reference baselines (`90` conditions × `10` Monte Carlo draws = **900 virtual single-cell draws**) to investigate two questions:

1. **Biological Hypothesis Generation:** Does zero-shot perturbation screening distinguish NT-3's acute migratory/ECM-remodeling role from late-stage myelination and nominate testable cues for a two-stage sequential nerve guidance conduit?
2. **Zero-Shot Virtual-Cell Calibration Audit:** Under strict two-sided Mann–Whitney *U* testing, per-axis Benjamini–Hochberg FDR, on-target knockdown audits, and negative-control scrutiny, which signals survive and where do current virtual cells still break?

![Study Workflow](https://github.com/vivmuk/cellgemma-nerve-repair/raw/HEAD/paper_orchestra_bundle/figures/fig1_methodology_workflow.png)

---

## Headline Verified Findings

### What Survived Strict Two-Sided BH-FDR Auditing
- **K562 Cross-Lineage Prior Diagnosis:** Applying CellGemma's default `Mean Global` residual (`norman`) onto primary human Schwann cells leaked erythroid hemoglobins (`HBZ`, `HBG2`, `ALAS2`) and collapsed active outputs; switching to **Unconditioned Control Prediction** ($\bar{\Delta} = 0$, decoder channel 0) resolved output collapse (while residual `HBG2` persisted in 4/90 conditions).
- **`NTF3` Ranks #1 on Collective Migration & ECM Remodeling (`q = 0.0009`):** Across 30 active CRISPRa perturbations evaluated against designated non-neural comparators (`ALB + HBB`), only **4 perturbations survived two-sided BH-FDR (`q < 0.05`)** on Collective Migration/ECM Tunneling: **`NTF3`** (`+0.0407`, `Z = +2.36`, `q = 0.0009`; `POSTN` 6/10, `MMP2` 5/10, `LOX` 5/10, `MMP9` 3/10; Enrichr GO *ECM Organization* OR = 16.3, `q = 9.4 × 10⁻¹¹`; Reactome *ECM Organization* `q = 5.6 × 10⁻¹⁸`), **`TGFB1`** (`q = 0.0265`), **`VEGFA`** (`q = 0.0265`), and **`CDH2`** (`q = 0.0348`, highest dual-axis comparator bootstrap `P(Both) = 0.78`).
- **Uniform Co-Activation Attenuation of `NTF3`:** `NTF3` left compact myelin transcripts uninduced (`-0.0058`, `P(Both) = 0.04`), and **all 7 simultaneous `NTF3` co-activations** (`+BDNF, +GDNF, +NRG1, +EPHB2, +JUN, +SOX10, +EGR2`) significantly lowered `NTF3`'s collective migration peak (two-sided `p = 0.0010–0.0039`, Bonferroni `p_bonf ≤ 0.0275`; identical mean DEG counts `370.5` singles vs. `370.0` pairs), while **`NTF3+JUN`** passed two-sided BH-FDR on Repair (`+0.0510`, `q = 0.0178`; `+0.0221` excluding prompted `JUN`, `p = 0.014`).
- **In-Distribution Macrophage Calibration:** Human macrophages cleanly separated `IFN-γ` (`M1 = +0.230`, 10/10 hits on `CXCL9/10/11/IDO1/GBP5`; Reactome *Interferon Signaling* `q = 2.2 × 10⁻³⁹`) from `IL-4` (`5.0×` lower M1, `+0.046`, two-sided `p = 0.0029`; M2 `p = 0.49`).

### Critical Zero-Shot Calibration Boundaries Uncovered
- **Myelination & Drug Migration FDR:** `0/30` active Arm 1 CRISPRa perturbations passed two-sided BH-FDR on Myelination (`min q = 0.825`), and `0/24` active Arm 4 small molecules passed BH-FDR on Migration (`min q = 0.225`).
- **Zero-Shot CRISPRi Knockdown Failure:** Only **5/15** active Arm 2 CRISPRi targets showed any on-target mRNA knockdown (`PTK2` 5/10, `ERBB2` 4/10, `ERBB3` 2/10, `ITGA5` 2/10, `NTRK2` 1/10); **10/15** showed `0/10` direct knockdown, and `CRISPRi: NTRK3` paradoxically increased collective migration (`q = 0.0050`).
- **Pathway Directionality Audit:** `CRISPRi: ERBB2` **downregulated** (not induced) Reactome *SREBP Cholesterol Biosynthesis* (`FDPS, SQLE, FASN, DHCR7`; OR = 12.5, `q = 0.0035`), consistent with intact NRG1–ErbB2/3 supporting myelin lipid synthesis.
- **Negative-Control Drift in Small-Molecule Screening:** Negative-mean comparator drugs (`Acetaminophen` `-0.0044`, `Amoxicillin` `-0.0072`) inflated control-relative Myelination rankings (giving zero-LFC `Cilengitide` `q = 0.012` and negative-LFC `LM22B-10` `q = 0.030`). Requiring positive raw signed LFC + comparator FDR alongside nominal Wilcoxon vs. zero (`0/24` surviving BH-FDR vs. zero) narrowed exploratory Stage-2 leads to FDA-approved **Clemastine** (`q_2 = 0.0078`, nominal `p_0 = 0.031`, `q_0 = 0.25`) and investigational **LM22A-4** (`q_2 = 0.0078`, nominal `p_0 = 0.020`, `q_0 = 0.23`), alongside **Forskolin** and **Miconazole**.

![Arm 1 CRISPRa Results](https://github.com/vivmuk/cellgemma-nerve-repair/raw/HEAD/paper_orchestra_bundle/figures/fig3_crispra_pareto_migration_myelination.png)

---

## Verified Cloud Compute & Cost Transparency

Measured directly from Modal billing telemetry (`modal billing summary` / `report` / `rates`, [`cost_audit.json`](https://github.com/vivmuk/cellgemma-nerve-repair/blob/HEAD/study_data/analysis/cost_audit.json)):

| Component | Verified Value |
| :--- | :--- |
| **Main 90-Condition / 900-Draw Screen (10× NVIDIA L40S on Modal)** | **\$3.70** (`$3.6972`) in **10.9 min** wall-clock (`5,848.1 s` active condition runtime / `6,504.8 s` billed GPU time) |
| **Unit Economics** | **\$0.041 / condition** ($M = 10$ draws) · **\$0.0041 / virtual single-cell draw** |
| **Total Metered Modal Compute (Setup + Diagnostics + Study + Volumes + PDF)** | **\$4.74 metered** → **\$0.00 out-of-pocket** after monthly free workspace credits |
| **Venice API Scientific Schematics (Figures 1, 2, 6)** | **\$1.23** initial generation + surgical edits (plus \$0.54 v3 polish) |

---

## Quick Start: Verify & Reproduce Locally in < 30 Seconds

### 1. Install dependencies
```bash
git clone https://github.com/vivmuk/cellgemma-nerve-repair.git
cd cellgemma-nerve-repair
pip install -r requirements.txt
```

### 2. Run the 13-point deterministic ground-truth verifier
```bash
python study_data/verify_manuscript_claims.py
```

### 3. Re-run all statistical tables, sensitivity checks, and Figures 3–5 from the raw 900-draw JSONs
```bash
python study_data/analyze_study.py
python study_data/run_v3_sensitivity_checks.py
python study_data/deep_dive_mechanisms.py     # queries live Enrichr API
python study_data/generate_data_figures.py    # regenerates Figs 3, 4, 5 at 300 DPI
```

### 4. Re-run the full 900-draw CellGemma E4B GPU study from scratch on Modal (~11 min, ~$3.70)
Requires a [Modal](https://modal.com) account (`modal setup`) and Hugging Face access to `google/cellgemma-e4b` (Apache 2.0):
```bash
modal run study_nerve_repair_modal.py
```

---

## Repository Structure

```text
cellgemma-nerve-repair/
├── README.md                                  # This guide
├── REVIEWER_GUIDE.md                          # 6-pillar adversarial evaluation playbook for external agents/reviewers
├── LICENSE                                    # MIT (code) / CC-BY 4.0 (manuscript, figures, data)
├── requirements.txt                           # Python dependencies
├── study_nerve_repair_modal.py                # Parallel 10x L40S Modal runner for CellGemma E4B (unconditioned)
├── pilot_prompt_check.py                      # 11-condition Mean Global vs. Unconditioned diagnostic
├── cellgemma_modal.py                         # Minimal CellGemma smoke-test script on Modal
├── study_data/
│   ├── study_design.json                      # Frozen 90-condition study design & 7 gene modules
│   ├── compounds.json                         # 26 PubChem-verified canonical SMILES (Arm 4)
│   ├── baselines/                             # Human Protein Atlas single-cell type baselines (nCPM)
│   ├── results_uncond/                        # CANONICAL 90 condition JSONs (900 draws) + summary
│   ├── results/                               # Archived 1-condition Mean Global artifact (K562 leakage demo)
│   ├── pilot_prompt_diagnostic.json           # 11x2 pilot ablation outputs
│   ├── analysis/
│   │   ├── analysis_summary_v2.json           # Hardened two-sided BH-FDR, synergy, self-KD & sensitivity checks
│   │   ├── deep_dive_mechanisms_v2.json       # Unrounded Enrichr pathways & gene-level drivers
│   │   └── cost_audit.json                    # Reconciled Modal & Venice billing ledger
│   ├── literature/
│   │   ├── pubmed_corpus_full.json            # 63 verified PubMed records (NCBI E-utilities)
│   │   └── references.bib                     # 69 verified BibTeX references
│   ├── analyze_study.py                       # Hardened statistical pipeline
│   ├── run_v3_sensitivity_checks.py           # Arm 4 q0, NTF3+JUN excl. JUN, 7-pair Bonferroni & DEG length checks
│   ├── deep_dive_mechanisms.py                # Gene drivers + live unrounded Enrichr queries
│   ├── generate_data_figures.py               # Publication Figures 3, 4, 5 generator (300 DPI)
│   └── verify_manuscript_claims.py            # Automated 13-point manuscript verification script
└── paper_orchestra_bundle/
    ├── manuscript/
    │   ├── main.tex                           # Final v3 LaTeX manuscript
    │   ├── main.pdf                           # Final compiled 18-page PDF (0 LaTeX/BibTeX warnings)
    │   └── references.bib                     # Clean ASCII BibTeX
    ├── figures/                               # All 6 visually verified publication figures (fig1..fig6.png)
    ├── raw_materials/                         # PaperOrchestra inputs & cost audit markdown
    └── peer_reviews/                          # Complete Round-1 & Round-2 multi-model peer-review archive
```

---

## Independent Multi-Model Peer Review Archive

All adversarial peer reviews conducted during revision are archived transparently in [`paper_orchestra_bundle/peer_reviews/`](https://github.com/vivmuk/cellgemma-nerve-repair/blob/HEAD/paper_orchestra_bundle/peer_reviews):
- Round 1: `astra_openai-gpt-62-astra-pro_review.md` · `local_independent_audit_review.md` · `UNIFIED_PEER_REVIEW_SUMMARY.md`
- Round 2: `gemini_4_carbon_round2_review.md` · `astra_pro_round2_review.md` · `grok_4_7_round2_review.md`

---

## Citation

```bibtex
@article{mukhatyar2026cellgemma_nerve,
  title   = {Evaluating the Migration--Myelination Trade-Off Hypothesis and Zero-Shot Calibration Boundaries in Peripheral Nerve Repair with CellGemma},
  author  = {Mukhatyar, Vivek J.},
  year    = {2026},
  note    = {Code and data available at https://github.com/vivmuk/cellgemma-nerve-repair}
}
```
