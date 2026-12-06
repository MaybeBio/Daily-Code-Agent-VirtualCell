# Verified Inference & Cloud Compute Cost Audit

**Date:** December 2, 2026  
**Modal Workspace:** `vivgatesai` (Profile: `main`)  
**Model:** `google/cellgemma-e4b` (4.5B effective parameters, `bfloat16`, 19,881 human protein-coding genes)  
**Hardware:** 10× parallel NVIDIA L40S (48 GB VRAM) on Modal (`$1.99 / GPU-hr`)  
**Data Sources:** Live `modal billing summary`, `modal billing report --show-resources`, `modal billing rates`, per-condition `elapsed_sec` telemetry (`all_conditions_summary.json`), and live Venice API `GET /api/v1/models?type=all` pricing.

---

## 1. Headline Numbers (Ready for LinkedIn / Paper)

| Metric | Verified Value |
| :--- | :--- |
| **Full 90-Condition / 900-Virtual-Cell Study Cost (Modal)** | **\$3.70** (`$3.6972`: `$3.5957` L40S GPU + `$0.0791` CPU + `$0.0224` RAM + `$0.00002` egress) |
| **Pure Inference GPU Compute Cost (excluding container warm-up)** | **\$3.23** (`5,848.1 s` = `1.6245` L40S GPU-hr) |
| **Billed GPU Time & Utilization (10× L40S parallel)** | `6,504.8 s` (`1.8069` GPU-hr) across `654.3 s` (**10.9 min** wall-clock) — **89.9% GPU utilization**, **9.94× parallel speedup** |
| **Cost per Perturbation Condition ($M = 10$ stochastic cells)** | **\$0.041** (4.1 cents) |
| **Cost per Virtual Single-Cell Transcriptome (19,881 genes)** | **\$0.0041** (0.41 cents — less than half a penny per cell; `6.50 s` GPU time/cell) |
| **Total Gene-Expression Predictions Computed** | **17,892,900** (900 cells × 19,881 genes = **~\$0.21 per million gene predictions**) |
| **Entire Project Metered Modal Cost (setup, diagnostics, 900-cell run, image builds, volumes, LaTeX PDF)** | **\$4.74** metered (`$4.63` apps + `$0.09` volumes + `$0.02` egress) → **\$0.00 out-of-pocket** (100% covered by Modal's monthly free credits & allowances) |
| **Venice API Scientific Schematics (Figures 1, 2, 6)** | **\$1.23** (`3 × $0.23` `nano-banana-pro` 2K generation + `3 × $0.18` `nano-banana-pro-edit` surgical text fixes) |
| **Public Biological & Literature APIs (HPA, PubChem, PubMed, Enrichr)** | **\$0.00** (free open scientific infrastructure) |
| **Grand Total End-to-End Metered Cost (Compute + Graphics + PDF)** | **\$5.97** all-in (or **\$4.93** for production 900-cell study + 3 Venice figures) |

---

## 2. Modal Billing Ledger Breakdown (Exact App-by-App)

Modal pricing rates verified via `modal billing rates`:
- **NVIDIA L40S (48 GB):** `\$1.99 / hr` (`\$0.0005528 / sec`)
- **CPU:** `\$0.0473 / core / hr`
- **Memory:** `\$0.0080 / GiB / hr`
- **Persistent Volumes:** `\$0.09 / GiB / month`
- **Network Egress:** `\$0.04 / GiB`

| Phase | Modal App ID(s) | L40S GPU | CPU | Memory | Egress | Total Runtime Cost |
| :--- | :--- | ---: | ---: | ---: | ---: | ---: |
| **1. Weight Download & Smoke Test** | `ap-e3nJIP...`, `ap-fNpQzY...`, `ap-qa8Sgm...` | \$0.1842 | \$0.0089 | \$0.0024 | \$0.0207 | **\$0.2162** |
| **2. Prompt Diagnostic (11 conds × 2 modes + 1 check)** | `ap-aEcCOJ...`, `ap-BxAUPQ...` | \$0.4184 | \$0.0126 | \$0.0026 | \$0.0002 | **\$0.4339** |
| **3. Main 90-Condition / 900-Cell Study (10× L40S)** | `ap-HhNDbJ...` | \$3.5957 | \$0.0791 | \$0.0224 | \$0.0000 | **\$3.6972** |
| **4. LaTeX PDF Compilation (2× CPU builds)** | `ap-WZlQhE...`, `ap-kXjIuR...` | \$0.0000 | \$0.0059 | \$0.0004 | \$0.0006 | **\$0.0069** |
| **Subtotal — Metered Container Runtime** | *(8 ephemeral apps)* | **\$4.1983** | **\$0.1064** | **\$0.0278** | **\$0.0216** | **\$4.3542** |
| **Container Image Builds (PyTorch + TeX Live)** | *(reconciled in `billing summary`)* | — | — | — | — | **~\$0.296** |
| **Persistent Volumes (`cellgemma-hf-cache`, `study-results`)** | *(~15.5 GB HF cache + results)* | — | — | — | — | **\$0.0900** |
| **Total Metered on Modal (`billing summary`)** | — | — | — | — | — | **\$4.74** |
| **Modal Monthly Free Credits & Allowances** | *(-\$4.63 credits, -\$0.09 vol, -\$0.02 egress)* | — | — | — | — | **-\$4.74** |
| **Actual Billed Out-of-Pocket on Modal** | — | — | — | — | — | **\$0.00** |

---

## 3. Cost Breakdown by Experimental Arm (Main 900-Cell Study)

Allocating the exact `\$3.6972` billed run cost proportionally to each arm's measured `elapsed_sec`:

| Study Arm | Conditions | Virtual Cells | Pure GPU Time | Allocated Modal Cost | Cost / Condition | Cost / Cell |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| **Arm 1:** Virtual CRISPRa (Neurotrophins, TFs, Combos) | 33 | 330 | 35.4 min | **\$1.34** | \$0.041 | \$0.0041 |
| **Arm 2:** Virtual CRISPRi (Integrins, FAK, Receptors) | 17 | 170 | 18.0 min | **\$0.68** | \$0.040 | \$0.0040 |
| **Arm 3A:** Macrophage Cytokine Calibration (M1/M2) | 9 | 90 | 10.2 min | **\$0.39** | \$0.043 | \$0.0043 |
| **Arm 3B:** Schwann Day 5 Cytokine Cascade | 5 | 50 | 5.5 min | **\$0.21** | \$0.041 | \$0.0041 |
| **Arm 4:** Unbiased SMILES-Only Drug Screen | 26 | 260 | 28.4 min | **\$1.08** | \$0.041 | \$0.0041 |
| **Total** | **90** | **900** | **97.5 min** | **\$3.70** | **\$0.041** | **\$0.0041** |

---

## 4. Translational Context (In Silico vs. Wet-Lab Pre-Screening)

- **Traditional 20-week rat sciatic/tibial nerve gap study (1 condition, e.g., NT-3 lipid microtubes vs. aligned-film control):** ~6–12 months of fabrication, microsurgery, animal housing, histology, electrophysiology, and qRT-PCR, typically costing **\$25,000–\$75,000+ per candidate cue** (meaning testing 90 single/combinatorial perturbations and drugs in vivo would cost millions of dollars and take decades).
- **Single-cell Perturb-seq wet-lab equivalent (90 perturbations across primary human Schwann cells & macrophages):** typically **\$15,000–\$50,000+** in lentiviral sgRNA libraries, primary human Schwann cell culture, 10x Genomics Chromium reagents, and Illumina sequencing over 2–4 months.
- **CellGemma on Modal (this study):** **\$3.70** and **10.9 minutes** wall-clock time to pre-screen all 90 perturbations (33 CRISPRa, 17 CRISPRi, 14 cytokines, 26 small molecules) across **900 full-transcriptome virtual single cells** before committing a single animal or wet-lab dollar.
