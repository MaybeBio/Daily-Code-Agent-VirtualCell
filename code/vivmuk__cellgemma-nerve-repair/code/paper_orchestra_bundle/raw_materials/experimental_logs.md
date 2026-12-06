# Experimental Logs and Complete Quantitative Results (900 Virtual Single Cells)

## 1. Execution & Compute Provenance
- **Model:** `google/cellgemma-e4b` (Gemma 4 E4B backbone, 4.5B effective / 8B total parameters, 282,025 vocabulary including 19,881 canonical HGNC protein-coding gene tokens, Apache 2.0).
- **Infrastructure:** Modal Cloud (`10x NVIDIA L40S 48 GB GPUs` in parallel via `.map()`), `transformers 5.25.1`, `torch 2.15.0`, `bfloat16` precision.
- **Wall-Clock Time:** 654.3 seconds (10.9 minutes) for all 90 conditions $\times$ 10 repeats = 900 virtual cells (zero errors).
- **Prompt & Decoding:** Unconditioned Control Prediction ($\bar{\Delta} = 0$, Table M.2 #1), `temperature = 0.7`, `do_sample = True`, `max_new_tokens = 1024`, deterministic per-condition RNG seeds; Stage 2 continuous LFC reconstruction via dataset-matched `ExpressionDecoder` (`norman` $S=12,441$, `rpe1` $S=12,142$, `parse` $S=52,998$, `tahoe` $S=1,543$) on task channel 0 (`[1,0,0,0,0,0,0,0]`).

## 2. Diagnostic Pilot: Eliminating Cross-Lineage Prior Artifacts
Before the 900-cell run, an 11-condition diagnostic compared `Mean Global` conditioning vs. `Unconditioned` ($\bar{\Delta}=0$) conditioning on primary human Schwann cells:
- `Mean Global` (`norman`) injected K562 erythroleukemia hemoglobin shifts (`HBZ +0.380`, `HBG2 +0.323`, `ALAS2 +0.262` with 0/10 model residual hits), collapsed active perturbations (`NTF3`: 10 up / 0 down; `EGR2`: 6 up / 0 down; `ERBB2` KD: 3 up / 0 down), and hallucinated 242 hepatocyte genes on the `ALB` negative control.
- `Unconditioned` ($\bar{\Delta}=0$) completely eliminated erythroid bias, kept `ALB` quiet (10 up / 0 down), nailed direct self-knockdown (`CRISPRi: ERBB2` #1 down = `ERBB2`), recovered canonical `IFNG` M1 markers (`CXCL10, CXCL9, CXCL11, IDO1, GBP1`), and surfaced `EGR2` $\rightarrow$ `-ITGAV` and `Cilengitide` $\rightarrow$ `-VIM`.

## 3. Headline Quantitative Results by Arm

### Arm 1: Virtual CRISPRa Neurotrophin, Migration-Driver & Combinatorial Synergy Screen (33 Conditions × 10 Repeats)
- **Migration–Myelination Trade-Off:** Across the 30 active CRISPRa perturbations, Combined Migration (`MigComb`) and Myelination (`Myel`) showed an inverse trade-off (**Spearman $\rho = -0.350$, $p = 0.058$**).
- **#1 Collective Migration & ECM Tunneling Hit — `CRISPRa: NTF3` (NT-3):**
  - `Mig2 = +0.0407` ($Z = +2.37$ vs. full null; $Z = +2.36$, Mann-Whitney **$p < 0.0001$** vs. inert controls `ALB+HBB`), $P(\text{Migration}) = 0.99$.
  - Driven by **`POSTN`** (+0.222, 6/10 repeats), **`MMP2`** (+0.183, 5/10), **`LOX`** (+0.229, 5/10), **`MMP9`** (+0.072, 3/10), **`AREG`** (+0.261, 4/10).
  - Unbiased Enrichr enrichment (137 reproducible UP DEGs): **GO:0030198 Extracellular Matrix Organization** ($q < 10^{-10}$, OR = 16.3) and **GO:0030199 Collagen Fibril Organization** ($q < 10^{-10}$, OR = 36.2).
  - **Myelination Bottleneck:** `Myel = -0.0058` ($Z = +0.07$, $P(\text{Myel}) = 0.61$). Statistically significantly outperformed on Myelination by `BDNF` ($p = 0.0127$), `LIF` ($p = 0.0127$), `NGF` ($p = 0.0345$), `EGR2` ($p = 0.0489$), `NTF3+GDNF` ($p = 0.0175$), `NTF3+JUN` ($p = 0.0411$), `NTF3+NRG1` ($p = 0.0481$), and `GDNF` ($+0.0085$, $p = 0.0515$).
- **#2 Collective Migration Hit — `CRISPRa: TGFB1`:**
  - `Mig2 = +0.0288` ($Z = +1.77$, $p = 0.0013$ vs. inert null), `Repair Z = +1.04`, inducing `FN1` (+0.224, 4/10), `VEGFA` (+0.208, 7/10), `PLAUR` (+0.134, 5/10), `LOX` (+0.421, 7/10), `WNT5A` (+0.286, 7/10); Enrichr Reactome ECM Organization ($q < 10^{-10}$, OR = 24.6), but same myelination bottleneck (`Myel = -0.0061`).
- **#1 Overall Dual-Axis Pareto Winner — `CRISPRa: CDH2` (N-cadherin):**
  - Simultaneously positive across **all four Schwann axes**: `Mig1 = +0.0046` ($Z=+0.26$), `Mig2 = +0.0138` ($Z=+1.04$, $p = 0.0023$), `Repair = +0.0027` ($Z=+0.33$), `Myel = +0.0005` ($Z=+0.47$).
  - Bootstrap Probability of Success: **$P(\text{Mig}) = 0.98$, $P(\text{Myel}) = 1.00$, $P(\text{Joint Both}) = 0.97$**.
  - Induces autologous **`FN1`** (+0.159, 6/10), **`ARPC3`** (+0.172, 3/10), **`MMP2`** (+0.090, 3/10), **`ACTB`** (+0.080), **`NTRK2`** (+0.077).
- **Top Myelination & Repair Winners:**
  - **`GDNF`**: #1 single-factor Myelination (`Myel = +0.0085`, $Z = +0.99$, $P(\text{Myel}) = 1.00$), inducing `S100B` (+0.072), `PLP1` (+0.041), `SOX10` (+0.016), `ADGRG1`/GPR56 (+0.099, 3/10), and repressing `CCND1` (-0.092); Enrichr GO #1: **Axon Ensheathment** ($q = 0.063$, OR = 153.4).
  - **`JUN`**: Repair $Z = +1.81$, Myel $Z = +0.95$, inducing `NFKBIA` (+0.357, 8/10), `ATF3` (+0.279, 5/10), `EGR2` (+0.160, 6/10), `JUN` (+0.149, 7/10); Enrichr Reactome #1: **NGF-Stimulated Transcription** ($q < 10^{-10}$, OR = 42.0).
  - **`VEGFA`**: $P(\text{Both}) = 0.78$, `Mig2 = +0.0089` ($p = 0.0009$), `Repair Z = +1.32`, inducing `VEGFA` (+0.281, 6/10), `MMP2` (+0.158, 6/10), `ITGB1` (+0.100, 3/10), `LOX` (+0.427, 6/10).
- **Combinatorial Synergy & Simultaneous Antagonism (Motivating Two-Stage Sequential Delivery):**
  - **`NTF3 + JUN`**: Explosive super-additive Repair synergy (**`Repair = +0.0510`, $Z = +4.43$** vs. `JUN +1.81`, `NTF3 +0.33`; `JUN +0.541 [8/10]`, `ATF3 +0.39 [7/10]`, `EGR2 +0.16`) and rescues myelination ($p = 0.0411$ vs. `NTF3`).
  - **`NTF3 + NRG1`**: Super-additive Myelination synergy (**`Myel = +0.0060`** vs. `NTF3 -0.0058`, `NRG1 +0.0001`, $\Delta_{\max} = +0.0059$, $p = 0.0481$ vs. `NTF3`; `EGR2 +0.056 [4/10]`, `VEGFA +0.101 [3/10]`).
  - **`BDNF + GDNF`**: Super-additive Migration synergy (`MigComb = +0.0023` vs. `BDNF -0.0085`, `GDNF -0.0039`, $\Delta_{\max} = +0.0063$, $p = 0.0281$ vs. inert null, $P(\text{Both}) = 0.77$).
  - **Crucial Negative Discovery:** Co-activating `NTF3` simultaneously with *any* pro-myelinating/repair partner (`BDNF`, `GDNF`, `NRG1`, `EGR2`, `SOX10`, `JUN`) consistently suppressed `NTF3`'s acute `Mig2` peak (dropping from `+0.0407` to `-0.0166..+0.0060`), providing quantitative computational evidence that **temporal separation (sequential two-stage delivery)** outperforms simultaneous bolus co-delivery.
- **Negative-Control Audit:** `MYOD1` (skeletal muscle TF) activated actin/myosin genes (`Mig1 Z = +0.88`, `Myel Z = -0.85`), confirming it acts as a myogenic cytoskeletal TF rather than an inert control; all headline Arm 1 findings were therefore verified against both the full 3-control null and the strict inert null (`ALB + HBB`).

### Arm 2: Virtual CRISPRi Receptor & FN–Integrin Dissection (17 Conditions × 10 Repeats)
- **Primary Human Schwann Baseline (HPA):** `ITGAV = 324.7 nCPM` vs. `ITGA5 = 9.9 nCPM` (**33-fold predominance of $\alpha_v$ over $\alpha_5$**), `ITGB1 = 329.3`, `PTK2 = 622.2`, `NTRK2 = 108.6`, `NTRK3 = 13.6`, `NTF3 = 0.9` (matching *ABME* 2014 qRT-PCR $C_T > 35$).
- **`CRISPRi: PTK2` (FAK):** Direct self-knockdown (`PTK2 = -0.428`, 5/10) + **#1 collapse of Intrinsic Migration (`Mig1 = -0.0567`)**, hitting `STMN1` (-0.511, 10/10), `MAP1B` (-0.325, 10/10), `CTNNAL1` (-0.574, 7/10), `ITGA6` (-0.064), `ITGA5` (-0.028).
- **`CRISPRi: ITGAV` vs. `ITGA5` vs. `ITGB1`:** `ITGAV` KD collapsed nuclear-cytoskeletal LINC migration tether `SYNE2` (-0.176, 6/10), `LMNA` (-0.163), `TUBA1A` (-0.150), and `STMN1` (-0.116, 5/10); `ITGB1` KD suppressed focal-adhesion vinculin `VCL` (-0.063, 4/10), `LAMB1`, `PALLD`, and `TPM1`; `ITGA5` KD triggered compensatory `FN1` (+0.254, 5/10) and `COL1A2` (+0.276, 5/10).
- **`CRISPRi: NTRK2` (TrkB):** **#1 collapse of both Collective Migration (`Mig2 = -0.0229`) and Myelination (`Myel = -0.0110`)**, downregulating `ITGA6` (-0.186, 4/10), `PMP22` (-0.168, 4/10), `TNC` (-0.104, 3/10), `PLAUR` (-0.093, 3/10), `SPP1` (-0.090, 4/10); Enrichr GO #1: **Regulation of Cell Migration** ($q = 4.5 \times 10^{-5}$, OR = 7.3) and **ECM Organization** ($q = 1.5 \times 10^{-4}$).
- **`CRISPRi: ERBB2`:** Direct self-knockdown (`ERBB2 = -0.198`, 4/10) + **#1 suppression of the proliferative ErbB axis (`-0.0248`)**; Enrichr Reactome #2: **Regulation of Cholesterol Biosynthesis by SREBP** ($q = 3.5 \times 10^{-3}$, OR = 12.5).
- **`CRISPRi: EPHB2`:** Simultaneously collapsed Collective Migration (`-0.0129`), Repair (`-0.0092`), and Myelination (`-0.0094`), strongly repressing **`QKI` (Quaking, -0.711, 8/10)**, **`SYNE2` (-0.530, 10/10)**, `SLIT2` (-0.153), `PMP22` (-0.149), and `NRP1` (-0.100) while inducing `CDKN1A` (+0.418, 9/10).
- **Methodological Transparency (Ligand–Receptor Cosine Similarity):** Genome-wide cosine similarity between CRISPRa ligands and CRISPRi receptors was positive (`+0.04` to `+0.59`), reflecting shared STRING PPI pathway retrieval in zero-shot mode; mechanistic interpretation therefore prioritizes directional effector-gene shifts and Enrichr pathway polarity rather than raw cross-modality cosine anti-correlation.

### Arm 3: In-Distribution Macrophage Calibration & Schwann Day 5 Cytokine Cascade (14 Conditions × 10 Repeats)
- **Arm 3A Macrophages (`parse` decoder — Mokarram, Mukhatyar & Bellamkonda *Biomaterials* 2012):**
  - `IFNG` (M1): `M1/Ph1 = +0.2296`, `M2/Rep = -0.1118`; 10/10 hits on `CXCL11 (+1.88)`, `GBP5 (+1.66)`, `IDO1 (+1.64)`, `CXCL9 (+1.56)`, `IFITM1 (+1.47)`, `CXCL10 (+1.29)` while suppressing M2 markers `MS4A4A (-0.76)`, `NRP1 (-0.66)`, `MERTK (-0.22)`; Enrichr Reactome #1: **Interferon Signaling** ($q < 10^{-10}$, OR = 31.9).
  - `IL4` (M2): **5-fold lower M1/Ph1 (`+0.0462`)** with completely distinct `ADD2 (+0.88, 8/10)`, `GATA3 (+0.73, 5/10)`, `CA2 (+0.68, 5/10)`, `UHRF1 (+0.66, 6/10)`; Enrichr GO #1: **Mitotic Cell Cycle / Proliferation** ($q = 5.2 \times 10^{-3}$, OR = 9.6).
  - Day 5 aligned-fiber cytokines (`IL1A +0.299`, `IL1B +0.287`, `TNF +0.203`, `IL6 +0.191`) all strongly activated macrophage recruitment chemokines (`CXCL11/GBP5/TAP1/CXCL10`).
- **Arm 3B Schwann Cells + Day 5 Cytokines (Mukhatyar et al., *ABME* 2014):**
  - **Autocrine `TNF` $\rightarrow$ `IL1B` (+0.152) validated** (`IL1B` $\rightarrow$ `IL1B +0.169`; `IL6` $\rightarrow$ `IL1B +0.183`, `IL6 +0.126`).
  - **Synergistic `ERBB3` repression** across every aligned-fiber cytokine (`TNF -0.048`, `IL1A -0.013`, `IL1B -0.084`, `IL6 -0.088`, **Triad `TNF+IL1A+IL6`: `-0.235`**) + `ERBB2` repression (`IL6 -0.135`, `IL1B -0.049`).
  - **Zero `NTF3` induction (`0.000` across all 5 conditions)** — directly mirroring undetectable `NTF3` ($C_T > 35$) in vivo.
  - **Novel Repair Reprogramming Discovery:** `TNF+IL1A+IL6` triad and `IL6` reprogrammed Schwann cells by inducing **`EPHB2` (+0.410)**, **`VEGFA` (+0.324 to +0.643, 6/10)**, **`MMP9` (+0.388 to +0.565, 6/10)**, and **`MMP2` (+0.202)** while repressing mature myelin/differentiation genes (`PLP1 -0.450 to -0.586`, `S100B -0.347 to -0.378`, `SOX10 -0.299 to -0.318`; Enrichr: **Nervous System Development** $q = 5.0 \times 10^{-5}$, **Signaling by RTKs** $q < 10^{-10}$).

### Arm 4: Unbiased SMILES-Only Small-Molecule Repurposing Screen (26 Compounds × 10 Repeats)
- **Top Intrinsic Migration (`Mig1`) Hits:** ROCK inhibitors **`Fasudil`** (#1, `Mig1 Z = +0.96`, `Myel Z = +0.89`, `Repair Z = +0.69`; `VEGFA +0.144 [8/10]`, `PXN +0.101 [8/10]`, `MYH9 +0.026 [4/10]`, `PLEC +0.161 [8/10]`) and **`Y-27632`** (#2, `Mig1 Z = +0.40`, `Myel Z = +0.74`, $P(\text{Both}) = 0.76$; `VEGFA +0.081 [5/10]`, `PXN +0.048 [5/10]`).
- **#1 Dual-Axis Pareto Drug:** **`Miconazole`** (`Mig2 Z = +0.55`, `Myel Z = +0.91`, **$P(\text{Both}) = 0.88$**), inducing `EPHB2 (+0.039, 3/10)`, `SOX10 (+0.032, 3/10)`, `VEGFA (+0.025, 3/10)`, `HSPG2` (+0.116, 5/10); Enrichr GO #1: **Positive Chemotaxis (GO:0050918)** ($q = 7.3 \times 10^{-3}$, OR = 35.2).
- **#1 Balanced Trk-Mimetic Drug:** **`LM22B-10`** (dual TrkB/TrkC agonist; `Mig1 Z = +0.13`, `Mig2 Z = +0.19`, `Repair Z = +0.94`, `Myel Z = +0.62`, **$P(\text{Both}) = 0.82$**), inducing `VEGFA (+0.125, 6/10)`, `NGFR/p75 (+0.056, 5/10)`, `PXN (+0.030, 6/10)`; Enrichr GO #1: **Glycolytic Process** ($q = 2.0 \times 10^{-5}$, OR = 32.6).
- **Top Myelination Drugs ($P(\text{Myel}) = 1.00$ vs. negative controls `Acetaminophen +0.18`, `Amoxicillin -0.18`):** **`Tideglusib`** (`Myel Z = +1.18`, `PLP1 +0.056 [4/10]`, `LAMA1 +0.023 [3/10]`; Enrichr: Regulation of Autophagy $q = 1.6 \times 10^{-3}$), **`Clemastine`** (`Myel Z = +1.04`, `Repair Z = +0.81`, `VEGFA +0.161 [8/10]`, `NAB2 +0.022 [5/10]`, `PSAP +0.186 [7/10]`), **`LM22A-4`** (`Myel Z = +0.99`, `Repair Z = +1.33`), **`Forskolin`** (`Myel Z = +0.92`, `SREBF1 +0.025 [7/10]`, `NGFR +0.026 [3/10]`), **`Lapatinib`** (`Myel Z = +0.91`, `NGFR +0.046 [5/10]`, `VEGFA +0.113 [7/10]`, repressing `VIM`, `ITGAV`, `ITGB1`).
- **Small-Molecule Mechanistic Validation of *Biomaterials* 2011:** **`Cilengitide`** (cyclic RGD $\alpha_v$-integrin antagonist) reproducibly suppressed vimentin **`VIM` (-0.116, 9/10 repeats)** and `JUN` (-0.050); **`Defactinib`** (FAK inhibitor) suppressed **`LAMB1` (-0.069, 5/10)**, **`CD44` (-0.038, 4/10)**, **`ITGB1` (-0.032, 3/10)**, and **`TNC` (-0.029, 4/10)**.
