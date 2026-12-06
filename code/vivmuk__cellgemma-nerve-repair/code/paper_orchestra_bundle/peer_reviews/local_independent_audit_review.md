# Independent Local On-Disk Peer-Review Audit Report

**Reviewer:** Independent read-only `research` audit agent (`212ffeaf-8913-4768-b4be-f2e7517c097f`)  
**Scope:** Direct file-by-file verification of `paper_orchestra_bundle/manuscript/main.tex` against all workspace JSONs, scripts, PDFs (`Vivek PhD Thesis.pdf`, `cellgemma-report.pdf`), figures (`fig1–fig6`), and PubMed records (`pubmed_corpus_full.json`, `references.bib`).

---

## 1. Critical / Major Issues Identified

1. **Inconsistent Null Pools & Unexplained Positive Hit Rate of `ALB` (`P(Both)=0.76`) and `CNTF` (`P(Both)=0.81`):**
   - Table 1 mixes 2-control (`ALB+HBB`) `Z_inert` and `*` p-values with 3-control (`ALB+HBB+MYOD1`) bootstrap `P(Mig)` and `P(Both)` columns.
   - `MYOD1` (`Myel = -0.0200`) and `HBB` (`Mig2 = -0.0159`) drag down the Arm 1 null mean so inert `ALB` scores `P(Both)=0.76` (outranking `NTF3`, `GDNF`, `JUN`, `BDNF`, `NTF3+NRG1`) and zero-output `CNTF` (`0.0000` LFC on all axes) scores `P(Both)=0.81`.
   - Arm 3A used `IL2` (`M1 = +0.3310`, higher than every active cytokine!) as its null control; Arm 3B used active `IL6` as its null control.
   - Arm 4 negative-control drugs (`Acetaminophen`/`Amoxicillin`) had negative Myelination means (`-0.0058`), causing zero-LFC `Cilengitide` (`0.0000`, `P(Both)=0.87`) and negative-LFC drugs (`LM22B-10`, `Rolipram`, `Valproic acid`, `Tacrolimus`) to pass Myelination `q < 0.05`.
2. **BH-FDR vs. Uncorrected One-Sided $p$-Values:**
   - Methods claims BH-FDR correction, but Results & Table 1 report uncorrected one-sided Mann-Whitney $p$-values.
   - Under BH-FDR, **0/33 Arm 1 perturbations pass `q < 0.05` on Myelination** (`min q = 0.3038`), and **0/26 Arm 4 drugs pass `q < 0.05` on Migration**.
   - `NTF3+NRG1` (`p = 0.0481`) is a 1-sided test vs `NTF3` alone (`2-sided p = 0.096`), NOT a synergy test vs `NRG1` (`p = 0.416`) or additive expectation.
   - `GDNF` vs `NTF3` myelination (`p = 0.0515`) does not clear `p < 0.05`, and `GDNF`'s `+0.0085` mean is driven by a single repeat (#8 = `+0.0901`, with 8/10 repeats at `0.0000`).
3. **`LM22B-10` Unit Mismatch & Conduit Candidate Trade-Offs:**
   - `main.tex` L190 reports `LM22B-10` `Z`-scores (`+0.13, +0.19, +0.94, +0.62, +0.38`) without labeling them as $Z$-scores; its raw LFCs are negative/zero (`Mig1 = -0.00045`, `Mig2 = -0.00072`, `Myel = -0.00082`, `ErbB = 0.00000`).
   - `Fasudil` had the worst `Mig2` score in Arm 4 (`Z = -1.31`), and `Tideglusib` caused the strongest ErbB proliferation reactivation (`Z = -1.56`).
4. **Pilot vs. Main-Study Discrepancies:**
   - `ALB` (`10 up / 0 down`) and `EGR2 -> ITGAV` came ONLY from the 1-repeat pilot. In the 10-repeat main run, `ALB` averaged `156.3 up / 86.9 down` and `EGR2 -> ITGAV` completely vanished (`0/10` repeats, `0.0000` LFC).
   - `HBG2` in the Mean Global check had `1/10` hits (not `0/10`), and unconditioned mode still predicted `HBG2` in `HGF` (`5/10`), `FGF2` (`5/10`), and `ITGA5` KD (`4/10`).
5. **Biological & Citation Errors:**
   - **Reversed `ERBB2` KD → SREBP direction:** Reactome SREBP cholesterol biosynthesis (`q = 0.0035`) was enriched in the **downregulated** gene list (`FDPS, SQLE, FASN, DHCR7` down), NOT upregulated, and `ERBB2` KD scored negative on Myelination (`-0.0076`) and non-significant on ErbB (`p = 0.184`).
   - **Receptor-ligand conflation (`fig2` & L83/L92):** `GDNF` binds GFRα1/RET (not GPR56/`ADGRG1`, whose ligand in `mehta2017` is collagen III in CNS oligodendrocytes vs. GPR126 in PNS Schwann cells); `POSTN` is secreted downstream of `NTF3`, not a `TrkC` ligand.
   - **Inverted citations:** `kwon2013` showed ErbB2/3 *activation* (via myocilin) promotes myelination; `milner1997` implicated $\alpha_v\beta_3/\alpha_v\beta_8$ (not $\alpha_v\beta_1$); `hiraga2006` found RhoA activation in motoneurons, not Schwann cells.
   - **`TNF -> IL1B` (`+0.152`):** Fired in only `1/10` repeats (`up_hits=1, down_hits=1`), and Thesis p. 123 cited literature `[213]` rather than experimentally proving autocrine TNF→IL-1β.
6. **Arm 2 Zero Self-Knockdown & Opposite-Direction Hits Omitted:**
   - `10/15` active Arm 2 CRISPRi targets (`ITGAV, ITGB1, FN1, NTRK3, EPHB2`, etc.) had **0/10 direct mRNA self-knockdown**.
   - `CRISPRi: NTRK3` significantly **increased** `Mig2` (`+0.0129, q = 0.0028, P(Both) = 0.994`), and `ITGA5/ITGA6/FN1/ITGAV/PTK2` KDs also increased `Mig2`.
7. **Ligand–Receptor & Drug Concordance Range:**
   - Actual ligand–receptor cosine range is `-0.0305` to `+0.5952` (not `+0.04` to `+0.59`), and `NTF3`'s #2 genome-wide drug cosine match is `Acetaminophen (+0.211)`.

## 2. Minor Issues
- `study_design.json` registered `max_new_tokens: 2048` vs `1024` executed.
- Abstract L46 says "Across 33" for Spearman $\rho = -0.350, p = 0.058$, which is actually $n = 30$ active conditions ($n = 33$ gives $\rho = -0.425, p = 0.014$).
- `GDNF` Enrichr `GO:0032291` (*Axon Ensheathment in CNS*) is non-significant (`q = 0.0635`, 2 genes `SOX10, GPM6B`).
- Several gene hits cited without counts (`ACTB, NTRK2, ITGA6, ITGA5, TUBA1A, LAMB1, PALLD, MMP2, EPHB2`) occurred in only 1–2/10 repeats.
- Enrichr top terms for `CDH2`/`EGR2`/`NTF3+JUN` are generic ribosomal/translation genes, `NTF3+NRG1` is interferon/antiviral, and `LM22B-10` is glycolysis (`GAPDH/PKM/LDHA`).
