# Unified Independent Peer-Review Summary (Astra Pro + Local On-Disk Audit + Fable Status)

## Reviewer Status
1. **Astra Pro (`openai-gpt-62-astra-pro`, Venice API — Full Multimodal Review of `main.tex`, All 6 Figures, Raw JSONs, Code & Thesis Excerpts):** **COMPLETED** (`279.6 s`, `508,213` prompt tokens, `25,713` completion tokens, est. `~$5.09`). Full verbatim report: `astra_openai-gpt-62-astra-pro_review.md`.
2. **Independent Local On-Disk Audit Agent (`research` subagent — Direct File-by-File Cross-Verification):** **COMPLETED**. Full report: `local_independent_audit_review.md`.
3. **Fable (`claude-fable-5-2` & `claude-fable-5`, Venice API):** Blocked upstream with `finish_reason: "content_filter"` on the CRISPR/perturbation manuscript text (even text-only without images or thesis surgery passages). Retries were halted immediately to avoid wasting Venice credits.
4. **Guide for Any External / Future Reviewer Agents:** Saved in workspace root at `REVIEWER_GUIDE.md` alongside automated checker `study_data/verify_manuscript_claims.py`.

---

## Convergent Critical Issues Caught Independently by BOTH Reviewers (Must Fix Before Submission or Public Posting)

### A. Biological & Mechanistic Accuracy Bugs
1. **Reversed Direction on `ERBB2` KD → SREBP Cholesterol Biosynthesis:** Reactome *Regulation of Cholesterol Biosynthesis by SREBP* ($q = 0.0035$, OR = 12.5) was enriched in the **DOWNREGULATED** gene list (`FDPS, SQLE, FASN, DHCR7` decreased, NOT increased), and `CRISPRi: ERBB2` scored negative on Myelination (`-0.0076`) and non-significant on ErbB (`p = 0.184, q = 0.447`). Both `main.tex` and `fig2` inverted this direction.
2. **Incorrect Direct Receptor–Ligand Arrows (`fig2` & `main.tex`):**
   - `fig2` draws `"GDNF activates GPR56 (ADGRG1)"` directly on a 7TM receptor. GDNF actually signals via **GFRα1/RET** (or NCAM); GPR56 (`ADGRG1`) binds **collagen III** (and `mehta2017` highlights CNS GPR56 vs. PNS Schwann GPR126/`ADGRG6`). GDNF merely *transcriptionally upregulated* `ADGRG1` mRNA in `3/10` repeats.
   - `fig2` draws `POSTN` feeding into `TrkC`; `POSTN` is a secreted ECM protein downstream of `NTF3`, not a `TrkC` ligand.
3. **Inverted / Imprecise Literature Citations:**
   - `kwon2013` showed myocilin *activates* ErbB2/3 to promote myelination (opposite to L149's claim that `ERBB2/3` downregulation promotes myelination).
   - `milner1997` implicated **$\alpha_v\beta_3$ / $\alpha_v\beta_8$** on fibronectin (anti-$\beta_1$ did *not* block Schwann migration on FN).
   - `hiraga2006` found RhoA activation in **motoneurons, not Schwann cells** after sciatic nerve injury.
4. **Thesis Appendix D Precision:**
   - Week 20 myelin thickness (`0.572` vs. `0.479` µm; autograft `0.528` µm): **`p = 0.09` is the 3-group ANOVA**, not a pairwise NT-3 vs. fibers test (NT-3 was +19.4% thicker than fibers, non-significant across the 3 groups).
   - `2,109 vs. 956 µm` is S100+ **Schwann cell migration from DRG explants** (DRG neurite length was separately `1,779 vs. 778 µm`).
   - Thesis cites `>200,000` peripheral nerve injuries (not `250,000–300,000 US gap defects`).

### B. Statistical, Null-Control & Reporting Bugs
5. **Mixed Null Pools & Contaminated Negative Controls (`ALB`, `CNTF`, `IL2`, `IL6`, `Acetaminophen/Amoxicillin`):**
   - Table 1 mixes 2-control (`ALB+HBB`) $Z/p$ with 3-control (`ALB+HBB+MYOD1`) bootstrap $P(\text{Mig})/P(\text{Both})$. Because `MYOD1` depressed Myelination (`-0.020`) and `HBB` depressed Mig2 (`-0.016`), inert `ALB` scored `P(Both) = 0.76` and completely zero-LFC `CNTF` (`0.0000` on all axes) scored `P(Both) = 0.81`.
   - In `analyze_study.py`, Arm 3A used `IL2` (`M1 = +0.331`, higher than every active cytokine!) as null, and Arm 3B used active `IL6` as null.
   - In Arm 4, negative-mean control drugs (`Acetaminophen`/`Amoxicillin`, Myel `-0.0058`) made zero-LFC **`Cilengitide`** (`0.0000`, `P(Both)=0.87`, #2 overall!) and negative-LFC **`LM22B-10`** (`Mig1=-0.00045, Mig2=-0.00072, Myel=-0.00082, ErbB=0.0`) appear statistically positive relative to controls (`Z`-scores in L190 were printed without `$Z=$` labels!).
6. **BH-FDR vs. Uncorrected One-Sided $p$-Values & Synergy Tests:**
   - **0/33 Arm 1 perturbations pass BH-FDR `< 0.05` on Myelination** (`min q = 0.304`), and **0/26 Arm 4 drugs pass BH-FDR `< 0.05` on Migration**.
   - `GDNF` vs. `NTF3` myelination (`p = 0.0515`) does **not** pass `< 0.05`, and `GDNF`'s `+0.0085` mean came from a **single repeat (#8 = `+0.0901`; 8/10 repeats = `0.0000`)**.
   - `NTF3+NRG1` (`p = 0.0481`) is a **1-sided** test vs. `NTF3` alone (`2-sided p = 0.096`), NOT a synergy/interaction test vs. `NRG1` (`p = 0.416`) or additive expectation.
   - `M = 10` stochastic draws from one HPA baseline are **Monte Carlo model draws**, NOT 900 independent human cells / biological replicates.
7. **Pilot vs. Main-Study Contradictions & Low-Frequency (`1–2/10`) Hits:**
   - `EGR2 -> ITGAV` existed **only** in the 1-repeat pilot and was `0/10` (`0.0000`) in the 900-cell main run (must be removed from Discussion L237!).
   - `ALB` averaged `156.3 up / 86.9 down` in the main run (not `10/0`, which was the 1-repeat pilot); `HBG2` appeared in `4` unconditioned main conditions (`HGF 5/10`, `FGF2 5/10`, `ITGA5 KD 4/10`).
   - `TNF -> IL1B` (`+0.152`) fired in only `1/10` repeats (`up_hits=1, down_hits=1`), and `Triad -> EPHB2` fired in `2/10` repeats.
8. **Omitted Arm 2 Calibration Failures:**
   - `10/15` Arm 2 CRISPRi targets (`ITGAV, ITGB1, FN1, NTRK3, EPHB2`, etc.) showed **0/10 direct mRNA self-knockdown**.
   - `CRISPRi: NTRK3` (the NT-3 receptor!) significantly **increased** `Mig2` (`+0.0129, q = 0.0028, P(Both) = 0.994`), and `ITGAV/ITGA5/ITGB1/FN1/PTK2` KDs also increased `Mig2`.
   - Actual ligand–receptor cosine range is `-0.031` to `+0.595` (not `+0.04` to `+0.59`).
9. **Enrichr Precision & Arm 4 Drug Trade-Offs:**
   - Retrieve exact unrounded Enrichr adjusted p-values rather than asserting `$q < 10^{-10}$` from 6-decimal rounded `0.0`.
   - `Fasudil` scored worst on `Mig2` (`Z = -1.31`), and `Tideglusib` caused the strongest ErbB reactivation (`Z = -1.56`).

---

## What Held Up Rock-Solid Under Both Ruthless Reviews
1. **Historical 2011 Appendix D Dichotomy:** Day 16 NT-3 doubled Schwann migration (`3,965 ± 106` vs. `1,928 ± 610 µm`, 2.06×) and axonal extension (`3,172 ± 533` vs. `1,511 ± 701 µm`, 2.10×), while Week 20 mean NCV was equal (`19.9 ± 2.3` vs. `19.9 ± 2.4 m/s`, autograft `29.1 ± 2.2 m/s`) with no significant 3-group myelin difference (`p = 0.09`).
2. **`CRISPRa: NTF3` #1 on Collective Migration & ECM Remodeling (`q_fdr = 0.00054`):** Survives both null pools AND BH-FDR, driven by reproducible (`3–6/10`) `POSTN`, `MMP2`, `MMP9`, `LOX` induction and massive Enrichr ECM/Collagen enrichment (OR = 16.3, 36.2), while failing to induce compact myelin genes (`-0.0058`).
3. **FDR-Surviving Collective Migration & Repair Hits:** `TGFB1` (`Mig2 q = 0.029`), `VEGFA` (`Mig2 q = 0.030`), `CDH2` (`Mig2 q = 0.030`), and **`NTF3+JUN` Repair (`Z = +4.43, q = 0.00385`)**.
4. **HPA Primary Human Schwann Baseline:** `ITGAV` 324.7 vs. `ITGA5` 9.9 nCPM (`32.8×`), `ITGB1` 329.3, `PTK2` 622.2, `NTF3` 0.9 nCPM.
5. **Macrophage Calibration & Schwann `IL6`/Triad Signatures:** `IFN-γ` (`10/10` `CXCL9/10/11/IDO1/GBP5`) vs. 5× lower M1 under `IL-4`; Schwann `IL6`/triad robustly upregulating `VEGFA`/`MMP9` while repressing `PLP1`/`S100B`/`SOX10`/`ERBB3`.
6. **Zero-Shot Virtual-Cell Calibration Lessons & Compute Economics:** K562 prior leakage diagnosis, zero-shot CRISPRi self-KD audit, and verified Modal compute cost (**\$3.70** for 900 stochastic virtual-cell draws in **10.9 min** on 10× L40S, **\$0.041/condition**, **\$0.0041/draw**).
