# Independent Peer Review — ASTRA (`openai-gpt-62-astra-pro` via Venice API)

- **Model:** `openai-gpt-62-astra-pro`
- **Elapsed:** `279.6 s`
- **Usage:** `508,213` prompt tokens, `25,713` completion tokens (estimated Venice cost: `$5.094`)

---

# Peer-review report

## 1. Executive verdict & overall score

**Recommendation: Reject in its present form.** There is a publishable question here: would a perturbation model, conditioned on a Schwann-cell reference profile, rank NT-3 differently for matrix remodeling than for myelin gene expression? The answer in this particular screen is yes. That is not the question answered by the title, which claims that a biological trade-off has been broken and that the model has been validated by wet-lab experiments.

The strongest historical result is sound: in a 15-mm rat tibial nerve gap, adding NT-3 increased the distance reached by Schwann cells and axons at day 16, but the two fiber groups had the same reported mean conduction velocity at week 20. The strongest computational result is also identifiable: the *NTF3* prompt ranked first for a **collective migration/ECM transcript score**, including after correction against the original control pool. Neither result measures what the other measures. In particular, there is no experiment on the proposed sequential conduit, no prospective validation of a drug hit, and no demonstration that ECM remodeling accounts for the early benefit or that deficient Schwann-cell myelination accounts for the late outcome.

| Criterion | Score | Principal reason |
|---|---:|---|
| Scientific rigor | 4/10 | Useful historical comparison, but different interventions, species, biological contexts and endpoints are treated as validation. |
| Statistical validity | 3/10 | Several descriptive rankings are correct. Control dependence, selective comparisons, misassigned interaction tests and uncalibrated “success” probabilities compromise the conclusions. |
| Biological accuracy | 4/10 | Substantial relevant Schwann-cell biology, but an incorrect GDNF receptor, a reversed lipid-pathway interpretation and unsupported receptor dependencies are central to the figures. |
| Reproducibility | 4/10 | The inference code and condition definitions are informative. The execution deviates from the design; seeds, environments, full outputs, analysis provenance and enrichment precision are not adequately preserved. |
| Visual quality | 5/10 | Legible overall design and several useful quantitative panels. Scientifically incorrect arrows, inconsistent timelines, omitted controls, ambiguous frontiers and clipped heatmaps make the figures unsuitable for publication as drawn. |

A new submission could take either of two routes: a **computational case study** that treats calibration failures as results, or a **biomaterials paper** that actually tests the nominated interventions and release schedules. Editing the verbs without addressing the controls would not suffice for either.

## 2. Fact-check & numerical verification audit

I distinguish agreement with a supplied summary from independent verification. The dossier contains the inference runner, summary statistics, selected gene records, limited-precision enrichment records, selected HPA values, thesis excerpts and rendered figures. It does **not** contain the original animal-level data, all 900 per-draw transcript vectors, the statistical/plotting scripts, the unrounded Enrichr responses, a timestamped registration, the decoder task map, or the billing ledger. The excerpt headed “Ch. 4 Day 5 cytokines / TNF→IL1B” is a **references section**, not the claimed experimental passage. The following are the checks that can be made from the materials supplied.

### Historical measurements: Abstract, Introduction, Table 2 and Fig. 1

| Claim | Source check and correction |
|---|---|
| Model, gap and follow-up | Appendix D, printed p. 156: **15-mm rat tibial nerve gap, 16 days and 20 weeks**; single aligned film plus agarose-suspended loaded lipid microtubes. Match. The excerpt does not establish a universal critical length in humans or rats. |
| Scratch migration | Printed p. 165: **566 ± 42 vs 401 ± 40 µm**, NT-3 vs control, \(p<0.05\). Means match; ratio **1.41**, not twofold. The thesis itself gives a nominal 200-µm scratch in Methods but **681 ± 20 µm** in Results; clarify if reproducing this assay. |
| DRG assay | **2,109 ± 416 vs 956 ± 307 µm**, \(p<0.05\), ratio **2.21**. This is **S100-positive Schwann-cell migration from DRG explants**, not movement of ganglia and not the neurite-length measurement. The latter was reported separately as 1,779 ± 324 vs 778 ± 258 µm; verify the comparator in the original figure before citing that contrast. |
| Day 16 in vivo | Printed p. 168/Fig. D3: Schwann migration **3,965 ± 106 vs 1,928 ± 610 µm**; proximal axonal extension **3,172 ± 533 vs 1,511 ± 701 µm**. All four means and errors match. Ratios **2.06** and **2.10** justify “approximately doubled.” D3 specifies SEM and \(p<0.05\). Table 2 gives the Schwann distances only; label them as such. Neither measurement demonstrates completion of a 15-mm bridge by day 16. |
| Week 20 conduction | Printed p. 169: NT-3 **19.9 ± 2.30**, fibers **19.9 ± 2.40**, autograft **29.1 ± 2.18 m/s**; autograft higher, \(p<0.05\). Matches, including assignment of the errors to the fiber groups. Equal **rounded means** are not an equivalence test or a longitudinal “plateau.” |
| Week 20 myelin | Printed p. 168: NT-3 **0.572 ± 0.0262**, fibers **0.479 ± 0.0236**, autograft **0.528 ± 0.0274 µm**. Means match; NT-3 minus fibers is **+0.093 µm**, approximately **+19.4%**. **\(p=0.09\) is reported for the three-group comparison**, not for NT-3 vs fibers. Correct the Abstract and Introduction. Say “no significant overall group difference was reported,” not “failed to improve myelin thickness over fibers.” |
| Earlier topography, cytokine and qPCR studies | FN depletion/blockade, the \(<1\%\) volume and 14–17-mm claims, day-5 detection by segment, week-3 \(\sim2\times BDNF\), \(>4\times NGFR\), proximal \(ERBB2/3\) changes, \(C_T>35\), and the p. 123 autocrine hypothesis **cannot be verified from the supplied Chapter 4 excerpt**. Supply exact original panels/pages, groups, \(n\), errors and contrasts. Keep “detected” distinct from “significantly elevated,” and mixed-tissue PCR distinct from Schwann-specific expression. |
| Sample sizes and incidence | The supplied excerpts do not give the independent animal \(n\) for each endpoint or the nesting of fields, fibers, explants or wells. Do not infer \(n\) from SEM. The thesis introduction says **over 200,000 patients with peripheral nerve injuries**, not 250,000–300,000 US **gap defects** annually. Source a denominator-matched estimate or omit. |

### Design, pilot and baselines

- **Counts match:** \(33+17+9+5+26=90\) conditions, 10 draws each, hence **330, 170, 90, 50, 260** draws respectively; **810 Schwann-reference and 90 macrophage-reference draws**. Arm 1 has 15 trophic/related singles, **five** master-regulator singles and **two** migration-driver singles, eight pairs and three designated controls. Arm 2 has 15 intended active targets plus two controls; Arm 4 has 24 selected agents plus two comparator drugs. These are not 900 independent human cells.
- **Modules:** the JSON contains **seven gene sets**: intrinsic 23, collective 23, repair 18, myelin 18, ErbB/proliferation 8, macrophage phase 1 16 and phase 2 14; there are also 13 tracked thesis-panel genes. “Five axes” is a conceptual grouping, not the number of sets tested. Combined migration is another derived score. The four used target depths **12,441, 12,142, 52,998, 1,543** and \(T=0.7,\ M=10\) match. **2,048 tokens were specified; 1,024 were used.**
- **Pilot:** 11 named conditions × two modes = 22 records, not 10 repeats of each comparison in the supplied diagnostic. Global-mode *NTF3* **10/0**, *EGR2* **6/0**, *ERBB2* **3/0**, *ALB* **242/0** up/down and unconditioned *ALB* **10/0** all match. Unconditioned *NTF3* was **178/41**, *EGR2* **122/126**, *ERBB2* **114/122**. *ERBB2* and *ITGAV* are indeed the first listed down genes in the respective *ERBB2* and *EGR2* pilot outputs. IFN-γ markers occur **in both modes**, as does down-listed *VIM* for cilengitide. The 242 genes are up tokens, with liver-associated genes among the leaders; they were not all authenticated as “liver transcripts.” The stated reconstructed HBZ +0.380, HBG2 +0.323, ALAS2 +0.262, their 0/10 counts, and BatchNorm range 0.236–0.254 are not in this pilot file. Supply the separate reconstruction and weight audit.
- **HPA:** *ITGAV* **324.7**, *ITGA5* **9.9**, ratio **32.80**; *ITGB1* **329.3**, *PTK2* **622.2**, *NTF3* **0.9**, *NTRK2* **108.6**, *NGFR* **96.4**, *NTRK3* **13.6** nCPM all match. Other Fig. 4a labels verifiable in the extract also match: VIM 4,801.4, CDH19 4,112.9, PMP22 1,395.9, S100B 1,229.9, MPZ 680.3, MBP 210.9, SOX10 188.0, CDH2 145.6, FN1 128.6, ERBB3 127.4, ERBB2 57.1, BDNF 9.3. MAP1B 518.1 is not in the supplied key-gene extract. The two 20,151-gene file lengths, donor counts/composition and decoder-specific mapped lengths need manifests. **0.9 is low, not zero, and has no numerical conversion to rat \(C_T>35\).**

### Arm 1: Table 1, Abstract and Fig. 3

Here is the row-level reconciliation. The four means are from the summaries before manuscript display rounding. The \(Z,p\) columns are **collective-axis, two-control** statistics from `arm1_vs_ntf3`; the last two columns are **combined-migration and joint, original three-control** bootstrap summaries. The table mixes these nulls.

| Prompt | Mig1, Mig2, repair, myelin means | \(Z_{\rm two}\) | \(p_{\rm two}\) (one-sided) | \(B_{\rm mig}\) | \(B_{\rm joint}\) |
|---|---|---:|---:|---:|---:|
| CDH2 | .00464, .01385, .00269, .00047 | 1.04 | .00232 | .9756 | .9706 |
| HGF | −.00150, .00393, −.00042, −.00088 | .55 | .08324 | .8518 | .8344 |
| VEGFA | −.00061, .00894, .01445, −.00350 | .79 | .00088 | .9492 | .7758 |
| BDNF+GDNF | −.00450, .00913, .00167, −.00198 | .80 | .02809 | .8368 | .7704 |
| NTF3 | −.01972, .04070, .00277, −.00581 | 2.36 | .00001 | .9870 | .5978 |
| NTF3+GDNF | −.00507, .00234, −.00029, .00000 | .47 | .02094 | .5814 | .5816 |
| TGFB1 | −.01130, .02882, .01107, −.00608 | 1.77 | .00132 | .9646 | .5446 |
| GDNF | −.00678, −.00109, .00011, .00849 | .30 | .21581 | .3968 | .3828 |
| NTF3+BDNF | −.01323, .00604, −.00089, −.00043 | .65 | .08305 | .4454 | .3600 |
| JUN | −.00728, −.00485, .02014, .00801 | .12 | .21509 | .3028 | .3032 |
| EGR2 | −.00686, −.01009, .01140, .00474 | −.14 | .94762 | .1380 | .1518 |
| BDNF | −.02032, .00336, −.00184, .00125 | .52 | .08194 | .1360 | .1248 |
| NTF3+JUN | −.00602, −.01105, .05098, .00513 | −.19 | .84398 | .1448 | .1054 |
| NTF3+NRG1 | −.02474, .00263, .01727, .00605 | .48 | .02497 | .0330 | .0314 |
| ALB | −.00211, .00155, .00245, −.00103 | .43 | **.03750** | .7790 | .7612 |
| HBB | −.01955, −.01594, −.00474, .00048 | −.43 | .94314 | .0050 | .0056 |

**Transcription verdict:** the displayed means, \(Z\)'s and bootstrap numbers agree to the precision available, including values lying on decimal rounding boundaries. Do not hand-correct half-last-digit differences using already-rounded JSON. The substantive annotation discrepancy is **ALB lacks the star its own footnote would assign**. Better than adding a star: do not significance-test a control against a pool containing itself. The dagger marks on the displayed rows match **raw** \(p<0.05\), not FDR.

Other checks that change the interpretation:

1. The reported \(\rho\simeq-0.350,\ p\simeq0.058\) is consistent with **30 active condition means**, **combined** migration vs myelin, two-sided. It is not the correlation “across 33” in the Abstract, nor is it the Axis-2 vs Axis-4 scatter in Fig. 3a. Including all three controls gives approximately \(-0.42\) using the supplied means. Do not switch analysis populations or axes. Report the 30-condition result as a negative **estimate**, not an established trade-off.
2. *NTF3* is first on Axis 2, *TGFB1* second. For the original null, *NTF3* Axis 2 is \(Z=2.366,\ p=0.00002,\ q=0.00054\); for the restricted null \(Z=2.36,\ p=0.00001\). Thus \(p<0.0001\) is supported under both. But the original-null **combined** migration score is \(+0.01049,\ p=0.12012,\ q=0.79279\); intrinsic migration is **negative**, \(Z=-0.844\). The reported 0.99 is the combined-migration bootstrap fraction; the collective-axis fraction is **1.0000**. They are not interchangeable. Myelin \(Z=0.067,\ p=0.71375,\ q=0.73606,\ B=0.6106\) matches the rounded values, but does not establish biological inability to myelinate.
3. Other original-null Axis-2 hits: *TGFB1* \(p=.00174,\ q=.02879\); *VEGFA* \(p=.00289,\ q=.03042\); *CDH2* \(p=.00369,\ q=.03042\). For *NTF3+GDNF*, *NTF3+NRG1* and *BDNF+GDNF*, original-null Axis-2 \(q=.28414\) each. Applying BH to the 33 displayed restricted-null contrasts in the JSON also leaves the first four, not these pairs, below .05. Do not attach an original-null \(q\) to a restricted-null \(p\).
4. Myelin head-to-head \(p\)'s against *NTF3*: **BDNF .01270, LIF .01270, NGF .03451, EGR2 .04889, NTF3+GDNF .01749, NTF3+JUN .04112, NTF3+NRG1 .04808**. The manuscript rounds these correctly. It omits nominal hits **CNTF .01749, STAT3 .02745, SOX10 .04840**. **GDNF .05145 does not pass even the raw threshold**; remove it from the “statistically worse than” sentence and correct Table 2. **None passes BH at .05 across the 32 non-self myelin contrasts.** The *CNTF* and *NTF3+GDNF* myelin means and SDs are exactly zero: beating a negative comparator is not induction.
5. *CDH2* ranks first on the joint bootstrap statistic, but its myelin mean is **.00047**, essentially that of *HBB* (**.00048**), original-null \(p=.13314,\ q=.30375\). *GDNF* ranks first by myelin mean (**.00849**, SD **.02871**, \(Z=.986,\ p=.14102,\ q=.30375,\ B=.9968\)). **No Arm 1 myelin condition passes the reported axis-wise BH threshold.** JUN repair \(Z=1.809\), myelin \(Z=.955\), VEGFA repair \(Z=1.325\), and MYOD1 intrinsic/myelin \(Z=.884/-.846\) account for the corresponding rounded text. JUN alone is the leading **single** on repair, not the overall leader.
6. Combination arithmetic is mostly right; assignment of tests is not. *NTF3+JUN* repair **.05098**, \(Z=4.429,\ p=.00012,\ q=.00385\) vs original controls; excess over best single **.03084**, over sum **.02807**. *NTF3+NRG1* myelin **.00605**, vs singles **−.00581, .00015**; excess over max **.00590**, over sum **.01171**. **.04808 tests the pair vs NTF3**, not vs NRG1, the maximum, or an additive expectation. *BDNF+GDNF* excess **.00626** is for **combined** migration; **.02809** tests **collective** migration vs restricted controls. The collective excess over max is **.00577**. There is no interaction \(p\)-value for any of these claims.
7. All seven *NTF3* pairs have lower collective means than *NTF3* alone: BDNF **.00604**, GDNF **.00234**, NRG1 **.00263**, EGR2 **−.01658**, SOX10 **−.01498**, JUN **−.01105**, and the unmentioned EPHB2 **−.00109**. The stated range rounds correctly. “Lower model scores for simultaneous prompts” is warranted; “bolus co-delivery sacrifices bridging speed” is not.

### Gene and pathway ledger: Results, Table 2 and Figs. 3–5

In the following, `value/count` denotes mean decoder delta and number of draws listing a token in the stated direction, **not** number of independent samples confirming differential expression.

- **Arm 1:** *NTF3*: POSTN **.2215/6**, MMP2 **.1831/5**, MMP9 **.0718/3**, LOX **.2294/5**, AREG **.2606/4** match. LOX is not in Axis 2. *TGFB1*: FN1, VEGFA, PLAUR, LOX and WNT5A all appear in the up list. *CDH2*: FN1 **.1592/6**, ARPC3 **.1717/3**, MMP2 **.0903/3**, ACTB **.0798/1**, NTRK2 **.0771/1** match; the last two do not meet the stated reproducibility criterion. *VEGFA*: MMP2 **.1575/6**, ITGB1 **.1000/3**. *GDNF*: ADGRG1 **.0985/3**, S100B **.0715/1**, PLP1 **.0409/1**, SOX10 **.0161/2**, CCND1 **−.0923/2**. The values support the directions but not a reproducible compact-myelin program. *JUN*: ATF3 **.2792/5**, EGR2 **.1596/6**, JUN **.1492/7**. *NTF3+JUN*: JUN **.5413/8**, ATF3 **.3872/7**, EGR2 **.1642/6**. *NTF3+NRG1*: EGR2 **.0556/4** matches.
- **Arm 2:** PTK2 **−.4279/5**, STMN1 **−.5114/10**, MAP1B **−.3246/10**, CTNNAL1 **−.5741/7**, ITGA6 **−.0638/1**, ITGA5 **−.0284/2** under the PTK2 prompt. ITGAV prompt: SYNE2 **−.1759/6**, LMNA **−.1631/3**, TUBA1A **−.1499/2**, STMN1 **−.1160/5**. ITGB1 prompt: VCL **−.0627/4**, LAMB1 **−.0260/1**, PALLD **−.1147/2**. ITGA5 prompt: FN1 **.2539/5**, COL1A2 **.2760/5**. NTRK2 prompt: ITGA6 **−.1860/4**, PMP22 **−.1677/4**, TNC **−.1036/3**, PLAUR **−.0929/3**, SPP1 **−.0900/4**. EPHB2 prompt: QKI **−.7110/8**, SYNE2 **−.5303/10**, CDKN1A **.4178/9**. ERBB2 self **−.1983/4**. These account for the cited rounded values. PTK2 Mig1 **−.05670** is the most negative; NTRK2 Mig2/myelin **−.02287/−.01097** are the lowest means; EPHB2 Mig2/repair/myelin **−.01290/−.00916/−.00935** and ERBB2 ErbB **−.02478** match. They are not tests of receptor dependence.
- **Arm 3A:** IFN-γ phase 1 **.22959**, phase 2 **−.11180**; CXCL11 **1.8764**, GBP5 **1.6649**, IDO1 **1.6365**, CXCL9 **1.5647**, CXCL10 **1.2924**, all **10/10**; MS4A4A **−.7617/4**, NRP1 **−.6627/5**, MERTK **−.2246/3**. IL-4: phase 1 **.04621** (ratio **4.97**), ADD2 **.8806/8**, GATA3 **.7259/5**, CA2 **.6846/5**. IL1A **.29906**, IL1B **.28674**, TNF **.20328**, IL6 **.19109** match the phase-1 means. The omitted fact is that IL-4 phase 2 is **−.03522**, not positive.
- **Arm 3B:** TNF-prompt IL1B **.1523/1**: magnitude correct, **one draw**, not corroboration of an autocrine loop. IL6-prompt ERBB2 **−.1351/3**; triad ERBB3 **−.2353/3**. Assign the other coefficients separately: **IL6** gives VEGFA **.6425/6**, MMP9 **.5646/6**, PLP1 **−.5863/5**, S100B **−.3781/7**, SOX10 **−.2993/5**; **triad** gives EPHB2 **.4096/2**, VEGFA **.3237/3**, MMP9 **.3882/3**, MMP2 **.2016/1**, PLP1 **−.4502/4**, S100B **−.3466/5**, SOX10 **−.3180/4**. The manuscript's ranges are numerical matches, but its “6/10” does **not** apply at both ends. EPHB2 and MMP2 under triad fail the three-hit rule. Fig. 4d is consistent with IL1B-prompt ERBB2 about −.05 and displays NTF3 as 0.00 throughout; the exact −.049, all five exact ERBB3 values and five exact unrounded NTF3 values cannot be independently recovered from the selected gene records.
- **Arm 4:** fasudil VEGFA **.1440/8**, PXN **.1008/8**, PLEC **.1606/8**, MYH9 **.0264/4**; miconazole EPHB2 **.0393/3**, SOX10 **.0315/3**, VEGFA **.0245/3**, HSPG2 **.1156/5**; LM22B-10 VEGFA **.1245/6**, NGFR **.0555/5**, PXN **.0296/6**; clemastine NAB2 **.0218/5**, PSAP **.1855/7**, VEGFA **.1608/8**; tideglusib PLP1 **.0561/4**, LAMA1 **.0229/3**; forskolin SREBF1 **.0254/7**, NGFR **.0258/3**; lapatinib NGFR **.0463/5**, VIM **−.0809/4**, ITGAV **−.0244/2**, ITGB1 **−.0189/3**; cilengitide VIM **−.1156/9**, JUN **−.0499/2**; defactinib LAMB1 **−.0693/5**, CD44 **−.0384/4**, ITGB1 **−.0324/3**, TNC **−.0288/4**. The quoted numbers agree within display precision. These are candidate transcripts, not confirmed effectors.

**Enrichr checks:**

| Prompt and list | Supplied result | Verdict |
|---|---|---|
| NTF3 up, 137 genes | First two GO entries ECM organization OR **16.28**, collagen fibril organization OR **36.17** | Terms, ranks, list size and ORs match. Both adjusted values are stored as **0.0**. That does **not** verify \(q<10^{-10}\). Indeed, under the usual Enrichr combined-score formula, the collagen entry implies raw \(p\approx \exp(-784.3/36.17)\approx3.8\times10^{-10}\), already larger than the claimed adjusted bound. Retrieve original precision. |
| GDNF up, 54 | **Axon ensheathment in central nervous system**, GO:0032291; raw **.000149**, OR **153.39**, adjusted **.063457** | Not significant at .05; overlap **SOX10 and GPM6B**, not ADGRG1 and PLP1. The more pertinent Reactome Schwann-myelination term has \(q=.108954\). Explain why SOX10 is in the up-list despite only **two up hits** in the driver file if the rule was \(\ge3\). |
| JUN up; IFNG up | NGF-stimulated transcription OR **42.00**; interferon signaling OR **31.85** | ORs match; both adjusted values stored as **0.0**, so claimed numerical bounds need original responses. JUN immediate-early gene overlap does not demonstrate NGF receptor activation. |
| NTRK2 down, 103 | GO **regulation of cell migration** \(q=.000045,\ {\rm OR}=7.29\); GO ECM organization \(q=.000146,\ {\rm OR}=11.31\) | Match after rounding. Fig. 5d's ECM OR **19.8** is the **Reactome** result (19.82, adjusted stored as 0.0), not this GO term. |
| ERBB2 **down**, 200 | SREBP regulation of cholesterol biosynthesis \(p=.000018,\ q=.003490,\ {\rm OR}=12.47\) | Numbers match. The down list includes **FDPS, SQLE, FASN, DHCR7**. The proposed induction of lipid synthesis has the wrong direction. |
| IL4 up; triad down | GO **mitotic cell cycle phase transition** \(q=.005239\); GO nervous system development \(q=.000050\) | Rounded values match. Proliferation is not M2 polarization; the latter term is a **down-list** result. |
| Miconazole up, 177; tideglusib up, 200 | Positive chemotaxis \(q=.007332,\ {\rm OR}=35.23\); regulation of autophagy \(q=.001598,\ {\rm OR}=5.97\) | Match. Chemotaxis overlap is **PLXNB3, SCRIB, VEGFA, MEN1**; these are not four observations of chemotaxis. Autophagy enrichment does not measure flux or myelin. |
| Other Fig. 5d values | TGFB1 ECM OR **24.62** is Reactome (GO **19.57**); LM22B-10 glycolytic process OR **32.61**, \(q=.000020\) | Specify library, term ID and list direction on each row. The dominant LM22B-10 signal is metabolic, not a demonstrated Trk response. |

### Arm 4: Table 3 and Abstract

All numeric Table 3 rows are traceable. Entries below are source \(Z\)'s in order **intrinsic, collective, repair, myelin**; last column is the supplied adjusted **myelin** test vs the **pooled** comparator drugs.

| Compound | Four source \(Z\)'s | Joint bootstrap | Myelin \(q\) |
|---|---|---:|---:|
| Miconazole | .020, .546, −.162, .905 | .8776 | .00672 |
| LM22B-10 | .128, .190, .943, .623 | .8174 | .01600 |
| Y-27632 | .397, −.251, .317, .739 | .7574 | .00637 |
| CHIR-99021 | −.051, .465, −.091, .519 | .6914 | .06212 |
| Forskolin | −.048, .207, .645, .923 | .6192 | .00637 |
| Fasudil | .956, −1.308, .688, .885 | .4946 | .00637 |
| Clemastine | −.436, .341, .807, 1.038 | .3036 | .00421 |
| Lapatinib | −.259, −.308, .777, .913 | .1330 | .00637 |
| Tideglusib | −.380, −.240, −.239, 1.176 | .0938 | .00637 |
| Acetaminophen | .225, .094, −.168, .177 | .4880 | .45627 |
| Amoxicillin | −.225, −.094, .168, −.177 | .0830 | .57883 |

The printed values are compatible with rounding. Additional text checks: LM22A-4 myelin **.991**, repair **1.327**; LM22B-10 reverse-oriented ErbB \(Z=.376\) but **absolute ErbB delta is exactly zero**. Its intrinsic, collective and myelin absolute means are **−.00045, −.00072, −.00082**. “Positive across all axes” means favorable *relative to these controls*, not activation of all programs.

Fasudil and Y-27632 are first and second for intrinsic migration; tideglusib is first for myelin; miconazole is first for joint bootstrap. But **cilengitide is second on joint (.8676), ahead of LM22B-10**, and valproic acid (.7748) exceeds Y-27632. Defactinib (myelin \(Z=1.071\)) exceeds clemastine. Fasudil intrinsic \(p=.00907,\ q=.23572\); miconazole collective \(p=.03863,\ q=.86942\); miconazole combined \(q=.87611\). **No drug clears .05 on any of the three migration tests after the supplied axis-wise corrections.** Some myelin contrasts do survive, including the five highlighted myelin agents, but the tests do not establish superiority to **each** comparator. CHIR-99021 is one counterexample to a blanket GSK3-class significance claim. Cilengitide is a particularly informative positive “myelin” result: **mean 0, SD 0, \(q=.00637\)** against drugs with negative means. This is evidence about the comparator, not remyelination.

### Cost and throughput audit

- **654.3 s = 10.905 min.** The audit reports 10 L40S devices; the code sets an upper bound of 10 containers. Arm seconds **2,125.5 + 1,082.4 + 610.2 + 327.0 + 1,703.0 = 5,848.1**, or **1.6245 GPU-h**. Billed **6,504.8 s = 1.8069 GPU-h**. At \$1.99/h, the two costs are **\$3.2327** and **\$3.5957**, respectively. Adding **\$0.1015** gives **\$3.6972**, or **\$0.04108/condition**, **\$0.004108/draw**. These match.
- Arm allocations **\$1.3438, .6843, .3858, .2067, 1.0766** sum to **\$3.6972**; the listed per-arm unit costs agree after rounding. **89.9%** is inference time/billed time, not measured GPU compute occupancy. **9.94** is billed device-seconds/wall-seconds; inference-seconds/wall-seconds is **8.94**. Neither is a measured speedup over a serial run. The runner's condition timer also includes decoding and summary processing; document the source of *pure inference* seconds.
- **\(19,881\times900=17,892,900\)** is correct multiplication, not a verified count of individually predicted gene values. Each decoder uses its own key list; non-emitted genes are assigned zero. Give actual mapped widths and numbers of decoded values. “Zero errors” requires logs and a defined error criterion; successful completion does not detect invalid predictions.
- Phase charges sum to **\$4.3542**. Resource line items sum to **\$4.3541**, a **\$0.0001** rounding discrepancy. With \$0.09 volumes, attributable Modal cost is **\$4.4442**, not the **\$4.74** monthly meter total; **\$0.2958** is unreconciled at the supplied precision. Credits offset \$4.74; **Modal out-of-pocket \$0**, not zero resource cost.
- Three graphics generations × \$0.23 = **\$0.69**; three edits × \$0.18 = **\$0.54**; total **\$1.23**. Thus **\$5.6742 → \$5.67** attributable metered project plus graphics, **\$4.9272 → \$4.93** production run plus graphics. Using the entire monthly meter would instead give **\$5.97**. The graphics cost is a rate-times-calls estimate