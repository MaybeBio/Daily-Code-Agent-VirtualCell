# Blind ICML Reviewer — Round 1 Evaluation

- **Soundness:** 2 / 4
- **Presentation:** 2 / 4
- **Contribution:** 3 / 4
- **Overall Rating:** 4 / 10 (Weak Reject)
- **Confidence:** 5 / 5

## Key Issues Raised (Prioritized)
1. **[Must-Fix — Theory]**
   - **Proposition 1 (Rao-Blackwell):** Dropping the cross-term $2\sum_{t<j}\gamma^{t+j}\operatorname{Cov}(p_j, D_t)$ is mathematically invalid under without-replacement decoding (explicit counterexample: $V=2, p_0(a)=0.5, \gamma=1 \Rightarrow \operatorname{Var}(\hat{I}_2)=0 < 0.25 = \operatorname{Var}(\hat{O}_2)$). Must derive the exact Doob-compensator variance identity and prove strict reduction specifically in the small-$p_t$ tail regime ($p_t = O(1/V), m \ll V$).
   - **Proposition 3 (Survival Weighting):** Proof A.4 equates $\Pr(A_t \mid h_t)$ with $S_t$; must prove properly via exact importance sampling under the non-EOS conditional proposal $q_{\text{non-EOS}}$, and clearly distinguish from greedy single-path inference.
   - **Theorem 1:** State $w_{u\to v}$ and upstream dominance assumptions explicitly; fix Part (2) bound (strict dominance forces AUROC $= 0$ on $\mathcal{V}_{\text{down}}$ vs. background); prove Part (3) cleanly for post-unmasking tail items so without-replacement post-emission suppression cannot invert top-$m$ ordering.
   - **Naming:** Rename `ScaleNorm` accurately (Prior-Scale Amplitude Normalization, NOT James-Stein shrinkage).
2. **[Must-Fix — Experimental Integrity]**
   - Eliminate post-hoc `Raw` vs. `+SN` switching in Table 3; print ALL 4 variants (`No-FiLM Raw/+SN`, `FiLM Raw/+SN`) on all 3 cell lines, commit to one fixed zero-shot protocol (`+SN`), and revise the 3/3 oracle claim honestly (including $r^2@20$ and $r^2@100$ where Oracles win).
   - Clarify transductive cohort PMI vs. strictly non-transductive (`pmi_center=False`) LOAO; add `Step-1 (m=1)` vs. `m=32` Module 2 ablation; run paired Wilcoxon on FiLM vs. No-FiLM across $N=169$ conditions and explicitly acknowledge the $N_{\text{train\_domains}}=2$ limitation for FiLM.
3. **[Must-Fix — Head-to-Head & Tier 5 Transparency]**
   - Document exact subset selection for HepG2 ($N=10$) and Jurkat ($N=5$), disclose $M{=}1$ vs. $M{=}10\text{--}16$ accuracy caveat, report exact EUR-LEX $N=15$, discuss GoEmotions AUROC trade-off and EUR-LEX $m=8$ drop honestly, and explicitly highlight the single-token vocabulary limitation exposed by C2S-Scale ($G=561$).
4. **[High Priority — Consistency & Definitions]**
   - Print all 18 rows in Table 1; add the 4th dataset to Appendix Table 6 ($N=179$) and clarify `fp16` vs `fp32` blocks; reconcile Table 4 & Fig 4(b) (`p >= 0.078`, `Attn-6`, positive Norman point estimates); include HepG2 in Fig 2(c); reconcile raw vs. PMI `AUC_res` across Tables 1–3; add full metric/architecture/prompt definitions in Appendix.
5. **[Presentation]**
   - Fix LaTeX float overflow past Conclusion into References (use `\FloatBarrier`), fix Algorithm 1 lines 9–12 KV rollback bug, fix p. 5 margin overflow, render proper math in Fig 1, fix Fig 2(a) legend overlap and Fig 4(a) dashed-line color wording.
