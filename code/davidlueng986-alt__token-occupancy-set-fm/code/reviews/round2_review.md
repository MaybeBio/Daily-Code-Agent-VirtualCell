# Blind ICML Reviewer — Round 2 Evaluation

- **Soundness:** 2 / 4 (improved exact Prop 1 & Prop 3 proofs; caught residual bugs in Thm 1(3) & Tier 1B Appendix C spec)
- **Presentation:** 2 / 4 (caught Eq. (3) & Eq. (5) horizontal overflow on p. 3, p. 5 hbox collision, Fig 1 `\sum_t` overlap, literal backticks on p. 4, and float queue length)
- **Contribution:** 3 / 4
- **Overall Rating:** 5 / 10 (Borderline Reject — improved +1 full point from Round 1's 4/10)
- **Confidence:** 5 / 5

## Final Surgical Fixes Applied After Round 2 (Pre-Release Polish)
All remaining mathematical, numerical, and layout issues caught in Round 2 were fixed directly in the final release:
1. **Theorem 1(3):** Corrected support to $V - r$ unemitted items for $\tilde{O}_{r:m}$ (and $V$ for $O_m$), and replaced the false $\lambda r \to \infty$ condition with the exact necessary/sufficient utility-gap margin $e^{u(v)-u(w)} - 1 > (\sum_{t<r} \gamma^t/Z_t)/(\sum_{t\ge r} \gamma^t/Z_t)$.
2. **Proposition 1 Proof A.2:** Replaced handwaved renormalization with the exact 1-line conditional expectation bound $|\operatorname{Cov}(D_t, p_j)| \le \frac{c}{V}\mathbb{E}[p_t(1-p_t)]$, proving $\operatorname{Var}(\hat{O}_m) < \operatorname{Var}(\hat{I}_m)$ unconditionally whenever $2c(m-1) < V$ and $\gamma \le 1$.
3. **Proposition 3 Proof A.4:** Added explicit $p_{\text{stop}}(h_j) < 1$ assumption and fixed off-by-one $\tau_{\text{stop}} \ge t$ notation.
4. **Tier 1A/1B Appendix C Alignment:** Documented the exact `tier1_synthetic_theory.py` parameters ($V{=}20{,}000, K_{\text{true}}{=}500, r{=}10, q{=}490$, progressive reveal $(0.15 + 0.85(n_{\text{drivers}}/10)^{1.5}) u(v)$) matching Figure 2(b) (`Oracle = 0.922`, `Step-1 = 0.602`) identically.
5. **All Numerical & Protocol Reconciliations:**
   - Added fixed `LOAO FiLM +SN` row to HepG2 in Table 2 (matching Jurkat's fixed `+SN` protocol).
   - Aligned Table 3's 3-seed weighted $N{=}169$ means (`0.5759 vs. 0.5739` $P_\Delta$, `0.1884 vs. 0.1834` $\text{PR}_{\text{res}}$) explicitly with the single-seed ($s{=}42$) paired Wilcoxon test.
   - Fixed percentage denominator in Sec. 4.3 item 2 (`-28.9% to -38.0%`, equivalently `+41% to +61%` forward gain).
   - Cited exact `50.9%` wrong-sign rate on `norman/one_gene_seen` ($N{=}5$ matched official) in Sec. 4.2.
   - Reported the exact full 4-dataset $\varepsilon$-shrinkage range (`+2.0% to +32.0%`) in Sec. 4.6.
   - Explicitly defined `prior_mode="cell"` benchmark prior $\Delta_{\text{prior}}$ and clarified "zero target-assay readout training labels" (vs. benchmark-provided baseline prior) in Sec. 3.2 & Appendix C.
   - Explicitly explained Table 4's high baseline `Source:` LM loss (`20.8–23.8` nats > $\ln 256\text{K} \approx 12.5$) as a consequence of prompt-token loss masking during `CellGemma` instruction tuning.
6. **All Typesetting & Visual Fixes:** Wrapped Eqs. (3) and (5) cleanly inside single-column width (zero overflow/clipping), fixed p. 5 hbox collision, fixed literal backticks on p. 4, fixed Fig. 1 `\sum_t` line spacing, moved Fig. 2(b) legend off the blue curve, reconciled Fig. 2(c) caption with `fp32` online vs `fp16` archive, and eliminated the empty Appendix B heading / 2-line orphan last page.
