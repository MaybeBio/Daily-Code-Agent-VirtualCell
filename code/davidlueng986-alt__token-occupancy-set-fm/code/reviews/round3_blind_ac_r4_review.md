# Round 3 Independent Zero-Context Blind ICML 2027 Area Chair Review & Post-Rebuttal Confirmation

- **Reviewer:** Independent Blind ICML Senior Area Chair (R4; zero prior context; audited full manuscript, all rendered PDF pages 1–13, all 5 figures, `src/token_occupancy/`, `tests/test_token_occupancy.py`, `experiments/verify_paper_numbers.py`, and all raw `results/*.json`).
- **Double-Blind Anonymity:** PASS
- **8-Page ICML Main-Body Limit:** PASS (pp. 1–8 strict main body, p. 9 References, pp. 10–13 Appendices A–D)

## Score Progression
| Stage | Soundness | Presentation | Contribution | Overall | Confidence | Recommendation |
| :--- | :---: | :---: | :---: | :---: | :---: | :--- |
| **Initial v2.0.0 Pre-Rebuttal Audit** | 3 / 4 | 3 / 4 | 3 / 4 | **7 / 10** | 5 / 5 | Accept |
| **Post-Rebuttal Final Camera-Ready Audit** | **4 / 4** | **4 / 4** | **3 / 4** | **8 / 10** | **5 / 5** | **Strong Accept** |

## Post-Rebuttal Verification Summary

1. **Exact Code-vs-Paper Alignment — VERIFIED FIXED:**
   - `zero_prior_ratio` aligned verbatim to $\sigma_{\text{ref}} = 0.15\,\operatorname{std}(c)$ ($\kappa\sigma_{\text{ref}} = 0.0525\,\operatorname{std}(c)$) across Section 3.2, Appendix C, and `src/token_occupancy/film_readout.py:84`; `scale_head` documented transparently.
   - Eq. (7) includes stabilizer $b_s = \max(b_v, 0) + 10^{-6}$, fits cleanly inside column 1 on p. 4, and matches the empirical bound $\min_v(b_v + \hat{\Delta}_{\text{res},v}) \ge -1.01\times 10^{-6}$ across all 169 LOAO conditions.
   - `extract_unsigned_occupancy(constrained_vocab=True)` ($\mathcal{V}\cup\{\text{EOS}\}$ softmax + separator stop indexing) and `extract_importance_sampled_survival_occupancy` (exact Proposition 2 $H \sim q, B \ge 1$) implemented in `src/token_occupancy/occupancy.py` and verified by **7/7 passing unit tests** in `tests/test_token_occupancy.py` (including full-tree analytical unbiasedness verification of Proposition 2 at $\gamma=1.0$).

2. **Statistical Uniformity, Table Harmonization & Scientific Honesty — VERIFIED FIXED:**
   - Table 3 harmonized: exact $N=169$-weighted 3-seed-mean $\Delta P_\Delta$ displayed alongside explicitly labeled `ens3` two-sided Wilcoxon tests (with final $10^{-4}$ `Train-Mean Res.` rounding fixed to `+.0105`).
   - Section 4.3(3) honestly discloses that under $\Delta_{\text{prior}} \equiv 0$, `No-FiLM` outperforms `FiLM` on HepG2 (`0.3501 vs 0.2914`) and Jurkat (`0.3380 vs 0.3178`), attributing this to 2-domain conditioning overfitting when prior features vanish.
   - Two-sided Wilcoxon tests standardized across Abstract, Sections 4.2–4.5, Tables 2–4, and Figure 3(a) (`p = 3.91e-3` vs $M=4$), with Table 1 / Table 5 explicitly labeled pre-specified one-sided + BH-FDR.
   - Table 2 `Speedup` normalized consistently per block (`1.0×` = $M=4$ in block 1; `1.0×` = $M=1$ in blocks 2–3).
   - Caveats explicitly documented for $B=4$ Doob rollouts at $T=0.7$ (minor Residual-DEG dip `0.7375 -> 0.7368`), HepG2 `Tent-Norm-6` non-significant `+0.0054` (`p=0.846`), and EUR-LEX-50 `Surv` vs `Raw` non-significance (`p >= 0.11`).
   - Automated JSON-to-LaTeX numeric audit (`experiments/verify_paper_numbers.py`): **286/286 PASSED**.

3. **Strict 8-Page Main Body & Visual Polish — VERIFIED FIXED:**
   - Clean 8-page main body, complete references with full volumes/pages on p. 9, Appendices A–D on pp. 10–13, zero figure/text overlaps, and strictly matched HepG2 $N=15$ panel in Figure 3(b).

## Final Area Chair Verdict
> **8 / 10 (Strong Accept), Confidence 5 / 5** — *"All technical, statistical, code-fidelity, and presentation objections have been thoroughly resolved, bringing Soundness (4/4) and Presentation (4/4) to top-tier ICML quality while maintaining exemplary scientific candor."*
