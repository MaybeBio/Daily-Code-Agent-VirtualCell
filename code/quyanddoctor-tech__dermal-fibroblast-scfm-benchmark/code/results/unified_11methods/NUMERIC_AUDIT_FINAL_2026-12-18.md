# NUMERIC AUDIT — final unified 11-method manuscript (2026-12-18)

Main: manuscript/overleaf_final/manuscript.tex
Supplement: manuscript/supplementary/supplementary.tex
Compiled: main 8 pages; supplement 10 pages (Tectonic).

Checks: 36; passed: 36; failed: 0

## Mechanical checks

| Check | Result | Detail |
|---|---|---|
| main PDF is 8 pages | PASS | 8 |
| main has no unresolved refs | PASS |  |
| main TeX log has no undefined references | PASS |  |
| 11 rows in Table 1 CSV and 11 in Table 2 CSV | PASS |  |
| Table I values all match CSV at 4 decimals | PASS | [] |
| Table II values all match CSV at 4 decimals | PASS | [] |
| main text contains no legacy frozen-model point estimates | PASS |  |
| main text has no original-nine patch wording | PASS |  |
| Abstract conclusion uses full-cohort scope and five/four wording | PASS |  |
| Section 5 conclusion uses full-cohort scope | PASS |  |
| Discussion states TF-Sapiens trained on ~57 million human cells and family up to 112 million | PASS |  |
| 3.1 uses signed pooled differences | PASS |  |
| 3.2 has new frozen times (1,770 s and 866 s) | PASS |  |
| 3.6 cites Table S5 and 3.7 cites S4 only | PASS |  |
| main captions describe 11-method figures and 9 cell-OOF panel C | PASS |  |
| Fig 4 caption has both paired +0.0237 and pooled +0.0241 | PASS |  |
| main caption says TF-Sapiens/UCE no recorded VRAM | PASS |  |
| supplement PDF has 10 pages | PASS | 10 |
| supplement has TABLE S4 | PASS |  |
| supplement has TABLE S4 (CONTINUED) | PASS |  |
| supplement has TABLE S5 | PASS |  |
| supplement no old 13-of-18 narrative | PASS |  |
| supplement has 13-of-16 donor-test narrative | PASS |  |
| supplement S2 has unified value 6.16e-05 | PASS |  |
| supplement S2 has unified value 1.54e-05 | PASS |  |
| supplement S2 has unified value 1.81e-02 | PASS |  |
| supplement S2 no longer calls its delta Median | PASS |  |
| S5 has 80 data rows (5 models x 16 settings) | PASS | 80 |
| S1 has all 11 unified main-cohort BA values | PASS |  |
| S4 has all four pooled F1 values from summary CSV | PASS |  |
| main figure matches new source: fig1_main.pdf | PASS |  |
| main figure matches new source: fig3_external.pdf | PASS |  |
| main figure matches new source: fig4_three_regime_crossover.pdf | PASS |  |
| supp fig matches new source | PASS |  |
| Fig4 figure text has +0.0237 and no +0.0241 | PASS |  |
| Fig4 figure text uses Geneformer V2 not hyphen | PASS |  |

## Primary numbers (from unified CSV; 4 decimals)

### GSE163973 (8 subtypes, 6 donors)

| Method | OOF F1 | BA | donor F1 mean ± SD | ΔF1 vs PCA | 6-donor wins | Holm p |
|---|---:|---:|---:|---:|---:|---:|
| HVG2000 + MLP (256) | 0.7556 | 0.7542 | 0.7343 ± 0.0478 | +0.0100 | 2/6 | 0.875 |
| scVI + LR | 0.7493 | 0.7953 | 0.7324 ± 0.0573 | +0.0037 | 3/6 | 0.875 |
| PCA50 + LR | 0.7456 | 0.7904 | 0.7352 ± 0.0598 | +0.0000 | 0/6 | ref |
| Geneformer V2 (top-layer FT) | 0.7454 | 0.7644 | 0.7215 ± 0.0609 | -0.0002 | 2/6 | 0.6562 |
| TranscriptFormer-Sapiens (frozen) | 0.7276 | 0.7375 | 0.7101 ± 0.0419 | -0.0180 | 2/6 | 0.625 |
| Geneformer V2-104M (frozen) | 0.7231 | 0.7432 | 0.7000 ± 0.0436 | -0.0225 | 1/6 | 0.3125 |
| CellTypist | 0.7216 | 0.7268 | 0.7026 ± 0.0466 | -0.0240 | 0/6 | 0.3125 |
| scGPT whole (top-layer FT) | 0.7066 | 0.7398 | 0.6868 ± 0.0495 | -0.0390 | 0/6 | 0.3125 |
| scGPT whole-human (frozen) | 0.6401 | 0.6707 | 0.6108 ± 0.0478 | -0.1055 | 0/6 | 0.3125 |
| UCE 33L (frozen) | 0.6362 | 0.6694 | 0.6172 ± 0.0487 | -0.1094 | 0/6 | 0.3125 |
| scGPT continual-pt (frozen) | 0.5924 | 0.6271 | 0.5596 ± 0.0330 | -0.1532 | 0/6 | 0.3125 |

### GSE195452 (10 subtypes, 141 donors)

| Method | OOF F1 | BA | fold F1 mean ± SD | ΔF1 vs PCA | F1/BA wins out of 5 | Holm p |
|---|---:|---:|---:|---:|---:|---:|
| Geneformer V2 (top-layer FT, 90% donors) | 0.7747 | 0.7865 | 0.7728 ± 0.0171 | +0.0205 | 5/0 | 6.16e-05 |
| scGPT whole-human (top-layer FT, 90% donors) | 0.7614 | 0.8045 | 0.7598 ± 0.0085 | +0.0072 | 5/1 | 1.81e-02 |
| PCA50 + LR | 0.7542 | 0.8145 | 0.7526 ± 0.0093 | +0.0000 | 0/0 | ref |
| HVG2000 + MLP (256) | 0.7519 | 0.7409 | 0.7504 ± 0.0095 | -0.0023 | 1/0 | 1.81e-02 |
| TranscriptFormer-Sapiens (frozen) | 0.7455 | 0.7671 | 0.7439 ± 0.0105 | -0.0087 | 0/0 | ref |
| scVI + LR | 0.7430 | 0.8066 | 0.7417 ± 0.0106 | -0.0112 | 0/0 | 1.17e-02 |
| Geneformer V2-104M (frozen) | 0.7177 | 0.7533 | 0.7156 ± 0.0145 | -0.0365 | 0/0 | 3.90e-11 |
| CellTypist | 0.7022 | 0.7059 | 0.7007 ± 0.0114 | -0.0520 | 0/0 | 5.12e-20 |
| scGPT whole-human (frozen) | 0.6581 | 0.7160 | 0.6569 ± 0.0071 | -0.0961 | 0/0 | 6.67e-23 |
| scGPT continual-pt (frozen) | 0.6489 | 0.7059 | 0.6467 ± 0.0117 | -0.1053 | 0/0 | 1.61e-23 |
| UCE 33L (frozen) | 0.6276 | 0.6730 | 0.6264 ± 0.0111 | -0.1266 | 0/0 | ref |

## Notes
- Supplement Table S2 was rebuilt from the unified table2 CSV, because the prior old 18-test S2 used different Holm families. The final supplement has 16 donor-level tests (8 models x 2 endpoints), 13 significant after Holm.
- S4 continuation is numbered S4 (continued); S5 is the complete 80-setting grid.
- Main Fig.1 and Fig.2 now come from the new 11-method sources; Fig.3 is the regenerated three-regime figure with +0.0237.
- Old Supplementary Methods value 0.7250 remains only as a explicitly qualified local-vs-unified sensitivity reference; main text and tables contain none of the legacy frozen point estimates.
- Local compile uses Tectonic 0.17.0 (fallback fonts); re-confirm page count with Overleaf pdfLaTeX.
