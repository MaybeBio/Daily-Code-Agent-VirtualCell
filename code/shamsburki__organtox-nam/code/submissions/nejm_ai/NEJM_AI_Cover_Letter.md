# Cover Letter: *NEJM AI*

**Date:** December 5, 2026

**To:** The Editors, *NEJM AI*

**From:** Shams Ur Rehman, MBBS, Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust

**Re:** Original Article Submission: *"Evaluation of a Virtual Cell Foundation Model for Human Organ Toxicity Prediction"*

Dear Editors,

I submit this Original Article for consideration in *NEJM AI*. Following the April 2025 U.S. Food and Drug Administration (FDA) roadmap to replace animal toxicology with human-relevant New Approach Methodologies (NAMs), language-model virtual cells such as Google DeepMind's CellGemma (`google/cellgemma-e4b`, released December 1, 2026) have attracted widespread interest as preclinical drug safety screens. Whether cancer-trained virtual cells generalize to differentiated adult human organs and novel FDA-regulated small molecules has not been tested systematically.

Using 2,178 deterministic `bfloat16` inferences on public single-cell and FDA regulatory data, this study audits CellGemma across 19 adult human cell lineages (six organs) and five clinical organ toxicity cohorts (891 unique organic small molecules from FDA DILIrank 2.0, DICTrank, ChEMBL, and OpenFDA) benchmarked against 1,718-feature multi-fingerprint chemistry QSAR ensembles and Open Targets human germline genetics under strict Bemis-Murcko chemical scaffold splits.

Four findings bear directly on clinical and regulatory AI deployment. First, vascular, mesenchymal, and single-nucleus lineages suffer frequent silent generation collapse (60.0% in vascular/mesenchymal runs), which is paradoxically predicted before inference by higher overlap with Tahoe-100M nuclear/mesenchymal transcripts (leave-one-lineage-out AUROC 0.949; P = 7.5 x 10^-4), inverting naive similarity-based safety gates. Pilot collapse rates prospectively predicted scale-up collapse across 1,830 FDA drugs (r = +0.95; P = 0.014). Second, although CellGemma detects structural heart damage above chance (AUROC 0.612; unseen drugs 0.606), five-organ macro-average AUROC is 0.532 versus 0.733 for chemistry QSAR (all paired DeLong P <= 0.0017), and naive tri-modal fusion degrades bone marrow (P = 0.044) and brain (P = 7.0 x 10^-5) screening. Third, even fluent outputs exhibit cancer-line dedifferentiation drift that erases cross-organ tissue specificity (matched vs. mismatched AUROC 0.532 vs. 0.531; P = 0.89). Fourth, a paired 120-drug blinding ablation (`Compound_XXXX`, identical SMILES) shows that masking English drug names selectively disrupts predictions for unseen FDA molecules (cosine 0.536 vs. 0.728 for seen Tahoe drugs; P = 4.3 x 10^-6), demonstrating why name blinding must be standard in virtual-cell safety benchmarks.

This manuscript is original, is not under consideration elsewhere, and complies with *NEJM AI* Original Article formatting limits (249-word structured abstract, main text under 2,700 words, 5 display items, and 16 references). I received no external funding and declare no competing interests. All data, prompt manifests, exact `bfloat16` outputs, and analysis scripts are fully public and reproducible.

Sincerely,

Shams Ur Rehman, MBBS
Consultant Nephrologist
Southend University Hospital, Mid and South Essex NHS Trust
