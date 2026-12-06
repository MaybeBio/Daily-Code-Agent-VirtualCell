# Cover Letter: *Nature Biotechnology*

**Date:** December 5, 2026

**To:** The Editors, *Nature Biotechnology*

**From:** Shams Ur Rehman, MBBS, Consultant Nephrologist, Southend University Hospital, Mid and South Essex NHS Trust, UK

**Re:** Analysis Submission: *"Failure modes of virtual cell models in human organ toxicity prediction"*

Dear Editors,

I submit this Analysis manuscript for consideration in *Nature Biotechnology*. Following the April 2025 US FDA Roadmap to Reducing Animal Testing in Preclinical Safety Studies and the December 1, 2026 open-weights release of Google DeepMind's CellGemma (`google/cellgemma-e4b`), virtual cell foundation models are widely discussed as candidate New Approach Methodologies (NAMs) for preclinical human drug safety. Yet no systematic study has evaluated whether cancer-trained generative virtual cells generalize across adult primary human organs and novel clinical chemistries, or characterized their failure modes relative to classical chemistry QSAR and human germline genetics.

In this study, I executed 2,178 deterministic exact `bfloat16` inferences on CellGemma across 19 primary adult human cell lineages (six organs from CZ CELLxGENE Census and KPMP) and 891 FDA-regulated organic small molecules harmonized across DILIrank 2.0, DICTrank, ChEMBL v34, and OpenFDA under five-fold Bemis-Murcko chemical scaffold cross-validation. The analysis identifies four mechanistic failure modes that directly inform both virtual cell engineering and regulatory qualification:

1. **Paradoxical silent collapse (`LOLO-CV AUROC 0.949`):** Vascular, mesenchymal, and snRNA-seq lineages collapse in up to 100% of runs (60.0% across vascular/mesenchymal lineages), and higher top-1,000 overlap with Tahoe-100M nuclear/mesenchymal transcripts paradoxically predicts greater collapse (`r = +0.71`, `P = 7.5 x 10^-4`), inverting naive training-similarity safety filters. Pilot 12-probe collapse rates prospectively predicted 1,830-drug collapse (`r = +0.95`, `P = 0.014`).
2. **A 0.20 AUROC reality gap and risk of naive multi-modal fusion:** CellGemma extracts genuine scaffold-generalizable signal for structural heart damage (`AUROC 0.612`; unseen non-Tahoe `0.606`), but trails 1,718-feature chemistry QSAR across every organ (`0.532` vs. `0.733`; all paired DeLong `P <= 0.0017`). Naive tri-modal fusion with chemistry and Open Targets germline genetics adds no significant gain and degrades bone marrow (`P = 0.044`) and brain (`P = 7.0 x 10^-5`) safety screening.
3. **Cancer-line dedifferentiation drift and absent tissue specificity:** Even fluent 128-gene outputs (such as cortical neurons at 0.0% collapse and AUROC 0.489) systematically suppress adult organ identity genes while elevating proliferating cancer-line transcripts regardless of drug safety, erasing matched-organ specificity across the 5x5 cross-organ matrix (`0.532` vs. `0.531`; `P = 0.89`).
4. **LLM lexical shortcutting on unseen drugs (`P = 4.3 x 10^-6`):** A paired 120-drug blinding ablation (`Compound_XXXX`, identical SMILES) shows that CellGemma reliably encodes chemical structure for seen Tahoe-100M compounds (`cosine = 0.728`), yet destabilizes markedly on unseen FDA molecules when English names are masked (`cosine = 0.536`), establishing drug-name blinding as an essential standard for retrospective virtual cell toxicology benchmarks.

The manuscript strictly adheres to *Nature Biotechnology* Analysis guidelines (71-character title, 146-word unreferenced unstructured abstract, main text under 3,000 words, Methods placed after Discussion, 5 display items, Source Data for Figs. 1-4, Reporting Summary notes, and Supplementary Tables 1-6). This work is original, is not under consideration elsewhere, received no external funding, and carries no competing interests.

Sincerely,

Shams Ur Rehman, MBBS
Consultant Nephrologist
Southend University Hospital, Mid and South Essex NHS Trust, UK
