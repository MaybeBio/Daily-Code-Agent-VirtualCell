# Cover letter — Genome Biology

**To:** The Editors, *Genome Biology*

**Re:** Research manuscript — "Evaluating single-cell foundation models across five mammalian species: the verdict depends on how cell identity is defined"

Dear Editors,

We submit the enclosed manuscript for consideration as a Research article in *Genome Biology*.

**What the paper shows.** Single-cell foundation models are now promoted as universal feature extractors, including for species absent from their pretraining data. The evaluations that support this practice differ in three choices that are almost never varied together: which baseline is used, which labels grades the models, and whether an unfitted random projection is reported as a floor. We evaluated 17 public datasets from five species (327,018 cells; pig, cattle, chicken, human, mouse) in one pipeline, with four models spanning two architectures and three orders of magnitude of parameter count, and we varied all three choices.

The result is a quantitative statement about the evaluation rather than about the models. Graded against clusters derived from the PCA baseline — the field convention — the baseline wins in all 17 datasets, by 0.116 of accuracy on average. Graded against curated cell-type annotations, with whole donors held out, the difference is +0.005 (95% CI −0.009 to +0.019): the deficit disappears. On the same five datasets, label provenance alone moves the verdict by 0.094 of accuracy — more than any difference between models, and more than three orders of magnitude in parameter count. A vocabulary-ablation experiment locates the mechanism: accuracy is flat while the model can see most of the genes that carry variance, and collapses once retention falls below 10–25%, at which point the embedding performs below a random projection.

**Why *Genome Biology*.** The journal has published the benchmarks that shaped how this field evaluates itself, and its readership is the group that will decide whether cross-species reuse of these models is defensible. Our contribution is methodological and cross-species at once: the datasets span three livestock species and both model-training species, the code is one pipeline, and the recommendations are concrete — both label sets, a floor at matched width, expression-weighted vocabulary coverage, donor-held-out folds, and the dataset as the unit of analysis. We believe this fits the journal's long-standing interest in rigorous evaluation of genome-scale methods.

**What we are not claiming.** We do not argue that foundation models are useless, and we do not argue that curated annotations are ground truth. Under curated labels the embedding matches a 2,000-gene PCA in four of five tissues and exceeds it clearly in one, with better-separated manifolds in three. Our claim is narrower: a benchmark that reports only one label set cannot distinguish model quality from protocol, and the field currently reports one.

**Availability.** All datasets are public (GSE326370, GSE345730, GSE334069; Tabula Sapiens and Tabula Muris Senis via CELLxGENE). Analysis code, the patches needed to run UCE on the released weights, per-cell predictions underlying every accuracy and bootstrap interval, and scripts that regenerate every figure and table are archived on Zenodo (doi:10.5281/zenodo.25164703; concept doi:10.5281/zenodo.25164649) and on GitHub (github.com/Bolinliu56/scfm-bench). No new data were generated.

**Authorship and ethics.** All authors have read and approved the manuscript. There are no competing interests. The work was supported by the University-Level Scientific Research Program of Nanyang Normal University (No. 2027QN051). All data are public and de-identified; no ethical approval was required.

We would be glad to suggest reviewers with expertise in single-cell benchmarking and in livestock genomics if that would help.

Yours sincerely,

**Bolin Liu** (corresponding author)
College of Water Resources and Modern Agriculture, Nanyang Normal University
1638 Wolong Road, Nanyang, Henan 473061, China
2021086000049@nynu.edu.cn · ORCID 0009-0007-6616-6491
on behalf of all authors
