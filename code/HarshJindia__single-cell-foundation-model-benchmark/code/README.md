# Single cell foundation model benchmark

![CI](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/actions/workflows/ci.yml/badge.svg)

I wanted to see how pretrained single cell models compare with PCA and scVI for cell type annotation. I used a public healthy human lung atlas with the same 62,160 cells and three donor splits for all five methods, tested across eight configurations.

## Project overview

- [Scientific report](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/reports/foundation_model_report.pdf)
- [Benchmark figures](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/reports/benchmark_figures.pdf)
- [Fold-level results](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/reports/fold_metrics.csv)
- [Reproduction guide](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/docs/reproduce.md)

### Dataset

The [Krasnow Lab Human Lung Cell Atlas, 10X](https://cellxgene.cziscience.com/collections/5d445965-6f1a-4b68-ba3a-b8f765155d3a) contains 65,662 cells, 24,769 genes and three donors. The benchmark retained 62,160 cells representing 28 author-annotated cell types shared across donors (at least 20 cells per donor per type).

In each fold, two donors train the classifier and the third donor is used for testing. PCA and scVI both use 2,000 genes selected from the training donors and a 50 dimensional representation. Hosted scGPT, fine-tuned Geneformer and UCE embeddings from CELLxGENE Census release `2023-12-15` were matched uniquely across the 24,760 shared genes and donor identifiers. All 62,160 cells had finite embeddings for all three methods.

## Results

Unweighted mean over the three held-out donors.

| Model | Dimensions | Accuracy | Balanced accuracy | Macro F1 | Weighted F1 |
| --- | ---: | ---: | ---: | ---: | ---: |
| scGPT | 50 | **88.68%** | **86.25%** | **83.36%** | **88.71%** |
| PCA | 50 | 88.24% | 86.18% | 82.99% | 88.30% |
| UCE | 1,280 | 88.18% | 84.14% | 82.71% | 88.01% |
| scGPT | 512 | 88.16% | 84.80% | 82.88% | 88.02% |
| Geneformer | 512 | 87.01% | 84.93% | 82.55% | 87.01% |
| scVI | 50 | 86.86% | 84.97% | 81.62% | 86.87% |
| UCE | 50 | 86.49% | 85.77% | 82.47% | 87.04% |
| Geneformer | 50 | 84.83% | 84.50% | 80.45% | 85.09% |

scGPT at 50 dimensions performed best on mean accuracy, balanced accuracy and macro F1, although PCA was only 0.45 percentage points behind on accuracy. Reducing scGPT from 512 to 50 dimensions also reduced downstream runtime from 164.64 to 12.63 seconds per fold (about 13 times). PCA reduction was fitted on the training donors only.

I used the published scGPT, Geneformer and UCE embeddings rather than training the models from their checkpoints. Each representation was evaluated using the same standardized logistic regression classifier with class weights. The differences are small and based on three donors.

## Interactive dashboard

The dashboard uses the released aggregate metrics and does not require the original expression matrix, model weights, or GPU.

```bash
python -m pip install -r requirements.txt
python -m streamlit run app.py
```

Explore overall metrics, donor-level variability and runtime tradeoffs for the hosted representations. Download the scientific report directly in the app.

## Reproducibility

The [analysis scripts](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/scripts) contain the completed workflow. PCA, scVI and Census retrieval use separate environments; see the [reproduction guide](https://github.com/HarshJindia/single-cell-foundation-model-benchmark/blob/HEAD/docs/reproduce.md).

```bash
python -m unittest discover -s tests -v
```

Automated checks verify the aggregate dataset, split consistency, metrics, script syntax, and dashboard views. They do not retrain the scientific models.

## Things to consider

The study has three normal status donors, and the benchmark includes only cell types represented in all three. I could not confirm whether the hosted models had seen these donors in their original training data. The hosted Geneformer version is the fine tuned Census representation, not V2.

Nine genes were missing from the Census release, so matching used the 24,760 genes shared between the two versions. The hosted runtime excludes pretraining and retrieval, whereas PCA and scVI learn their representations locally. Those timings are therefore not an end to end comparison.

## References

- Travaglini et al. (2020). A molecular cell atlas of the human lung from single-cell RNA sequencing. [Nature](https://doi.org/10.1038/s41586-020-2922-4).
- Lopez et al. (2018). Deep generative modeling for single-cell transcriptomics. [Nature Methods](https://doi.org/10.1038/s41592-018-0229-2).
- CELLxGENE Census. [Hosted embedding benchmark and provenance](https://chanzuckerberg.github.io/cellxgene-census/articles/2024/20240710_embedding_metrics_dec_2023_lts.html).
