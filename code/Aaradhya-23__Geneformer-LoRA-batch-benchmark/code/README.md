
# Benchmarking Single-Cell Foundation Models vs. Specialized Generative AI on Multi-Lab Integration

An empirical, fully unsupervised benchmark evaluating whether a pretrained single-cell foundation model (**Geneformer**) — both **zero-shot** and adapted via **parameter-efficient LoRA (Masked Language Modeling)** — outperforms a specialized single-cell generative model (**scVI**) on multi-batch human pancreas integration.

## Motivation
In NLP, large pretrained transformers consistently outperform smaller domain-specific models. In single-cell genomics, however, cross-laboratory technical noise (**batch effects**) and lossy rank-based tokenization create a very different trade-off. This project tests:
1. How well **Geneformer** generalizes zero-shot to multi-platform single-cell RNA-seq data.
2. Whether **unsupervised LoRA domain adaptation (MLM)** improves tissue representation without leaking cell-type labels.
3. How both compare against **scVI** (a batch-conditioned Variational Autoencoder) and a raw **HVG + PCA** baseline.

## Experimental Setup
* **Dataset:** Human Pancreas multi-batch benchmark (`human_pancreas_norm_complexBatch.h5ad`), stratified subsample of **6,000 cells** across multiple sequencing technologies (`tech`). Cell-type labels (`celltype`) were strictly held out during all training/adaptation and used **only** for `scIB` evaluation.
* **Preprocessing:** Gene symbols mapped to Ensembl IDs via `mygene`; cells rank-tokenized with Geneformer's 30M-series gene dictionaries (`max_len=1024`).
* **Models Benchmarked:**
  * `X_PCA`: Top 2,000 batch-aware highly variable genes + 30-component PCA (uncorrected baseline).
  * `X_scVI`: Unsupervised `scVI` VAE (`n_latent=30`, `max_epochs=150`, conditioned on `tech`).
  * `X_Geneformer_ZeroShot`: `ctheodoris/Geneformer` (`Geneformer-V1-10M`), second-to-last layer mean-pooled cell embeddings.
  * `X_Geneformer_LoRA`: `Geneformer-V1-10M` adapted with `peft` LoRA (`r=8`, `lora_alpha=16`, `dropout=0.05` on `query`/`value` projections) for 3 epochs using unsupervised Masked Language Modeling (15% token masking, `lr=3e-4`, fp16 on Tesla T4 GPU).
* **Evaluation:** Standardized `scib-metrics` benchmark separating **Bio Conservation** (60% weight) and **Batch Correction** (40% weight).

## Benchmark Results (`scIB` Scorecard)

| Method | Isolated Labels | KMeans NMI | KMeans ARI | Silhouette Label | cLISI | BRAS | iLISI | KBET | Graph Conn. | PCR Comp. | **Batch Correction** | **Bio Conservation** | **Total Score** |
| :--- | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: | :---: |
| **`X_scVI`** | 0.62 | **0.77** | **0.56** | **0.60** | **1.00** | **0.70** | **0.12** | **0.29** | **0.95** | **0.57** | **0.52** | **0.71** | **0.63** |
| **`X_PCA`** | **0.63** | 0.67 | 0.39 | 0.58 | **1.00** | 0.49 | 0.01 | 0.09 | 0.92 | 0.00 | 0.30 | 0.65 | 0.51 |
| **`X_Geneformer_ZeroShot`** | 0.49 | 0.10 | 0.04 | 0.39 | 0.92 | 0.35 | 0.04 | 0.22 | 0.64 | 0.00 | 0.25 | 0.39 | 0.33 |
| **`X_Geneformer_LoRA`** | 0.49 | 0.10 | 0.05 | 0.35 | 0.92 | 0.27 | 0.02 | 0.13 | 0.62 | 0.00 | 0.21 | 0.38 | 0.31 |

### Visual Comparison (UMAP)
<img width="1984" height="884" alt="image" src="https://github.com/user-attachments/assets/71dd9a52-d769-42d0-84e3-39f5a39bd4fc" />

*Top row: colored by sequencing lab/protocol (`tech`). Bottom row: colored by biological cell type (`celltype`).*

## Key Findings
1. **Specialized Bio-AI still beats foundation models on multi-batch integration:** `scVI` (`0.63` total) decisively outperformed both `Geneformer` zero-shot (`0.33`) and raw `PCA` (`0.51`), mixing sequencing platforms while preserving crisp cell-type islands (`KMeans NMI = 0.77`, `Graph Connectivity = 0.95`).
2. **Naive unsupervised LoRA (MLM) can amplify batch effects:** Adapting Geneformer with standard Masked Language Modeling slightly *reduced* batch integration (`0.25` → `0.21`, with `BRAS` dropping `0.35` → `0.27` and `KBET` dropping `0.22` → `0.13`). Because protocol-specific dropout and technical variance are strong statistical signals in multi-lab data, an unconditioned MLM objective adapts to lab artifacts rather than stripping them out.
3. **Engineering takeaway:** Parameter-efficient adaptation of single-cell foundation models to multi-batch tissues requires explicit **batch-aware objectives** (e.g., adversarial batch invariance or contrastive alignment) rather than plain NLP-style MLM.

## Limitations & Future Work
* Evaluated on a 6,000-cell subsample using the lightweight `Geneformer-V1-10M` checkpoint (`max_len=1024`) to fit single-GPU T4 constraints.
* `human_pancreas_norm_complexBatch.h5ad` mixes UMI-based integer counts with full-length protocols (e.g., Smart-Seq2), triggering a non-integer count warning in `scVI`'s Negative Binomial likelihood despite clean convergence.
* Future work: test **Geneformer V2 (104M)** and add a batch-adversarial loss head during LoRA fine-tuning.

## Repository Structure
```text
├── geneformer_unsupervised_lora_benchmark.ipynb   # End-to-end Google Colab notebook
├── scib_benchmark_results.csv                 # Full scIB metric table
├── pancreas_benchmark_umaps.png               # 2x4 UMAP grid (Lab vs. Cell Type)
└── geneformer_pancreas_lora_adapter/          # Saved PEFT LoRA adapter weights
