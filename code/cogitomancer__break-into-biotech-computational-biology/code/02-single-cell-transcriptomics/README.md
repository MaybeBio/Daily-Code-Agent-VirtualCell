Single-Cell Transcriptomics & Biological Foundation Models

Overview

An exploration of single-cell RNA sequencing (scRNA-seq), classical machine learning, and transformer-based biological foundation models for immune cell type identification.

Based on the BioHack 2026 combined Colab notebook, this project compares conventional PCA-derived features with pretrained Geneformer embeddings for cell type classification under limited labeled-data conditions.
Research Question
Can pretrained biological foundation models improve cell type classification when labeled transcriptomic data is limited?

Dataset

The workflow uses PBMC3k, a dataset of approximately 3,000 human peripheral blood mononuclear cells. Gene expression is represented as a sparse cells-by-genes count matrix with associated cell and gene metadata.

Analytical Workflow

1. Data Ingestion & Quality Control
   
- Load raw expression counts into Scanpy and AnnData.
- Evaluate total transcript counts, detected genes, and mitochondrial transcript percentages.
- Retain cells with more than 200 and fewer than 2,000 detected genes and less than 5% mitochondrial counts.
- Preserve filtered raw counts for downstream foundation model analysis.
  
2. Classical Transcriptomic Analysis
   
- Library-size normalization and logarithmic transformation
- Highly variable gene (HVG) selection
- Principal component analysis (PCA)
- Nearest-neighbor graph construction
- Leiden clustering and UMAP visualization
- Differential marker gene ranking across clusters
- Manual cell type annotation using canonical immune cell markers
Representative markers include CD3D/CD3E for T cells, CD8A for CD8+ T cells, MS4A1/CD79A for B cells, NKG7/GNLY for natural killer cells, and LYZ/S100A9 for monocytes.

3. Geneformer Foundation Model
   
The workflow uses the Geneformer V1 10-million-parameter checkpoint, pretrained on approximately 30 million single-cell transcriptomes.
- Sample up to 120 cells per annotated cell type.
- Map gene symbols to Ensembl identifiers.
- Normalize expression against the pretrained gene median dictionary and rank genes using Geneformer's transcriptome tokenizer.
- Generate token sequences and apply pretrained transformer inference with padding and attention masks.
- Extract hidden states and aggregate token representations into cell-level embeddings through mean pooling.
- Visualize the learned embedding space.
  
4. Few-Shot Classification & Benchmarking
   
Compare PCA-derived features with Geneformer embeddings on the same cells and marker-derived labels using logistic regression.
Benchmark setting	Configuration
Labeled examples per cell type	1, 3, 5, 10, 20
Random seeds	15 per shot count
Classifier	Logistic regression, maximum 2,000 iterations
Feature scaling	StandardScaler fitted to the training subset
Evaluation	Accuracy on remaining cells; mean and standard deviation across seeds


Workflow Summary

```mermaid
flowchart TD
    A[Raw scRNA-seq counts] --> B[Cell quality control]
    B --> C[Classical analysis]
    C --> D[Normalization and HVG selection]
    D --> E[PCA and Leiden clustering]
    E --> F[Marker-based annotation]
    E --> G[PCA features]
    B --> H[Raw counts and Ensembl mapping]
    H --> I[Rank-value tokenization]
    I --> J[Geneformer inference]
    J --> K[Cell embeddings]
    G --> L[Few-shot logistic regression]
    K --> L
    F --> L
    L --> M[Comparative accuracy evaluation]
```

Technologies

Category	                       Tools
Transcriptomics              	  Scanpy, AnnData
Biological foundation models	  Geneformer V1
Deep learning	                  PyTorch, Hugging Face Transformers, Datasets
Machine learning	              scikit-learn, logistic regression, StandardScaler
Dimensionality reduction	      PCA, UMAP
Clustering	                    Leiden
Genomic identifiers	            Ensembl
Data processing & visualization	Pandas, NumPy, Matplotlib
Environment	                    Google Colab, Jupyter Notebook


Evaluation & Scientific Considerations

The tutorial investigates whether pretrained biological embeddings offer better label efficiency than PCA features. Its narrative reports favorable Geneformer performance under few-shot conditions; these results are not claimed as independently reproduced findings.

The reference labels are generated through manual annotation of the classical clustering pipeline, not independently validated cell type labels. PCA features and annotations are constructed before the few-shot split, so held-out classification accuracy should not be interpreted as fully independent external validation. Evaluation on additional datasets and independently established labels would be needed to assess generalizability.

Running the Notebook

Open scRNAseq_Geneformer.ipynb in Google Colab. The notebook specifies a Python 3.12 runtime (the source repository supports Python 3.10–3.12).
1. Clone the BioHack 2026 repository and install its pinned dependencies.
2. Download the Geneformer V1 checkpoint with the supplied setup script.
3. Restart the runtime as instructed; continue from the designated post-restart cell.
4. Execute data ingestion, quality control, classical annotation, embedding extraction, and benchmarking sequentially.
For local execution, consult the original repository's setup instructions and separate notebooks.

Research Directions

- Biological representation learning and foundation model evaluation
- Automated immune cell annotation
- Disease transcriptomics and precision medicine
- Label-efficient machine learning for biological data
  
References & Acknowledgments

This notebook is based on the BioHack 2026 instructional workflow taught by Aneesa Valentine. Its relationship to Break into Biotech is based on the context in which the material was collected; the notebook itself does not identify Genspace or the Wang Lab as its authors.
- BioHack 2026 — Original Repository by Aneesa Valentine
- Geneformer
- Theodoris et al., Transfer learning enables predictions in network biology, Nature (2023)
- Scanpy
- AnnData
- PyTorch
- Ensembl
  
Original instructional materials, model architectures, datasets, and analytical workflows are credited to their respective authors.
