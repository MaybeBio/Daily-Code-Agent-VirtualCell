16S rRNA V4 Microbiome Analysis & Phylogenetics

Overview

This project explores microbial community composition, ecological diversity, and evolutionary relationships through 16S rRNA amplicon sequencing analysis using QIIME 2.

The notebook identifies its sequencing data as originating from Genspace's 2025 Exploring the Microbiome course and its computational workflow as adapted from the 2024 Institute for Systems Biology (ISB) Virtual Microbiome Series. Dr. Harris H. Wang and members of the Wang Lab at Columbia University Irving Medical Center are acknowledged for their contributions to Genspace's microbiome education and sequencing training.

The analysis focuses on the V4 hypervariable region of the bacterial 16S rRNA gene, targeted by the 515F–806R primer pair, connecting sequencing data with microbial taxonomy, phylogenetics, and statistical ecology.

Scientific Objectives

- Evaluate sequencing quality and identify amplicon sequence variants (ASVs).
- Reconstruct phylogenetic relationships between representative sequences.
- Characterize microbial diversity within and between samples.
- Investigate associations between community composition and sample metadata.
- Assign microbial taxonomy and visualize genus-level abundances.

Analytical Workflow

1. Data Import & Quality Control
   
Import single-end FASTQ reads with Phred33 quality encoding using a manifest, associate sample metadata, and inspect QIIME 2 sequencing summaries.

2. Denoising & ASV Identification
   
Use DADA2 single-end denoising with reads truncated to 150 bases. The workflow performs quality filtering, error modeling, denoising, and chimera removal, producing an ASV feature table, representative sequences, and denoising statistics.

3. Phylogenetic Reconstruction

Apply MAFFT multiple sequence alignment and FastTree phylogenetic inference through the QIIME 2 phylogeny plugin. Generate rooted and unrooted trees and visualize the rooted tree using Empress.

4. Microbial Diversity & Statistical Analysis
   
Rarefy the ASV table to a sampling depth of 5,000 reads per sample using QIIME 2 core phylogenetic metrics.
Analysis	Methods
Alpha diversity	Shannon index; group significance testing
Beta diversity	Weighted and unweighted UniFrac, Bray-Curtis, Jaccard
Ordination	Principal coordinate analysis (PCoA), Emperor visualizations
Statistical testing	PERMANOVA via the adonis action on weighted UniFrac, using the metadata variable type

5. Taxonomic Classification
   
Use QIIME 2's classify-sklearn action with a pretrained Naive Bayes classifier specific to the 515F–806R V4 region and NCBI RefSeq genus-level reference data (ncbi-refseqs-genus-515f-806r-2025.4.qza). Generate taxonomic bar plots and collapse feature abundances to genus level (level 6).

6. Data Export & Visualization

Export the genus-level feature table to BIOM and convert it to TSV for analysis using Pandas, NumPy, and Seaborn. The notebook samples 50 genera and applies a pseudocount-adjusted log transformation relative to the arithmetic mean before constructing a clustered heatmap. This is a log-ratio-style visualization, not a conventional centered log-ratio transformation based on the geometric mean.

The final exercise combines the rooted tree, ASV feature table, sample metadata, and taxonomic annotations in an Empress community plot.

Workflow Summary

```mermaid
flowchart TD
    A[Single-end FASTQ reads] --> B[QIIME 2 import and quality review]
    B --> C[DADA2 denoising]
    C --> D[ASV feature table]
    C --> E[Representative sequences]
    E --> F[MAFFT and FastTree]
    E --> G[Naive Bayes taxonomy]
    D --> H[Diversity analysis]
    F --> H
    H --> I[PCoA and PERMANOVA]
    D --> J[Genus-level abundance]
    G --> J
    J --> K[Bar plots and heatmap]
    F --> L[Empress community tree]
    G --> L
    D --> L
```
Technologies

Category                 	Tools
Bioinformatics	     QIIME 2, DADA2
Phylogenetics	       MAFFT, FastTree, Empress
Reference database	 NCBI RefSeq
Machine learning	   scikit-learn, Naive Bayes
Statistics	         Shannon, UniFrac, Bray-Curtis, Jaccard, PCoA, PERMANOVA
Data processing	     Python, Bash, Pandas, NumPy, BIOM
Visualization	       Seaborn, Emperor, QIIME 2 View
Environment	         Google Colab, Jupyter Notebook


Running the Notebook
Open 16S_V4_Microbiome_QIIME2.ipynb in Google Colab and follow the environment setup and data retrieval instructions before executing the analysis cells in order. The notebook retrieves the Genspace materials and the region-specific classifier from external repositories.
Explore generated .qzv visualization files using QIIME 2 View.

Scientific Considerations

Sequencing depth, sample size, compositionality, confounding variables, and reference database coverage influence interpretation. The V4 region does not necessarily resolve organisms to species level. Statistical associations do not establish causality.

The notebook retains explanatory examples about healthy and Parkinson's disease cohorts from earlier instructional material. These examples should not be taken as descriptions of the actual Genspace samples without examining the associated metadata. This README documents the analytical workflow rather than independently reproduced experimental findings.

References & Acknowledgments

Special acknowledgment to Dr. Harris H. Wang and members of the Wang Lab at Columbia University Irving Medical Center for their contributions to Genspace's Exploring the Microbiome course and next-generation sequencing education. This acknowledgment does not imply that the Wang Lab authored the QIIME 2 workflow or generated the specific dataset used here.

The notebook states that it was adapted from the 2024 ISB Virtual Microbiome Series to analyze sequencing data from Genspace's 2025 Exploring the Microbiome course.

Institutions & Instructional Materials

- Genspace
- Wang Lab — Columbia University Irving Medical Center
- Dr. Harris H. Wang — Columbia University Department of Systems Biology
- Gibbons Lab — 2024 ISB Virtual Microbiome Series
- 16S Amplicon Sequencing Analysis — Course Slides
- Genspace Microbiome Materials
- 
Bioinformatics Resources
- QIIME 2
- DADA2
- Empress
- NCBI RefSeq
- scikit-learn
Original instructional materials, computational workflows, datasets, and software are credited to their respective authors.
