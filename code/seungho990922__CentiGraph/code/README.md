# CentiGraph
CentiGraph (CEll-ceNTrIc GRAPH) is a self-supervised cell representation model for multiplexed spatial proteomics (CODEX, CellDIVE, IBEX, MxIF, CyCIF, IMC, ...). It embeds every segmented cell of a tissue section into a 256-d vector that combines the cell's marker intensities, an image embedding of the cell and its tissue context.



### A Cell-Centric Graph Transformer for Self-Supervised Single-Cell Representation Learning in Spatial Proteomics

CentiGraph is a self-supervised graph Transformer framework designed to learn cell-level representations from large-scale spatial proteomics datasets.

### Project Overview

Unlike conventional spatial proteomics foundation models that primarily rely on image patches, CentiGraph explicitly models individual cells as graph nodes and incorporates spatial relationships between neighboring cells during representation learning.

### Key Features

- Cell-centric spatial k-nearest-neighbor graph construction (k=8)
- Global-local multi-view graph representation learning
- Graph Transformer architecture
- Self-supervised DINO distillation and masked marker reconstruction
- 256-dimensional single-cell embeddings

### Research Scale

- 204 million cells
- 598 samples
- 18 data sources
- 199 shared protein markers
- 9 independent benchmark cohorts
- 182,842 benchmark evaluation cells

### Applications

- Single-cell representation learning
- Spatial proteomics analysis
- Cell-type characterization
- Tissue microenvironment analysis
- Cross-cohort representation evaluation

### Status

Research project. Documentation and implementation resources are being organized for public release.

### License

To be determined for the public code release.
