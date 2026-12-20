# st-histology-agent-pilot

Two small questions about combining histology with spatial transcriptomics. First, how much of
a tissue's gene expression can a frozen, general-purpose image model read from the H&E stain
alone, once you stop neighbouring spots from leaking into the test set? Second, can a simple
tool-using LLM agent answer region questions ("which cluster is richest in oligodendrocytes?")
from that predicted expression as well as from the measured one?

I built this one-day pilot before applying to Dr Nona Farbehi's UNSW Taste of Research project
*"An Agentic Vision-Language Foundation Model Integrating Spatial Transcriptomics with
Histopathology"*. Her group's recent benchmark of foundation models for single-cell and spatial
transcriptomics (Chen et al., arXiv:2607.17227, 2026) found that no model wins everywhere, so I
started with the plainest image baseline.

## Data and setup

- **Section.** The 10x Visium adult mouse brain H&E section distributed with squidpy: 2,688 spots
  with expression and the stained image.
- **Image.** I used the 2,000-pixel "hires" H&E image stored inside the AnnData (about 0.17 of
  full resolution), because the full-resolution TIFF download failed on this machine. Each patch
  is 2 spot diameters (about 30 pixels at this scale), resized to 224 x 224. That is a real
  handicap: the model sees tissue texture, not cells.
- **Image features** (`scripts/embed.py`). Frozen DINOv2 ViT-S/14 (`facebook/dinov2-small`),
  CLS token plus mean patch token (768-d). No fine-tuning.
- **Expression prediction** (`scripts/predict.py`). Top 50 highly variable genes (Seurat flavour).
  Standardise, PCA to 128, then RidgeCV, giving one Pearson r per gene:
  - **spatially blocked CV**: the tissue is cut into a 6 x 6 grid and whole blocks are held out
    (5 folds);
  - **random 5-fold CV**, reported only to show how much neighbour leakage inflates r.
- **Agent world** (`scripts/agent_prep.py`).
  - Leiden clusters (14, resolution 0.5) from the measured expression, given to the agent as
    unnamed integers.
  - PanglaoDB mouse brain markers for 20 cell types.
  - The reference answer for each cell type is the cluster ranking by mean marker z-score in
    the measured data.
  - Predicted expression for the 920 marker genes comes from the same blocked-CV ridge, so no
    spot's prediction saw its own block.
- **Agent** (`scripts/agent.py`). Claude Haiku with three JSON tools (`cluster_spots`,
  `marker_lookup`, which shows up to 15 markers, and `gene_map`, which shows the top 5 clusters
  for a gene) and at most 6 turns. It answers 20 questions of the form "which cluster is richest
  in X?" twice: once with tools reading the **measured** expression, once with tools reading
  expression **predicted from histology**.

## Results

**Histology to expression** (`results/predict_summary.json`, `results/per_gene_r.csv`):

| CV scheme | median r (50 genes) | genes with r > 0.3 | genes with r > 0.5 |
|---|---|---|---|
| spatially blocked | 0.19 | 14 | 0 |
| random 5-fold | 0.35 | 29 | 2 |

The best genes under blocked CV were Fmod (0.47), Spink8 (0.40), Npy (0.36) and Cartpt (0.35).

![gene prediction](https://github.com/thisisshivamtiwari/st-histology-agent-pilot/raw/HEAD/results/gene_prediction.png)

**Agent region questions** (`results/agent_measured.json`, `results/agent_predicted.json`):

| tools read | top answer = reference top cluster | top answer in reference top 2 | Haiku calls | cost (USD) |
|---|---|---|---|---|
| measured expression | 8 / 20 | 9 / 20 | 111 | 0.18 |
| histology-predicted expression | 7 / 20 | 10 / 20 | 103 | 0.16 |

The agent gave no answer within 6 turns twice in each condition. It picked the same top
cluster in both conditions for 11 of 20 questions.

Split by how clear the reference is (top cluster's marker score at least 0.3 z above the
second; I chose this cut after seeing the results):

| | cell types | correct, measured | correct, predicted |
|---|---|---|---|
| clear winner (choroid plexus, ependymal, meningeal, microglia, oligodendrocytes, OPCs) | 6 | 5 | 5 |
| near-tie | 14 | 3 | 2 |

What I take from this:

1. **Neighbour leakage nearly doubles the apparent signal.** Random CV gives a median r of 0.35
   and 29 genes above 0.3. Holding out whole tissue blocks cuts that to 0.19 and 14 genes. Any
   claim about histology-to-expression needs the blocked number.
2. **A frozen general image model at low resolution still recovers some layered structure.**
   Spink8, which in this section traces a hippocampal layer, shows that arc in the predicted map.
3. **The agent did about as well on histology-predicted expression as on measured expression.**
   That says less about the image model than it seems: the agent was the bottleneck in both
   conditions.
4. **Most agent "errors" were questions without a clear answer.** For broad types (neurons,
   interneurons, pyramidal cells) the reference marker scores of several clusters are within a
   few tenths of a z-score. The agent checked about 3 markers per question where the reference
   averages 10 to 218. Where the biology gave a clear winner, it found it 5 times out of 6, even from
   predicted expression.

## Limitations

- **Correction, 17 December 2026.** The Claude calls on this page went through a Claude Code account that adds its own
  standing instructions to every request, on top of the prompt shown here. They ask for caution and for checking
  things. This page did not say so before. It affects only the agent's answers, for measured and predicted expression
  alike. The image-model results are not affected.
- One section, one image model, low-resolution patches, a linear head. A fine-tuned or
  pathology-specific encoder at full resolution should do better.
- The reference answers are themselves computed from markers on measured data. They are not
  expert annotations.
- 20 templated questions, one run each, with no repeats to estimate agent variance.
- The clarity split was chosen after the fact.

## Reproduce

```bash
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python anndata scanpy igraph leidenalg torch transformers pillow scikit-learn matplotlib
# _raw/visium_hne_adata.h5ad (squidpy.datasets.visium_hne_adata) and _raw/PanglaoDB_markers_27_Mar_2020.tsv.gz
cd scripts
../.venv/bin/python embed.py && ../.venv/bin/python predict.py && ../.venv/bin/python agent_prep.py
../.venv/bin/python agent.py measured && ../.venv/bin/python agent.py predicted   # needs the Claude Code CLI
../.venv/bin/python figures.py
```

## Licence

MIT for the code. The Visium dataset (10x Genomics, via squidpy), PanglaoDB and DINOv2 are under
their own licences.
