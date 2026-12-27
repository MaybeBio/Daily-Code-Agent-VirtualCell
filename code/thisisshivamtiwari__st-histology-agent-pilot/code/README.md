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

## Follow-up, 24 December 2026

The results above are unchanged. This section is the plan for the two gaps named in Limitations: one
tissue section, and one agent run per question. The plan was written before anything ran; the results (run 25 Dec,
written up 26 Dec) follow it.

### Plan (written 24 Dec, before running)

**Questions.**
1. Does the histology-to-expression signal hold on a second section, and does a model trained on one
   section read expression from another?
2. Is the 13 Dec agent result stable when the same 20 questions are asked again, and does "about as
   well on predicted as on measured expression" survive the repeats?

**Gate first.** Rebuilding the deleted caches must reproduce the 13 Dec numbers (blocked-CV median r
0.19 and 14 genes above 0.3) before anything new is scored. If it doesn't, I'll report that and stop.

**Part A, second section.** 10x Visium adult mouse brain, sagittal posterior (H&E,
`scanpy.datasets.visium_sge("V1_Mouse_Brain_Sagittal_Posterior")`), with the same pipeline: hires H&E
patches of 2 spot diameters, frozen DINOv2 ViT-S/14, PCA 128, RidgeCV.
- Within the new section: 6 x 6 spatially blocked CV on its own top 50 highly variable genes; median r
  and genes above 0.3 and 0.5, against 0.19 / 14 / 0 on the coronal section.
- Across sections: train on every coronal spot, predict the sagittal section, for the 13 Dec genes that
  are measured in both; median r. Patches are not colour-normalised between sections, and the hires
  scale differs, so this is a hard test.

**Part B, agent repeats.** The same 20 questions, tools, prompt and 6-turn limit on the original
section, run 2 more times in each condition (measured and predicted), so 3 runs per question per
condition with the 13 Dec run. About 400 Haiku calls. Measures: top-1 and top-2 accuracy per run
(mean and range), how often the agent picks the same top cluster across the 3 runs, and the paired
measured-minus-predicted difference per question.

**What counts as a failure**, fixed now:
1. The signal doesn't replicate: blocked-CV median r on the new section is below 0.10.
2. It doesn't transfer: cross-section median r is 0.05 or below.
3. "As well on predicted as on measured" doesn't hold: mean top-1 accuracy over the 3 runs is more than
   3 of 20 lower on predicted than on measured.
4. The agent is too unstable to read: in the measured condition it picks the same top cluster in all 3
   runs for fewer than 10 of the 20 questions.

Any of these will be reported as it is. **Schedule.** The image-model steps need memory this 8 GB Mac
doesn't have while another overnight job runs, so Part A runs from the night of 25/26 Dec, 23:00 to
06:55 UK only. The agent calls in Part B are light and run with it. The Claude calls go through the
same account as before (correction note in Limitations). The agent is not run on the new section.

**Scripts (25 Dec, still nothing scored).** `scripts/v2_gate.py` checks the rebuilt caches against the 13 Dec numbers and
also requires the same 14 clusters and the same reference ranking for all 20 cell types, so the repeats ask exactly the
13 Dec questions. `scripts/v2_section.py` is Part A, `scripts/v2_analyze.py` is Part B, and `scripts/v2_night.sh` runs them
in that order and stops at the gate if it fails. `predict.py` and `agent_prep.py` now take `ST_OUT` and `agent.py` takes a run
tag, so nothing new is written over the 13 Dec files. A dry run of `v2_analyze.py` on copies of the 13 Dec runs gave back
8/20 and 7/20, as it should. One detail I got wrong in the plan: the hires scales are almost the same (0.170 coronal, 0.172
sagittal), so the cross-section test is hard because of staining and anatomy, not scale.

### Results (run 25 Dec 04:00 to 04:10 UK, written up 26 Dec)

**Two of my four failure lines were hit, both in Part A.** The image signal I reported on 13 Dec did not replicate on a
second section, and a model trained on the first section did not transfer to the second. The 13 Dec agent result held
by my own rule, but only just, and measured expression was ahead in every run.

**Gate: passed.** The rebuilt caches gave the 13 Dec numbers exactly (blocked-CV median r 0.19, 14 genes above 0.3, 0
above 0.5, same 50 genes), the same 14 clusters with the same markers, and the same reference ranking for all 20 cell
types (`results/v2/gate.json`).

**Part A, second section** (`results/v2/section2_summary.json`, per-gene files next to it):

| test | genes | median r | r > 0.3 | r > 0.5 | failure line | hit? |
|---|---|---|---|---|---|---|
| coronal, blocked CV (13 Dec, for reference) | 50 | 0.19 | 14 | 0 | | |
| sagittal posterior, blocked CV, its own top-50 HVGs | 50 | 0.084 | 2 | 0 | below 0.10 | **yes** |
| trained on coronal, predicts sagittal (13 Dec genes) | 49 | 0.049 | 0 | 0 | 0.05 or below | **yes** |

Ces1d was dropped from the cross test because it has no expression in the new section. The best within-section genes
were Tbata (0.41) and Cpne4 (0.34); the best transferred genes were Myoc (0.27), Igfbp2 (0.25) and Mgp (0.23).

One check I added after seeing this, so it doesn't change the verdict: the coronal object from squidpy had genes seen in
fewer than 5 spots removed, and my script didn't do that for the new section. With the same filter the within-section
median r was 0.063 (2 genes above 0.3), so the filter is not the reason (`scripts/v2_section_check.py`,
`results/v2/section2_check.json`). What I can say about the reasons, without having tested them: the posterior sagittal
section covers different anatomy, and many of the 13 Dec genes are hypothalamic markers (Hcrt, Oxt, Agrp, Pomc). In the
new section the median 13 Dec gene is detected in 6% of spots, against 13% in the coronal one. There is also no colour
normalisation between the two stains.

**Part B, agent repeats** (`results/v2/agent_repeats.json`, `results/v2/agent_repeats.png`):

| tools read | top-1 correct per run (13 Dec, r2, r3) | mean | top-2 mean | same pick in all 3 runs | no answer per run |
|---|---|---|---|---|---|
| measured expression | 8, 10, 10 | 9.3 / 20 | 11.3 / 20 | 13 / 20 | 2, 1, 1 |
| histology-predicted expression | 7, 7, 6 | 6.7 / 20 | 9.3 / 20 | 13 / 20 | 2, 1, 1 |

![agent repeats](https://github.com/thisisshivamtiwari/st-histology-agent-pilot/raw/HEAD/results/v2/agent_repeats.png)

- Failure line 3 (predicted more than 3 of 20 lower on average): **not hit**, the gap is 2.7. It is close, and it is
  one-sided: measured was ahead in all three runs. "About as well" was too generous on 13 Dec; "somewhat worse, by
  about 3 of 20" is the fairer reading.
- Failure line 4 (measured picks the same top cluster in all 3 runs for fewer than 10 of 20): **not hit**, 13 of 20.
- Paired per question, over the 3 runs: measured was better on 4 questions, predicted on 2, equal on 14.
- The 13 Dec observation about clear questions held up. On the six clear-winner cell types the agent was right 15 of 18
  times in each condition (microglia was wrong in every run of both). All of the gap is in the near-tie questions: 13 of
  42 correct on measured against 5 of 42 on predicted, mostly neural stem/precursor cells and neuroblasts (3 of 3 against
  0 of 3 each).
- 427 new Haiku calls for the repeats, about USD 0.70; the same account note as in Limitations applies.

**What changes in my reading of the 13 Dec results.** The 0.19 median r is a one-section number and should be quoted
that way: the same frozen-encoder pipeline gave 0.08 on a second section and 0.05 across sections. The agent did not hide
the difference between measured and predicted expression as completely as the single run suggested; the difference
shows up exactly where the question needs finer biology. The next honest step would be a pathology encoder at full
resolution with stain normalisation, before any more agent work.

## Reproduce

```bash
uv venv --python 3.12 .venv && uv pip install --python .venv/bin/python anndata scanpy igraph leidenalg torch transformers pillow scikit-learn matplotlib
# _raw/visium_hne_adata.h5ad (squidpy.datasets.visium_hne_adata) and _raw/PanglaoDB_markers_27_Mar_2020.tsv.gz
cd scripts
../.venv/bin/python embed.py && ../.venv/bin/python predict.py && ../.venv/bin/python agent_prep.py
../.venv/bin/python agent.py measured && ../.venv/bin/python agent.py predicted   # needs the Claude Code CLI
../.venv/bin/python figures.py
```

Follow-up (needs `cache/dinov2_emb.npy` from `embed.py`). The second section is two 10x files, saved into
`_raw/sagittal_posterior/` as `filtered_feature_bc_matrix.h5` and an unpacked `spatial/` folder:
- https://cf.10xgenomics.com/samples/spatial-exp/1.0.0/V1_Mouse_Brain_Sagittal_Posterior/V1_Mouse_Brain_Sagittal_Posterior_filtered_feature_bc_matrix.h5
- https://cf.10xgenomics.com/samples/spatial-exp/1.0.0/V1_Mouse_Brain_Sagittal_Posterior/V1_Mouse_Brain_Sagittal_Posterior_spatial.tar.gz

```bash
scripts/v2_night.sh   # gate -> v2_section.py -> agent.py <cond> r2|r3 -> v2_analyze.py; results in results/v2/
.venv/bin/python scripts/v2_section_check.py   # post-hoc gene-filter check on Part A
```

## Licence

MIT for the code. The Visium dataset (10x Genomics, via squidpy), PanglaoDB and DINOv2 are under
their own licences.
