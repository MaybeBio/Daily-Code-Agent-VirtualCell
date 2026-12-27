

This page surveys the biological workflows that spaGFM enables and demonstrates in-repo, bridging the engineering topics of the previous Deep Dive chapters with practical tissue-analysis outcomes. spaGFM is positioned as "a scalable graph foundation model for spatial transcriptomics analyses" whose core value is capturing **tissue context over cellular graphs** — the property that makes cell typing and microenvironment (niche) mapping possible at scale. All showcased applications operate on real, single-cell-resolution imaging data rather than synthetic fixtures, so every result quoted here is reproducible from the bundled notebooks and checkpoints.
Sources: [README.md](/README.md#L1-L5), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L5-L12)

Three application layers are covered: **zero-shot label transfer** onto new tissue replicates, **fine-tuned niche prediction** with per-niche diagnostics and attention-based interpretability, and **systematic biological benchmarking** via linear probes, kNN, and clustering under spatially aware data splits. Each layer answers a different biological question and requires a different level of annotation effort, which the comparison section at the end makes explicit.
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L297-L345), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L287-L292), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L71-L79)

## The Showcase Dataset: CosMx NSCLC Lung Atlas

Both tutorials demonstrate applications on the human **CosMx lung data** from the NSCLC FFPE dataset — three replicates of lung tissue samples with pre-annotated cell type and niche labels. The samples are large by imaging standards (roughly 100,000 cells each, 958-plex gene panel), which is precisely the regime where a scalable graph foundation model earns its keep: graph construction and inference complete in minutes per replicate on a single GPU (~25 inference batches/second, ~2 minutes per ~100K-cell sample at batch size 32).
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L5-L12), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L243-L255)

| Sample | Cells × Genes | Zero-shot role | Fine-tuning role |
|---|---|---|---|
| Lung5_Rep1 | 98,002 × 958 | Reference (KNN training) | Train split |
| Lung5_Rep2 | 105,800 × 958 | Query (prediction) | Validation split |
| Lung5_Rep3 | 97,809 × 958 | Query (prediction) | Test split |

Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L263-L296), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L126-L133)

The **niche label taxonomy** is the biologically rich part of this dataset: nine spatial microenvironment classes spanning immune, structural, and tumor compartments — `immune`, `lymphoid structure`, `macrophages`, `myeloid-enriched stroma`, `neutrophils`, `plasmablast-enriched stroma`, `stroma`, `tumor interior`, and `tumor-stroma boundary`. These labels encode tissue architecture, not just cell identity, which is why neighborhood-aware embeddings (rather than per-cell expression alone) are the relevant representation for the niche tasks. Gene-name alignment with the pretrained vocabulary is near-total in practice: 958 of 960 panel genes match the 60,697-entry scGPT human vocabulary.
Sources: [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L178-L200), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L64-L102)

## Biological Application Workflow at a Glance

The two embeddings spaGFM emits per cell — the **cell-level node embedding** and the **neighborhood-level subgraph embedding** — map directly onto the two biological label types in the dataset. The diagram below traces how the showcased CosMx data flows through graph construction and random-walk serialization into the four application endpoints; the mechanics of the upstream stages are detailed in [AnnData to PyG Graph Conversion](11-anndata-to-pyg-graph-conversion) and [Random Walk Neighborhood Serialization](7-random-walk-neighborhood-serialization).

```mermaid
flowchart LR
    A["CosMx NSCLC Lung Atlas<br/>3 replicates · ~100K cells<br/>958 genes · cell type + niche labels"]
    B["Cellular graph + scGPT<br/>node initialization"]
    C["Random-walk serialization<br/>walk_length = 8"]
    D1["X_node_emb_wl_8<br/>cell-level embedding"]
    D2["X_subgraph_emb_wl_8<br/>neighborhood embedding"]
    E1["Cell type label transfer<br/>KNN, k = 5"]
    E2["Niche label transfer<br/>KNN, k = 5"]
    E3["Fine-tuned niche prediction<br/>classification head +<br/>walk attention scores"]
    E4["Benchmarking<br/>linear probe · kNN · kmeans"]
    A --> B --> C
    C --> D1
    C --> D2
    D1 --> E1
    D2 --> E2
    D1 --> E3
    D2 --> E3
    D1 --> E4
    D2 --> E4
```

Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L257-L261), [inference.py](/spaGFM/stRoamer/inference/inference.py#L13-L27)

## Application 1: Zero-Shot Cell Type and Niche Label Transfer

The zero-shot application asks: *can annotations from one tissue replicate be mapped onto unseen replicates without any model training?* The tutorial answers this with a reference/query design — KNN classifiers (k=5) are fit on Lung5_Rep1's spaGFM embeddings and applied to predict labels for Lung5_Rep2 and Lung5_Rep3. Critically, **two separate classifiers** are trained: cell type is predicted from node embeddings, and niche is predicted from subgraph embeddings, reflecting the biological fact that cell identity is a per-cell property while niche membership is a property of the local tissue context.
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L297-L345)

> [!TIP]
> Pairing the label type with the correct embedding is the single most consequential choice in this application: `X_node_emb_wl_8` for cell-type tasks, `X_subgraph_emb_wl_8` for niche tasks. The embedding names are parameterized by walk length (`_wl_8`), so if you re-run inference at `walk_length=32` or `64` — which the tutorial explicitly encourages experimenting with for broader tissue context — you must update the `obsm` keys accordingly.

The output of this application is spatial: predictions are written back as `adata.obs['pred_cell_type']` and `adata.obs['pred_niche']`, then visualized as per-cell spatial scatter maps with a shared color scheme across ground truth and transferred rows — a 4×2 panel comparing ground-truth vs transferred cell types and niches for both query replicates. This visualization pattern (ground truth above, prediction below, identical palette) is the standard evidence format for judging transfer quality in spatial omics, and the notebook's `plot_spatial` helper is reusable for your own datasets.
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L303-L345), [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L397-L412)

The zero-shot checkpoint used is the largest human model, **spaGFM-317M**, pulled directly from the Hugging Face model zoo (`tinywind123/spaGFM`); the zoo also ships 36M-parameter variants and mouse counterparts, so cross-species zero-shot transfer is possible by swapping the checkpoint.
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L39-L62), [README.md](/README.md#L37-L45)

## Application 2: Fine-Tuned Niche Prediction with Interpretability

The fine-tuning application addresses a harder biological question: *can a tissue-adapted model predict niche labels for an unseen replicate, and can it explain which neighborhoods drove each prediction?* Here Lung5_Rep1 trains, Rep2 validates, and Rep3 tests, with a lightweight **classification head** added on top of the pretrained backbone for node-level prediction — this tutorial uses the spaGFM-36M backbone (the tutorial notes 317M may improve performance further).
Sources: [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L287-L292), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L126-L133)

Fine-tuning is efficient and stable: five epochs with a bfloat16 mixed-precision backbone, batch size 250, took roughly one minute per epoch, with validation macro-F1 peaking at 0.610 by epoch 3 before best-model checkpointing captured it. The two prediction artifacts returned on the test replicate are `test_logits` (shape `[97809, 9]`, per-cell class scores) and `test_attn_weights` (shape `[97809, 128, 1]`) — the latter being the **contribution score of each of the 128 random walks to the node prediction**, a direct interpretability channel linking each cell's niche assignment to the specific tissue neighborhoods the model consulted.
Sources: [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L322-L352), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L354-L375)

The benchmark results on the held-out Lung5_Rep3 replicate are biologically coherent rather than uniform — architecturally distinctive niches transfer almost perfectly, while rare populations fail for support reasons:

| Niche | Support (cells) | Precision | Recall | F1 |
|---|---|---|---|---|
| tumor interior | 13,751 | 0.907 | 0.762 | **0.828** |
| myeloid-enriched stroma | 20,378 | 0.868 | 0.869 | **0.868** |
| lymphoid structure | 22,147 | 0.848 | 0.846 | **0.847** |
| stroma | 23,520 | 0.776 | 0.668 | 0.718 |
| tumor-stroma boundary | 8,457 | 0.562 | 0.627 | 0.592 |
| plasmablast-enriched stroma | 8,269 | 0.474 | 0.603 | 0.531 |
| neutrophils | 961 | 0.176 | 0.615 | 0.274 |
| immune | 323 | 0.151 | 0.068 | 0.094 |
| macrophages | 3 | 0.000 | 0.000 | 0.000 |
| **Aggregate** | 97,809 | — | — | macro F1 **0.528** · weighted F1 **0.761** · accuracy **0.752** |

Sources: [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L392-L410), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L570-L640)

Reading this table biologically: the three structurally distinctive compartments (tumor interior, myeloid-enriched stroma, lymphoid structure) all score F1 > 0.84, confirming that neighborhood-serialized embeddings capture genuine tissue architecture. The neutrophil row illustrates an over-prediction failure mode (recall 0.615 but precision 0.176 — the model scatters neutrophil labels too widely), and the macrophage row (3 total cells) shows that per-class F1 is meaningless below a minimum support threshold.
Sources: [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L570-L640)

> [!TIP]
> When reporting niche-prediction results, always quote weighted F1 alongside macro F1: the per-niche table shows macro F1 (0.528) is dominated by near-empty classes, while weighted F1 (0.761) reflects performance on the tissue compartments biologists actually map. For systematic sweeps, the evaluation CLI ships `filter_low_abundance_labels` precisely to exclude such support-starved classes from metric aggregation.

## Application 3: Systematic Biological Benchmarking

For controlled model comparison rather than one-off transfer, the evaluation CLI benchmarks saved embedding graphs against any node-level biological label using three downstream protocols: **linear probe** (trainable linear classifier — the strictest test of embedding linear separability), **kNN**, and **kmeans clustering**. All three are invoked through a single entry point and share the label/embedding attribute interface that works both on PyG graphs and directly on `.h5ad` files.
Sources: [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L1-L9), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L71-L79), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L130-L140)

The metric vocabulary maps onto the three biological evaluation regimes — supervised label transfer, unsupervised structure discovery, and continuous phenotypes:

| Metric family | Metrics | Biological evaluation question |
|---|---|---|
| Classification | `acc`, `acc_macro`, `f1`, `f1_macro`, `mcc` | Do embeddings recover curated cell-type/niche annotations? |
| Clustering | `ari`, `nmi`, `silhouette` | Do embeddings discover tissue structure without any labels? |
| Regression | `rmse`, `mae` | Do embeddings predict continuous phenotypes (e.g., expression or morphology scores)? |

Sources: [model_downstream.py](/spaGFM/stRoamer/utils/model_downstream.py#L15-L17), [metric_eval.py](/spaGFM/stRoamer/utils/metric_eval.py#L33-L55)

The benchmarking layer's most biologically motivated feature is its **split strategy**: beyond random cell fractions (`low`/`median`/`high`/`very_high` label availability), it supports `fov_group` splits that hold out entire fields of view and drop training/validation cells within a configurable graph-hop buffer (default 48 hops) of any test cell — a spatial cross-validation design that prevents the spatial autocorrelation leakage that would otherwise inflate embedding-quality estimates. The module interaction chain is deliberately simple, so whole benchmark suites reduce to one CLI invocation per method:

```mermaid
flowchart TD
    CLI["CLI_evaluation.py"] --> SPL["get_split<br/>random fractions or<br/>fov_group + buffer hops"]
    FIL["eval_filter<br/>filter_low_abundance_labels"] --> SPL
    SPL --> DS["model_downstream<br/>linear_probe_node · knn_node · kmeans_node"]
    DS --> MET["metric_eval.evaluate<br/>acc · f1 · mcc · ari · nmi ·<br/>silhouette · rmse · mae"]
```

Sources: [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L87-L116), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L28-L35)

## Choosing Between Applications

The three applications form a cost/benefit ladder — use the zero-shot path for immediate annotation of new tissue with no training budget, fine-tuning when you have labeled data in the target tissue and need both accuracy and attention-based interpretability, and the benchmarking CLI when you must compare checkpoints, walk lengths, or competing models on equal footing:

| Dimension | Zero-shot transfer | Fine-tuned prediction | Benchmarking suite |
|---|---|---|---|
| Biological question | Generalizable annotation? | Tissue-adapted accuracy + explainability? | Robust embedding quality? |
| Labels required | Annotated reference only | Train/val/test labeled split | Any node labels (or none, for kmeans) |
| Compute | Inference only (~2 min/replicate) | ~1 min/epoch fine-tuning | CPU-sufficient |
| Output | Spatial prediction maps | Logits + per-walk attention scores | Metric tables across repeated splits |
| Demonstrated on | Rep1→Rep2/Rep3, both label types | Rep1/2→Rep3 niches, 9 classes | CLI over saved embedding graphs |

Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L297-L345), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L354-L375), [CLI_evaluation.py](/spaGFM/stRoamer/evaluation/CLI_evaluation.py#L117-L131)

## Where to Go Next

To reproduce or extend these applications: run the hands-on walkthroughs in [Zero-Shot Inference Tutorial](4-zero-shot-inference-tutorial) and [Fine-Tuning Inference Tutorial](5-fine-tuning-inference-tutorial); understand the embedding objects consumed by these applications in [Zero-Shot Embedding Extraction](18-zero-shot-embedding-extraction); automate evaluation in [Downstream Task Benchmarking](19-downstream-task-benchmarking) and interpret its metrics in [Clustering and Label Transfer Metrics](20-clustering-and-label-transfer-metrics); select checkpoints per tissue/species from [Model Zoo and Pretrained Checkpoints](3-model-zoo-and-pretrained-checkpoints); and contextualize these biological results against other foundation models in [Comparison with Alternative Foundation Models](23-comparison-with-alternative-foundation-models).
Sources: [01_zeroshot_inference.ipynb](/tutorials/01_zeroshot_inference.ipynb#L5-L12), [02_ft_inference.ipynb](/tutorials/02_ft_inference.ipynb#L5-L12)