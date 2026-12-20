

This page is your guided entry point into the runnable tutorial notebooks shipped with Helical. Instead of reading about the API, you will execute it: every notebook is a self-contained Jupyter notebook that loads a real dataset, instantiates a Bio Foundation Model, and produces embeddings or predictions. Below you will find the full catalog of the 13 notebooks, the common execution pattern they all share, a recommended learning path for beginners, and practical guidance for running them on Google Colab or locally.

![Helical](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

## Where the Notebooks Live and How They Are Served

The notebooks exist in two mirrored locations with identical filenames. The **canonical, runnable versions** live in `examples/notebooks/`, and each begins with an "Open In Colab" badge pointing at that folder — for example, the Quick Start Tutorial badge targets `examples/notebooks/Quick-Start-Tutorial.ipynb` on the repository's main branch. The **documentation site** serves its own copies from `docs/notebooks/`: the MkDocs navigation under "Example Notebooks" lists nine of them (`Quick-Start-Tutorial`, `Helix-mRNA`, `Cell-Type-Annotation`, `Cell-Type-Classification-Fine-Tuning`, `Geneformer-vs-TranscriptFormer`, `Hyena-DNA-Inference`, `HyenaDNA-Fine-Tuning`, `Cell-Gene-Cls-embedding-generation`, `Evo-2`), and the `mkdocs-jupyter` plugin renders the `.ipynb` files directly as documentation pages on [helical.readthedocs.io](https://helical.readthedocs.io/). The remaining four notebooks (`Cell2Sen-Tutorial`, `Tahoe-x1-Tutorial`, `Geneformer-Series-Comparison`, `Genegpt-sample-run`) are newer additions announced in the repository's "What's new?" section and are runnable from `examples/notebooks/` even though they are not yet wired into the docs navigation.

The surrounding `examples/` folder has a deliberate split: `run_models/` contains minimal Python scripts proving that every model shares one uniform calling convention, while `notebooks/` builds on that convention to demonstrate complete use cases — the README explicitly frames the notebooks as "use case examples" and highlights Cell-Type-Annotation as the flagship step-by-step walkthrough.

```
examples/
├── README.md                 # explains the uniform API + notebook purpose
├── run_models/               # minimal, model-per-file scripts
│   ├── run_geneformer.py
│   ├── run_scgpt.py
│   └── ... (one script per model)
└── notebooks/                # 13 end-to-end tutorials (mirrored in docs/notebooks/)
    ├── Quick-Start-Tutorial.ipynb
    ├── Cell-Type-Annotation.ipynb
    └── ...
docs/
└── notebooks/                # same 13 notebooks, rendered by mkdocs-jupyter
```

Sources: [mkdocs.yml](mkdocs.yml#L76-L87), [mkdocs.yml](mkdocs.yml#L103-L109), [examples/README.md](examples/README.md#L1-L27), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L3-L10), [README.md](README.md#L57-L79)

## The Full Notebook Catalog

Every notebook teaches a specific slice of the Helical workflow. The table below maps each notebook to the models it uses and the task it demonstrates, so you can jump directly to what matches your goal. Notebooks marked **Beginner** assume no prior Helical knowledge; **Intermediate** ones combine models, fine-tuning, or benchmarking logic.

| Notebook | Model(s) | What You Will Learn | Level |
|---|---|---|---|
| Quick-Start-Tutorial | Geneformer (others optional) | Full loop: dataset → `process_data` → `get_embeddings` → UMAP plot | Beginner |
| Cell-Type-Annotation | scGPT, Geneformer | Train a small neural network on embeddings to predict cell types | Beginner |
| Geneformer-vs-TranscriptFormer | Geneformer, TranscriptFormer | Standardized benchmarking of two RNA models for cell-type classification | Beginner |
| Cell-Type-Classification-Fine-Tuning | GeneformerFineTuningModel, scGPTFineTuningModel | Native fine-tuning heads with confusion matrices and classification reports | Intermediate |
| Cell-Gene-Cls-embedding-generation | scGPT | The different embedding modes available for single-cell RNA models | Intermediate |
| Geneformer-Series-Comparison | Geneformer (multiple sizes) | Zero-shot scaling study on SciPlex 2 drug perturbations | Intermediate |
| Cell2Sen-Tutorial | Cell2Sen (Gemma 2-2b backend) | Embeddings and perturbed gene profile generation | Intermediate |
| Tahoe-x1-Tutorial | Tahoe-x1 | Cell *and* gene embeddings, UMAP, attention-weight extraction | Intermediate |
| Genegpt-sample-run | GenePT | Running the LLM-backed GenePT embedding model | Intermediate |
| Helix-mRNA | Helix-mRNA | mRNA embeddings plus fine-tuning; requires the `mamba-ssm` extra | Intermediate |
| Hyena-DNA-Inference | HyenaDNA | DNA sequence embeddings feeding a classifier for nucleotide transformer tasks | Beginner |
| HyenaDNA-Fine-Tuning | HyenaDNA | Fine-tuning on binary classification of cis-regulatory elements | Intermediate |
| Evo-2 | Evo 2, Helix-mRNA | Zero-shot mRNA downstream task (mRFP expression); special hardware/install constraints | Advanced |

A structural observation worth internalizing: the catalog deliberately spans all three data modalities supported by Helical — **single-cell RNA** (Geneformer, scGPT, TranscriptFormer, UCE-class models), **RNA sequence** (Helix-mRNA), and **DNA sequence** (HyenaDNA, Evo 2) — so completing the tutorials gives you hands-on coverage of the entire model surface described in the [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide).

Sources: [examples/notebooks/Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L1-L332), [Cell-Type-Annotation.ipynb](examples/notebooks/Cell-Type-Annotation.ipynb#L1-L90), [Cell-Type-Classification-Fine-Tuning.ipynb](examples/notebooks/Cell-Type-Classification-Fine-Tuning.ipynb#L1-L60), [Geneformer-vs-TranscriptFormer.ipynb](examples/notebooks/Geneformer-vs-TranscriptFormer.ipynb#L1-L60), [Geneformer-Series-Comparison.ipynb](examples/notebooks/Geneformer-Series-Comparison.ipynb#L1-L55), [Cell2Sen-Tutorial.ipynb](examples/notebooks/Cell2Sen-Tutorial.ipynb#L1-L50), [Tahoe-x1-Tutorial.ipynb](examples/notebooks/Tahoe-x1-Tutorial.ipynb#L1-L50), [Genegpt-sample-run.ipynb](examples/notebooks/Genegpt-sample-run.ipynb#L1-L55), [Helix-mRNA.ipynb](examples/notebooks/Helix-mRNA.ipynb#L1-L45), [Hyena-DNA-Inference.ipynb](examples/notebooks/Hyena-DNA-Inference.ipynb#L1-L45), [HyenaDNA-Fine-Tuning.ipynb](examples/notebooks/HyenaDNA-Fine-Tuning.ipynb#L1-L45), [Evo-2.ipynb](examples/notebooks/Evo-2.ipynb#L1-L45), [Cell-Gene-Cls-embedding-generation.ipynb](examples/notebooks/Cell-Gene-Cls-embedding-generation.ipynb#L1-L55)

## The Universal Notebook Workflow

Every inference-focused notebook follows the same five-stage skeleton, which mirrors the uniform API advertised in `examples/README.md`. Understanding this pattern once means every notebook becomes skimmable: the model name changes, the pipeline does not.

```mermaid
flowchart TD
    A[Acquire data<br/>HF dataset or .h5ad download] --> B[Convert to AnnData<br/>get_anndata_from_hf_dataset]
    B --> C[Instantiate model<br/>Model + ModelConfig]
    C --> D[process_data<br/>model-specific preprocessing]
    D --> E[get_embeddings<br/>batched GPU inference]
    E --> F[Downstream use<br/>UMAP plot / classifier head / fine-tuning]
```

The Quick Start Tutorial is the canonical demonstration of each stage. Data acquisition pulls a 10% slice of the `helical-ai/yolksac_human` HuggingFace dataset and converts it into an AnnData object (2,534 cells × 37,318 genes) via `get_anndata_from_hf_dataset` — the notebook even pauses to explain what AnnData is for newcomers. Model instantiation is two lines: `GeneformerConfig(batch_size=10, device=device)` followed by `Geneformer(configurer=model_config)`, and the notebook notes that the first call automatically downloads model weights and supporting files. Preprocessing and inference are then literally one call each — `geneformer.process_data(ann_data, gene_names="gene_name")` and `geneformer.get_embeddings(dataset)` — producing a `(100, 512)` embedding matrix that the final cell visualizes as a UMAP scatter plot colored by cell type. The tutorial also shows how to discover all installed models programmatically by iterating over `helical.models` with `pkgutil`, so you never have to guess what is available.

For downstream-task notebooks, stages A–E are identical and only stage F differs. In Cell-Type-Annotation, embeddings from scGPT (and separately Geneformer) feed a small PyTorch neural network whose training "greatly reduces time and complexity" compared to fine-tuning the whole foundation model. In Hyena-DNA-Inference, the same embedding-then-classify pattern is applied to nucleotide sequences and works for any of the 18 nucleotide transformer downstream tasks. The fine-tuning notebooks replace stage F with the `*FineTuningModel` classes (e.g., `GeneformerFineTuningModel`, `scGPTFineTuningModel`), which are covered in depth in [Fine-Tuning Heads](11-fine-tuning-heads).

Sources: [examples/README.md](examples/README.md#L3-L16), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L33-L55), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L118-L133), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L155-L192), [Cell-Type-Annotation.ipynb](examples/notebooks/Cell-Type-Annotation.ipynb#L3-L10), [Hyena-DNA-Inference.ipynb](examples/notebooks/Hyena-DNA-Inference.ipynb#L3-L10)

## Recommended Learning Path for Beginners

If you are new to Helical, the notebooks are best consumed in a deliberate order that builds one capability on top of the previous. The path below moves from environment readiness to inference, then to model comparison, and finally to fine-tuning — matching the conceptual progression of the wider documentation catalog.

1. **Prepare the ground first.** Skim [Installation and GPU Setup](3-installation-and-gpu-setup) so you know how `pip install helical`, the CUDA-enabled PyTorch variant, the optional `helical[mamba-ssm]` extra, and Flash Attention fit together. The root README documents all of these variants, and two notebooks (Helix-mRNA, Evo-2) depend on them directly.
2. **Run Quick-Start-Tutorial end to end.** This is the highest-value first notebook: it teaches the dataset-loading utility, the two-call inference API, and UMAP visualization in under ten cells. Every later notebook reuses these exact patterns.
3. **Add a second modality.** Run Hyena-DNA-Inference to see that the same workflow handles DNA sequences, not just single-cell expression matrices — this solidifies the "uniform interface" mental model.
4. **Compare models on one task.** Geneformer-vs-TranscriptFormer shows how Helical turns "which model should I use?" into a measurable experiment, evaluating two leading RNA foundation models on a labelled cell-type dataset.
5. **Move to fine-tuning.** Cell-Type-Classification-Fine-Tuning and HyenaDNA-Fine-Tuning introduce the `*FineTuningModel` layer; pair them with the conceptual coverage in [Fine-Tuning Heads](11-fine-tuning-heads) and [Fine-Tuning Model Composition](12-fine-tuning-model-composition).
6. **Explore the frontier models last.** Cell2Sen-Tutorial, Tahoe-x1-Tutorial, Geneformer-Series-Comparison, and Evo-2 involve larger downloads, extra dependencies, or longer runtimes — tackle them once the core workflow is muscle memory. After Evo-2's hardware notes make sense, the architecture context in [Architecture Overview](6-architecture-overview) and the downstream usage ideas in [Downstream Task Applications](23-downstream-task-applications) are natural next reads.

> [!TIP]
> The Colab badges are the fastest route for beginners: click one, select a free GPU runtime, and the notebook runs without any local installation. But read each badge's target carefully — they point at the `main` branch's `examples/notebooks/` copy, so behavior can drift slightly ahead of the `release` branch you may have installed locally.

Sources: [README.md](README.md#L79-L120), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L3-L10), [Geneformer-vs-TranscriptFormer.ipynb](examples/notebooks/Geneformer-vs-TranscriptFormer.ipynb#L7-L17), [Hyena-DNA-Inference.ipynb](examples/notebooks/Hyena-DNA-Inference.ipynb#L3-L10)

## Running the Notebooks: Setup and Troubleshooting

Running locally follows the same installation contract as the package itself. The standard sequence is creating a Python environment (the README recommends conda with Python 3.12), installing `pip install helical`, and opening any notebook from `examples/notebooks/` in Jupyter. All notebooks begin with a commented-out `# !pip install helical` cell — uncomment it if you are on Colab, skip it in a prepared local environment. Notebooks that need extra acceleration call it out in their first cells: Helix-mRNA instructs `pip install --upgrade helical[mamba-ssm]` on compatible CUDA hardware (and to drop the extra on Colab), while Evo-2 requires a separate installation path documented in `helical/models/evo_2/README.md` via the `[evo-2]` extra of `pyproject.toml`. Dataset access needs no manual work for most notebooks: the Quick Start flow streams from HuggingFace with `reuse_cache_if_exists`, and Cell2Sen-Tutorial demonstrates the explicit alternative using Helical's `Downloader` utility to fetch the 553 MB yolksac `.h5ad` file.

| Problem | Where It Appears | Fix |
|---|---|---|
| Torch installed without CUDA support | Any notebook on a local GPU box | Install per README: `pip install helical --extra-index-url https://download.pytorch.org/whl/cuXXX` with your CUDA version |
| `flash_attn is not installed` warning | scGPT-based notebooks | Optional; run `pip install flash-attn --no-build-isolation` ensuring PyTorch and system CUDA versions match |
| mamba-ssm / causal-conv1d build errors | Helix-mRNA notebook | Only install `helical[mamba-ssm]` on CUDA devices that support it; on Colab, remove the extra as the notebook advises |
| Evo-2 fails to launch | Evo-2 notebook | Verify NVIDIA GPU compute capability ≥ 8.9, x86_64 system, Ubuntu 22.04.5 LTS, and the separate `[evo-2]` installation |
| Large first-cell delay | Any first model instantiation | Expected: Helical auto-downloads model weights and supporting files on first use; subsequent runs hit the cache |
| Notebooks missing from the docs sidebar | docs site navigation | Only 9 of 13 are wired into mkdocs nav; the other 4 are runnable directly from `examples/notebooks/` |

> [!TIP]
> Model instantiation is idempotent thanks to the caching layer — if a notebook seems to hang on the first Geneformer or scGPT cell, it is downloading weights, not frozen. The download-and-cache mechanics behind this are detailed in [Weight Downloading and Caching](10-weight-downloading-and-caching).

Sources: [README.md](README.md#L88-L120), [Helix-mRNA.ipynb](examples/notebooks/Helix-mRNA.ipynb#L10-L20), [Evo-2.ipynb](examples/notebooks/Evo-2.ipynb#L5-L22), [Cell2Sen-Tutorial.ipynb](examples/notebooks/Cell2Sen-Tutorial.ipynb#L13-L28), [Quick-Start-Tutorial.ipynb](examples/notebooks/Quick-Start-Tutorial.ipynb#L118-L127), [Cell-Gene-Cls-embedding-generation.ipynb](examples/notebooks/Cell-Gene-Cls-embedding-generation.ipynb#L25-L34)

## Connecting the Notebooks to the Rest of the Documentation

The notebooks are the practical complement to the conceptual pages of this catalog, and the mapping is one-to-one in most cases. The data-handling code you typed in Quick-Start (`load_dataset` → `get_anndata_from_hf_dataset` → `process_data`) is formally explained in [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings), with the AnnData/HuggingFace conversion mechanics in [AnnData and HuggingFace Interoperability](18-anndata-and-huggingface-interoperability). The `GeneformerConfig(batch_size=10, device=device)` pattern generalizes into the configuration system described in [Model Configuration System](9-model-configuration-system), and the fact that swapping `Geneformer` for `scGPT` requires no other code changes is the design contract formalized in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy). When you finish the fine-tuning notebooks and want to go deeper, [Training, Saving and Checkpoint Loading](13-training-saving-and-checkpoint-loading) extends what `HyenaDNA-Fine-Tuning` demonstrates, and the cell-type classification tasks reappear as case studies in [Downstream Task Applications](23-downstream-task-applications). If your end goal is contributing rather than consuming, the uniform notebook structure doubles as a template when following [Adding a New Model](21-adding-a-new-model).
