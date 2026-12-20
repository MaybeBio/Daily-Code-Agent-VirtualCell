

![Helical Logo](https://github.com/helicalAI/helical/blob/release/docs/assets/logo_and_text_v2.png?raw=true)

Helical is an open-source Python framework that gives you a **unified interface to state-of-the-art Bio Foundation Models** across genomics, transcriptomics, and single-cell modalities — from model access to fine-tuning and in-silico experimentation. This Quick Start page takes you from zero to your **first generated embeddings** in under ten minutes: you will install the package, load a public single-cell dataset, run a pre-trained model, and inspect the embedding output — all without writing any model-specific preprocessing code. Everything shown here is verified directly against the repository's own tutorial notebook and runnable example scripts. For the conceptual background, start with [Overview](1-overview); this page is the hands-on companion.

Sources: [README.md](/README.md#L16-L30), [README.md](/README.md#L200-L208)

## Prerequisites and Installation

Helical requires **Python 3.12** — the package metadata pins `requires-python = ">=3.12,<3.13"`. The recommended setup is a clean conda environment followed by a single pip install, which pulls in all core dependencies (PyTorch 2.10, `anndata`, `transformers`, `scanpy`, and more) automatically:

```bash
conda create --name helical-package python=3.12.13
conda activate helical-package
pip install helical
```

If your architecture does not receive a CUDA-compiled PyTorch wheel automatically, install Helical with GPU support explicitly by pointing pip at the PyTorch CUDA index (replacing `XXX` with your CUDA version, e.g. `130` for CUDA 13.0). Optional extras exist for specific models: `pip install helical[mamba-ssm]` for Mamba-based architectures (Helix-mRNA, Mamba2-mRNA, Caduceus), `pip install helical[tahoe]` for Tahoe-x1, and `pip install helical[evo-2]` for Evo 2 — these are covered in depth on the [Installation and GPU Setup](3-installation-and-gpu-setup) page.

```python
# Verify your installation
import helical
from helical.models.geneformer import Geneformer, GeneformerConfig
print("Helical installed successfully")
```

Sources: [pyproject.toml](/pyproject.toml#L8-L12), [pyproject.toml](/pyproject.toml#L20-L46), [README.md](/README.md#L60-L77), [README.md](/README.md#L98-L128)

## Your First Embeddings in Five Steps

The fastest path to results uses **Geneformer** (a single-cell RNA foundation model) applied to the public `yolksac_human` dataset from Helical's Hugging Face hub. The script below is the complete, runnable quick start — each numbered step maps to one method call. On a free-tier Colab GPU this runs in a few minutes, most of which is the one-time model weight download:

```python
# Step 0 — Load example data as an AnnData object
from datasets import load_dataset
from helical.utils import get_anndata_from_hf_dataset
import torch

dataset = load_dataset(
    "helical-ai/yolksac_human",
    split="train[:10%]",
    trust_remote_code=True,
    download_mode="reuse_cache_if_exists",
)
ann_data = get_anndata_from_hf_dataset(dataset)   # → AnnData (2534 cells × 37318 genes)

# Step 1 — Configure the model
from helical.models.geneformer import Geneformer, GeneformerConfig

device = "cuda" if torch.cuda.is_available() else "cpu"
model_config = GeneformerConfig(batch_size=10, device=device)

# Step 2 — Instantiate the model (weights download automatically on first use)
geneformer = Geneformer(configurer=model_config)

# Step 3 — Preprocess the data (model-specific pipeline, handled for you)
processed = geneformer.process_data(ann_data[:100], gene_names="gene_name")

# Step 4 — Generate embeddings
embeddings = geneformer.get_embeddings(processed)
print(embeddings.shape)   # → (100, 512): 100 cells, 512-dimensional embeddings
```

> [!TIP]
> The very first `Geneformer(...)` call downloads all model weights and supporting files automatically — there is no manual checkpoint step. First-time runs are slow only because of this download; subsequent runs reuse the cached weights.

Sources: [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L33-L90), [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L131-L200), [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L200-L232), [run_geneformer.py](/examples/run_models/run_geneformer.py#L17-L36)

## The Workflow at a Glance

Every Helical model, regardless of modality, follows the same **four-stage contract**: configure → load → process → embed. `process_data` always converts your raw input into a Hugging Face `Dataset` that the model understands, and `get_embeddings` always returns a NumPy array of dense vectors. This uniformity is deliberate — it means benchmarking a second model against your data requires changing only the import lines, never the pipeline logic:

```mermaid
flowchart LR
    A["Raw input<br/>AnnData / DNA strings"] --> B["ModelConfig<br/>(batch_size, device, ...)"]
    B --> C["Model(configurer=cfg)<br/>auto-downloads weights"]
    C --> D["model.process_data(input)<br/>→ HF Dataset"]
    D --> E["model.get_embeddings(dataset)<br/>→ numpy ndarray"]
    E --> F["Downstream tasks<br/>UMAP · annotation · fine-tuning"]
```

| Step | Method | Input | Output | Who does the work |
|------|--------|-------|--------|-------------------|
| 1. Configure | `XxxConfig(batch_size=..., device=...)` | Options | Config object | You |
| 2. Load | `Xxx(configurer=config)` | Config | Ready model | Helical (auto-download) |
| 3. Process | `model.process_data(x)` | `AnnData` or sequence list | HF `Dataset` | Helical (preprocessing) |
| 4. Embed | `model.get_embeddings(dataset)` | HF `Dataset` | `numpy.ndarray` | Helical (GPU inference) |

Sources: [base_models.py](/helical/models/base_models.py#L22-L25), [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L131-L232)

## Anatomy of the Unified API

The four-step contract is enforced at the type level. Every foundation model in Helical implements the `BaseModelProtocol`, which declares exactly the two methods you used above — `process_data(x: AnnData) -> Dataset` and `get_embeddings(dataset: Dataset) -> ndarray`. Concrete models inherit from the `HelicalBaseFoundationModel` abstract class, which adds modality-specific validation mixins: `HelicalRNAModel` checks that your AnnData contains the required gene-name column and integer raw counts, while `HelicalDNAModel` validates that sequences contain only valid characters (`ACTGN`). This is why validation errors surface immediately at `process_data` time rather than deep inside GPU inference:

```mermaid
classDiagram
    class BaseModelProtocol {
        +process_data(x: AnnData) Dataset
        +get_embeddings(dataset: Dataset) ndarray
    }
    class HelicalBaseFoundationModel {
        <<abstract>>
    }
    class HelicalRNAModel {
        +ensure_rna_data_validity()
    }
    class HelicalDNAModel {
        +get_valid_dna_sequence()
    }
    class Geneformer
    class ScGPT
    class HyenaDNA
    HelicalBaseFoundationModel --|> BaseModelProtocol : implements
    HelicalRNAModel --|> HelicalBaseFoundationModel
    HelicalDNAModel --|> HelicalBaseFoundationModel
    Geneformer --|> HelicalRNAModel
    ScGPT --|> HelicalRNAModel
    HyenaDNA --|> HelicalDNAModel
```

The full inheritance details, configuration system, and data pipeline internals are documented in [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) and [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings) — as a beginner, you do not need them to be productive, but they explain *why* the code above never mentions tokenizers, vocabularies, or padding.

Sources: [base_models.py](/helical/models/base_models.py#L22-L25), [base_models.py](/helical/models/base_models.py#L28-L45), [base_models.py](/helical/models/base_models.py#L66-L89), [base_models.py](/helical/models/base_models.py#L138-L152)

## The Same Pattern Across Modalities

Swapping models is an exercise in changing imports. The repository currently ships RNA models (Geneformer, scGPT, UCE, TranscriptFormer, Tahoe-x1, Helix-mRNA, Mamba2-mRNA, Cell2Sentence) and DNA sequence models (HyenaDNA, Caduceus, Evo 2), each with a matching `Config` class. The comparison below shows how identical the calling pattern is — note that DNA models consume a plain list of nucleotide strings instead of AnnData, and the same two-step `process_data → get_embeddings` flow applies:

```python
from helical.models.hyena_dna import HyenaDNA, HyenaDNAConfig

hyena_config = HyenaDNAConfig(**{"preset": "hyenadna-tiny-1k-seqlen"})
model = HyenaDNA(configurer=hyena_config)

sequence = ["A", "CC", "TTTT", "ACGTN", "ACGT"]
dataset = model.process_data(sequence)          # same contract, DNA input
embeddings = model.get_embeddings(dataset)
print(embeddings.shape)
```

| Model | Modality | Import (Config) | Input type | Typical first use |
|-------|----------|-----------------|-----------|-------------------|
| Geneformer | scRNA | `helical.models.geneformer` (`GeneformerConfig`) | `AnnData` (raw counts) | Cell embeddings, shown above |
| scGPT | scRNA | `helical.models.scgpt` (`ScGPTConfig`) | `AnnData` | Cell-type annotation |
| UCE | scRNA | `helical.models.uce` (`UCEConfig`) | `AnnData` | Reference mapping |
| TranscriptFormer | scRNA | `helical.models.transcriptformer` (`TranscriptFormerConfig`) | `AnnData` | Cross-species embeddings |
| Tahoe-x1 | scRNA | `helical.models.tahoe` (`TahoeConfig`) | `AnnData` | Cell + gene embeddings |
| Helix-mRNA | mRNA | `helical.models.helix_mrna` (`HelixmRNAConfig`) | sequence list | mRNA therapy design |
| HyenaDNA | DNA | `helical.models.hyena_dna` (`HyenaDNAConfig`) | sequence list | Genomic sequence probing |

> [!TIP]
> Not sure which model fits your task? Compare candidates with the same input data using the identical script — only the first two lines change. The full decision matrix (model size, modality, output types, license) lives on the [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide) page.

Sources: [README.md](/README.md#L155-L165), [run_hyena_dna.py](/examples/run_models/run_hyena_dna.py#L7-L19), [run_geneformer.py](/examples/run_models/run_geneformer.py#L7-L15)

## Visualizing Your Embeddings

Because `get_embeddings` returns a plain NumPy array, any standard analysis stack plugs in directly. The official tutorial projects the 512-dimensional Geneformer output to 2D with UMAP and colors points by cell-type labels — a one-cell sanity check that biologically similar cells cluster together:

```python
import umap, seaborn as sns, pandas as pd, matplotlib.pyplot as plt

reducer = umap.UMAP(min_dist=0.1, n_components=2, n_neighbors=4)
mapper = reducer.fit(embeddings)

plot_df = pd.DataFrame(mapper.embedding_, columns=["px", "py"])
plot_df["Cell Type"] = labels[:100]

sns.scatterplot(data=plot_df, x="px", y="py", hue="Cell Type", palette="pastel")
plt.title("UMAP of Reference Data")
plt.show()
```

Sources: [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L233-L300)

## First-Run Troubleshooting

Beginners hit a small, well-defined set of issues. Each maps to a validation guard built into the framework, so failures are early and explicit rather than silent:

| Symptom | Cause | Fix |
|---------|-------|-----|
| Torch not CUDA-compiled / GPU unused | Default pip wheel lacks your CUDA build | `pip install helical --extra-index-url https://download.pytorch.org/whl/cuXXX` |
| `KeyError: Data must have the provided key 'gene_name' in its 'var' section` | AnnData missing the gene-symbol column | Pass the correct column, e.g. `process_data(adata, gene_names="your_column")` |
| `ValueError: The data in X must be integers` | Model expects raw integer counts, not normalized values | Provide raw counts, or set the config's `use_raw_counts` appropriately |
| Invalid characters error on DNA input | Sequence contains characters outside `ACTGN` | Clean sequences; `N` is allowed, other letters are not |
| First model load is slow | One-time weight download (auto-cached afterwards) | Expected behavior — no action needed |
| Flash-Attention build failure | CUDA/toolchain mismatch | See [Attention Backends and GPU Acceleration](20-attention-backends-and-gpu-acceleration) |

Sources: [base_models.py](/helical/models/base_models.py#L66-L89), [base_models.py](/helical/models/base_models.py#L138-L152), [README.md](/README.md#L73-L96)

## Where to Go Next

You have completed the minimal loop: install → load data → process → embed. The repository layout below shows where everything you just used lives, so you can navigate the codebase with confidence:

```
helical/
├── models/                 ← every foundation model + its Config class
│   ├── base_models.py      ← the unified contract you just used
│   ├── geneformer/         ← models you imported in this guide
│   ├── hyena_dna/
│   └── fine_tune/          ← fine-tuning heads & framework
├── utils/
│   ├── downloader.py       ← automatic weight download & caching
│   └── converter.py        ← get_anndata_from_hf_dataset lives here
examples/
├── notebooks/              ← Quick-Start-Tutorial.ipynb + task notebooks
└── run_models/             ← one runnable script per model
```

Recommended reading progression from here:

1. **Deepen the setup** — [Installation and GPU Setup](3-installation-and-gpu-setup) for CUDA, flash-attention, and Mamba-SSM specifics.
2. **Choose your model deliberately** — [Model Catalog and Selection Guide](4-model-catalog-and-selection-guide) compares all foundation models in the table above.
3. **Run real applications** — [Hands-On Tutorial Notebooks](5-hands-on-tutorial-notebooks) walks through the Colab-ready notebooks, starting with the official [Quick-Start-Tutorial.ipynb](/examples/notebooks/Quick-Start-Tutorial.ipynb#L1-L20).
4. **Understand the machinery** — [Base Model Contract and Hierarchy](7-base-model-contract-and-hierarchy) and [Data Pipeline: AnnData to Embeddings](8-data-pipeline-anndata-to-embeddings) explain the abstractions this page treated as magic.
5. **Go beyond embeddings** — [Fine-Tuning Heads](11-fine-tuning-heads) when zero-shot embeddings are not enough for your task.
