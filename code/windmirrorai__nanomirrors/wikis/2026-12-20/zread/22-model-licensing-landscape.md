
![nanomirrors](https://github.com/windmirrorai/nanomirrors/blob/main/assets/nanomirrors.png?raw=true)

# Model Licensing Landscape

nanomirrors ships clean-room reimplementations of several single-cell foundation models under one roof — and that architectural convenience creates a licensing situation beginners frequently misread: **one repository, two distinct licensing layers**. This page maps the full landscape: which parts of nanomirrors are governed by its own Apache-2.0 license, which artifacts (weights, tokenizers, datasets) inherit terms from their original providers, and what you must do before using any model commercially. This is an engineering-oriented summary, not legal advice.

Sources: [README.md](README.md#L238-L242), [NOTICE](NOTICE#L1-L27)

## The Two-Layer Licensing Model

The single most important concept on this page is the deliberate separation between the **code layer** and the **artifact layer**. The nanomirrors Python source — every model implementation, encoder, trainer, and data loader you read in `src/nanomirrors/` — is released under the Apache License 2.0, Copyright 2026 WindMirror Authors. The `NOTICE` file then draws an explicit boundary: Apache-2.0 "does not automatically apply to third-party assets used with nanomirrors, including pretrained model weights, checkpoints, datasets, tokenizers, vocabularies, or other artifacts obtained from external providers." Each wrapped model's pretrained weights instead "inherit the license of the original model" — and those licenses can differ, including being non-commercial, while the code reading them stays permissive.

Sources: [LICENSE](LICENSE#L1-L177), [NOTICE](NOTICE#L3-L27), [README.md](README.md#L238-L242)

The reason this separation exists is architectural: nanomirrors **reimplements each model from scratch** rather than vendoring upstream code. Ownership of an architecture's expression (the code) is legally distinct from ownership of the trained parameters (the weights). The repository's own README states this plainly: "Each wrapped model's **pretrained weights and model-specific terms** inherit the license of the original model."

> [!TIP]
> The `NOTICE` file is not boilerplate here — it is load-bearing documentation. Apache-2.0 §4(d) requires distributed derivative works to carry a readable copy of NOTICE attribution notices, so if you redistribute nanomirrors (or a fork), you must preserve both `LICENSE` and `NOTICE` verbatim.

```mermaid
graph TB
    subgraph CODE["Code Layer — Apache-2.0"]
        SRC["nanomirrors source<br/>src/nanomirrors/*"]
        LIC["LICENSE + NOTICE<br/>(must be preserved on redistribution)"]
    end

    subgraph ARTIFACTS["Artifact Layer — provider-specific licenses"]
        W1["scGPT weights<br/>paradoxdan/nano-scGPT (HF Hub)"]
        W2["Geneformer weights<br/>ctheodoris/Geneformer (HF Hub)"]
        W3["State weights<br/>(none yet — trained from scratch)"]
        TOK["Tokenizers / vocabularies<br/>downloaded from HF Hub"]
        DS["Datasets<br/>windmirror/perturb_datasets (HF Hub)"]
    end

    UP1["bowang-lab/scGPT<br/>(original scGPT license)"]
    UP2["ctheodoris/Geneformer<br/>(Geneformer license)"]
    UP3["ArcInstitute/state<br/>(State license)"]

    SRC -- "runtime download<br/>hf_hub_download()" --> W1 & W2 & TOK & DS
    SRC -- "from-scratch init" --> W3
    W1 -. "terms inherited from" .-> UP1
    W2 -. "terms inherited from" .-> UP2
    W3 -. "architecture reference only" .-> UP3
    LIC -.- SRC
```

Sources: [NOTICE](NOTICE#L7-L27), [README.md](README.md#L201-L205), [README.md](README.md#L240-L242)

## What Apache-2.0 Covers — and What It Doesn't

The `LICENSE` file contains the full Apache License 2.0 text (177 lines). In beginner terms, it grants you a perpetual, royalty-free license to use, modify, and redistribute the nanomirrors **software**, including commercially and in derivative works, subject to a few conditions: you must pass along a copy of the license to recipients (§4a), mark modified files with change notices (§4b), retain copyright/attribution notices (§4c), and preserve the `NOTICE` file's attributions in distributed derivatives (§4d). The license is provided "AS IS" with no warranty (§7).

What it does **not** cover is equally important. Because `NOTICE` explicitly disclaims that Apache-2.0 applies to external artifacts, downloading and running a pretrained checkpoint places you under that checkpoint's provider terms at the moment of use — the license "attaches" at runtime, not at clone time. This follows directly from the implementation: weights are fetched on demand via `huggingface_hub.hf_hub_download()` inside each model's `from_pretrained`, so nothing third-party is vendored into the repository itself.

Sources: [LICENSE](LICENSE#L1-L177), [NOTICE](NOTICE#L7-L11), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L211-L222), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L60-L65)

## Checkpoint-to-License Map

The registry resolves four public checkpoints across three model families. The table below consolidates the registry entries, the verified weight sources in the loading code, and the license references from the README — the authoritative terms always live at the linked upstream repositories.

| Checkpoint identifier | Model family | Weights source (verified in code) | Weights currently loaded? | License reference (README) |
|---|---|---|---|---|
| `"scGPT_human"` | `scgpt` | HF Hub: `paradoxdan/nano-scGPT` (`model.safetensors`) | ✅ Yes | [bowang-lab/scGPT](https://github.com/bowang-lab/scGPT) |
| `"Geneformer-V2-104M"` | `geneformer` | HF Hub: `ctheodoris/Geneformer` (`{model_name}/model.safetensors`) | ✅ Yes | [ctheodoris/Geneformer](https://huggingface.co/ctheodoris/Geneformer) |
| `"Geneformer-V1-10M"` | `geneformer` | HF Hub: `ctheodoris/Geneformer` (`{model_name}/model.safetensors`) | ✅ Yes | [ctheodoris/Geneformer](https://huggingface.co/ctheodoris/Geneformer) |
| `"State"` | `state` | None — `from_pretrained` initializes randomly | ❌ Trains from scratch | [ArcInstitute/state](https://github.com/ArcInstitute/state) |

Sources: [registry.py](src/nanomirrors/auto/registry.py#L18-L30), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L212-L222), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L60-L65), [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L209-L229), [README.md](README.md#L201-L205)

Two details in this table deserve attention. First, the scGPT checkpoint is downloaded from `paradoxdan/nano-scGPT` — a converted, "nano" packaged artifact — but the README's licensing table points you to the **original** bowang-lab/scGPT repository for the governing terms, consistent with the NOTICE principle that converted weights remain subject to their upstream model's conditions. Second, the `"State"` checkpoint currently carries **no weight-licensing burden at all**: its `from_pretrained` only builds a fresh `StateConfig` and initializes parameters, printing "No pretrained weights are loaded," with pretrained state-embedding weights explicitly noted as "not yet supported."

> [!TIP]
> The scGPT and Geneformer perturbation-response variants (`*ForPerturbationResponsePrediction`) load the licensed base weights but add **randomly initialized** decoder/delta heads written as original nanomirrors code. That means the head parameters you train are yours under Apache-2.0 — but the frozen or fine-tuned base transformer beneath them stays under the upstream model's terms.

Sources: [modeling_state.py](src/nanomirrors/models/state/modeling_state.py#L210-L227), [modeling_scgpt.py](src/nanomirrors/models/scgpt/modeling_scgpt.py#L277-L287), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L100-L111)

## Third-Party Assets Beyond Weights: Tokenizers and Datasets

The NOTICE's boundary covers more than model weights. Two other asset classes flow through the same runtime-download pattern and are equally subject to their providers' terms:

**Tokenizer artifacts.** Each input encoder fetches its vocabulary assets from the Hugging Face Hub at construction time. The Geneformer encoder's tokenizer is built from four dictionaries — the gene-token vocab, gene-median expression values, Ensembl ID mappings, and gene-symbol-to-Ensembl maps (`GeneformerTokenizer.__init__`); the scGPT tokenizer wraps a gene-symbol-to-ID vocab consumed during sequence alignment. Since `GeneformerInputEncoder.from_pretrained` instantiates this tokenizer via Hub downloads, vocabularies are third-party artifacts in the NOTICE's sense — a checkpoint can be license-clean while its vocabulary carries separate restrictions.

Sources: [NOTICE](NOTICE#L8-L10), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L22-L40), [input_encoding_geneformer.py](src/nanomirrors/models/geneformer/input_encoding_geneformer.py#L449-L475), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L27-L39), [input_encoding_scgpt.py](src/nanomirrors/models/scgpt/input_encoding_scgpt.py#L50-L56)

**Perturbation datasets.** The data layer downloads preprocessed `.h5ad` files from the `windmirror/perturb_datasets` Hub repository: `adamson2016`, `arc_replogle_nadig`, and `norman2019`. These are processed derivatives of published perturbation studies, and `NOTICE` explicitly lists "datasets" among the assets for which "users are responsible for reviewing and complying with the applicable license." If you publish results trained on these datasets, you inherit the citation obligations of the underlying studies in addition to any dataset terms.

Sources: [NOTICE](NOTICE#L15-L17), [data/load.py](src/nanomirrors/data/load.py#L4-L11), [data/load.py](src/nanomirrors/data/load.py#L25-L32)

## Practical Compliance Checklist

`NOTICE` enumerates the exact actions that trigger your review obligation: "download, load, convert, evaluate, fine-tune, or redistribute." Combined with the README's directive to "check the table above before using a model commercially," this translates into a repeatable checklist:

| Your action | What the repo requires | Governing source |
|---|---|---|
| Clone / read / modify the code | Keep `LICENSE`; mark modified files; preserve `NOTICE` on redistribution | [LICENSE](LICENSE#L1-L177) §4, [NOTICE](NOTICE#L20-L23) |
| First `from_pretrained` call (weights download) | Review the weights license at the provider's repository before commercial use | [README.md](README.md#L242), [README.md](README.md#L201-L205) |
| Fine-tuning on Hub datasets | Review dataset terms; cite the original study | [NOTICE](NOTICE#L15-L17), [data/load.py](src/nanomirrors/data/load.py#L4-L11) |
| Publishing any results | Cite nanomirrors **and** "the original paper for each model you use" | [README.md](README.md#L244-L255) |
| Redistributing weights or converted checkpoints | Comply with the original model's redistribution terms — the NOTICE's own example warns weights may be non-commercial even when code is permissive | [NOTICE](NOTICE#L13-L15) |

The citation section in the README provides a ready-to-use BibTeX entry for nanomirrors itself (authors Danqi Liao and Ann Yu, 2026), and the model-by-model paper links (Cui et al., 2024 for scGPT; Theodoris et al., 2023 for Geneformer; the State paper) live in the same references table — so academic attribution is a copy-paste operation once you've picked your model.

Sources: [NOTICE](NOTICE#L17-L19), [README.md](README.md#L201-L205), [README.md](README.md#L244-L255)

## Summary: The One Rule to Remember

If you retain only one mental model from this page, make it this flow: cloning the repo licenses you under **Apache-2.0**; the first time your code calls `AutoModel.from_pretrained(...)`, `hf_hub_download()` pulls a third-party artifact across the NOTICE boundary, and **that artifact's provider license becomes binding for your use**. Code and weights are separate licensing universes that happen to meet at a single function call.

```mermaid
sequenceDiagram
    participant You as Your code
    participant Auto as AutoModel / AutoTrainer
    participant Hub as Hugging Face Hub
    participant Terms as Provider license terms

    You->>Auto: from_pretrained("Geneformer-V2-104M")
    Auto->>Hub: hf_hub_download(ctheodoris/Geneformer, model.safetensors)
    Hub-->>Auto: weights downloaded to local cache
    Note over You,Terms: From this point, Geneformer's<br/>provider license governs your weights usage
    Auto->>Terms: obligations attach (commercial use? redistribution? citation?)
    You->>You: still Apache-2.0 for all nanomirrors source you run
```

Sources: [modeling_auto.py](src/nanomirrors/auto/modeling_auto.py#L5-L18), [modeling_geneformer.py](src/nanomirrors/models/geneformer/modeling_geneformer.py#L60-L65), [NOTICE](NOTICE#L7-L27)

## Where to Go Next

Understanding this landscape slots into the broader architecture story: the registry mechanism that maps checkpoint names to families is detailed in [Model Registry and Dynamic Class Resolution](7-model-registry-and-dynamic-class-resolution), while the mechanics of the runtime download path are covered in [Checkpoint Loading from Hugging Face Hub](9-checkpoint-loading-from-hugging-face-hub). For the dataset side of the asset boundary, see [Hub Dataset Loading and Caching](15-hub-dataset-loading-and-caching). If you plan to contribute a new model — which means adding a new row to the licensing table above — start with [Extending with New Models](21-extending-with-new-models), and ground yourself first in [Architecture Overview](6-architecture-overview).