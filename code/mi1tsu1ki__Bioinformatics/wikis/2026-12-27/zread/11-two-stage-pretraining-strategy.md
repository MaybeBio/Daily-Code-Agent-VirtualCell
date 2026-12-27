

This page documents the core training design of scBridge-FM: a **Stage-1 self-supervised pretraining** phase that learns gene-expression priors from unlabeled multi-organ atlases, followed by a **Stage-2 cross-platform supervised fine-tuning** phase that specializes the frozen-prior backbone into a domain-aligned cell-type classifier. The repository makes this split explicit at the module level — `train.py` opens with the docstring *"Stage-1 self-supervised pretraining and Stage-2 cross-platform alignment fine-tuning engines"* — and the entire experiment suite is architected around producing, abrating, and consuming these two checkpoint families.

Sources: [train.py](src/scbridge_fm/train.py#L1-L9), [run_experiments.py](scripts/run_experiments.py#L2-L9)

## Architectural Position: Why Two Stages

Starting from first principles: single-cell annotation suffers from severe label scarcity — cell-type labels exist only for curated reference cohorts, while raw expression measurements exist for every platform and tissue. The two-stage strategy decouples these regimes. Stage-1 extracts universal gene-gene structure from **unlabeled pan-organ corpora** (pancreas, lung, myeloid, MS cortex, PBMC 10K) using only self-supervised objectives; Stage-2 then injects labeled source-platform cells plus *unlabeled* target-platform cells to specialize the encoder for a concrete cross-platform benchmark. This is why the experiment suite trains five Stage-1 checkpoint variants *before* any supervised benchmark runs, and why every Stage-2 run records a `"use_pretrained"` flag — enabling a built-in scratch-vs-pretrained A/B ablation inside the same suite.

The prerequisite for reading the diagram below: rounded rectangles are data artifacts, dashed borders are checkpoints on disk, and the two shaded phases correspond to the two engine functions in `train.py`.

```mermaid
flowchart LR
    subgraph S1["Stage 1 — pretrain_foundation_model"]
        A["Pan-organ h5ad atlases<br/>(pancreas/lung/myeloid/MS/PBMC)"] --> B["HVG vocab +<br/>co-expression prior"]
        B --> C["Masked gene modeling +<br/>dual-view InfoNCE"]
        C --> D1[("pretrain_panorgan_base.pt")]
        C --> D2[("pretrain_panorgan_base_mgmonly.pt")]
        C --> D3[("pretrain_single_base.pt")]
        C --> D4[("pretrain_panorgan_light.pt")]
        C --> D5[("pretrain_panorgan_large.pt")]
    end
    subgraph S2["Stage 2 — finetune_cross_platform"]
        D1 -- "filtered state_dict transfer" --> E["Backbone init"]
        E --> F["Supervised CE +<br/>CORAL/MMD/DANN alignment"]
        F --> G[("scbridge_hpancreas_base.pt")]
    end
    D3 -. "scratch A/B control" .-> F
    G --> H["Benchmark metrics +<br/>scIB batch-bio trade-off"]
```

The two phases differ in every training dimension — objective, supervision, data exposure, and validation criterion — as summarized below.

| Dimension | Stage 1 — Pretraining | Stage 2 — Fine-Tuning |
|---|---|---|
| Engine function | `pretrain_foundation_model` | `finetune_cross_platform` |
| Supervision | None (self-supervised) | Source labels + unlabeled target cells |
| Objective | Masked gene reconstruction + InfoNCE | Class-balanced CE + domain alignment |
| Data | Pan-organ corpus, no labels | Benchmark train split + unlabeled target split |
| Validation | Held-out imputation PCC/RMSE | Macro-F1 on labeled validation split |
| Checkpoint payload | `"stage": "pretrain"` + gene vocab | `"stage": "finetune"` + class/batch names |
| Epochs (base tier) | 6 | 10 |

Sources: [train.py](src/scbridge_fm/train.py#L137-L145), [train.py](src/scbridge_fm/train.py#L420-L458), [run_experiments.py](scripts/run_experiments.py#L147-L341)

## Stage 1 — Self-Supervised Pretraining Engine

### Corpus and Prior Construction

Stage-1 quality is determined before the first gradient step, by three RAM-resident artifacts built in `data.py`. First, `select_hvg_vocab` ranks genes by mean-normalized dispersion pooled across organs, but **reserves up to one-fifth of the vocabulary for canonical markers** (`marker_cap = n_genes // 5`) so biologically meaningful genes survive dispersion filtering. Second, `build_pan_organ_pretrain_corpus` concatenates cell matrices from up to five atlases into a single dense corpus, emitting per-organ `organ_ids` and `organ_valid_masks` that record which genes were actually measured in each source study. Third, `compute_coexpression_prior` z-scores a capped cell sample (25,000 cells), computes a gene-gene correlation matrix, and sparsifies it to the top-K strongest co-expressed partners (K=32 for the base tier) — this becomes the static graph bias consumed by the BioGraph-ISAB attention blocks.

Sources: [data.py](src/scbridge_fm/data.py#L191-L237), [data.py](src/scbridge_fm/data.py#L240-L266), [run_experiments.py](scripts/run_experiments.py#L156-L164)

### Expressed-Biased Gene Masking

The masking strategy reflects the extreme sparsity of single-cell data: masking uniformly would waste most corruption budget on already-zero genes. `_sample_gene_mask` applies asymmetric per-element probabilities on-GPU — expressed genes (`expr > 1e-6`) are masked at `min(mask_ratio × 1.4, 0.45)` while zero genes are masked at `max(mask_ratio × 0.6, 0.08)` — so at the default `mask_ratio=0.25`, expressed genes face a 35% corruption probability versus 15% for silent ones. Two correctness guards complete the design: masks are intersected with the per-organ `valid_mask` (never asking the model to predict a gene the platform never measured), and any all-empty row receives its first measured gene to guarantee a non-degenerate loss.

Sources: [train.py](src/scbridge_fm/train.py#L50-L72)

### Composite Objective: Reconstruction + Contrastive

Each training step computes a three-term loss over two independently masked views of the same cells. The full batch passes through `forward_pretrain` with `mask1` for the primary **masked gene modeling (MGM)** term; the first half of the batch receives a second mask `mask2` producing a dropout-perturbed view whose projection embeddings feed a **symmetric NT-Xent InfoNCE** loss (temperature 0.15). The composite is `loss = 0.65 × MGM₁ + 0.35 × MGM₂ + 0.20 × InfoNCE`. Inside the MGM term itself, `masked_gene_reconstruction_loss` weights non-zero targets at 2.0× in the MSE and adds a correlation regularizer `0.15 × (1 − Pearson r)` over masked positions, forcing the decoder to recover expression *shape*, not just magnitude. The half-batch contrastive view is a deliberate throughput concession — full-batch MGM fidelity is preserved while the second encoder pass costs only half a batch.

Sources: [train.py](src/scbridge_fm/train.py#L227-L236), [losses.py](src/scbridge_fm/losses.py#L11-L45)

### Held-Out Imputation Validation and Optimization Discipline

Unlike classification tasks, Stage-1 has no labels to validate against, so the engine holds out 5–8% of cells (drawn from the primary organ when multi-organ, capped between 256 and 1,500 cells) and evaluates **masked gene imputation** each epoch: 20% of measured genes are re-masked, and the engine reports held-out Pearson r and RMSE between predictions and true expression. Optimization follows a modern LLM recipe transplanted to the single-cell domain — AdamW with `betas=(0.9, 0.95)` and weight decay 0.01, cosine annealing to 5% of peak LR, gradient accumulation with global-norm clipping at 1.0, and BF16 autocast (FP16 GradScaler fallback on pre-Adastra GPUs).

Sources: [train.py](src/scbridge_fm/train.py#L82-L113), [train.py](src/scbridge_fm/train.py#L150-L166), [train.py](src/scbridge_fm/train.py#L192-L197), [train.py](src/scbridge_fm/train.py#L274-L303)

### Measured Stage-1 Runs

The committed `experiment_summary.json` verifies four Stage-1 runs on the RTX 4060 Laptop (8GB, BF16). The contrastive ablation pair is the scientifically interesting one: adding InfoNCE to MGM lifts final imputation PCC from **0.7531 → 0.7682** (+1.5 points) at the cost of ~58% more wall-clock time (2,454s vs 1,551s) and reduced throughput (72.1 vs 114.1 cells/s), because the second encoder pass dominates the extra cost. The dataset-specific runs reveal corpus difficulty scaling: the myeloid corpus reaches PCC 0.6639 while the MS cortex corpus plateaus at 0.3940, consistent with brain-tissue expression being harder to reconstruct from a shared 1,024-gene vocabulary.

| Stage-1 Run | Corpus Cells | Genes | Epochs | Throughput | Peak VRAM | Final Imputation PCC |
|---|---|---|---|---|---|---|
| Pan-Organ Base (full) | 29,520 | 1,024 | 6 | 72.1 c/s | 2.098 GB | **0.7682** |
| Pan-Organ Base (MGM-only) | 29,520 | 1,024 | 6 | 114.1 c/s | 2.050 GB | 0.7531 |
| Pan-Organ Myeloid Base | 19,600 | 1,024 | 5 | 77.3 c/s | 2.252 GB | 0.6639 |
| Pan-Organ MS Base | 14,600 | 1,024 | 5 | 77.2 c/s | 2.252 GB | 0.3940 |

![Stage-1 pretraining curves](https://github.com/mi1tsu1ki/Bioinformatics/blob/main/outputs/figures/fig3_few_shot_and_pretrain_curves.png?raw=true)

Sources: [experiment_summary.json](outputs/summary/experiment_summary.json#L10-L89), [experiment_summary.json](outputs/summary/experiment_summary.json#L90-L169), [experiment_summary.json](outputs/summary/experiment_summary.json#L382-L427), [experiment_summary.json](outputs/summary/experiment_summary.json#L429-L474)

## Stage 2 — Cross-Platform Supervised Fine-Tuning

### Checkpoint Hand-Off: The Critical Interface

The stage boundary is a single `torch.load(...)["state_dict"]` call in the orchestration script, which extracts backbone weights from all five Stage-1 checkpoints and passes them into `finetune_cross_platform` as `pretrained_state_dict`. The transfer itself is deliberately **lossy**: the engine filters the incoming state dict, dropping any key that starts with `classifier.`, `domain_disc.`, or `coexpr_bias_padded`, and loads the remainder with `strict=False`. This is what makes a pan-organ checkpoint (trained with no classifier at all) cleanly initialize a Stage-2 model whose classifier head, domain discriminator, and per-benchmark co-expression bias buffer are freshly re-instantiated for the target benchmark's class and batch counts. The suite runs the identical configuration twice — once with `pretrained_state_dict=None` ("Scratch", lr 5e-4) and once with the pan-organ base weights (lr 3.5e-4) — so the pretraining contribution is measured as a controlled A/B, not assumed.

> [!TIP]
> The filtered `strict=False` weight transfer is the entire compatibility contract between stages. Any new module you add to `ScBridgeFM` will silently keep random init through Stage-2 hand-off unless its parameters appear in the Stage-1 checkpoint under a non-filtered prefix — verify with `params_total` in both checkpoint summaries when extending the architecture.

Sources: [run_experiments.py](scripts/run_experiments.py#L332-L397), [train.py](src/scbridge_fm/train.py#L485-L498)

### Parameter-Efficient Modes

Stage-2 exposes three `finetune_mode` options that trade adaptation capacity against hardware budget, each with a compensated learning-rate policy so effective plasticity stays comparable across modes. The `linear` mode freezes the entire backbone and unfreezes only the classifier (and domain discriminator if present) at 4× the base LR (floor 1.5e-3); the `lora` mode injects rank-8 adapters (`alpha = 2 × rank`) into the backbone at 2.5× LR (floor 8e-4); `full` trains everything at the base LR. Notably, LoRA application happens *after* pretrained weight loading, so adapters wrap an already-informed backbone rather than a random one.

| Mode | Trainable Scope | LR Policy | Notes |
|---|---|---|---|
| `full` | All parameters | `lr` as given | Reference configuration |
| `lora` | Rank-8 adapters + classifier | `max(lr × 2.5, 8e-4)` | Adapters applied post-pretrained-load |
| `linear` | Classifier + domain disc only | `max(lr × 4.0, 1.5e-3)` | Backbone fully frozen |

Sources: [train.py](src/scbridge_fm/train.py#L499-L511), [train.py](src/scbridge_fm/train.py#L459-L466)

### Domain Alignment Objective

The alignment machinery implements true **unsupervised domain adaptation**: a second DataLoader streams *unlabeled target-platform cells* alongside the labeled source batches, with the code comment explicitly stating "zero target label leakage". Each step concatenates source and target cell embeddings into one tensor with synthetic domain IDs (source=0, target=1), then applies one of three alignment losses — `coral` (multi-batch Deep CORAL matching means and covariances to the global statistics), `mmd` (multi-kernel RBF Maximum Mean Discrepancy across four bandwidths), or `dann` (adversarial domain discrimination whose gradient-reversal coefficient ramps as `min(1.0, epoch / (0.5 × total_epochs))` so the discriminator stabilizes before the adversarial signal reaches full strength). The alignment term is scaled by `align_weight=0.12` and added to a class-balanced cross-entropy with label smoothing 0.03, where class weights come from the effective-number reweighting scheme (β=0.999, sqrt-softened) that protects rare subtypes.

Sources: [train.py](src/scbridge_fm/train.py#L545-L561), [train.py](src/scbridge_fm/train.py#L586-L625), [losses.py](src/scbridge_fm/losses.py#L48-L104), [losses.py](src/scbridge_fm/losses.py#L107-L125)

### Selection, Evaluation, and Persistence

Stage-2 closes the loop with a three-tier evaluation protocol. Per-epoch, the engine tracks validation macro-F1 and snapshots a CPU clone of the best state — after the final epoch it **restores the best-F1 state**, not the last one, protecting against late-epoch alignment-driven drift. Post-training, it runs held-out cross-platform test inference, computes prediction metrics against train-set class frequencies, and additionally evaluates scIB-style batch/bio trade-off metrics on pooled validation+test embeddings — including a fallback that synthesizes source-vs-target domain labels when the dataset's batch annotation collapses to a single value. Every Stage-2 result dict carries `"use_pretrained": true/false` alongside `finetune_mode` and `alignment_mode`, making each benchmark row self-describing for downstream ablation analysis. Both stages persist checkpoints atomically (write-to-temp-then-rename) so interruption never corrupts an existing file.

Sources: [train.py](src/scbridge_fm/train.py#L631-L650), [train.py](src/scbridge_fm/train.py#L684-L754)

## Module Interaction Contract

The interaction diagram below shows the full call chain with the artifact boundaries made explicit — each dashed edge is a point where state leaves a process and must survive reload (all checkpoint writes are atomic).

```mermaid
sequenceDiagram
    participant R as run_experiments.py
    participant D as data.py
    participant T1 as train.py::pretrain_foundation_model
    participant FS as Filesystem (.pt)
    participant T2 as train.py::finetune_cross_platform
    participant L as losses.py

    R->>D: build_pan_organ_pretrain_corpus + compute_coexpression_prior
    D-->>R: x_corpus, organ_ids, valid_masks, coexpr_bias
    R->>T1: cfg + corpus + prior
    T1->>L: masked_gene_reconstruction_loss, info_nce_contrastive_loss
    T1->>FS: atomic save {stage:"pretrain", cfg, gene_vocab, coexpr_bias}
    R->>FS: torch.load(...)["state_dict"]
    R->>T2: cfg + split + pretrained_state_dict
    T2->>L: coral/mmd + build_class_weights
    T2->>FS: atomic save {stage:"finetune", metrics, class_names}
    FS-->>R: summary JSON updates per stage
```

The per-epoch `.resume.pt` sidecar files, budget-stop protocol (`SystemExit(75)`), and stage-level skip logic are documented in depth on the dedicated resumability page — conceptually, both engines share the identical checkpoint discipline, which is what allows the 5-variant pretraining matrix and the 3-benchmark fine-tuning suite to be interrupted and resumed with zero lost work.

> [!TIP]
> The contrastive branch deliberately computes InfoNCE on only the first half of each batch (`xb[:half]`) while MGM runs full-batch. This asymmetry means per-step contrastive gradient signal is half as noisy-sample-rich as reconstruction — if you retune `contrastive_weight`, expect the imputation-PCC/throughput trade-off to shift non-linearly, as the measured +1.5 PCC cost 58% more training time.

Sources: [train.py](src/scbridge_fm/train.py#L305-L332), [train.py](src/scbridge_fm/train.py#L707-L747), [run_experiments.py](scripts/run_experiments.py#L11-L13)

## Where to Go Next

The two-stage strategy is the trunk from which several deeper branches extend: the alignment terms introduced here are analyzed mathematically in [Domain Alignment Losses](12-domain-alignment-losses); the class-balancing weight construction belongs to [Rare Subtype Class Balancing](13-rare-subtype-class-balancing); the atomic checkpoint and budget-stop machinery is expanded in [Resumable Budget Training](14-resumable-budget-training); and how the Stage-1 scaling matrix (light/base/large corpora) feeds the scaling-law analysis is covered in [Ablation and Scaling Studies](16-ablation-and-scaling-studies). For the model-side primitives consumed during pretraining — linear attention, rank encoding, and LoRA adapters — see [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention), [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding), and [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head).