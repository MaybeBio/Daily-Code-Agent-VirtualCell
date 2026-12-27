

This page documents the systematic ablation suite and model-scaling protocol of scBridge-FM — the experiments that answer two questions: *which architectural and training components actually contribute* (ablation), and *how performance and resource cost evolve as the model grows* (scaling). Both studies are orchestrated by the master experiment script, persisted as resumable JSON records, and rendered into the publication figure `fig2_ablation_and_scaling.png`.

## Where the Studies Live in the Codebase

The entire ablation and scaling apparatus is a thin orchestration layer over two trainable engines. `scripts/run_experiments.py` declares the suite up front — "Full Architectural, Alignment, and LoRA/Full Fine-Tuning Ablations" plus the "Scaling Law (Light 512 / Base 1024 / Large 2048)" — and `src/scbridge_fm/train.py` provides `finetune_cross_platform`, whose keyword surface is exactly the ablation knob set. The results are written into two dedicated keys of `outputs/summary/experiment_summary.json`: `ablations_hpancreas` and `scaling_law_hpancreas`, both initialized in the resume-safe summary loader alongside a `few_shot_hpancreas` key for the label-efficiency curve.

```mermaid
flowchart LR
    subgraph Orchestration["scripts/run_experiments.py"]
        TIERS["MODEL_TIERS registry"] --> CFG["_make_cfg(tier, use_rank, use_graph)"]
        CFG --> PT["Stage-1 pretraining per tier<br/>Light 512 / Base 1024 / Large 2048"]
        PT --> SD["pretrained state_dicts"]
        SD --> AB["[4/6] _run_ablation loop"]
        AB --> SUM["experiment_summary.json<br/>ablations_hpancreas + scaling_law_hpancreas"]
        SUM --> FIG["generate_figures.py<br/>fig2_ablation_and_scaling.png"]
    end
    subgraph Engine["src/scbridge_fm/train.py"]
        FT["finetune_cross_platform()"]
    end
    AB -- "alignment_mode / finetune_mode /<br/>use_prototypical / use_class_balanced" --> FT
```

The design principle is that ablations never fork new training code — each variant is a keyword delta on the same `finetune_cross_platform` call, which guarantees that measured differences are attributable to the toggled component rather than divergent code paths.

Sources: [run_experiments.py](scripts/run_experiments.py#L1-L11), [run_experiments.py](scripts/run_experiments.py#L63-L84), [train.py](src/scbridge_fm/train.py#L421-L441), [generate_figures.py](scripts/generate_figures.py#L93-L97)

## Scaling Tiers: The MODEL_TIERS Registry

The scaling study is anchored by three frozen dataclass instances in `src/scbridge_fm/configs.py`. Each tier bundles gene vocabulary size, transformer depth/width, and — critically for an 8 GB consumer GPU — memory strategy (`use_grad_checkpoint`, `batch_size`, `grad_accum`). The large tier compensates for its 2048-gene / 8-layer footprint by halving batch size and doubling gradient accumulation, keeping the effective batch at 64 across all tiers.

| Tier | Genes | Layers | d_model | Heads | Params | Batch × GradAccum | Grad Checkpoint | Target Hardware |
|---|---|---|---|---|---|---|---|---|
| `light` | 512 | 4 | 128 | 4 | ~small | 64 × 1 | No | macOS 8 GB / Intel / CPU |
| `base` | 1024 | 6 | 256 | 8 | 6.83 M | 64 × 1 | Yes | Apple Silicon 16 GB+ / mainstream GPU |
| `large` | 2048 | 8 | 384 | 8 | 20.07 M | 32 × 2 | Yes | RTX 4060 8 GB BF16 + 32 GB RAM |

The measured summary confirms the registry in practice: the `base` tier pretraining checkpoint records `params_total: 6,826,247` and was trained on 29,520 pan-organ cells for 6 epochs in 2,453.8 s at a 2.098 GB VRAM peak.

Sources: [configs.py](src/scbridge_fm/configs.py#L9-L64), [experiment_summary.json](outputs/summary/experiment_summary.json#L16-L35)

## The Scaling Law Protocol

Scaling is measured as a controlled sweep: the identical five-organ pretraining corpus (hPancreas train, Lung atlas, Myeloid reference, MS train, PBMC-10K) is tokenized at three vocabulary sizes via `select_hvg_vocab(n_genes=512/1024/2048)`, then each tier is pretrained with tier-appropriate schedules. Notably, the protocol scales *more than just parameters* — co-expression prior density (`top_k_neighbors`), cells-per-file sampling caps, learning rate, and epoch count are all tier-conditioned, reflecting that a 20 M-parameter BF16 model on an 8 GB card needs a tighter data pipeline than the light tier.

| Pretraining run | Key in summary | Epochs | LR | Corpus cap | Coexpr prior |
|---|---|---|---|---|---|
| Light (512 genes) | `pan_organ_light` | 8 | 1.2e-3 | default | top-24, ≤25k cells |
| Base (1024 genes) | `pan_organ_base_full` | 6 | 1e-3 | 6000 cells/file | top-32, ≤25k cells |
| Large (2048 genes) | `pan_organ_large` | 4 | 8e-4 | 1400 cells/file | top-32, ≤7k cells |

Each run's checkpoint embeds a `summary` dict (param count, wall time, peak VRAM, throughput, final imputation PCC/RMSE, per-epoch history) that is lifted into `summary["pretraining"]`; the figure code later joins `scaling_law_hpancreas` fine-tuning metrics with these `peak_vram_gb` values via an explicit mapping (`light_512 → pan_organ_light`, `base_1024 → pan_organ_base_full`, `large_2048 → pan_organ_large`). This makes the scaling plot a two-axis story: quality (Macro-F1, rare-recall) against deployment cost (VRAM) per tier.

> [!TIP]
> The scaling sweep reuses the *same* HVG selection function for all three vocabularies, with the 512-gene vocabulary computed first so its genes are a deterministic subset selection over identical corpus statistics — tier comparisons are therefore vocabulary-controlled, not just size-controlled.

Sources: [run_experiments.py](scripts/run_experiments.py#L156-L168), [run_experiments.py](scripts/run_experiments.py#L267-L329), [generate_figures.py](scripts/generate_figures.py#L118-L126)

## The Ablation Taxonomy

The `[4/6]` block seeds two reference points from the benchmark stage — the full configuration (`m_pan_base`) and the no-pretraining scratch baseline (`m_pan_scratch`) — then walks four orthogonal ablation axes. Every variant is fine-tuned on the same hPancreas 1024-gene benchmark split for 8 epochs at batch 64, isolating each component under identical supervision.

| Axis | Variant | Knob that changes |
|---|---|---|
| Reference | Full (Pan-Organ + GraphBias + Rank + CORAL + Proto) | — |
| Reference | Scratch (No Pretraining) | `pretrained_state_dict=None` |
| Pretraining source | Single-Organ Pretrain | loads `sd_single` (pancreas-only corpus) |
| Pretraining source | Pan-Organ (MGM Only, w/o Contrastive) | loads `sd_mgm_only` (masked-gene objective only) |
| Domain alignment | w/o Domain Alignment (CE Only) | `alignment_mode="none"` |
| Domain alignment | RBF-MMD / DANN (GRL) | `alignment_mode="mmd"` / `"dann"` |
| Architecture | w/o Co-Expression Graph Bias | `use_graph=False` in config |
| Architecture | w/o Dual-Channel Rank Encoding | `use_rank=False` in config |
| Loss component | w/o Cosine Prototypical Head (Linear) | `use_prototypical=False` |
| Loss component | w/o Class-Balanced Weights | `use_class_balanced=False` |
| Parameter efficiency | Linear Probe / LoRA r=8 / LoRA r=16 | `finetune_mode="linear"/"lora"` |

Two points deserve emphasis. First, the architecture ablations do not merely flip a flag at fine-tune time — they rebuild the `ScBridgeConfig` through `_make_cfg("base", use_rank=..., use_graph=...)`, because graph bias and rank encoding are baked into the model construction and its pretrained weights. Second, the alignment axis tests three *alternative* mechanisms (CORAL default, MMD, DANN) rather than only removal, so the study answers "which alignment family works" in addition to "does alignment matter."

```mermaid
flowchart TB
    FULL["Full config<br/>(CORAL + Proto + Balanced + Graph + Rank)"]
    FULL --> A1["Pretraining source<br/>Scratch / Single-Organ / MGM-Only"]
    FULL --> A2["Alignment loss<br/>none / CORAL / RBF-MMD / DANN"]
    FULL --> A3["Architecture<br/>GraphBias / RankEncoding"]
    FULL --> A4["Loss + FT strategy<br/>Proto / ClassBalanced / Linear / LoRA r=8,16"]
    A1 & A2 & A3 & A4 --> REC["ablations_hpancreas[label] = metrics"]
```

Sources: [run_experiments.py](scripts/run_experiments.py#L584-L625), [run_experiments.py](scripts/run_experiments.py#L104-L116), [train.py](src/scbridge_fm/train.py#L426-L432)

## Resumable Ablation Runner Mechanics

Each ablation is wrapped by the `_run_ablation(label, **kwargs)` closure, which implements a three-layer resumability contract. It checks the in-memory summary for the label and skips completed runs; converts the label into a deterministic filesystem slug (e.g., `w/o Dual-Channel Rank Encoding` → `ablation_w_o_dual_channel_rank_encoding.pt`) under `outputs/runs/`; and passes `resume=True` so `finetune_cross_platform` loads finished checkpoints through its fast path or continues from rolling per-epoch saves. Results are flushed to `experiment_summary.json` via atomic `.json.tmp → replace` writes after every single ablation, so a Ctrl+C at any point loses at most the in-flight run.

One measured contrastive-ablation data point is already visible in the pretraining records: removing the contrastive term (MGM-Only) cut pretraining time from 2,453.8 s to 1,551.5 s and raised throughput from 72.1 to 114.1 cells/s, but dropped final imputation PCC from 0.7682 to 0.7531 — a quantified quality-versus-cost trade at the objective level. The same bookkeeping pattern extends to the label-efficiency curve, where 1% / 5% / 10% / 25% subsets are drawn by `_subsample_stratified` (per-class `max(1, round(n × frac))` sampling, so rare classes never drop to zero), each fine-tuned as a scratch/pretrained pair, and the 100% point is aliased to the main benchmark metrics to avoid recomputation.

> [!TIP]
> Budget caps are enforced inside the engines themselves: `SCBRIDGE_STOP_AFTER_EPOCHS` and `SCBRIDGE_TIME_BUDGET_SEC` trigger a clean `SystemExit(75)` after a checkpoint is persisted, so external schedulers can chunk a long ablation suite across sessions without corrupting any record.

Sources: [run_experiments.py](scripts/run_experiments.py#L592-L603), [run_experiments.py](scripts/run_experiments.py#L56-L60), [run_experiments.py](scripts/run_experiments.py#L627-L653), [train.py](src/scbridge_fm/train.py#L408-L418), [train.py](src/scbridge_fm/train.py#L33-L47), [experiment_summary.json](outputs/summary/experiment_summary.json#L90-L104)

## Visualization: fig2_ablation_and_scaling

The figure generator converts the two summary keys into a single two-panel publication figure. The left panel sorts all ablation entries ascending by Macro-F1 and renders horizontal bars with semantic coloring — teal for the full configuration (name contains `"Full ("`), amber for LoRA variants, slate for everything else — so the reader can visually separate *component removals* from *parameter-efficiency strategy* at a glance, with per-bar value labels at two-decimal precision. The right panel plots the tier sweep (Light → Base → Large) as a line chart with Macro-F1 (solid teal) and rare-subclass recall (dashed violet) plus VRAM reference points pulled from the pretraining records. The function degrades gracefully: it returns early if `ablations_hpancreas` is empty, and the scaling panel renders only tiers present in the summary.

Sources: [generate_figures.py](scripts/generate_figures.py#L93-L116), [generate_figures.py](scripts/generate_figures.py#L118-L130)

## Running the Studies Yourself

Both studies run inside the single resumable suite — there is no separate ablation entry point. After acquiring datasets, execute `python scripts/run_experiments.py`; sections `[2/6]` (tier pretraining) and `[4/6]` (ablations + few-shot) populate `outputs/summary/experiment_summary.json`, and `python scripts/generate_figures.py` re-renders `fig2_ablation_and_scaling.png` from whatever measurements exist so far. Interrupting mid-suite is safe by design: re-running skips every label whose checkpoint or summary entry already exists.

Sources: [run_experiments.py](scripts/run_experiments.py#L119-L146), [run_experiments.py](scripts/run_experiments.py#L783-L788), [generate_figures.py](scripts/generate_figures.py#L1-L2)

## Where to Go Next

The ablation table's "Full" row is defined by the architecture documented in [BioGraph-ISAB Linear Attention](7-biograph-isab-linear-attention), [Gene Tokenization and Rank Encoding](8-gene-tokenization-and-rank-encoding), and [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head); the alignment modes compared here are derived from the objectives in [Domain Alignment Losses](12-domain-alignment-losses). For how these ablated configurations fare against classical baselines, see [Baseline Benchmark Protocol](15-baseline-benchmark-protocol); for how the full model behaves on harder distribution shifts, continue to [Cross-Cohort Boundary Analysis](17-cross-cohort-boundary-analysis). The complete measured numbers behind the figures are cataloged in [Figures and Measured Results](29-figures-and-measured-results).