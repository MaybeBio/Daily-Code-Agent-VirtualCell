

Single-cell atlases are textbook long-tailed datasets: a handful of abundant cell types coexist with clinically decisive subtypes represented by dozens of cells. A vanilla cross-entropy objective lets majority classes dominate gradient updates until rare subtypes become statistically invisible. scBridge-FM counters this with a **five-layer balancing architecture** that operates simultaneously at the data floor, the loss function, the classifier geometry, the checkpoint selection criterion, and the evaluation protocol. This page dissects each layer, traces the exact code paths, and shows how the layers compose into a single verifiable mechanism chain.

Sources: [losses.py](src/scbridge_fm/losses.py#L116-L124), [train.py](src/scbridge_fm/train.py#L421-L441)

## Why Rare Subtypes Get Silenced

The benchmark corpora this model trains on — the Human Pancreas cross-platform atlas, the Pan-Cancer Myeloid cohort, and the Multiple Sclerosis CNS dataset — all register in the dataset registry with substantially more abundant classical cell types than rare endocrine or dendritic subpopulations. In Stage-2 supervised fine-tuning, unweighted cross-entropy sums per-cell losses equally, meaning a class with 5,000 cells exerts roughly 500× the gradient pressure of a class with 10 cells. Without intervention, the decision boundary bends toward majority geometry and rare subtype recall collapses — the exact failure the downstream `rare_f1` metric is designed to expose.

Sources: [configs.py](src/scbridge_fm/configs.py#L78-L156), [baselines.py](src/scbridge_fm/baselines.py#L23-L62)

## Layer 1: Effective-Number Loss Weighting

The mathematical core is `build_class_weights`, a pure-function implementation of the *effective number of samples* reweighting scheme. For each class it computes the effective sample count **Eₙ = (1 − βⁿ)/(1 − β)** with saturation rate **β = 0.999**, then assigns weight proportional to **1/Eₙ**. Two deliberate modifications follow: the weights pass through a square root to compress extreme ratios, and the vector is divided by its own mean so the average loss magnitude is invariant to whether balancing is enabled. The `clamp(min=1.0)` on counts makes the function safe for classes with zero training examples.

The table below shows the raw effect for a single class at varying sizes (pre-normalization):

| Cells in class (n) | Eₙ = (1−βⁿ)/(1−β) | Raw weight ∝ (1−β)/Eₙ | After √ softening |
|---|---|---|---|
| 1 | 1.00 | 1.000 | 1.000 |
| 10 | 9.96 | 0.100 | 0.317 |
| 100 | 95.2 | 0.0105 | 0.102 |
| 1,000 | 632 | 0.00158 | 0.0398 |
| 10,000 | ~1,000 | 0.00100 | 0.0316 |

Read the last two columns together: raw effective-number weighting spans a **1000:1** ratio between a 1-cell class and a 10,000-cell class, while √ softening compresses that to **31.6:1**. This is a calibrated compromise — full inversion would let a 3-cell subtype inject gradient violence into training, while no weighting lets majority classes erase it.

Sources: [losses.py](src/scbridge_fm/losses.py#L116-L124)

> [!TIP]
> The mean-normalization at `weights / weights.mean()` means toggling `use_class_balanced` off does **not** change the average loss scale — ablation runs isolate *gradient redistribution* rather than an incidental learning-rate effect. This makes the ablation comparisons on [Ablation and Scaling Studies](16-ablation-and-scaling-studies) methodologically clean.

## Layer 2: Injection into the Stage-2 Objective

The weights are consumed inside `finetune_cross_platform`, whose signature exposes two balancing switches with **defaults enabled**: `use_class_balanced: bool = True` and `use_prototypical: bool = True`. Critically, the weight tensor is computed from `y_tr` — the labels *after* stratified subsampling — so in low-label experiments the weights adapt to the actually-trained distribution rather than the original census. At loss assembly time, the weights are passed directly into PyTorch's cross-entropy alongside `label_smoothing=0.03`, which additionally tempers the overconfidence of majority-class predictions:

```python
loss_cls = F.cross_entropy(out["logits"], yb, weight=cls_weights, label_smoothing=0.03)
```

The classification term then combines with the platform-alignment term at weight 0.12 into the total objective — the alignment side is documented separately in [Domain Alignment Losses](12-domain-alignment-losses).

Sources: [train.py](src/scbridge_fm/train.py#L421-L441), [train.py](src/scbridge_fm/train.py#L503-L507), [train.py](src/scbridge_fm/train.py#L589-L616)

## Layer 3: The Stratified Subsampling Floor

Before any loss is computed, `_subsample_stratified` enforces a data-level guarantee for the few-shot regime driven by `label_fraction`. It shuffles each class's indices independently and retains `k = max(1, round(n_c × fraction))` of them — the hard `max(1, ...)` floor means **no class can be entirely eliminated**, even at extreme label budgets where rounding would otherwise zero out rare classes. This function is the reason the label-fraction scaling experiments (visible in the few-shot curves of the benchmark figures) can report per-class metrics at all: every class always has at least one training anchor, and Layer 1's `clamp(min=1.0)` handles the zero-count edge case symmetrically.

Sources: [train.py](src/scbridge_fm/train.py#L408-L418), [train.py](src/scbridge_fm/train.py#L498-L501)

## Layer 4: Prototype Head as Geometric Balancing

The default classifier is not a linear layer but the `CosinePrototypicalHead`: each class owns a learnable prototype vector, both cell embeddings and prototypes are **L2-normalized**, and logits are cosine similarities multiplied by a learnable temperature scale (initialized at 16, exponent clamped to [2.0, 64.0]). The balancing contribution here is subtle but architectural: norm invariance prevents majority classes from widening their embedding norms and dominating the logit landscape — every class competes on direction, not magnitude, within a geometrically equal footing. The head returns both scaled logits and raw cosine similarities; the cosine output is reused downstream as the novelty signal for open-set discovery (documented in [Open-Set Cell Discovery](20-open-set-cell-discovery)).

Sources: [model.py](src/scbridge_fm/model.py#L296-L310), [model.py](src/scbridge_fm/model.py#L347-L348), [model.py](src/scbridge_fm/model.py#L370-L377), [pipeline.py](src/scbridge_fm/pipeline.py#L135-L146)

## Layer 5: Macro-F1 Selection and Rare-Class Reporting

Checkpoint selection is itself a balancing mechanism: after every epoch, validation uses `f1_score(..., average="macro")`, where each class contributes equally regardless of frequency — a rare subtype gaining recall moves the metric as much as a common one. The best-scoring state dict is snapshotted and restored before final testing. The evaluation protocol then closes the loop: `evaluate_predictions` receives the training-set class counts and designates the **bottom ~30% of classes by training frequency** (minimum 3 classes, filtered to those present in test) as the rare set, reporting dedicated `rare_recall` and `rare_f1` aggregates alongside full `per_class_f1`/`per_class_recall` dictionaries. This means rare-subtype performance is not just encouraged during training — it is a first-class, named output of every experiment.

Sources: [train.py](src/scbridge_fm/train.py#L639-L647), [train.py](src/scbridge_fm/train.py#L692-L693), [baselines.py](src/scbridge_fm/baselines.py#L23-L62)

## Benchmark Fairness: Every Baseline Is Balanced Too

A subtle integrity property: the balancing machinery is shared, not hoarded. The deep MLP baseline imports and applies the **same `build_class_weights`** function; Logistic Regression and Linear SVM baselines both use sklearn's `class_weight="balanced"`; the PCA+kNN baseline uses cosine distance weighting. Consequently, when `rare_f1` comparisons appear in the benchmark figures, the gap between scBridge-FM and baselines measures *representation quality* under identical balancing conditions — not an artifact of unequal treatment.

Sources: [baselines.py](src/scbridge_fm/baselines.py#L20), [baselines.py](src/scbridge_fm/baselines.py#L94), [baselines.py](src/scbridge_fm/baselines.py#L142-L180)

## Mechanism Interaction Map

The five layers form a causal chain from raw labels to reported metrics:

```mermaid
flowchart TD
    A["Training labels<br/>split.y_train"] --> B["_subsample_stratified<br/>floor: max(1, n_c × fraction)"]
    B --> C["y_tr (post-subsampling)"]
    C --> D["build_class_weights<br/>β=0.999 → √ → mean-norm"]
    C --> E["SingleCellTensorDataset<br/>plain shuffle loader"]
    F["ScBridgeFM encoder"] --> G["CosinePrototypicalHead<br/>L2-norm · cosine · scale ∈ [2, 64]"]
    G --> H["logits"]
    H --> I["F.cross_entropy<br/>weight=cls_weights<br/>label_smoothing=0.03"]
    D --> I
    I --> J["total loss = loss_cls<br/>+ 0.12 × alignment loss"]
    J --> K["per-epoch validation"]
    K --> L{"val macro-F1<br/>new best?"}
    L -->|yes| M["snapshot best_state"]
    M --> N["final test: rare_recall · rare_f1<br/>per-class F1 / recall dicts"]
```

Equally instructive is what the design **rejects**:

| Technique | Status | Rationale |
|---|---|---|
| Effective-number CE weighting | ✅ Default on | Smooth, sub-linear rare-class boost with β-tunable saturation |
| √ weight softening | ✅ Always | Caps ratio explosion at √ of raw inverse counts |
| Label smoothing (0.03) | ✅ Always | Dampens majority-class overconfidence |
| Stratified per-class floor | ✅ When label_fraction < 1 | Guarantees ≥1 anchor per class in few-shot runs |
| Cosine prototype head | ✅ Default on | Norm-invariant geometric parity across classes |
| Macro-F1 selection | ✅ Always | Class-uniform checkpoint criterion |
| Oversampling / duplication | ❌ Not used | Avoids rare-cell overfitting from repeated exact copies |
| Focal loss | ❌ Not used | Addresses hardness, not frequency; redundant here |
| Class-balanced batch sampler | ❌ Not used | Balancing is achieved in the objective, not the loader |

Sources: [train.py](src/scbridge_fm/train.py#L510-L517), [losses.py](src/scbridge_fm/losses.py#L116-L124)

> [!TIP]
> The prototype head choice interacts with balancing more than it appears: a linear classifier trained with weighted CE can still accumulate asymmetric weight-norm growth across classes, partially undoing loss-level balancing. The cosine head structurally eliminates that degree of freedom — the temperature is a single global scalar, not per-class.

## Configuration Surface and Reproducibility

The entire mechanism is controlled by a compact knob set, and — importantly for reproducibility — the chosen flags are persisted into both result metrics and checkpoint payloads, then faithfully restored at inference time via `load_checkpoint`:

| Knob | Default | Location | Effect |
|---|---|---|---|
| `use_class_balanced` | `True` | finetune signature | Enables effective-number weights |
| `use_prototypical` | `True` | finetune signature | Cosine prototype head vs. plain linear |
| `label_fraction` | `1.0` | finetune signature | Stratified budget with per-class floor |
| β (saturation rate) | `0.999` | `build_class_weights` parameter | Hardcoded default; governs effective-number curve |
| `label_smoothing` | `0.03` | Hardwired at CE call | Constant confidence damping |
| `align_weight` | `0.12` | finetune signature | Scales the co-existing alignment term |

Because `use_prototypical` and `use_class_balanced` are written into the metrics dict and the fine-tune checkpoint, any reproduction run from [Experiment Reproduction Pipeline](28-experiment-reproduction-pipeline) can verify exactly which balancing configuration produced a given `rare_f1` figure.

Sources: [train.py](src/scbridge_fm/train.py#L714-L715), [train.py](src/scbridge_fm/train.py#L726-L734), [pipeline.py](src/scbridge_fm/pipeline.py#L39)

## Where to Go Next

The balancing mechanism does not operate in isolation. To see how the other half of the total loss (the alignment term at weight 0.12) shapes cross-platform embeddings, continue to [Domain Alignment Losses](12-domain-alignment-losses). For the full architecture of the prototype head the balancing rides on, see [LoRA Adapters and Prototype Head](9-lora-adapters-and-prototype-head). To understand how `use_class_balanced` toggles translate into measured deltas, follow [Ablation and Scaling Studies](16-ablation-and-scaling-studies) and [Baseline Benchmark Protocol](15-baseline-benchmark-protocol), and inspect the resulting `rare_recall`/`rare_f1` numbers in [Figures and Measured Results](29-figures-and-measured-results).