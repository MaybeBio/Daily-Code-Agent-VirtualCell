

This page specifies the **base scorer** of VCDesign: a two-tower (dual-encoder) retrieval model that scores *any* candidate intervention against a requested source-to-goal transition, using only public knowledge on the candidate side. Architecturally it lives in two layers of the tree: the incumbent machinery in `model/global_objective_knowledge_attribution_v1/` and the final "clean" specialization in `final_clean_model_v1/`, which inherits everything except one deliberate correction. The page covers the architecture, the scoring contract, the clean correction, and the module composition; training mechanics and checkpoint locking belong to [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints).

Sources: [model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L1-L8), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L1-L12), [README.md](/README.md#L177-L188)

## A Two-Tower Retriever, Not a Response Predictor

The model is explicitly documented as "the V2 global path with no slots, cross attention, or residual branch" — a retrieval architecture whose entire job is to produce one number per (query, candidate) pair ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L99-L100)). The **query tower** consumes two 8248-dimensional expression states (`source`, `goal`) and encodes the requested *transition*; the **capability tower** consumes per-candidate knowledge descriptors with boolean present-masks and produces a candidate embedding. Neither tower ever receives a measured candidate response, a candidate identity, or any pool-dependent quantity: the score is `logit_scale · q·cᵀ`, a scaled inner product that is invariant to the rest of the candidate pool ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L145-L153)). This pool-invariance is what allows the same scorer to rank variable-size candidate sets under a finite budget, the core interface described in [Problem Formulation: Finite-Budget Intervention Design](5-problem-formulation-finite-budget-intervention-design).

```mermaid
flowchart TB
    subgraph QT["Query tower — encode_query"]
        S["source x_s [B, 8248]"] --> SCE["source_context_encoder<br/>8248 → 1024 → 512"]
        S --> GDE
        G["goal x_g [B, 8248]"] --> GDE["global_delta_encoder<br/>8248 → 2048 → 1024 → 512"]
        SCE --> FI
        GDE --> FI["global_context_modulation<br/>FiLM: γ · delta + β"]
        FI --> GQP["global_query_projection<br/>512 → 256"]
        GQP --> QN["L2-normalize → q"]
    end
    subgraph CT["Capability tower — capability_encoder"]
        D1["STRING descriptors [N, 512] + present mask"] --> A1["CapabilityAdapter(512)"]
        D2["MAPKG descriptors [N, 1024] + present mask"] --> A2["CapabilityAdapter(1024)"]
        A1 --> T["token = normalize(adapter(d) + modality_embedding)"]
        A2 --> T
        T --> MP["masked mean pooling"]
        MP --> GP["global_projection 128 → 256"]
        GP --> CN["L2-normalize → c"]
        CN --> Z["all-missing ⇒ c = 0 exactly"]
    end
    QN -->|"logit_scale · q · cᵀ"| SCORE["scores [B, N]"]
    Z --> SCORE
```

Sources: [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L99-L153)

## Query Tower: Context-Modulated Transition Encoding

The query is a function of the *pair* `(source, goal)`, decomposed into two streams ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L104-L132)). A shallow **source-context encoder** maps the source state to a 512-D context vector. A deeper **global delta encoder** maps the transition `goal − source` through 2048 → 1024 → 512. A single-layer **FiLM-style modulation** (`global_context_modulation`) then produces `γ, β` from the source context and computes `γ · delta + β` before a final 512 → 256 projection and L2 normalization. The modulation is initialized as the identity — weights zero, first-half bias one, second-half bias zero — so at initialization the query is purely the projected transition encoding, and the source-context influence is learned from zero ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L113-L117). This design encodes the study's structural claim: the query is the *desired transition*, conditioned on where the cell starts, never conditioned on which candidates happen to be in the pool.

The 8248 dimension is `STATE_DIM`, the gene-level state width shared with the V2 tokenizer lineage ([gene_tokenizer.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/gene_tokenizer.py#L8)). Inputs to both towers come from frozen, integrity-checked assets: the loader refuses to run unless the source/goal arrays align with the frozen delta cache, its SHA-256 matches the manifest, and the `goal − source` delta invariant is certified ([assets.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/assets.py#L48-L57)).

Sources: [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L104-L132), [gene_tokenizer.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/gene_tokenizer.py#L8), [assets.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/assets.py#L48-L57)

## Capability Tower: Per-Modality Adapters and Masked Pooling

The candidate side is the "capability" half of the name. `GlobalCapabilityEncoder` holds one `CapabilityAdapter` per knowledge modality plus a learned `modality_embedding` row per modality ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L25-L40)). Each adapter is a fixed recipe — LayerNorm, Linear to 512, GELU, Dropout, Linear to 128, LayerNorm — reused verbatim from the V2 energy-model lineage ([knowledge.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/knowledge.py#L12-L26)). Per candidate, each present modality contributes a token `normalize(adapter(descriptor) + modality_embedding[modality])`; tokens are stacked, L2-normalized, and **masked mean-pooled** over the modalities actually present, then projected 128 → 256 and normalized ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L42-L56), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L77-L96)). The final track uses exactly two modalities — STRING (512-D) and MAPKG (1024-D) — because the frozen contract `PRIMARY_MODALITIES = ("STRING", "MAPKG")` bars literature-derived TEXT from the primary model ([contract.py](/src/gene_open_inverse/final_clean_model_v1/contract.py#L43-L45)).

| Property | Query tower | Capability tower |
| :--- | :--- | :--- |
| Inputs | `source`, `goal` expression states `[B, 8248]` | Per-candidate descriptors + boolean present masks |
| Widths | 8248 → 1024/2048 → 512 → 256 | adapter: dim → 512 → 128; pool → 256 |
| Modality awareness | None (transition only) | One adapter + embedding row per modality |
| Output | L2-normalized `[B, 256]` | L2-normalized `[N, 256]`; zero if nothing present |
| Pool dependence | None | None (per-candidate, order-free) |

Sources: [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L25-L56), [knowledge.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/knowledge.py#L12-L26), [contract.py](/src/gene_open_inverse/final_clean_model_v1/contract.py#L43-L45)

## The One Correction: No Learnable Unknown Token

`final_clean_model_v1` is "the incumbent architecture with one correction" ([model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L1-L8)). The incumbent handled candidates with no legal modality by appending a **shared learnable `unknown_token`** to the token pool before pooling ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L82-L89)). The final `CleanCapabilityEncoder` deletes that parameter entirely: it pools over present modalities with a clamped denominator, and any candidate with no evidence receives an all-zero embedding, which — because the score is an inner product against this embedding — scores exactly the neutral value 0.0 against every query ([model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L22-L44)). The motivation is recorded, not folklore: the incumbent's shared token put 100% of its goal-blind Top-10 at information-free genes, and zero was chosen because it is "a cosine's own indifference point," not because it looked good on held-out data ([contract.py](/src/gene_open_inverse/final_clean_model_v1/contract.py#L23-L31)). A candidate with *one* modality present is explicitly *not* treated as missing — this is asserted, not assumed, in the protocol tests ([test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L43-L51)).

| Aspect | Incumbent (`GlobalObjectiveKnowledgeAttributionModel`) | Final clean base scorer (`CleanAttributionModel`) |
| :--- | :--- | :--- |
| All-missing candidate | Shared learnable `unknown_token` joins the pool | Zero embedding; contribution exactly `0.0` |
| Measured failure mode | 100% of goal-blind Top-10 were information-free | `ALL_MISSING_CONTRIBUTION = 0.0` frozen in contract |
| Modalities | Frozen loader admits STRING or STRING+MAPKG+TEXT | STRING + MAPKG; TEXT dropped before any tensor exists |
| Modality-restricted banks | `encode_modality_embeddings` supported | Deliberately `NotImplementedError` |
| Training recipe | Factorial trainer | Imported (`_epoch`, `_role_tensors`, `_seed`), not reimplemented |

> [!TIP]
> Every architectural guarantee on this page is enforced by tests, not conventions: `test_01` asserts no parameter name ends with `unknown_token`, `test_02` asserts all-missing embeddings are exactly zero and scores are exactly zero while present candidates keep unit norm ([test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L16-L40)). If you subclass either tower, run `python -m pytest -q` — these invariants are the contract.

Sources: [model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L1-L44), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L82-L89), [contract.py](/src/gene_open_inverse/final_clean_model_v1/contract.py#L23-L52), [test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L16-L51)

## Dimensional Budget and Scoring Rule

The scoring rule is deliberately minimal: both towers emit L2-normalized vectors in the same 256-D space, so the raw score is a cosine, scaled by a learnable `logit_scale` initialized to `log(1/0.07)` (temperature 0.07) and clamped at 100 on exponentiation ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L118-L120), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L145-L147)). Dropout is 0.10 everywhere by default ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L28)). The complete dimensional budget:

| Quantity | Value | Where defined |
| :--- | :--- | :--- |
| `STATE_DIM` (source/goal width) | 8248 | [gene_tokenizer.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/gene_tokenizer.py#L8) |
| `MODEL_DIM` (capability token width) | 128 | [knowledge.py](/src/gene_open_inverse/model/structured_requirement_capability_energy_v2/knowledge.py#L12) |
| STRING descriptor dim | 512 | [test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L13) |
| MAPKG descriptor dim | 1024 | [test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L13) |
| Shared embedding width | 256 | [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L38) |
| `logit_scale` init / clamp | `exp → 1/0.07`, max 100 | [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L120) |
| Dropout | 0.10 | [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L28) |

Sources: [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L28), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L118-L147), [test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L13)

## Class Composition and Weight Inheritance

The final scorer is a thin subclass chain, designed so that the *only* delta from the incumbent is the capability encoder ([model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L47-L55)):

```mermaid
classDiagram
    class GlobalObjectiveKnowledgeAttributionModel {
        +source_context_encoder
        +global_delta_encoder
        +global_context_modulation
        +global_query_projection
        +capability_encoder
        +logit_scale
        +encode_query(source, goal)
        +encode_candidates(descriptors, masks)
        +score_embeddings(query, candidates)
    }
    class CleanAttributionModel {
        +capability_encoder = CleanCapabilityEncoder
        +encode_modality_candidates() raises
    }
    class GlobalCapabilityEncoder {
        +adapters per modality
        +modality_embedding
        +unknown_token
        +global_projection 128→256
    }
    class CleanCapabilityEncoder {
        no unknown_token
        +forward() zero-fallback pooling
    }
    class CapabilityAdapter {
        +LayerNorm → Linear(512) → GELU → Linear(128)
    }
    GlobalObjectiveKnowledgeAttributionModel <|-- CleanAttributionModel
    GlobalCapabilityEncoder <|-- CleanCapabilityEncoder
    GlobalObjectiveKnowledgeAttributionModel o-- GlobalCapabilityEncoder
    CleanAttributionModel o-- CleanCapabilityEncoder
    GlobalCapabilityEncoder o-- CapabilityAdapter
```

Two operational details matter for anyone loading these weights. First, `load_v2_global_state` copies V2 global-path weights by explicit prefix (query tower, adapters, projections, `logit_scale`) and remaps modality-embedding rows **by modality name**, raising if any parameter is missed — so initialization across modality sets is name-safe, not positional ([model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L155-L179)). Second, constructing the model requires only the modality dimension map — the protocol uses `{"STRING": 512, "MAPKG": 1024}` ([test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L13-L21)) — while the frozen asset loader accepts only its frozen modality configurations, so the clean track loads STRING+MAPKG+TEXT *as frozen* and drops TEXT before any tensor exists ([scoring.py](/src/gene_open_inverse/final_clean_model_v1/scoring.py#L28-L47), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L47-L52)).

> [!TIP]
> The clean trainer imports `_epoch`, `_role_tensors`, `_seed`, and `capture_branch_state` directly from the incumbent's `train_factorial` module — "identical by construction rather than by inspection" ([train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L2-L19)). If you fork this pattern, resist the urge to copy-paste those functions: the import *is* the guarantee that the optimizer, sampler, seed, and objective schedule cannot silently drift.

Sources: [model.py](/src/gene_open_inverse/final_clean_model_v1/model.py#L47-L55), [model.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/model.py#L155-L179), [test_protocol.py](/src/gene_open_inverse/final_clean_model_v1/test_protocol.py#L13-L21), [scoring.py](/src/gene_open_inverse/final_clean_model_v1/scoring.py#L28-L47), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L47-L52)

## What Shapes the Two Towers (and Where Training Continues)

The towers are trained against measured transition utility, not response regression: the role tensors expose cross-view utility and measurement margins, and the objective combines a top-focused pairwise loss with a top-20 positive-set loss ([train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L18-L26), [train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L80-L88)). The clean run follows the incumbent's schedule exactly: epochs 1–5 under the `PAIR` objective ("global" stage), epochs 6–10 under `SET` ("conditional"), with seed 20260916, batch size 8, AdamW at lr 1e-4, weight decay 1e-4, and gradient clipping at 1.0 ([train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L25-L26), [train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L72-L77), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L69-L77)). The selected artifact is `checkpoints/final_clean_epoch_008.pt`, pinned by SHA-256 in the frozen run contract ([paper_run_v1.json](/configs/paper_run_v1.json#L28-L42)). Full training pipeline, per-epoch checkpointing, and the selection/locking protocol are documented in [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints); the knowledge features feeding the capability tower are covered in [STRING and MAP-KG Knowledge Features](14-string-and-map-kg-knowledge-features).

Sources: [train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L18-L26), [train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L72-L88), [train.py](/src/gene_open_inverse/final_clean_model_v1/train.py#L69-L77), [paper_run_v1.json](/configs/paper_run_v1.json#L28-L42)

## Disambiguation: Not the Open-Vocabulary Dual Encoder

One naming trap deserves a paragraph. The repository also contains `open_vocab_dual_encoder_v1.FixedControlTransitionDualEncoder` — a *candidate-independent* dual encoder over frozen control-centred transitions with a STRING-plus-mask descriptor channel ([model.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/model.py#L1-L47)). That module serves the open-vocabulary generalization analyses (and supplies the shared frozen-asset plumbing, `FrozenTransitionAssets`, used by the capability model's loader ([train_factorial.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/train_factorial.py#L18), [assets.py](/src/gene_open_inverse/model/global_objective_knowledge_attribution_v1/assets.py#L10-L11))) — it is **not** the base scorer described here, and its masking analyses belong to [Response Masking and Open-Vocabulary Analyses](17-response-masking-and-open-vocabulary-analyses). The two share the dual-encoder *pattern* — normalized embeddings, scaled cosine, no response inputs — but differ in candidate representation: dynamic STRING descriptor sets there, multi-modality adapters with masked pooling here.

**Where to go next**: see how the base score fuses with the distilled effect branch in [Out-of-Fold Score Fusion](9-out-of-fold-score-fusion); see the model's position in the whole system in [Architecture Overview](6-architecture-overview); or continue to [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints) for the epoch-by-epoch recipe and the locked artifact.
