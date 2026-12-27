

Every candidate gene in VCDesign-CED is scored from two frozen, static knowledge modalities — **STRING** protein-interaction descriptors and **MAP-KG** knowledge-graph gene representations — and from nothing else at inference time. This page documents where these features come from, how they are frozen and verified, how "presence" and standardization are defined, and how they flow into the candidate-effect distillation machinery described on [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor). Response measurements are deliberately kept out of this story; that boundary belongs to [Four-Context Data Packs](13-four-context-data-packs) and [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls).

Sources: [DATA_SOURCES.md](/DATA_SOURCES.md#L11-L14), [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L40-L44)

## Why Static Knowledge Exists at All

The distillation contract states the motivating hypothesis in its frozen preamble: STRING and MAP-KG individually carry little information about a candidate's effect, and — more importantly — they live in a coordinate space with no relationship to the desired gene-space transition. A ranker consuming them raw must simultaneously learn what a candidate *does* and how to *compare* candidates, from weak supervision. The program's answer is to split the problem: learn a map `static knowledge → signed gene-space effect` on `G_fit` identities, where measured responses are legally available as targets, so that a deployment candidate's predicted effect lands in the same 8248-gene coordinate system as the desired transition and the comparison becomes a training-free cosine. This contract, including the modality list, was frozen before the first number was produced.

Sources: [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L4-L12)

## The Two Knowledge Sources at a Glance

| Property | STRING | MAP-KG |
|---|---|---|
| Public source | STRING v12.0 | MAP / MAP-KG (MAGIC-AI4Med/MAP) |
| Feature type | Static protein-interaction descriptor table | Frozen knowledge-graph gene representation |
| Raw dimension | 512 (`Z` matrix) | 1024 (gated-residual projector output) |
| Derived from | Precomputed network embedding + per-gene `degree` | Frozen `gene_projector` MLP applied to ESM-2 sequence embeddings (5120-d) |
| Presence rule | `degree > 0`, all-finite, non-zero norm | Gene has an ESM-2 embedding available |
| Fit rows for standardization | `G_fit` present rows (CED path) / `KG_fit` (adjudication path) | `KG_fit` present rows (adjudication) / `G_fit` (CED path) |
| Primary consumers | Dual-encoder (513-d with mask), CED, adjudication | CED primary modality, adjudication arms |

Sources: [DATA_SOURCES.md](/DATA_SOURCES.md#L11-L13), [build_features.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/build_features.py#L10-L16), [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L113-L128)

## Frozen Asset Format and Legality Checks

The STRING asset is a compressed NumPy archive with exactly three arrays — `genes`, `Z` (a `[genes × 512]` float32 table), and `degree` — and the loader refuses anything else: it verifies the archive hash against the hash recorded in the frozen lock (`string_sha256`), asserts the 512-dimension shape, and raises on missing keys. MAP-KG is derived rather than stored: the adjudication builder loads an official frozen MAP checkpoint, asserts its byte size and MD5 against config, verifies the ESM-2 embedding file's SHA-256, extracts *only* the `gene_projector` weights, and asserts that no downstream perturbation-response keys (`perturb`, `scfm`, `condition_encoder`, `cell_projector`, `gene_decoder`, `project_out`) exist in the checkpoint — a structural proof that no response-trained weights leaked into the knowledge features. (The checkpoint's MoleculeSTM SMILES `decoder` is explicitly whitelisted as unrelated molecule-side state.)

Sources: [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L109-L128), [build_features.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/build_features.py#L27-L52)

The produced feature archive is written exclusively (failing if the path exists), hashed, and described by a manifest whose governance block records `perturbation_response_read: False`, `relevance_read: False`, `downstream_MAP_checkpoint_used: False`, and `MAPKG_finetuned: False` — the manifest is itself the audit artifact that the features are response-blind. Every frozen asset a downstream run touches is re-hashed into `result.json` provenance, so any run's exact knowledge inputs are reproducible bit-for-bit.

Sources: [build_features.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/build_features.py#L58-L74), [assets.py](/src/gene_open_inverse/model/decision_alignment_v1/assets.py#L48-L63)

## The Presence Rule and Fit-Only Standardization

Presence is a per-gene boolean computed identically across consumers: a gene is "present" in STRING when its interaction degree is positive, its row is entirely finite, and its norm is non-zero; in MAP-KG when an ESM-2 embedding exists for it. Standardization is the critical leakage control: per-dimension mean and standard deviation are computed **only over the present rows of the fit split** (`G_fit` in the CED/dual-encoder path, `KG_fit` in the adjudication path), dimensions whose fit-split standard deviation falls below a configured floor are zeroed as degenerate, and absent rows are forced to exactly zero. The same `standardise_present` helper is reused across the candidate-knowledge and adjudication modules, so every modality obeys one identical recipe.

> [!TIP]
> The standardization statistics (`mu`, `sd`, degenerate-dimension mask) are hashed into the manifest (`mu_sha256`, `sd_sha256`). If anyone recomputed statistics on a wider gene set, the hash chain would break — the freeze makes "quietly re-standardizing on more genes" detectable, not just forbidden.

Sources: [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L127-L141), [common.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/common.py#L82-L91), [common.py](/src/gene_open_inverse/model/candidate_knowledge_v1/common.py#L91-L104)

## From Raw Features to Model Inputs

Two consumers shape the same assets into slightly different inputs. The dual-encoder builds a `STRING_WITH_MASK_DIM` (513) descriptor per identity: the 512 standardized STRING values, zero-filled where absent, concatenated with a single present-flag column, then validated for finiteness. The effect distiller instead concatenates *blocks* of all requested modalities — for each modality, the zero-filled descriptor matrix followed by its present-flag column — producing the `StaticFeatures` object whose `fit_rows()` selects exactly the candidates with at least one primary modality present. Both designs encode the same principle: absence is never imputed by a learned token; it is an explicit, linearly-visible flag.

Sources: [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L143-L156), [predictor.py](/src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L21-L43)

```mermaid
flowchart TD
    S["STRING v12.0"] --> A1["string archive:<br/>genes, Z (512-d), degree"]
    E["ESM-2 embeddings (5120-d)"] --> P["Frozen MAP gene_projector<br/>ResidualProjector 5120 to 1024"]
    M["MAP checkpoint<br/>size + md5 pinned"] --> P
    P --> A2["MAPKG matrix (1024-d)<br/>standardized on fit-present rows"]
    A1 --> L["Presence rule:<br/>degree &gt; 0, finite, non-zero norm"]
    L --> B1["STRING block + present flag"]
    A2 --> B2["MAPKG block + present flag"]
    B1 --> C["static_features:<br/>concatenated zero-filled blocks"]
    B2 --> C
    C --> R["RidgePath on G_fit<br/>targets: rank-256 basis coordinates"]
    R --> O["Predicted effect<br/>8248-gene space"]
    O --> K["Cosine vs desired transition<br/>PREDICTED_EFFECT_COSINE"]
```

Sources: [predictor.py](/src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L29-L43), [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L46-L52), [DATA_SOURCES.md](/DATA_SOURCES.md#L11-L13)

## Consuming Knowledge in Candidate Effect Distillation

The fitted `EffectPredictor` maps a candidate's static features through the ridge path into basis coordinates and reconstructs them into the full 8248-gene axis (`r_hat = B·z_hat`); any candidate with no legal modality present receives *exactly* zero — the cosine's own indifference point, fixed in the contract rather than tuned, because a shared learnable token for missing-knowledge genes is precisely what placed 92 information-free genes at the top of prior goal-blind orderings. The ridge itself is a single-SVD path over eight penalties (`1e-2` to `1e5`), with the penalty chosen by 5-fold identity-level cross-validation under a held-out **mean cosine in gene space** criterion — squared error is computed too, but only as a reported sensitivity, because deployment compares directions, not magnitudes. The same recipe transfers unchanged to pooled multi-context fits, where fold unit and basis-fitting order are the only selection-time variants, each named in the record.

Sources: [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L30-L36), [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L57-L72), [predictor.py](/src/gene_open_inverse/four_context_v1/predictors.py#L70-L87), [predictors.py](/src/gene_open_inverse/four_context_v1/predictors.py#L126-L149)

```mermaid
flowchart LR
    subgraph Modules["Module interaction map"]
        direction LR
        DA["decision_alignment_v1.assets<br/>BASE_ASSET_NAMES pins<br/>string, mapkg, mapkg_manifest"]
        DENC["open_vocab_dual_encoder_v1.data<br/>FrozenTransitionAssets<br/>513-d STRING+mask"]
        CED["candidate_effect_distillation_v1<br/>static_features, RidgePath,<br/>identity_folds"]
        ADJ["mapkg_candidate_adjudication_v1<br/>arms: STRING, MAPKG,<br/>MAPKG_shuffled, FUSION"]
        FC["four_context_v1.predictors<br/>weighted ridge over contexts"]
    end
    A["Frozen STRING npz"] --> DENC
    A --> CED
    A --> ADJ
    A --> DA
    B["Frozen MAPKG matrix"] --> CED
    B --> ADJ
    B --> DA
    CED --> FC
```

Sources: [assets.py](/src/gene_open_inverse/model/decision_alignment_v1/assets.py#L17-L22), [common.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/common.py#L12), [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L48-L107)

## The TEXT Exclusion Boundary

A third modality — literature-derived gene descriptions (`TEXT`) — exists in legacy assets (e.g., `decision_alignment_v1_assets.json` still carries it), but `GENE_INFORMATION_POLICY_v1` bars it from the primary model, a bar reaffirmed on 2026-09-09 as a literature-leakage measure. The resolution recorded in the distillation contract is deliberately non-argumentative: the primary track consumes STRING and MAP-KG only, and any result computed with TEXT is reported separately as a labelled legacy-contract comparator. This keeps the primary pipeline's knowledge inputs free of literature text that could paraphrase measured phenotype information.

> [!TIP]
> When reading run artifacts, check the `schema` and modality labels before comparing numbers: `CANDIDATE_KNOWLEDGE_V1` and `MAPKG_CANDIDATE_ADJUDICATION_V1` manifests declare their own arms, and a TEXT-carrying result is never comparable to a primary-track result by construction.

Sources: [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L21-L28), [contract.py](/src/gene_open_inverse/candidate_effect_distillation_v1/contract.py#L40-L44), [build_features.py](/src/gene_open_inverse/model/candidate_knowledge_v1/build_features.py#L139-L200)

## Where Each Piece Lives

| Module | Responsibility | Key symbols |
|---|---|---|
| `model/open_vocab_dual_encoder_v1/data.py` | Validates and adapts the frozen STRING asset; role-partition checks; 513-d descriptor | `FrozenTransitionAssets._load_string`, `_raw_string`, `role_arrays` |
| `model/mapkg_candidate_adjudication_v1/build_features.py` | Derives MAP-KG features from the frozen MAP checkpoint + ESM-2; legality gate; manifest | `ResidualProjector`, `extract_state`, `main` |
| `candidate_effect_distillation_v1/predictor.py` | Concatenated modality blocks + flags; exact ridge path; identity folds | `StaticFeatures`, `static_features`, `RidgePath`, `identity_folds` |
| `four_context_v1/predictors.py` | Same recipe pooled over contexts; row weighting; grouped vs frozen selection | `WeightedRidgePath`, `EffectPredictor.effect`, `fit` |
| `model/decision_alignment_v1/assets.py` | Config-driven frozen-asset resolution with SHA-256 provenance | `AuditConfig.load`, `provenance` |
| `model/candidate_knowledge_v1/build_features.py` | The wider STRING/SEQUENCE/FUNCTION/TEXT feature family (legacy arms) | `build_string`, `standardise_present` |

Sources: [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L48-L156), [build_features.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/build_features.py#L43-L76), [predictor.py](/src/gene_open_inverse/candidate_effect_distillation_v1/predictor.py#L21-L110), [predictors.py](/src/gene_open_inverse/four_context_v1/predictors.py#L26-L165), [assets.py](/src/gene_open_inverse/model/decision_alignment_v1/assets.py#L25-L63)

## Verification Discipline in One Sentence

Every knowledge artifact enters the pipeline through the same gate: hash-pinned source, response-blind derivation asserted by manifest, presence and standardization defined on fit splits only, and zero-filling (never learned tokens) for absence — so any downstream score can be traced to exactly the frozen bits that produced it.

Sources: [build_features.py](/src/gene_open_inverse/model/mapkg_candidate_adjudication_v1/build_features.py#L48-L74), [data.py](/src/gene_open_inverse/model/open_vocab_dual_encoder_v1/data.py#L65-L92)

## Continue Through the Catalog

With the knowledge side understood, the natural next steps are: how these features become a learned effect space in [Response Basis via Randomized SVD](7-response-basis-via-randomized-svd) and [Ridge Knowledge-to-Effect Predictor](8-ridge-knowledge-to-effect-predictor); how absent knowledge is scored in [Missing-Knowledge Score Handling](10-missing-knowledge-score-handling); and how the training pipeline locks its checkpoints in [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints). For the measurement side that knowledge must never touch, return to [Four-Context Data Packs](13-four-context-data-packs).