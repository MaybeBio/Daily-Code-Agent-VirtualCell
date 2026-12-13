

This page defines the primary experimental variable of the Virtual Tissue benchmark: the set of pretrained encoders under audit, organized per modality, together with the deliberately first-class baselines they must be measured against. Everything here comes from the project proposal's benchmark design (§4.1 "What varies") and its supporting audit (§3.3), cross-checked against the repository's current implementation state. Fusion strategies consume encoder outputs but are specified separately — see [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods).

Sources: [project_proposal.md](project_proposal.md#L168-L175)

## Why Encoder Choice Is a First-Class Benchmark Axis

The proposal's core claim is a gap: no published study holds specimens, spatial units, probes and splits constant while varying **pretrained encoders and fusion strategies across all three modalities** on same-section tri-modal data. That gap only matters if encoder choice actually moves results, and three findings from the related-work survey say it does. STP-BENCH found that standardising the image encoder substantially reordered downstream method rankings; Hou et al. found PCA still competitive with single-cell foundation models in some settings; and PathScaleBench found no pathology encoder dominated every evaluation dimension. The consequence is architectural: encoders are not implementation details to be picked once — they are one controlled axis of a grid, with the fusion axis crossed against them.

```mermaid
flowchart TB
    subgraph ENC["Encoder axis — what varies (one candidate list per modality)"]
        HE["H&E image encoders: pathology FMs, molecularly aligned FMs, ResNet50 and morphology baselines"]
        RNA["Visium RNA encoders: expression foundation models, HVG and PCA baselines"]
        PROT["PhenoCycler protein encoders: KRONOS, VirTues-sp32, intensity / PCA / cell-typing baselines"]
        XMOD["Cross-modal variants: Eva joint H&E + protein, H&E-to-protein translators"]
    end
    subgraph FIX["Held constant — the controlled perimeter"]
        C["Specimens, registration, spatial units, probe type, embedding dimension, splits, seeds"]
    end
    ENC -->|"one latent per candidate"| L["Common latent interface"]
    FIX -.->|"controls every run"| L
    L --> FU["Fusion axis (crossed factor, separate page)"]
    FU --> EV["Aim 1 metrics + Aim 2 biology tests"]
```

Reading the diagram: each candidate family produces a latent through a common interface; the held-constant factors gate every run; and only then does the fusion axis apply. This is what turns a pile of pretrained models into a benchmark — the grid cell, not the model, is the unit of reporting.

Sources: [project_proposal.md](project_proposal.md#L53-L55), [project_proposal.md](project_proposal.md#L57-L63)

## The Controlled Perimeter Around Every Encoder

Encoder comparison is only meaningful if the surrounding pipeline cannot silently absorb the differences. The proposal pins five factors constant (§4.2): specimens and registration; spatial units (Visium spot / pseudospot, single cell where available); probe type (linear/ridge plus one non-linear probe such as TabPFN or a small MLP); embedding dimension control; and splits and random seeds. Each of these neutralises a specific confound — for instance, comparing a 768-d pathology embedding against a 2,000-d expression embedding without dimension control would confound representational content with sheer capacity.

| Held constant | Neutralises this confound |
|---|---|
| Specimens and registration | Different tissue preprocessing between candidates |
| Spatial units (spot / pseudospot / cell) | Resolution-mismatch advantages |
| Probe type (linear/ridge + one non-linear) | Probe capacity masquerading as encoder quality |
| Embedding dimension (PCA to a fixed dimension, as in HEST) | Embedding size and information compression artifacts |
| Splits and random seeds | Split luck and training variance |

> [!TIP]
> The PCA-to-fixed-dimension control is the single most important fairness mechanism on this page. When you implement encoder wrappers, plan for PCA post-processing as part of the wrapper contract, not as an afterthought in the evaluation code — otherwise the grid silently compares incomparable latent spaces.

Sources: [project_proposal.md](project_proposal.md#L204-L209)

## H&E Image Encoders

The H&E axis (§4.1 i) has three families with distinct roles. The seven pathology foundation models provide the "modern default" tier: UNI / UNI2, CONCH, Virchow2, H-Optimus-0/1, Phikon / Phikon-v2, Prov-GigaPath and CTransPath. The three molecularly aligned encoders — SEAL, H2O, STORM — are pathology FMs additionally fine-tuned or pretrained with paired expression (sometimes protein) data, making them the natural test of whether alignment pretraining transfers to the tri-modal setting. Finally, two baselines — ImageNet ResNet50 and handcrafted morphology features — anchor the floor: if a foundation model cannot beat them, the benchmark must say so.

| Family | Candidates | Role in the grid |
|---|---|---|
| Pathology foundation models | UNI / UNI2, CONCH, Virchow2, H-Optimus-0/1, Phikon / Phikon-v2, Prov-GigaPath, CTransPath | Modern morphology-only representations |
| Molecularly aligned | SEAL, H2O, STORM | Tests whether ST-paired pretraining changes what H&E latents encode |
| Baselines | ImageNet ResNet50, handcrafted morphology features | Non-negotiable floor for the whole axis |

Three practical constraints follow from the data landscape. First, patch extraction must target roughly **0.5 µm per pixel** — the proposal documents that a 3.28 µm/px Space Ranger image is too coarse for these encoders, which is why wrapper workstreams own patch extraction at fixed µm/px. Second, TCGA exposure is a nuance rather than a disqualifier: HNSCC tissue type is represented in corpora some of these models saw, but the anchor patients are unseen. Third, availability varies inside the molecularly aligned family — most were trained on HEST-1k, whose public file listing does not include the Badoual Visium release, while STORM has no public weights and lists only example training sections, limiting what can be run at all.

Sources: [project_proposal.md](project_proposal.md#L172-L175), [project_proposal.md](project_proposal.md#L120), [project_proposal.md](project_proposal.md#L103), [project_proposal.md](project_proposal.md#L154), [project_proposal.md](project_proposal.md#L158)

## Visium RNA Encoders

The RNA axis (§4.1 ii) pairs seven expression foundation models — scGPT, Geneformer, UCE, CellPLM, Nicheformer, scGPT-spatial and Novae — against two deliberately simple baselines: log-normalised highly variable genes and PCA. The baselines are not a gesture; Hou et al. found PCA competitive with single-cell foundation models in some settings, so the proposal treats them as reference points the FMs must beat, mirroring how the fusion axis treats established integration methods as the bar for new fusion of embeddings.

The candidate list interacts with the data timeline in a useful way: the Simkin HNSCC Visium dataset (a candidate RNA partner dataset) was released in June 2026, after every encoder in §4.1, making it clean probe-training material from a held-out perspective. Note that the seven RNA FMs were all individually checked against published training lists in the held-out audit, so "foundation model" status does not imply uncontrolled exposure to the anchor data.

Sources: [project_proposal.md](project_proposal.md#L176-L178), [project_proposal.md](project_proposal.md#L60), [project_proposal.md](project_proposal.md#L155), [project_proposal.md](project_proposal.md#L125)

## PhenoCycler Protein Encoders

The protein axis (§4.1 iii) is where panel chemistry constrains model choice most directly. The baseline tier is four-fold: mean marker intensity per cell or pseudospot, PCA, and the cell-typing baselines used in spora [bench] — astir and MAPS. The foundation-model tier has two public-weight candidates: **KRONOS**, which accepts only markers it was pretrained on (so panel coverage must be checked before any run), and **VirTues**, whose released VirTues-sp32 checkpoint was trained on 32 named spatial proteomics datasets including CODEX cohorts. Unlike every other axis, both protein FMs carry named-cohort exposure questions that the audit resolves per dataset.

> [!TIP]
> KRONOS's marker gating is a hard preprocessing dependency, not a soft caveat. On the anchor samples the panel is 6-plex (Cécile's reply), and the preprint's wider PhenoCycler panel covers ~33 markers — your wrapper needs an explicit marker-coverage check that fails loudly when a requested marker is outside the model's pretraining panel, before inference is ever invoked.

Sources: [project_proposal.md](project_proposal.md#L179-L181), [project_proposal.md](project_proposal.md#L93), [project_proposal.md](project_proposal.md#L105), [project_proposal.md](project_proposal.md#L255)

## Joint and Cross-Modal Baselines

Two candidate categories sit across modalities rather than inside one (§4.1 iv–v). **Eva** is a joint H&E + protein encoder that feeds H&E in as extra channels alongside multiplexed immunofluorescence — but its public weights are not confirmed in the preprint text and its checkpoint was re-uploaded on 19 Aug 2026 with no changelog, so availability verification is an open task. The **H&E → protein translators** — ROSIE, GigaTIME and MIPHEI-ViT (all with public weights or code), plus HistoPlexer (wrapped in spora [bench]; weights and licence to check) — play a categorically different role: they synthesize protein signal from histology rather than embedding it, so they serve as cross-modal baselines asking whether generated protein can substitute for measured protein. That distinction matters for the evaluation design: translators answer a prediction question, encoders answer a representation question.

Sources: [project_proposal.md](project_proposal.md#L182-L186), [project_proposal.md](project_proposal.md#L157), [project_proposal.md](project_proposal.md#L162)

## Held-Out Exposure Differs by Encoder Family

Because the benchmark's premise is evaluation on data none of the tools have seen, each candidate was audited (checked 3 Nov 2026) by comparing dataset release dates against encoder release dates and membership in published training lists — HEST (all versions via the public file listing), STimage-1K4M, the scGPT-spatial source table, Novae's training files, and others. The methodology is documented in [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology); the encoder-facing results for the anchor dataset look like this:

| Encoder family (audit column) | Badoual anchor exposure |
|---|---|
| H&E FMs (UNI/UNI2, CONCH, Phikon/Phikon-v2, CTransPath) | N — public corpora checked or older than the data; TCGA tissue-type exposure noted |
| SEAL, H2O (HEST-trained) | N — Badoual Visium is in no HEST version |
| STORM | n/c — not checkable; no public weights, SPATCH is its own evaluation set |
| RNA FMs (scGPT, Geneformer, UCE, CellPLM, Nicheformer, scGPT-spatial, Novae) | N — checked against their lists |
| KRONOS | N for anchor; ? for IN-DEPTH (private BIDMC pretraining; shared author) |
| VirTues-sp32 | N — 32 named cohorts checked against the anchor |
| Eva | ? — Badoual data processed on Enable Medicine, Eva's platform of origin; 327 UPMC-HNC regions confirmed in its training |
| Translators (ROSIE, GigaTIME, MIPHEI-ViT, HistoPlexer) | N for anchor |

The asymmetry is deliberate and informative: Virchow2, H-Optimus-0/1 and Prov-GigaPath describe internal clinical archives and cannot be checked at all, and Eva's region-level pretraining list remains an open request. For candidate selection this means the audit output is a triage instrument — candidates are grouped into verified-clean, verifiable, and structurally uncheckable, which determines how strongly each grid cell's result can be claimed as held-out.

Sources: [project_proposal.md](project_proposal.md#L133-L137), [project_proposal.md](project_proposal.md#L139-L152), [project_proposal.md](project_proposal.md#L154-L164)

## The Encoder Inventory and Wrapper Contract

On the engineering side, the encoder landscape translates into a shared deliverable and three owned workstreams. The **encoder inventory** — weights, licence, pretraining corpus, input requirements — is a shared team artifact, and workstreams 2–4 each own one modality's wrapper layer: H&E wrappers with patch extraction at fixed µm/px and an embedding cache; RNA wrappers with harmonised, documented preprocessing and tokenisation; protein wrappers handling marker-panel mapping for cells and pseudospots. The architectural invariant that binds the whole landscape is stated in the fusion scope: every method must expose a joint latent usable by probes, SAEs and LEACE, and most fusion operators accept an arbitrary per-spot feature matrix (many default to PCA input) — which is precisely what makes the encoder × fuser grid executable at all.

```mermaid
flowchart LR
    A["Raw input: slide / AnnData / QPTIFF"] --> B["Modality wrapper, workstream 2 / 3 / 4"]
    B -->|"frozen inference, fixed um-per-px patches"| C["Embedding cache"]
    C --> D["PCA to the fixed benchmark dimension"]
    D --> E["Probes, SAEs, LEACE - Aim 2"]
    D --> F["Fusion operators - Aim 1 grid"]
    E --> G["Common results schema"]
    F --> G
```

Reading the diagram: inference runs exactly once per encoder candidate, results are cached, and everything downstream — the fusion axis and the interpretability toolkit — consumes cached latents through one interface. Workstream 5's probe library and metric implementations plug into the same schema, so the modality leads' only obligation is exposing latents in that common format.

> [!TIP]
> Design wrappers as frozen-embedding producers, never as re-inference triggers. Because the grid is encoder × fuser, every fusion strategy that re-ran encoder inference would multiply GPU cost by the size of the fusion candidate list; the cache + fixed-dimension contract keeps each additional fusion candidate nearly free.

Sources: [project_proposal.md](project_proposal.md#L316-L328), [project_proposal.md](project_proposal.md#L195), [project_proposal.md](project_proposal.md#L200)

## Implementation Status in the Repository

None of this landscape exists in code yet, and the repository state is consistent with that. The `model` package that the wheel build targets (`packages = ["src/model"]`) currently contains no implementation — the only test is a smoke import asserting the package is importable — and runtime dependencies are explicitly empty (`dependencies = [] # add as we go`), with the base conda environment carrying tooling only (pytest, ruff, pre-commit, conda-lock). The infrastructure for encoder work is nonetheless pre-declared: pytest ships `gpu` and `slow` markers, deselected by default, which is exactly how embedding jobs over ~30 candidates should be gated; and the contribution rules already fix the two policies this workstream will hit first — no model weights in the repo ever, and the environment.yml → conda-lock → both-files-in-one-PR workflow for adding each encoder's dependencies.

Sources: [pyproject.toml](pyproject.toml#L5), [pyproject.toml](pyproject.toml#L15), [pyproject.toml](pyproject.toml#L21-L22), [tests/test_smoke.py](tests/test_smoke.py#L1-L6), [environment.yml](environment.yml#L1-L13), [CONTRIBUTING.md](CONTRIBUTING.md#L30), [CONTRIBUTING.md](CONTRIBUTING.md#L35-L42)

## Where to Go Next

This page fixes the *what varies* axis; the following pages complete the benchmark design around it. For the second axis of the grid — including the Tier 1/Tier 2 integration-method scope and why learned integrators count as fusion operators — read [Fusion Strategies and Integration Methods](15-fusion-strategies-and-integration-methods). For how the exposure table above was produced, and how to extend it to new candidates, see [Held-Out Status Audit Methodology](12-held-out-status-audit-methodology). For the data those encoders will consume, start with [Anchor Dataset: Badoual Same-Section HNSCC](10-anchor-dataset-badoual-same-section-hnscc) and [Public Supporting Dataset Landscape](11-public-supporting-dataset-landscape). Once latents exist, they are scored by [Overlap Metrics for Shared Information](18-overlap-metrics-for-shared-information), [Underlap Metrics for Modality-Specific Information](19-underlap-metrics-for-modality-specific-information), and exercised biologically through [Q1: RNA–Protein Discordance Recovery Tests](21-q1-rna-protein-discordance-recovery-tests) with the machinery in [Interpretability Toolkit: Probes, SAEs, LEACE](23-interpretability-toolkit-probes-saes-leace). For the engineering practices that will govern the wrapper PRs, see [Reproducible Environment with Conda-Lock](25-reproducible-environment-with-conda-lock) and [Testing Strategy and Pytest Markers](26-testing-strategy-and-pytest-markers).
