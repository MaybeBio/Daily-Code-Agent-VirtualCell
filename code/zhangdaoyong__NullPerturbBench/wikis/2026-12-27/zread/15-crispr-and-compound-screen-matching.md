

This page explains how `code/04_lincs_crispr_drug_groundtruth.py` (Stage 4) converts raw LINCS L1000 Phase II Level 5 signatures (GSE70138) into *matched, ranked empirical ground-truth cohorts*. Whereas the previous stage of this section handled signature file parsing mechanics ([LINCS L1000 Signature Parsing](14-lincs-l1000-signature-parsing)), this page focuses on the **matching logic**: which perturbations enter the benchmark, how they are aggregated and classified, how exposure times are harmonized against the wet-lab benchmark, and what the stage hands downstream for cross-modal scoring.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L1-L18), [README.md](/README.md#L19-L21)

## Position in the Pipeline & Data Contract

Stage 4 is the *empirical anchor* of the six-stage pipeline: it is the first component that works exclusively against **real perturbation data** rather than model predictions. It reads three public LINCS artifacts from `data/raw/mr/` — the Level 5 GCTX matrix, `gene_info.txt.gz` (probe-ID ↔ symbol mapping plus landmark flags), and `sig_info.txt.gz` (per-signature metadata). It also *softly consumes* the shift tables produced by the two virtual perturbation engines (Stage 2 Geneformer, Stage 3 scTenifoldKnk) to compute alignment statistics, but its primary deliverables are four ranked cohort tables plus a consolidated JSON summary under `results/stage4_lincs/`.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L19-L33), [README.md](/README.md#L49-L55)

```mermaid
flowchart TB
    subgraph LINCS["Public LINCS Inputs (data/raw/mr/)"]
        GCTX["GSE70138_level5.gctx<br/>978-gene Level 5 matrix"]
        GI["gene_info.txt.gz<br/>pr_gene_id / symbol / pr_is_lm"]
        SIG["sig_info.txt.gz<br/>cell_id / pert_type / pert_iname / pert_itime"]
    end
    subgraph UP["Upstream Engine Artifacts (optional)"]
        GF["results/stage2_geneformer/<br/>gf_del_TG_gene_shifts.csv"]
        ST["results/stage3_sctenifold/<br/>st_del_TG_gene_shifts.csv"]
    end
    subgraph S4["Stage 4: Matching and Aggregation"]
        FILTER["Metadata cohort filters"]
        AGG["groupby pert_iname, mean, rank"]
        CLASS["DRUG_TO_CLASS MoA annotation"]
        TP["pert_itime 24 h timepoint split"]
        STAT["Mann-Whitney and paralog percentiles"]
        FULL["Genome-wide profile extraction"]
    end
    subgraph OUT["results/stage4_lincs/"]
        O1["mcf7_crispr_53_app.csv"]
        O2["mcf7_compounds_1760_app.csv"]
        O3["mcf7_compounds_24h_app.csv"]
        O4["breast_celllines_hdaci_jaki_app.csv"]
        O5["cross_modal_benchmark_summary.json"]
    end
    GI --> FILTER
    SIG --> FILTER
    GCTX --> AGG
    FILTER --> AGG --> CLASS --> TP
    AGG --> STAT
    AGG --> FULL
    GF --> FULL
    ST --> FULL
    STAT --> O5
    FULL --> O5
    AGG --> O1
    CLASS --> O2
    TP --> O3
    CLASS --> O4
```

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L61-L77)

The stage enforces a **hard input contract** on the LINCS files and a **soft contract** on engine artifacts. If `GSE70138_level5.gctx` is missing, `_require_path` aborts with a pointer to the README download instructions; by contrast, Geneformer/scTenifoldKnk shift tables are checked with `os.path.exists` at alignment time, so ground-truth table generation never depends on the models having been run. This asymmetry keeps the empirical layer independently reproducible.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L293-L303), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L204-L225)

## Metadata-Driven Cohort Selection

Cohort membership is decided entirely by predicates on `sig_info.txt.gz` metadata — never by expression values. This is a deliberate design property: it makes the benchmark cohorts exactly reproducible from public metadata alone. Three cohorts are extracted through three distinct predicate shapes:

| Cohort | Metadata predicate | Biological scope | Unit of analysis |
|---|---|---|---|
| MCF-7 CRISPR KOs | `cell_id.startswith("MCF7")` **and** `pert_type == "trt_xpr"` | 53 KO genes across Cas9 sublines (MCF7.101 / MCF7.311, 96 h) | per `pert_iname` (target gene) |
| MCF-7 compounds | `cell_id == "MCF7"` **and** `pert_type == "trt_cp"` | 1,760 compounds, all exposure times | per `pert_iname`, with `pert_itime` retained |
| Breast cell-line panel | `cell_id` in 7-line list **and** `pert_type == "trt_cp"` | HDACi / JAKi / DNMTi / SERM-SERD across MCF7, HME1, MCF10A, BT20, HS578T, MDAMB231, SKBR3 | per (`drug_class`, `pert_iname`, `cell_id`) |

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L79-L87), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L97-L98), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L184-L193)

> [!TIP]
> The CRISPR predicate uses `str.startswith("MCF7")` rather than strict equality — this intentionally captures *both* Cas9-engineered sublines (MCF7.101, MCF7.311) in one cohort, while the compound predicate uses exact `"MCF7"`. If you extend this stage to another cell type, replicate this asymmetry consciously: subline pooling raises KO replicate counts but mixes clone-specific backgrounds.

## Composite Scores and Landmark Awareness

After cohort selection, every signature is reduced to a small vector of **antigen-presentation pathway genes**. The stage defines two composite scores: `APP4` (mean of HLA-A, B2M, TAP1, PSMB8) and the broader `APP8` (adding HLA-B, HLA-C, TAP2, PSMB9), alongside a key-column panel (`KEY_COLS`) spanning MHC-I machinery, antigen processing, interferon-axis transcription factors (NLRC5, CIITA, STAT1, IRF1), and the estrogen/HDAC axis (ESR1, HDAC1–3). These constants are the fixed vocabulary through which both CRISPR and compound cohorts are scored, guaranteeing that the two modalities are compared on identical gene space.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L35-L47), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L74-L77)

Because L1000 profiles mix directly measured **landmark genes** (`pr_is_lm = 1`) with imputed inferred genes, the stage records the landmark/bing status of every key gene via `gene_info` and persists it in the JSON summary as `landmark_status`. This lets downstream consumers distinguish evidence quality — a strong effect on PSMB8 carries different weight if it is landmark-measured versus inferred.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L51-L59), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L277)

## Per-Perturbation Aggregation and Mechanism Classification

The core matching operation collapses replicate signatures into one profile per perturbation using `groupby("pert_iname")`, then converts raw composite scores into **rank coordinates** within the cohort. The aggregation grammar differs subtly between modalities, as summarized below:

| Property | CRISPR cohort (53 KOs) | Compound cohort (1,760) | 24 h-matched subset |
|---|---|---|---|
| Grouping key | `pert_iname` | `pert_iname` | `pert_iname` (only `pert_itime == "24 h"`) |
| Aggregation | `mean` | `mean` + `count` | `mean` + `count` |
| Replicate column | — | `n_sigs` | `n_sigs_24h` |
| Ranking columns | `rank_APP4`, `rank_PSMB8` | `rank_APP4`, `pct_APP4` | `rank_APP4_24h` |
| Class annotation | — (gene targets) | `drug_class` via `DRUG_TO_CLASS` | `drug_class` via `DRUG_TO_CLASS` |
| Sort anchor | `APP4` descending | `APP4` descending | `APP4` descending |

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L83-L87), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L141-L148), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L156-L164)

Compounds are additionally annotated with a **mechanism-of-action taxonomy** (`DRUG_CLASSES` → `DRUG_TO_CLASS`): 15 HDAC inhibitors, 5 JAK inhibitors, 2 DNMT inhibitors, and 4 SERM/SERD agents, with everything else defaulting to `"Other"`. This transforms the flat 1,760-compound table into a stratified cohort where the central benchmark question — *"do HDAC inhibitors preferentially activate antigen presentation?"* — becomes testable by class-level contrast rather than by individual drug name.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L39-L47), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L144-L152)

> [!TIP]
> Drug-name matching is **case-insensitive by construction**: `DRUG_TO_CLASS` keys and the genome-wide extraction filter both normalize with `.str.lower()`, because LINCS `pert_iname` capitalization is inconsistent (e.g., `"JNJ-26481585"` versus `"jnj-26481585"`). Any new class added to `DRUG_CLASSES` must be written in lowercase or it will silently classify as `"Other"`.

## Timepoint-Matched 24 h Evaluation and Kinetics

The compound screen is evaluated **twice**: once across all exposure times (the full 1,760-compound screen), and once restricted to `pert_itime == "24 h"` — the exposure matching the wet-lab RT-qPCR benchmark, which was profiled at 24 h. This dual evaluation is a confound control: HDAC inhibitor effects on MHC-I expression can be time-dependent, and pooling 6 h and 24 h signatures could either dilute or exaggerate the class-level signal. Both tables share the identical gene panel and ranking grammar, so the two appraisals are directly comparable.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L156-L169)

Beyond the static 24 h cut, the stage builds an explicit **kinetic breakdown**: for every HDACi and JAKi class member, signatures are grouped by `pert_itime`, recording per-timepoint signature counts plus `APP4` and `STAT1` means. The result is stored under `hdaci_jaki_timepoint_kinetics` in the JSON summary, enabling 6 h-versus-24 h trajectory inspection for all 9 MCF-7 HDAC inhibitors (including trichostatin-a) and all 3 MCF-7 JAK inhibitors (ruxolitinib, baricitinib, tofacitinib).

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L171-L181), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L276)

## Within-Screen Statistical Contrasts

Once cohorts are ranked, Stage 4 runs a set of formal non-parametric contrasts that constitute the *empirical* null-comparison layer — conceptually parallel to the rank-matched null design used for the virtual engines ([Rank-Matched Null Design](12-rank-matched-null-design)). Each test compares a hypothesized "positive" subset against its within-screen background, avoiding cross-dataset confounds:

| Contrast | Positive group | Background group | Test | Direction |
|---|---|---|---|---|
| CRISPAR HDAC specificity | HDAC1/2/3 KOs (n=3) | Other 50 CRISPR KOs | Mann-Whitney U | one-sided greater + two-sided |
| HDACi class effect (all times) | HDACi drugs | `"Other"` drugs | Mann-Whitney U on `APP4` | one-sided greater + two-sided |
| HDACi class effect (24 h) | HDACi drugs | `"Other"` drugs | Mann-Whitney U on `APP4` | one-sided greater + two-sided |
| Paralog compensation | Each HDAC1/2/3 KO | Other 50 KOs (per target gene) | percentile + z-score | empirical distribution position |

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L108-L122), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L150-L154), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L166-L169)

The paralog diagnostic deserves attention: for each HDAC KO source gene, the stage records the KO's expression value at all three HDAC target genes as a **percentile against the other-50-KO background** (`pct_vs_other50`) and a background-standardized z-score. This quantifies whether knocking out one HDAC paralogue compensatorily *increases* sibling paralog expression — the in-silico counterpart of the biological confound when interpreting triple-deletion predictions from the virtual engines.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L123-L135)

```mermaid
flowchart LR
    subgraph CR["53 MCF-7 CRISPR KOs"]
        H["HDAC1 / HDAC2 / HDAC3<br/>positive set n=3"]
        O["Other 50 KOs<br/>background"]
    end
    subgraph CP["MCF-7 Compounds"]
        HD["HDACi class<br/>9 drugs in MCF-7"]
        JK["JAKi class<br/>3 drugs, fully reported"]
        OT["Other compounds"]
    end
    H -- "Mann-Whitney U<br/>APP4 / PSMB8 / STAT1 ..." --> O
    HD -- "Mann-Whitney U on APP4<br/>all-timepoint and 24 h" --> OT
    H -- "paralog percentiles<br/>HDAC1/2/3 expression" --> O
    JK -. "descriptive rank report<br/>rank_APP4 + APP4 + STAT1" .-> CP
```

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L265-L267)

Note that the JAK inhibitor cohort is treated **descriptively rather than inferentially** at this stage: all 3 MCF-7 JAKi are exported with their `rank_APP4`, `APP4`, and `STAT1` values into the JSON, but no JAKi-versus-Other significance test is computed here — the class-level inference is reserved for the HDAC axis. This reflects the benchmark's directional hypothesis about antigen-presentation activation.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L265), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L286-L289)

## Genome-Wide Profile Extraction for Cross-Modal Handoff

The ranked tables reduce each perturbation to ~16 key genes, but cross-modal scoring requires **full 978-gene vectors**. The stage therefore extracts genome-wide mean profiles for eight CRISPR targets (HDAC1/2/3 plus AKT1, PIK3CA, TP53, MYC, EGFR) and twelve key drugs, pulling raw matrix rows directly from the GCTX store by signature ID. Each extraction deduplicates probe-level rows with `groupby(level=0).mean()` and aggregates replicate signatures by column-mean before the vector is cached in memory for the alignment step.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L89-L95), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L97-L106)

These genome-wide CRISPR and drug profiles are then correlated — via Spearman rank statistics on absolute shifts, signed shifts, and top-100 set overlap — against the Geneformer `mean_shift` and scTenifoldKnk `displacement` tables, with results written into the `cross_modal_alignment` block of the JSON summary. The mechanics and interpretation of those correlation statistics belong to the next page of this section.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L195-L226), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L228-L253)

**Where to go next:** for the correlation framework that consumes these profiles — absolute-vs-signed Spearman logic, top-100 recall semantics, and combo-triple deletion alignment — continue to [Cross-Modal Benchmark Alignment](16-cross-modal-benchmark-alignment). For how Stage 5 extends these empirical contrasts with OLS residualization and bootstrap confidence intervals, see [Inductive-Bias Diagnostics](17-inductive-bias-diagnostics).

## Output Artifact Contract

Stage 4 writes exactly five artifacts, each with a well-defined schema role in the downstream pipeline:

| Artifact | Content | Primary consumer |
|---|---|---|
| `mcf7_crispr_53_app.csv` | 53 KOs × key genes, `APP4`/`APP8` composites, `rank_APP4`, `rank_PSMB8` | CRISPR specificity analysis, figure tables |
| `mcf7_compounds_1760_app.csv` | 1,760 compounds × key genes + `n_sigs`, `drug_class`, `rank_APP4`, `pct_APP4` | Class-level HDACi contrast |
| `mcf7_compounds_24h_app.csv` | 24 h-matched subset with `n_sigs_24h`, `rank_APP4_24h` | Time-controlled benchmark validation |
| `breast_celllines_hdaci_jaki_app.csv` | Class × drug × cell-line matrix across 7 breast lines | Cross-line generalization |
| `cross_modal_benchmark_summary.json` | All statistics: MWU results, paralog percentiles, kinetics, landmark status, `cross_modal_alignment` | Stage 5 diagnostics, Stage 6 figures |

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L12-L17), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L87-L193), [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L255-L285)

The JSON summary also embeds cohort provenance — the exact Cas9 sublines discovered (`crispr_cell_sublines`), the timepoints encountered, and cohort sizes — so any reproduction can verify that the matched population equals the expected design (53 KOs at 96 h, 1,760 compounds, and the 24 h-matched subset counts) before trusting downstream statistics.

Sources: [04_lincs_crispr_drug_groundtruth.py](/code/04_lincs_crispr_drug_groundtruth.py#L255-L263)

## Key Takeaways

The matching layer's design can be reduced to four verifiable principles. Cohort membership is **metadata-only** (reproducible from public `sig_info` predicates); comparison is **within-screen** (each positive set is contrasted against its own cohort background, never across datasets); exposure is **time-controlled** (the 24 h-matched table mirrors the wet-lab benchmark's exposure window, with kinetics retained for all class members); and evidence quality is **annotated** (landmark versus inferred gene status travels with every key gene). These principles are what make the empirical layer a fair referee for the virtual perturbation engines.
