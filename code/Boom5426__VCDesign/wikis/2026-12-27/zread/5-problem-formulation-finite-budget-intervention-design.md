

This page is the mathematical foundation for everything else in the VCDesign documentation: it defines what the system is asked to solve before any model, metric, or baseline is discussed. The formulation is deliberately encoded as **frozen contracts in code** rather than prose — every constant, estimator, and decision rule you will see here lives in a `contract.py` file that is hash-checked at runtime. After reading, you will know exactly what a "query," "candidate," "budget," and "utility" mean in this repository, why the utility estimator is structured the way it is, and how a ranking becomes a signed scientific verdict.

## The Design Problem in One Sentence

VCDesign formulates cellular intervention design as **finite-budget ranking over a variable candidate set**: a solver ranks feasible interventions for a requested source-to-target transition, and evaluation scores the *executable top-B prefix* of that ranking using independently measured, held-out outcomes. The framing shift is stated in the repository tagline — *"Rank the experiments worth running, not just the intervention identity"* — the deliverable is an ordered short list an experimenter can actually afford to run, not a single best prediction.

Sources: [README.md](README.md#L43-L47), [README.md](README.md#L24-L24)

Three operational consequences follow directly. First, a *candidate pool* — not a fixed one: the scored pool varies in size and composition per query. Second, a *budget*: only the first B picks are graded, because only those would be executed. Third, *outcome-based grading*: the solver never sees the utility it is graded on; that utility is measured independently. Both deployment routes in the repository (direct response retrieval when candidate responses exist, and predicted-effect scoring when they do not) feed this identical downstream interface.

Sources: [README.md](README.md#L55-L78)

## Formal Objects of the Formulation

The vocabulary is small and every term has a unique code anchor. Before reading the diagram below: queries and candidates are **identities in a shared feature space** (the "IDENTITY" metric space with `W = I`, i.e., plain Euclidean inner products); the direction and response vectors are *latent* — never observed directly — and only noisy cross-view estimates of their inner products are ever computed.

| Object | Symbol | Meaning in code | Owning contract |
| :--- | :--- | :--- | :--- |
| Query | $q$ | One source→target transition identity | `utility_gt_v2/contract.py` |
| Candidate | $c$ | One CRISPRi intervention (gene-level knockdown) | `four_context_v1/contract.py` |
| Transition direction | $d^*_q$ | Latent unit-consensus target of query $q$ | `utility_gt_v2/contract.py` |
| Candidate response | $r^*_c$ | Latent effect direction of candidate $c$ | `utility_gt_v2/contract.py` |
| Budget | $B$ | One of $\{10, 20, 50\}$; primary is 20 | `decision_alignment_v1/contract.py` |
| Legal pool | — | Self-excluded candidates of one stratum, size ≥ max budget | `evaluation_contract_v1/metrics.py` |

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L5-L11), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L80-L81), [decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L22-L28)

```mermaid
graph TD
    subgraph DT["Decision-time inputs — firewall-safe"]
        K["Candidate static knowledge<br/>STRING + MAP-KG features"]
        S["Source / control cell state"]
    end
    subgraph LAT["Latent objects — never observed directly"]
        Q["Query q: source→target transition"]
        D["d*_q — latent transition direction"]
        C["Candidate c: CRISPRi intervention"]
        R["r*_c — latent candidate response"]
    end
    subgraph DEC["Decision"]
        SCORE["Solver f(knowledge, state) → s_qc"]
        ORDER["stable_order: self-exclusion,<br/>descending score, ascending-ID ties"]
        TOPB["Top-B prefix, B ∈ {10, 20, 50}"]
    end
    subgraph EVAL["Outcome-based evaluation"]
        V["V_qc = 2⟨r*_c, d*_q⟩ − ‖r*_c‖²"]
        GT["Held-out utility row"]
        NRU["nRU@B → BU@20"]
        VER{"POSITIVE / NULL / NEGATIVE"}
    end
    Q --- D
    C --- R
    D --> V
    R --> V
    K --> SCORE
    S --> SCORE
    SCORE --> ORDER --> TOPB
    V --> GT
    GT --> NRU --> VER
```

Sources: [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L158-L165), [open_vocab_dual_encoder_v1/metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L12-L25)

## What a Candidate Is Worth: The Latent Utility

The grading quantity is the **reduction in squared endpoint distance** a candidate buys for a query. In exact latent terms:

$$V_{qc} = \lVert d^*_q \rVert^2 - \lVert r^*_c - d^*_q \rVert^2 = 2\langle r^*_c, d^*_q\rangle - \lVert r^*_c \rVert^2$$

A positive $V_{qc}$ means applying candidate $c$ lands the cell closer to the transition goal than doing nothing; $V = 0$ is a no-op; $V < 0$ is harmful. Three deliberate design choices are documented in the contract docstring: **no denominator** (the earlier normalization by an estimate of $\lVert d^*_q \rVert^2$ was removed), **no clipping**, and **no per-query rescaling** — the code that computes the four-way estimate applies all three verbatim.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L27-L45), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L155-L167)

> [!TIP]
> The removed no-op denominator looks harmless because it is a per-query constant — it never changed a within-query ranking. But when the energy estimate came out *non-positive*, dividing by it flipped the sign of every utility in the row and produced a catastrophic metric tail. The fix works **by construction, not by filtering**, and it is safe because the ranking metric (nRU) is exactly invariant to a per-query affine transform with a *positive* multiplier — the old denominator was a negative multiplier precisely in the failure case.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L42-L50)

## Unbiased by Construction: Two-View Estimation

Neither $d^*_q$ nor $r^*_c$ is ever observed; only **cross-view inner products** are computed. Every perturbation batch is assigned to view A or view B by a deterministic SHA-256 hash bit (131 A-batches, 136 B-batches in the frozen K562 lock), and a quarter refinement $\{Q0..Q3\}$ nests inside that split. Both views must independently clear a minimum-cell threshold (25 cells per identity per view) before an identity participates at all.

Sources: [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L19-L30), [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L33-L44), [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L68-L74)

The estimator then takes a **cross-view Gram matrix** $M = \text{view}_A \cdot \text{view}_B^\top$, where $M[i,j] = \langle \text{first}_i, \text{second}_j \rangle$ under $W = I$, and writes the utility as the *four-way* estimate:

$$V[q, c] = M[c, q] + M[q, c] - M[c, c]$$

Because every term multiplies one vector from view A against one vector from view B, **no vector ever multiplies itself**, so the estimator is unbiased for the latent quantity instead of being inflated by measurement noise energy. The same cross-view logic supplies the query's own transition energy $E_q = \langle d_A^q, d_B^q \rangle$, which is unbiased for $\lVert d^*_q \rVert^2$ since the noise cross-term vanishes in expectation over disjoint batches. A guard, `physical_bound_violation`, flags $V > E_q$ — an implied negative squared distance — and reads it as *estimator variance*, not as a candidate that overshoots the goal.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L83-L99), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L155-L167), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L176-L182), [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L100-L127)

```mermaid
flowchart LR
    A["Perturbation batches"] -->|"SHA-256 hash bit<br/>REPLOGLE_BATCH_DISJOINT_V1"| B1["View A — 131 batches"]
    A --> B2["View B — 136 batches"]
    B1 --> G["Cross-view Gram<br/>M = view_A · view_Bᵀ"]
    B2 --> G
    G --> E["E_q = diag(M)<br/>permutation null → BH-FDR 0.05"]
    G --> V["V[q,c] = M[c,q] + M[q,c] − M[c,c]"]
    E -->|"eligible queries only"| P["Legal pool per stratum<br/>(self-excluded)"]
    V --> P
    P --> R["Rank → RU@B → nRU@B"]
    R --> M["BU@20 primary +<br/>MU / HvHit / PHR / QWR"]
    M --> D{"Paired per-row median,<br/>query-gene cluster bootstrap"}
    D -->|"majority ≥ 2 contexts,<br/>median gain ≥ 0.005"| AD["ADOPT_NEW_METHOD"]
    D -->|"otherwise"| KP["KEEP_INCUMBENT"]
```

Sources: [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L16-L32)

## Which Queries Are Questions: Eligibility

Not every identity can host a query. The formulation's Phase-1 rule states: *a query is only a question if its transition is measurable at all*. The frozen rule is BH-FDR at level 0.05 applied to a one-sided permutation p-value of the shared latent transition energy $E_q$, **plus** a requirement that the energy itself be positive. The null costs nothing extra to compute: row $q$ of the cross-view Gram already contains $\langle d_A^q, d_B^j \rangle$ for every mismatched partner $j$ — the identical statistic under the hypothesis that identity pairing carries no signal. With $m = n - 1$ mismatched partners, the p-value is written $(1 + b)/n$, so the smallest attainable value is $1/n$, which bounds how small an FDR level can ever be met.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L13-L25), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L102-L121), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L59-L71)

Crucially, the rule is **pre-registered, not calibrated**: the level is prescribed by the frozen instruction and applied to the $G_{\text{select}}$ role unchanged, and the module records `GATE_SELECTED_FROM_G_SELECT = False` — nothing in it may read a pass count, a model score, or a reproducibility number in order to set its own threshold. The eligibility object carries the full audit trail per identity: energy, p-value, q-value, FDR pass, positive energy, and the final decision.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L59-L71), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L73-L131)

## The Action Extension: Attenuation-Only Intervention Strength

The base formulation is direction-only; a separate frozen contract extends the action space to **attenuation**: an intervention strength $a \in [0, 1]$, frozen before any result and never widened, because amplification is not assumed to be biologically available. The deployment utility becomes a per-pair quadratic:

$$J_{qc}(a) = 2\,a\,s_{qc} - a^2 R_c, \qquad s_{qc} = \langle r_c, d_q \rangle, \quad R_c = \lVert r_c \rVert^2$$

which equals $\lVert d_q \rVert^2 - \lVert a\,r_c - d_q \rVert^2$ — the same squared-endpoint-distance semantics as $V_{qc}$, with $a = 1$ recovering the fixed-endpoint value as a slice of the same family.

Sources: [action_conditioned_utility_v1/contract.py](src/gene_open_inverse/action_conditioned_utility_v1/contract.py#L4-L19)

The closed-form optimum is what makes this extension scientifically interesting rather than decorative: at the interior stationary point $a = s/R$, the value collapses to $s^2/R = \lVert d_q \rVert^2 \cos^2(r_c, d_q)$ — the candidate's **magnitude cancels completely**, so any interior candidate is worth exactly its squared directional alignment scaled by a per-query constant. Ranking by the attenuation-aware optimum is therefore ranking by cosine *except* in the boundary regime $s \geq R$, where a candidate is too weak to reach its own optimum even at full strength and is penalized for it. This is why the policy comparison below is a real test rather than a foregone conclusion.

Sources: [action_conditioned_utility_v1/contract.py](src/gene_open_inverse/action_conditioned_utility_v1/contract.py#L21-L30)

| Ranking policy | Behavior | Relationship to cosine |
| :--- | :--- | :--- |
| `ATTENUATION_AWARE` | Maximizes $J_{qc}(a)$ on $[0,1]$ | Cosine-equivalent in the interior; penalizes over-magnitude candidates at the boundary |
| `DIRECTION` | Ignores $a$; ranks by $s_{qc}$ | Cosine up to per-query scale |
| `FIXED_ENDPOINT` | Fixes $a = 1$ | Magnitude-sensitive: strong off-direction candidates can outrank well-aligned weak ones |
| `GOAL_INDEPENDENT` | Goal-blind baseline | No transition signal |

All policies are graded under **one shared utility** — the comparison is meaningful only if every policy is scored by the same $J$.

Sources: [action_conditioned_utility_v1/contract.py](src/gene_open_inverse/action_conditioned_utility_v1/contract.py#L37-L44), [action_conditioned_utility_v1/contract.py](src/gene_open_inverse/action_conditioned_utility_v1/contract.py#L21-L30)

## From Ranking to Numbers: nRU and the Budget Metric Family

A solver emits scores; the formulation then fixes the *entire* path from scores to a number. Ordering is `stable_order`: descending score, ties broken by ascending candidate ID, with the query itself excluded from its own pool — so a method emitting constant scores gets a *deterministic* ordering, not a favorable one. The legal pool must contain at least the largest deployment budget (50) after self-exclusion, or the contract raises rather than silently shrinks.

Sources: [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L12-L13), [open_vocab_dual_encoder_v1/metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L12-L25), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L70-L84)

The raw score is the **discounted Ranked Utility** $\text{RU@}B = \frac{1}{Z_B}\sum_{r=1}^{B} d_r\, U_{(r)}$ with $d_r = 1/\log_2(r+1)$ fixed and never tuned. It is then normalized into the headline metric:

$$\text{nRU@}B = \frac{\text{RU@}B - \text{RU}_{\text{rand}}}{\text{RU}_{\text{oracle@}B} - \text{RU}_{\text{rand}}}$$

with two properties worth internalizing: the value is **not clipped**, so worse-than-random is negative; and the denominator has an absolute floor of $10^{-8}$, with an identifiability gate that *stops the comparison* rather than reporting a ratio without scale when more than 1% of queries have degenerate denominators (an oracle indistinguishable from random at that budget).

Sources: [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L35-L59), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L101-L116), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L143-L152)

> [!TIP]
> The random reference needs **no Monte Carlo**: under a uniform permutation the expected utility is identical at every rank, so the discount weights cancel and $\text{RU}_{\text{rand}}$ is simply the plain mean over the legal pool. This is why the nRU denominator is a closed-form per-query object (`QueryReferences`) computed once and reused across every method being compared.

Sources: [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L70-L84)

The per-row metric family, all evaluated on the same ranked prefix of the self-excluded legal pool:

| Family | Role | Per-row definition | Requires |
| :--- | :--- | :--- | :--- |
| **BU@B** | Primary | Exactly the frozen `nRU@B` identity | Utility row |
| **MU@B** | Secondary | Mean of picked utilities | Utility row |
| **HvHit@B** | Experimental efficiency | Count of picks ≥ 95th percentile of legal utilities | Utility row |
| **PHR@B** | Validity guardrail | Fraction of picks with realized $J > 0$ | Realized $J$ matrix — never approximated |
| **QWR** | Consistency | Two forms: `paper` = wins/all rows vs. BASE; `gate` = wins/(wins+losses) vs. incumbent | Two BU vectors |

Sources: [evaluation_contract_v1/metrics.py](src/gene_open_inverse/evaluation_contract_v1/metrics.py#L1-L5), [evaluation_contract_v1/metrics.py](src/gene_open_inverse/evaluation_contract_v1/metrics.py#L17-L69), [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L11-L14)

## Information Regimes: SEEN vs. MASKED

The formulation distinguishes two information regimes, and every experiment declares which one it runs in. They correspond exactly to the two deployment routes from the README: when measured candidate responses are available at decision time, direct response-profile retrieval applies (`SEEN`); when they are not, predicted-effect scoring applies (`MASKED`). Every solver arm in the repository runs both — `REGIMES = ("SEEN", "MASKED")` and `MODES = ("effect_only", "fused")` appear in the arm contracts — but the **decision regime is MASKED**, with SEEN retained as a companion, because the open-vocabulary question is what happens when the candidate's own response was never measured.

| Aspect | SEEN regime | MASKED regime (decision) |
| :--- | :--- | :--- |
| Candidate response at decision time | Measured, available | Excluded |
| Scoring route | Direct profile retrieval | Predicted-effect scoring |
| Role | Companion / ceiling analysis | Decisive for adoption |
| Candidate response in inference features | — | Forbidden by contract |

Sources: [README.md](README.md#L69-L78), [ppm_v1/contract.py](src/gene_open_inverse/ppm_v1/contract.py#L15-L19), [rwed_v1/contract.py](src/gene_open_inverse/rwed_v1/contract.py#L97-L105)

The MASKED regime is enforced by a **deployment firewall** written as contract constants: allowed inputs are candidate static knowledge and source/control state; forbidden inputs are the candidate perturbed state, the target perturbation outcome, and any held-context candidate response. One caveat is documented rather than hidden: response masking applies to the CED atlas, *not* to all prior supervision — the fixed base scorer was trained on 68% of masked candidate identities, and the manuscript additionally reports a base-scorer-unseen subset and a locked K562 identity test.

Sources: [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L158-L165), [README.md](README.md#L100-L104)

## Candidate Strata: Two Generalization Questions, Never One Number

Evaluation pools are partitioned into strata — `ALL`, `SEEN_CANDIDATE`, `UNSEEN_CANDIDATE`, `COMMON4` — with the contract stating that *context generalization and candidate generalization are different questions and are never collapsed into one number*. The four contexts (K562 anchor plus RPE1, HepG2, Jurkat) each carry per-context train/query rules: the anchor's K562 is queried only on `G_select`-role identities so the shared base ranker is never evaluated in-sample, and the anchor's `G_check` role is dropped entirely and never opened. New contexts qualify through a hard checklist that includes `no_candidate_response_in_inference_features` — the firewall as a data-admission criterion.

Sources: [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L119-L123), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L93-L107), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L109-L117), [four_context_v1/contract.py](src/gene_open_inverse/four_context_v1/contract.py#L71-L90)

## What Is Frozen, and What It Buys

The formulation terminates in a decision procedure whose every constant was fixed **before the first number existed**. Statistical inference is the *median of paired per-row differences* (mean reported beside it), resampled with 10,000 bootstrap replicates clustered by query gene, with `POSITIVE` meaning the lower interval end sits above zero. Adoption of a new method requires the primary metric gain to clear 0.005 with a majority in at least 2 of the 3 primary contexts; K562 with its 6255 unseen-candidate pool is declared a stress test — *limitation only, never decisive* — and the anchor's sealed `G_check` is reported on its pre-registered metric alone.

| Frozen choice | Value | Rationale encoded in the contract |
| :--- | :--- | :--- |
| Budgets | (10, 20, 50), primary 20 | Fixed deployment budgets, never swept |
| Utility metric space | $W = I$ | A noise-weighted $W$ is a later sensitivity analysis; choosing it from downstream scores would make the comparison circular |
| Eligibility level | BH-FDR 0.05 | Prescribed, `GATE_SELECTED_FROM_G_SELECT = False` |
| Rank discount | $1/\log_2(r+1)$ | Fixed, never tuned |
| Metric roles | BU primary; MU, HvHit, PHR, QWR auxiliary | Retired from paper: MBRU, Best@B, J RU@B |
| High-value threshold | 95th quantile of legal utilities | Fixed quantile, not data-driven |
| Adoption thresholds | Gain ≥ 0.005, majority ≥ 2, QWR gate 0.5 | Verdict vocabulary: POSITIVE / NULL / NEGATIVE |

Sources: [evaluation_contract_v1/contract.py](src/gene_open_inverse/evaluation_contract_v1/contract.py#L8-L32), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L5-L11), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L35-L37)

Integrity is enforced mechanically: the alignment contract file is SHA-256 hashed, and every artifact records that hash — if the file is edited, the check fails and the run stops rather than reporting numbers under a contract that no longer says what it said. This is why the constants above can be cited as properties of the *formulation* rather than configuration choices of some particular run.

Sources: [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L1-L11), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L28-L29)

## How the Formulation Maps to the Source Tree

Each formulation object is owned by exactly one module, and the dependency direction is acyclic: measurement split → utility/eligibility estimators → ranking primitives → per-row metrics → frozen protocol. Reading the module names below is reading the formulation's table of contents; the prerequisites for the diagram are the two-view split (top-left) and the nRU family (center), both defined earlier on this page.

```mermaid
graph TD
    subgraph M["measurement_v2_quad"]
        SP["split.py<br/>A/B view + quarter assignment,<br/>eligibility thresholds"]
    end
    subgraph U["utility_gt_v2"]
        EL["eligibility — BH-FDR gate,<br/>permutation null"]
        LV["latent_value — V[q,c]<br/>four-way cross-view estimate"]
    end
    subgraph A["action_conditioned_utility_v1"]
        ACU["attenuation contract,<br/>J_qc(a), view statistics"]
    end
    subgraph DA["model/decision_alignment_v1"]
        PRIM["RU@B / nRU@B primitives,<br/>QueryReferences, identifiability gate"]
    end
    subgraph E["evaluation_contract_v1"]
        EC["contract.py — frozen protocol<br/>budgets, bootstrap, verdicts"]
        MET["metrics.py — per-row<br/>BU / MU / HvHit / PHR / QWR"]
    end
    subgraph F["four_context_v1"]
        FC["contexts, train/query rules,<br/>strata, deployment firewall"]
    end
    SP --> EL
    SP --> LV
    SP --> ACU
    LV --> PRIM
    EL --> FC
    PRIM --> MET
    EC --> MET
    FC --> MET
```

Sources: [evaluation_contract_v1/metrics.py](src/gene_open_inverse/evaluation_contract_v1/metrics.py#L6-L9), [measurement_v2_quad/split.py](src/gene_open_inverse/measurement_v2_quad/split.py#L1-L10)

The import graph in `evaluation_contract_v1/metrics.py` makes the last two edges concrete: it pulls `normalized_ranked_utility` and `query_references` from the alignment primitives and `stable_order` from the dual-encoder metrics, then combines them with the protocol constants from `evaluation_contract_v1/contract.py` — the per-row metric code is nothing more than the formulation, assembled.

Sources: [evaluation_contract_v1/metrics.py](src/gene_open_inverse/evaluation_contract_v1/metrics.py#L6-L15)

## Key Invariants to Carry Forward

Five invariants summarize the formulation's character and will recur on every subsequent page. **Unbiasedness by construction**: two disjoint measurement views, so no estimator term is a vector's self inner product. **Failure removal, not failure filtering**: the no-op denominator was deleted rather than patched, exploiting nRU's exact invariance to positive per-query affine transforms. **Deterministic tie-breaking**: constant scores yield the ascending-ID order, never a favorable one. **Stop rather than rescale**: degenerate nRU denominators and PHR without a realized-$J$ matrix halt evaluation instead of producing approximations. **Pre-registration over calibration**: thresholds (FDR 0.05, gain 0.005, quantile 0.95, majority 2) are frozen constants, and the code carries explicit flags proving they were not selected from the data they gate.

Sources: [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L42-L50), [model/decision_alignment_v1/contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L143-L152), [open_vocab_dual_encoder_v1/metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L17-L25), [evaluation_contract_v1/metrics.py](src/gene_open_inverse/evaluation_contract_v1/metrics.py#L29-L30), [utility_gt_v2/contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L59-L71)

## Where to Go Next

With the objects, utility, and metric family in place, the natural progression follows the catalog: **[Budget Utility Metrics (BU@B)](15-budget-utility-metrics-buatb)** develops the nRU family in full depth, including the retired MBRU lineage hinted at here; **[Four-Context Data Packs](13-four-context-data-packs)** shows how the query/candidate/stratum objects are materialized as datasets; and **[Architecture Overview](6-architecture-overview)** places the arms (BASE, CED, PPM, RWED) that consume this decision interface. If you want the estimator before the evaluation, proceed to **[Response Basis via Randomized SVD](7-response-basis-via-randomized-svd)**; if you want the guardrails first, **[Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls)** expands the MASKED-regime firewall introduced above.
