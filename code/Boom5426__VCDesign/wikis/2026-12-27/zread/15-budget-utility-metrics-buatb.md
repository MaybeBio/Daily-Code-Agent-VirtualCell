

BU@B is the evaluation currency of VCDesign: a family of metrics that score an executable top-B prefix of a candidate ranking by *how much measured utility it delivers*, rather than by how many names it shares with another ranking. This page explains the frozen metric contract (`RU@B` → `nRU@B` → `MBRU`), the companion budget statistics (`Mean@B`, `HighValueCount@B`, `Best@B`), the ground-truth utility definitions those metrics grade against, and the cross-view grading protocol that makes the numbers trustworthy. Everything here lives in three modules: the frozen contract in `model/decision_alignment_v1/contract.py`, the ground-truth definitions in `utility_gt_v2/contract.py`, and the grading machinery in `utility_gt_v2/validate.py`.

Sources: [README.md](README.md#L31-L31), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L1-L11), [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L1-L15)

## Why Budget Utility, Not Identity Overlap

The design question BU@B answers is not "which candidates come back?" but "how much of the achievable value does the budget prefix capture?" The codebase states this trade-off explicitly: identity overlap punishes a disagreement about which near-equal candidate sits at rank 7 exactly as hard as a disagreement about a candidate worth ten times the median, while the deployment question is about the value. The primary endpoint is therefore graded in **decision units**: rank the pool by one measurement view, grade the resulting prefix under an independently measured view, and report what fraction of that view's own achievable value the prefix delivers.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L1-L15)

This framing has one non-negotiable precondition: the utility being graded must come from measurements that are statistically independent of the measurements used to rank. That is why the metric modules are paired with a frozen eligibility gate (Phase 1) before any grading happens (Phase 2) — a query only enters evaluation if its latent transition is measurable at all, decided by a permutation null and BH-FDR at level 0.05.

Sources: [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L1-L31), [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L57-L70)

## The Metric Stack: From Utility Row to MBRU

The whole metric is a four-stage reduction applied per query. Each stage is a small, frozen function; nothing in the chain is tuned.

```mermaid
flowchart TD
    A["Ground-truth utility row U of query q<br/>one value per candidate"] --> B["stable_order: descending score,<br/>candidate-ID tie-break, self excluded"]
    B --> C["Top-B prefix, ranks r = 1..B"]
    C --> D["RU@B = sum d_r * U_r / Z_B<br/>d_r = 1/log2(r+1)"]
    D --> E["nRU@B = (RU@B - RU_rand) / (RU_oracle@B - RU_rand)<br/>floor 1e-8, never clipped"]
    E --> F["MBRU = mean of nRU@10, nRU@20, nRU@50"]
    F --> G["Paired differences between arms,<br/>identity-cluster bootstrap"]
```

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L43-L58), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L121-L133)

## RU@B — Discounted Ranked Utility

`ranked_utility` computes RU@B as a DCG-style weighted sum of the utilities already arranged in predicted rank order, normalized by the discount mass `Z_B = Σ 1/log2(r+1)`. The rank discount is fixed, never tuned: rank 1 carries weight 1.0, rank 2 roughly 0.63, rank 50 roughly 0.177, so early selections dominate the score in proportion to their decision importance.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L43-L53), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L66-L72)

Two structural rules apply before the sum: the ordering must be a *legal* ordering (self-excluded, descending, deterministic under ties), and the pool must be long enough — `query_references` raises if the self-excluded legal pool is shorter than the largest deployment budget of 50. The ordering itself comes from `stable_order`, which uses `np.lexsort` on `(-score, candidate_id)`: descending score with an **ascending candidate-ID tie-break**, and self-exclusion implemented by writing `-inf` into the excluded slot.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L85-L103), [metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L17-L27)

> [!TIP]
> Self-exclusion is positional, never score-based. `utility_gt_v2.validate.legal_orders` removes the query identity by its column index so a score tie can never "smuggle the target intervention back in", and `four_context_v1.evaluate` passes `excluded_index=None` (not `-1`) for queries outside the stratum because `stable_order` would otherwise read `-1` as the last candidate and silently delete a real one.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L37-L55), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L1-L17)

## nRU@B — Normalization Against Random and Oracle

Raw RU@B values are not comparable across queries, because each query has its own achievable ceiling. The frozen contract therefore normalizes twice: the **random reference** `RU_rand` is the plain mean of the utility row over the legal pool — under a uniform permutation every rank carries the same expected utility, so the discount cancels and no Monte Carlo is needed — and the **oracle reference** `RU_oracle@B` is RU@B of the utility row itself sorted best-first. The denominator is `oracle − random`, guarded by the `1e-8` floor:

```
nRU@B = (RU@B − RU_rand) / max(RU_oracle@B − RU_rand, 1e-8)
```

nRU@B is deliberately **not clipped**: a selection worse than random scores negative, and that negativity is signal. The contract also exposes `rank_coefficients`, the exact derivative of MBRU with respect to the utility placed at rank r — so a two-element swap changes MBRU by exactly `(a(r_j) − a(r_i)) · (U_i − U_j)` with no tunable term.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L85-L103), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L106-L128), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L141-L161)

An identifiability gate protects the ratio: if the oracle ordering is nearly indistinguishable from random for a query, nRU has no scale there, and the contract stops the comparison rather than reporting it, allowing at most 1% degenerate queries.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L191-L200)

> [!TIP]
> nRU's invariance properties are why a historical bug mattered: an earlier utility definition divided by an estimate of `||d_q||²`. As a per-query constant it never changed within-query rankings, but whenever the estimate came out non-positive it *flipped the sign* of the whole row — reversing orderings instead of merely rescaling them. The fix was structural (drop the denominator), not filtering; the invariance holds exactly because nRU only cares about orderings under positive multipliers.

Sources: [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L34-L44)

## MBRU — The Mean Budget-Ranked Utility

`mbru_from_nru` collapses the three deployment budgets `(10, 20, 50)` with equal weights. Equal weighting is a commitment: a method cannot look good by excelling only at the budget that flatters it. In `utility_gt_v2` the comparison is additionally run in **both directions** — `first_ranks_second_grades` and `second_ranks_first_grades` — and the per-query MBRU is averaged over the two directions, so neither measurement side can enjoy a favorable role.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L23-L24), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L131-L133), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L30-L30), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L114-L117)

## The Companion Budget Metrics

`BU@B` in the manuscript is realized in code as a family computed together in `stratum_metrics` (and its sibling `topk_summary`). The headline paper numbers — "pooled paired BU@20 gain of +0.0492 ... and among 20 selections, 1.11 more top-5% candidates on average" — correspond to `Mean@20` and `HighValueCount@20`, which `stratum_metrics` emits side by side.

| Metric | Code symbol | Definition | Range | Role |
| :--- | :--- | :--- | :--- | :--- |
| BU@B | `Mean@B` | Mean ground-truth utility of the B selected candidates | unbounded | Headline budget utility |
| nRU@B | `normalized_ranked_utility` | (RU@B − random) / (oracle − random), floored, unclipped | can be negative | Scale-free per-budget score |
| MBRU | `mbru_from_nru` | Equal-weight mean of nRU@10/20/50 | can be negative | Primary decision-reproducibility endpoint |
| HighValueCount@B | `HighValueCount@B` | Count of picks at or above the 95th-percentile utility of the legal pool | 0..B | Value-concentration check |
| Best@B | `topk_summary.best` | Max utility among the B picks | unbounded | Top-pick quality |
| Set overlap | `set_overlap` | Fraction of shared identities in two top-B lists | 0..1 | Secondary diagnostic only |

Sources: [README.md](README.md#L69-L73), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L107-L137), [metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L30-L54), [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L110-L120)

Two more diagnostics round out the picture without entering decisions: `secondary_topk_diagnostics` reports self-excluded regret and oracle-top-B recall, and `oracle_ceiling` grades the pool using the utility itself to expose the ceiling any scorer is chasing.

Sources: [metrics.py](src/gene_open_inverse/model/open_vocab_dual_encoder_v1/metrics.py#L72-L96)

## Ground-Truth Utility: What Gets Graded

BU@B is meaningless without a credible U. The repository freezes two definitions of utility and grades each under the other's independent measurement:

| Aspect | Latent value `V_qc` | Incumbent cosine |
| :--- | :--- | :--- |
| Formula | `M[c,q] + M[q,c] − M[c,c]` over the cross-view Gram | Row-normalized cosine of a single measurement view |
| Statistical property | Two disjoint views per term → unbiased for `2⟨r*_c, d*_q⟩ − ‖r*_c‖²`; no self inner products | Single view; self inner products inflate with noise |
| Interpretation | Reduction in squared endpoint distance the candidate buys (decision units) | Dimensionless direction alignment |
| Independent grading pairs | `(Q0, Q1)` proposes, `(Q2, Q3)` grades | Side A proposes, side B grades |
| Known failure mode removed | No-op normalization dropped by construction (sign-flip tail) | Structurally immune to the energy-sign issue |

Sources: [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L26-L48), [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L164-L183), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L29-L30), [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L11-L15)

The utility row handed to `stratum_metrics` in the four-context evaluation is cross-view by construction: a view-0 query is graded by view-1 responses and vice versa (`cross_view_utility`), so the graded utility is independent of the query's own measurement batch.

Sources: [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L42-L45)

## The Cross-View Grading Protocol

The modules interact in a strict dependency chain — the frozen contract is imported downward, never sideways, and nothing in the grading path reads model scores:

```mermaid
flowchart LR
    OV["stable_order<br/>open_vocab_dual_encoder_v1.metrics"] --> DA["BUDGETS, discount,<br/>RU@B / nRU@B / MBRU<br/>decision_alignment_v1.contract"]
    DA --> VAL["grade, legal_orders,<br/>cluster_bootstrap, controls<br/>utility_gt_v2.validate"]
    GT["latent_value, cosine_value,<br/>eligibility gate<br/>utility_gt_v2.contract"] --> VAL
    DA --> EV["stratum_metrics, evaluate_arms<br/>four_context_v1.evaluate"]
    VAL --> EV
```

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L22-L26), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L22-L26), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L22-L26)

Within a Phase-2 run the two measurement quarters exchange roles:

```mermaid
sequenceDiagram
    participant A as Quarters Q0,Q1 (side A value)
    participant B as Quarters Q2,Q3 (side B value)
    participant P as Phase 2 grader
    Note over A,B: latent value, and cosine on its own two sides
    A->>P: propose ordering of candidate pool
    B->>P: grade prefix in nRU / MBRU
    B->>P: propose ordering of candidate pool
    A->>P: grade prefix in nRU / MBRU
    P->>P: average per-query MBRU over both directions
    P->>P: paired latent-minus-cosine difference + cluster bootstrap
```

Sources: [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L29-L30), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L107-L123), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L124-L139)

Because both estimators consume the *same cells* — the cosine uses sides A/B that the latent value splits into quarter pairs — the comparison is paired at the query level, which is what makes the paired-difference analysis legitimate.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L11-L15), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L1-L17)

## Uncertainty: Identity-Cluster Bootstrap

Every headline comparison is paired and bootstrapped. `cluster_bootstrap` resamples **queries** (the cluster unit is the query identity) with 10,000 replicates and a fixed seed, reporting CI95 for the mean and median plus the fraction of replicates above zero — a direct, model-free significance statement about the sign of the difference.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L89-L107), [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L27-L29)

Two supplementary readouts quantify *where* the metric's sensitivity lives. `boundary_flip` asks how often the independent view reverses the specific pair that decides the budget — the candidates at ranks B and B+1 — with chance level 0.5 by construction, so it measures whether rank-B decisions are actually distinguishable. `set_overlap` is retained as a diagnostic with its chance level `B/pool` reported alongside, but it never substitutes for utility grading.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L110-L120), [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L123-L141)

## The Control That Anchors the Metric

A reproducible metric can still be a vacuous one. If a utility definition ranks well mainly through a large query-independent component, then a policy that ignores the goal entirely reproduces most of the advantage. `goal_independent_order` implements exactly that control: rank every query by the candidate's mean utility across queries, excluding each query's own diagonal entry (the largest in its column by construction, which would leak self-similarity into a supposedly goal-blind policy). The column-mean policy is a *lower bound* on what goal-blind ranking can achieve — so any advantage a definition shows over it is an **upper bound** on its goal-conditioned content. The companion scripts stress-test this from three angles: `steelman.py` asks whether the selected prefixes physically move cells toward goals (`V > 0` under the *other* definition's independent view), `pool_composition.py` reruns the comparison with the candidate vocabulary restricted to eligible identities, and `mechanism.py` decomposes value variance into query-independent versus goal-conditioned shares.

Sources: [validate.py](src/gene_open_inverse/utility_gt_v2/validate.py#L175-L200), [steelman.py](src/gene_open_inverse/utility_gt_v2/steelman.py#L56-L92), [pool_composition.py](src/gene_open_inverse/utility_gt_v2/pool_composition.py#L1-L16), [mechanism.py](src/gene_open_inverse/utility_gt_v2/mechanism.py#L42-L75)

## Configuration Constants

| Constant | Value | Meaning |
| :--- | :--- | :--- |
| `BUDGETS` | `(10, 20, 50)` | Deployment budgets; `MAX_BUDGET = 50` |
| `DENOMINATOR_FLOOR` | `1e-8` | Absolute nRU denominator floor |
| `MAX_DEGENERATE_FRACTION` | `0.01` | Identifiability gate on degenerate queries |
| `BOOTSTRAP_REPLICATES / SEED` | `10000 / 20260916` | Fixed, reproducible resampling |
| `PRIMARY_FDR / SENSITIVITY_FDR` | `0.05 / (0.01, 0.10)` | Eligibility gate levels, never tuned on outcomes |
| `HIGH_VALUE_QUANTILE` | `0.95` | Threshold for HighValueCount@B |
| `ALIGNMENT_CONTRACT_SHA256` | `2c2d00ba…63c1f` | Hash check; a mismatch stops the run |

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L23-L40), [contract.py](src/gene_open_inverse/utility_gt_v2/contract.py#L62-L64), [evaluate.py](src/gene_open_inverse/four_context_v1/evaluate.py#L29-L29)

The contract hash is more than documentation hygiene: `verify_contract` recomputes the SHA-256 of the frozen contract file and fails the run if the file no longer says what the numbers assume — the evaluation cannot silently drift under an edited metric definition.

Sources: [contract.py](src/gene_open_inverse/model/decision_alignment_v1/contract.py#L33-L40)

## Running It and Where to Go Next

The Phase-1/Phase-2 pipeline is one command that writes a single JSON record plus per-query arrays (`G_select_eligible.npy`, `per_query__*.npy`, …), with flags in the record asserting `trained_anything: False` and `read_G_check: False` — the metric layer is verifiably insulated from training and model selection.

Sources: [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L224-L241), [run.py](src/gene_open_inverse/utility_gt_v2/run.py#L180-L186)

To continue through the catalog: the ground-truth utilities graded here are produced from the data packs described in [Four-Context Data Packs](13-four-context-data-packs), and the model whose prefixes BU@B grades is covered in [Training Pipeline and Locked Checkpoints](12-training-pipeline-and-locked-checkpoints). Next, see the same metric applied against competitors in [External Baselines: GEARS and CellNavi](16-external-baselines-gears-and-cellnavi) and [Response Masking and Open-Vocabulary Analyses](17-response-masking-and-open-vocabulary-analyses), then the testing discipline behind these modules in [Contract-and-Protocol Testing Pattern](18-contract-and-protocol-testing-pattern) and [Leakage Prevention and Evaluation Firewalls](19-leakage-prevention-and-evaluation-firewalls).