# ICMLA 2027 research brief

**Working title — Can a 4B Language Model Reproduce Reference-Based Single-Cell Annotation in Pediatric Cancer?**

**[Master Research PRD and Experimental Plan](https://github.com/rs25-labs/icmla-2027/blob/HEAD/docs/MASTER_RESEARCH_PRD.md)** · [Project overview](https://github.com/rs25-labs/icmla-2027/blob/HEAD/docs/PROJECT_OVERVIEW.md) · [Implementation](https://github.com/rs25-labs/icmla-2027/blob/HEAD/docs/IMPLEMENTATION.md)

The internal and external neuroblastoma evaluations are complete for [combined-v1](https://github.com/rs25-labs/icmla-2027/blob/HEAD/docs/combined-v1.json). See [Phase 2 gate P2-G1](https://github.com/rs25-labs/icmla-2027/blob/HEAD/docs/P2-G1.md) for retrieval versus Nemotron, the disagreement audit and the planned Gemma comparison. The original planning brief below is preserved for context.

**Original plan — 19 December 2026.** Target the ICMLA main conference regular paper. At the time of this brief, only the historical neuroblastoma study had results. The pilot design below was a proposal for approval. No new experiments, GPU purchases or conference submissions are authorized by this document.

## 1. Research direction

A research group with access to public data and limited specialist time wants to annotate new single-cell clusters. Can it reproduce the outputs of an established reference workflow from compact expression summaries? When should it send a case back through the full workflow? Would a simpler classifier do just as well?

The practical aim is to make pediatric cancer research easier to reproduce and less expensive to extend. The first scientific contribution would be a controlled measurement of what a compact model retains, where it fails and how much computation it saves or adds. A negative result is valuable if it identifies when the original pipeline or a simple classifier is preferable.

| Decision | Rationale |
|---|---|
| Keep neuroblastoma as the starting point | Existing data preparation, scoring code and failure analysis reduce startup work. |
| Use reproducible computational labels | A specialist is unavailable for comprehensive new annotation. Document the source of every label. |
| Start with one project and one 4B checkpoint | Isolate the effect of supervision before introducing model scale or cancer type. |
| Add osteosarcoma only after the pilot | It offers a meaningful transfer test, subject to reference quality and donor eligibility. |
| Defer active learning and extensive model comparisons | Each requires a separate question, comparison budget and evaluation set. |

**Claim boundary.** The primary outcome is agreement with a specified computational reference. Agreement cannot establish biological correctness, clinical utility, malignancy, subtype accuracy or expert time saved. The student may inherit systematic errors from its teacher. Keep any independently documented human assessment separate.

## 2. What the GTC project established

The previous project used OpenScPCA SCPCP000004 and NVIDIA Nemotron 3 Nano 4B. Its historical report describes a single reviewer and a LoRA adapter trained on 101 clusters from 12 donors. Development used 21 clusters from four donors. Testing used 67 clusters from four more donors across six samples. Of these, 57 had resolved identities and ten required review. The original study had prior whole-cohort exploratory exposure, a single training seed and an analyst-defined label map.

| Historical measure | Untuned | V1 adapter |
|---|---:|---:|
| Broad identity agreement on resolved clusters | 29/57 (50.9%) | 39/57 (68.4%) |
| Macro-F1 over nine reference groups | 0.301 | 0.465 |
| Explicit requests for review | 67/67 | 0/67 |
| Uncertain cases flagged by original response | 10/10 | 0/10 |

The separate V1 review pass caught one uncertain cluster and two resolved mismatches. Of 64 accepted cases, 39 matched, 16 disagreed and nine were uncertain. The paired records show 20 gains and ten losses. All eight previously matching stromal cases switched to endothelial. This motivates reporting errors by lineage and asking whether a model can abstain selectively. The prior same-family DeepEval scores are exploratory only.

**Provenance check before publication.** The earlier files describe expert review. The present project assumes no new specialist access. Confirm how earlier labels were actually produced, reviewer qualifications, independence and permission before reusing any human-reference claim. If unverified, omit that claim from the paper. Never relabel computational outputs as expert judgments. Train a fresh adapter from the unmodified base to isolate the new supervision source.

Historical records remain in the separate GTC 2027 workspace under `outputs/final-test-results/FINAL-TEST-REPORT.md`, `case-comparison.csv`, `locked-scoring-protocol.json` and `release/nemotron-single-cell-annotation/docs/STUDY.md`. These are provenance pointers. This repository does not contain the underlying records.

## 3. Smallest useful pilot

**One cancer · one project · one backbone · one new adapter.** Use existing eligible neuroblastoma donors. Keep the old four test donors closed during pilot development. The only GPU comparison initially proposed is untuned Nemotron versus the same checkpoint after computational supervision.

| Arm | Inputs and supervision | Purpose |
|---|---|---|
| Reference workflow | Full expression data, atlas and published reconciliation rules | Generate target labels and measure workflow runtime |
| Simple baseline | Regularized multinomial logistic regression on the same numeric marker evidence, trained on the same resolved targets | Determine whether an LLM adds value |
| Untuned 4B | Fixed expression packet and broad-label vocabulary | Estimate what the base model already knows |
| Adapted 4B | Identical inference packet and vocabulary, fresh LoRA trained only on training-donor targets | Estimate the effect of computational supervision |

### 3.1 Reproduce the reference first

1. Pin the [OpenScPCA neuroblastoma module](https://github.com/AlexsLemonade/OpenScPCA-analysis/tree/main/analyses/cell-type-neuroblastoma-04), upstream commit, ScPCA release, NBAtlas version, processed input checksums, R and Python environments and random seeds. Read the [entry script](https://github.com/AlexsLemonade/OpenScPCA-analysis/blob/main/analyses/cell-type-neuroblastoma-04/run-analysis.sh) and retain intermediate predictions.
2. Prefer the upstream mixed-language implementation initially. It uses R for SingleR and preprocessing, Python for scANVI/scArches and R Markdown for final ontology reconciliation. Verify availability of processed SingleCellExperiment objects, consensus annotations and reference files. Existing AnnData files alone may be insufficient.
3. Check atlas overlap with study donors and whether merged query preparation lets evaluation donors influence training labels. Document any transductive steps. If a split-specific run changes the published workflow, label it as a modified implementation and report the difference.
4. For a later Python port, compare cell keys, missing values, ontology IDs, per-lineage disagreement and final labels against a fixed upstream fixture. Wrapping SingleR through rpy2 preserves an R dependency. A replacement classifier is a new method. If original outputs cannot be reproduced, describe the implementation and limitations explicitly.

### 3.2 Turn cell labels into cluster targets

- Reuse sample-specific clustering wherever input versions permit. Join by project, sample, library and cell barcode. Reject duplicate keys and account for every unmatched cell. Never join by row order.
- Freeze a documented ontology-to-broad-lineage map before looking at model predictions. Retain ambiguous, unknown, mixed and unmapped categories. Preserve per-cell labels and cluster proportions for auditing.
- Proposed starting rule for development: require one lineage to account for at least 80% of all eligible cells in a cluster, counting unclassified cells in the denominator. Otherwise mark the cluster unresolved. Inspect 70% and 90% sensitivity on development only. This is our aggregation rule, separate from upstream cell annotation.
- Train the identity model on resolved training clusters. Retain unresolved clusters for evaluating review behavior. Report how many donors, clusters and cells are lost at every step. A mixed cluster and an uncertain model prediction are distinct phenomena.
- Generate input packets from expression alone. Remove donor IDs, teacher outputs, confidence values, reference annotations, revealing filenames and old reviewer rationales. Fit feature selection and scaling on training donors only. Do not invent expert reasoning to accompany a computational target.

### 3.3 Comparison protocol

Use the historical 12 training and four development donors where eligible. Recount clusters after matching. Do not assume the earlier 101/21 labels remain usable. Group repeated samples, libraries and derivative models by originating donor. If the pilot needs a technical smoke check, propose one training donor first and obtain approval before running it.

Use a fixed prompt, allowed labels, constrained output, input order, context budget and timeout across both 4B arms. Record checkpoint revisions, generation settings, seed, actual precision, adapter configuration and decoding failures. Retain every failure in the denominator and route failed calls to fallback separately. One seed is sufficient for feasibility only. Repeat the selected training recipe across at least three seeds before a robustness claim.

The old test results have already informed research choices. Treat any rerun there as a historical comparison. Reserve a previously unused cohort for confirmatory evidence and freeze the mapping, model and review rule before opening those results.

### 3.4 Outcomes and expansion decision

| Question | Measure |
|---|---|
| Does adaptation improve agreement? | Primary paired difference in macro-F1 on resolved development clusters, adapted minus untuned. Report the same contrast with logistic regression. |
| Who benefits or loses? | Per-lineage precision, recall, support, confusion matrix, donor-level scores and paired gains/losses. Include stromal versus endothelial errors. |
| Does abstention help? | Coverage, disagreement among accepted resolved cases, unresolved cases accepted and fallback rate. Keep the denominators separate. |
| Is the shortcut economical? | Wall time, GPU-hours, peak memory, cost per sample and per cluster, preprocessing, reference construction, training and fallback costs. |
| How stable is the result? | Show each donor and equal-donor means. Use paired donor resampling when enough donors are available. Four development donors support descriptive conclusions only. |

Compare the same end product at cluster level. The reference also returns cell-level information that the student does not provide. Compare cold-start and repeated-use costs separately. Include any reusable atlas model in the warm baseline. Break-even sample count equals incremental setup cost divided by per-sample savings including fallback, only when savings are positive.

**Proposed decision rules.** Advance to a larger model comparison if the adapter improves macro-F1 over both baselines, improves over untuned on at least three of four eligible development donors and has a plausible cost or reliability benefit. If eligibility changes, revisit this criterion before scoring. If logistic regression ties or wins, prioritize that finding and examine when language modeling adds value. If the labels cannot be traced or matched reliably, fix the reference first. These gates guide spending and do not establish statistical significance.

## 4. Expand one question at a time

Each stage starts only after reviewing the previous evidence. The full matrix is a menu for the research program. The ICMLA paper should include only comparisons needed to support its central claim.

| Stage | Add one question | Control and decision |
|---|---|---|
| A. Feasibility | Can we regenerate traceable labels and distill them? | Run the pilot above after approval. |
| B. Selective prediction | Can the model identify cases that need fallback? | Compare scoring policies at the same review budget on the same outputs. |
| C. Scale | Does a larger untuned model close the gap? | Start with Qwen3 4B and 32B, then add 14B and Gemma only if informative. |
| D. Transfer | Does a frozen policy generalize beyond the original dataset? | Evaluate a new neuroblastoma cohort or an osteosarcoma cohort first. Keep the second for replication. |
| E. Label efficiency | Can fewer teacher queries achieve comparable agreement? | Compare active selection with random selection under equal budgets. |

### Uncertainty and biological verification

Begin with a single-model score such as the gap between the top two normalized label probabilities, if available. Use a consistent scoring procedure for multi-token labels. Compare with self-reported confidence and an always-accept policy. Add cross-model disagreement only when a second model is already justified. Measure the extra inference cost.

Use a fixed, independently sourced marker panel to flag absent supporting evidence and contradictory markers. Distinguish unmeasured genes from observed zeros. Record panel provenance and overlap with the teacher or input features. A marker check is a consistency signal. It cannot independently validate the cell identity when derived from the same data.

Compare confidence alone, verifier alone and both together at a proposed 20% fallback budget, plus the full risk–coverage curve. Select thresholds on development donors only. Report the fraction of resolved disagreements caught, unresolved-reference cases flagged, accepted matches lost and invalid generations. If no expert is available, fallback means running the reference pipeline or leaving the case unresolved.

### Model shortlist and compute

| Open-weight checkpoint | Role | Training scope | Candidate Colab GPU for inference |
|---|---|---|---|
| [Nemotron 3 Nano 4B](https://huggingface.co/nvidia/NVIDIA-Nemotron-3-Nano-4B-BF16) | Existing architecture | Untuned and fresh LoRA in pilot | L4 24 GB BF16 if compatible, A100 fallback |
| [Qwen3 4B](https://huggingface.co/Qwen/Qwen3-4B) | Same-scale family control | Untuned, then LoRA for matched supervision | L4 24 GB BF16 |
| [Qwen3 14B](https://huggingface.co/Qwen/Qwen3-14B) | Intermediate scale | Untuned | A100 40 GB BF16 with limited batch size |
| [Qwen3 32B](https://huggingface.co/Qwen/Qwen3-32B) | Large generalist | Untuned | A100 40 GB at 4-bit, or 80 GB class for BF16 if feasible |
| [Gemma 3 12B IT](https://huggingface.co/google/gemma-3-12b-it) | Alternative family | Untuned | A100 40 GB BF16 |

A tuned Nemotron versus untuned Qwen comparison measures a deployment trade-off. Isolate scale using the Qwen family at matched precision, reasoning mode, evidence and generation budget. If using 4-bit throughout that series, include a small-model BF16 sensitivity check. Keep the large-model comparison on a single cohort first. Do not multiply all five checkpoints by every dataset, training fraction and review policy.

Earlier US planning estimates were approximately $0.19/L4-hour and $0.70/A100-40GB-hour, $9.99 per 100 pay-as-you-go units or monthly Pro allocation, and $49.99 for 600 monthly Pro+ units. The earlier $100–150 estimate was for broader exploration, with no approved spend. [Reported rates](https://fastero.com/blog/colab-compute-units) vary and [Colab does not guarantee GPU availability](https://research.google.com/colaboratory/faq.html). Check live rates, context requirements and training memory before purchasing. Use measured throughput for budgeting. The original Nemotron run used an A100, custom Mamba dependencies and constrained decoding. Verify compatibility before assuming L4 performance.

### Cohorts and transfer

| ScPCA project | Listed samples | Planned role and caveat |
|---|---:|---|
| [SCPCP000004](https://scpca.alexslemonade.org/projects/SCPCP000004) | 40 | Primary neuroblastoma project. Existing study used 20 eligible donors. |
| [SCPCP000027](https://scpca.alexslemonade.org/projects/SCPCP000027) | 16 | Bone marrow cohort, 11 neuroblastoma patients and five controls. Separate controls and account for tissue shift. |
| [SCPCP000023](https://scpca.alexslemonade.org/projects/SCPCP000023) | 52 | Osteosarcoma patient tumors and matched xenografts. Prefer patient tumors first. |
| [SCPCP000017](https://scpca.alexslemonade.org/projects/SCPCP000017) | 27 | Candidate independent osteosarcoma study. Verify overlap, nucleus protocol and reference coverage. |

The [neuroblastoma](https://scpca.alexslemonade.org/projects?diagnoses=Neuroblastoma) and [osteosarcoma](https://scpca.alexslemonade.org/projects?diagnoses=Osteosarcoma) listings total 135 downloadable samples across these four projects. This is an inventory count. Unique patients, usable clusters and independence require metadata checks. Keep xenografts paired with their source donor, report them separately and account for species differences.

The [osteosarcoma module](https://github.com/AlexsLemonade/OpenScPCA-analysis/tree/main/analyses/cell-type-osteosarcoma) describes OsteoCAR, SingleR, scANVI and reconciliation. The [entry script reviewed](https://github.com/AlexsLemonade/OpenScPCA-analysis/blob/main/analyses/cell-type-osteosarcoma/run-analysis.sh) ended after SingleR. Recheck the pinned version before use. SingleR-only outcomes must be labeled separately. The neuroblastoma module targets project 004 specifically. Verify reference suitability before extending it to bone marrow.

Freeze a shared ontology for comparable immune, endothelial and stromal groups. Evaluate cancer-specific or unseen classes separately as open-set cases. Start with zero-shot transfer. Later compare few-shot adaptation and pooled versus cancer-specific training on disjoint donors. Changes in teacher, tissue, sequencing protocol and disease can all alter agreement. Do not attribute the entire difference to cancer type.

### Active learning and alternatives

Use the same starting donors, seed labels and cumulative budgets of 25%, 50%, 75% and 100% of eligible training examples. Compare random acquisition with uncertainty-driven selection, then optionally verifier disagreement. Keep the evaluation donors fixed. At 100% the selected sets converge. Compare the learning curves and cost to reach a fixed score.

If the teacher must process an entire sample, charge a sample-level query. Selecting clusters after computing all labels measures simulated label efficiency only. Human effort savings require real reviewer time measurements. If later available, use independent reviewers for a blinded audit with documented provenance. An optional retrieval baseline can use training-donor exemplars only. Exclude development and test answers, and measure retrieval overhead. Keep retrieval, additional reviewer studies and LLM judging outside the pilot.

## 5. Paper strategy and schedule

**Candidate contribution.** A reproducible comparison of reference-based annotation, a simple classifier and compact language models under donor separation, with explicit fallback costs. The paper becomes more compelling if it explains which lineages fail and whether the selective policy transfers. Existing work already covers [LLM annotation and consensus](https://www.nature.com/articles/s41467-025-67084-x) and [uncertainty quantification in single-cell annotation](https://academic.oup.com/bioinformatics/article/41/10/btaf521/8257682). Complete a focused novelty review before asserting priority.

The [ICMLA call](https://www.icmla-conference.org/icmla27/callforpapers.html) emphasizes technical quality, originality, significance and clarity. Map these to controlled comparisons, a precise contribution relative to prior work, realistic costs and transparent denominators. The best paper award depends on reviewer and program committee recommendations.

| Target | Deliverable |
|---|---|
| December 2026–January 2027 | Approve protocol, resolve data access and provenance, reproduce the reference on a small authorized subset |
| February | Complete pilot, review failure modes and decide whether to expand |
| March | Test one selected extension, freeze final protocol and reserve an independent cohort |
| April | Complete evaluation, repeated runs, error analysis and full manuscript |
| May 1–10 | Internal review, anonymization, reproducibility checks and target submission by May 10 |
| May 15, 2027 | Main paper deadline at 11:59 p.m. Pacific time |
| June 15 / July 1 / July 20 | Main decision / camera-ready manuscript / pre-registration |
| December 14–16, 2027 | In-person conference. A registered author must present if accepted. |

[Official dates](https://www.icmla-conference.org/icmla27/keydates.html) also list special-session proposals March 8, special-session papers June 20 and workshop papers May 15. The regular main track is the target. Verify current requirements before submission.

**IEEE submission checklist**

- Use the [IEEE conference template](https://conferences.ieeeauthorcenter.ieee.org/write-your-paper/authoring-tools-and-templates/) in double-column format. [ICMLA instructions](https://www.icmla-conference.org/icmla27/howtosubmit.html) allow six regular pages plus up to two extra pages at $50 each, including references and all material. Aim for six, with eight as the absolute limit. The short poster category has separate limits.
- Proposed six-page allocation: introduction and prior work 1, data and reference 1, methods 1, experiments and results 1.5, discussion and limitations 0.5, references 1. Prioritize a pipeline figure, paired performance and cost table, and risk–coverage plot.
- Submit original work through [Microsoft CMT](https://cmt3.research.microsoft.com/ICMLA2027). Check GTC dissemination and any publication overlap before submission. Cite prior work in third person. Remove identifying authors, affiliations, links, figures and PDF metadata. Keep essential evidence in the paper because linked supplements are outside review.
- The [conference homepage](https://www.icmla-conference.org/icmla27/) describes IEEE Xplore consideration subject to scope and quality requirements. Recheck the venue and author attendance arrangements after acceptance.

## 6. Handoff to the new project

Use a separate local Git checkout for the project, GitHub for versioned source and plans, and an approved cloud GPU runtime only when needed. A new thread should start from this brief. Keep access-controlled data, per-case records, credentials, raw annotations, checkpoints and identifiable metadata outside Git. Check ScPCA, atlas, model and code terms before redistribution or cloud transfer.

**First decision for the next session:** approve or revise the single-project pilot, including label aggregation and the proposed expansion criteria. Before implementing, propose a one-donor reproduction check with purpose, inputs, expected outputs and cost. Wait for explicit approval before any tests, experiments or spending. Keep ideation to five one-line options and routine updates concise.

After approval, capture the protocol, environment lock files, dataset manifests, split hashes, label mapping, model revisions, prompts, scoring scripts and aggregate results. Log deviations and unsuccessful runs. Keep new findings separate from the historical GTC results.
