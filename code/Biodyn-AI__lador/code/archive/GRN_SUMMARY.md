# Tensor models vs. other SCFMs and baselines on GRN inference

> **Archived.** This is an earlier internal summary, kept for reference. The paper supersedes it. Its numbers were measured under other settings (ground truth, factor panel, negative set) and differ from the paper's. Where the two disagree, use the paper.

*2026-08-09. Full numbers, controls and retractions: `route_a/scgpt/BENCHMARK.md`
(★ CONSOLIDATED HEADLINE + Addenda 1–13).*

Our bilinear-FFN transformers (314M, 1.13B) benchmarked against **scGPT, Geneformer-30M,
Geneformer-V2-104M, MaxToki-217M/1B, ours52M**, plus **co-expression, gene popularity and random**.
Two ground truths: curated annotation (DoRothEA/TRRUST) and **measured CRISPRi knockouts** (Replogle
K562 + RPE1, 620 TFs). Layer choice and combiner weights fitted on one tissue, applied unchanged to
five held-out tissues.

**Only runnable methods are ranked.** Scores derived from the ground truth's own edge counts
(in-degree, the configuration model) reach AUROC 0.851 / P@20 0.640 but require the network they
predict — reported as a benchmark property, not a competitor.

---

## 1. Annotation recovery — AUROC under the 2-D null (co-expression + abundance matched)

| model | probe | **AUROC 2-D** | P@20 | hit@10 |
|---|---|---|---|---|
| **ours1.13B** | attn+FFN cross-probe | **0.627** | 0.222 | 0.309 |
| **ours1.13B** | FFN combined | **0.622** | **0.231** | 0.290 |
| **ours314M** | FFN (single layer) | **0.613** | 0.123 | 0.300 |
| **ours314M** | FFN combined | **0.609** | 0.190 | 0.293 |
| Geneformer-30M | attn combined | 0.555 | 0.076 | 0.360 |
| Geneformer-V2-104M | attn combined | 0.552 | 0.069 | 0.349 |
| MaxToki-1B | attn combined | 0.548 | 0.106 | 0.272 |
| ours1.13B | attn combined | 0.543 | 0.149 | **0.434** |
| scGPT | attn combined | 0.539 | 0.102 | 0.305 |
| MaxToki-217M | attn combined | 0.538 | 0.066 | 0.410 |
| scGPT | cosine | 0.520 | 0.125 | 0.177 |
| co-expression | — | 0.501 | 0.067 | 0.184 |
| random | — | 0.501 | 0.052 | 0.166 |

**Our tensor models lead every other SCFM by a wide margin under the 2-D null: 0.606–0.627 vs a best
non-ours of 0.555.** The gap (~0.07 AUROC) is larger than the spread among all five competing models
combined. **The bilinear FFN is the reason** — our own attention probe scores 0.543, in the same band
as everyone else's. It is the architecture, not the training data.

Cross-layer combination (idea 6) adds a further **+0.019** over the best single layer.

## 2. Measured CRISPR perturbation — AUROC on real knockouts

Whole-ranking AUROC against measured |ΔE|, Replogle. All models scored on the same TFs, same tissue
prep, combiner weights fitted identically.

| method | **RPE1** (149 TFs) | **K562** (470 TFs) |
|---|---|---|
| gene responsiveness a(h)\* | 0.7806 | 0.5626 |
| **ours314M FFN** | **0.5736 [0.5644, 0.5827]** | 0.5168 [0.5144, 0.5192] |
| **ours1.13B FFN** | 0.5625 [0.5543, 0.5706] | **0.5192 [0.5167, 0.5219]** |
| co-expression | 0.5535 [0.5452, 0.5619] | 0.5079 [0.5060, 0.5098] |
| scGPT attention | 0.5422 [0.5346, 0.5499] | 0.5071 [0.5049, 0.5092] |
| popularity | 0.5269 | 0.5066 |
| DoRothEA (the ground truth itself) | 0.5016 | 0.5010 |
| MaxToki-217M attention | 0.4862 | 0.5006 |
| random | 0.5004 | 0.5004 |

\*a per-gene constant — "which genes move at all" — assigns every TF the same targets, so it is not a
network method.

**Our tensor models are the best runnable predictors of real CRISPR knockouts in both cell lines**,
ahead of co-expression, scGPT attention, popularity and the curated database itself, with
non-overlapping intervals. Only the TF-agnostic responsiveness prior scores higher.
**MaxToki-217M is at or below random** in both lines. scGPT attention is third, behind co-expression
on RPE1 and level with it on K562.

**The counterweight:** at the *head* of the ranking, co-expression wins. Fold-enrichment of the top-20
predictions among genes that actually respond — RPE1: co-expression **2.99**, scGPT attention 2.71,
ours314M 1.53; K562: co-expression 1.25, scGPT attention 1.22, ours 1.08–1.10. So our model is better
**across the whole ranking**, co-expression is better **at the very top**. Both are real and they
describe different parts of the list; which matters depends on how many candidates you can test.

## 3. Four caveats

1. **Much of the annotation skill is gene popularity.** Match negatives on identical popularity and
   every method falls to ~0.50–0.52. That control is database-internal and describes a situation that
   cannot occur in deployment — it says what the model learned, not what it delivers — but it means
   the mechanism is "which genes are commonly regulated", not "which genes *this* TF regulates".
2. **On the high-confidence subset our lead is unresolved, not lost.** Restricted to DoRothEA A+B+C,
   scGPT scores 0.063 and ours 0.047–0.049 on P@20 — **the confidence intervals overlap**, so neither
   is established as better on that subset. The union-level advantage came substantially from level-D
   edges (88% of the union). On the same subset, 1.13B ≈ 314M, so scale gives no benefit there.
3. **Forward and reverse need different probes.** FFN wins forward (P@20 0.231), attention wins reverse
   (hit@10 0.434). Ship two methods, never one score.
4. **Absolute level is low** — ~1–2 real edges per 20 predictions.

**Unique to us and unchallenged:** the *antisymmetric* half of the bilinear FFN predicts **edge
direction** (0.551). No prior art found; the standard bilinear-interpretability reference explicitly
discards this component, and no attention model shows it at any scale.

## 4. Wet lab — gated off by a free experiment

The aligned assay is **binding** (ChIP/CUT&RUN), not knockdown: DoRothEA is binding-derived, and the
models provably do not predict knockdown response.

Public-data version first — **ChIP-Atlas**, 17 TFs, 1,661 pairs, each novel predicted edge matched to a
control of **exactly equal popularity** and nearest co-expression and abundance:

> **novel predictions bound 53.2% vs matched controls 60.7% — paired −7.5% [−10.6%, −4.6%]**,
> significantly *negative*; 12 of 17 TFs below 1.0.

**Do not commission wet-lab validation of these predictions.** One afternoon on a public database
answered what would have cost thousands at the bench.

## 5. What is still worth running

1. **Tighten the ChIP negative** (~1 day, free): stricter binding threshold (background is 53–61%,
   little headroom) and matched-cell-type ChIP rather than the pooled compendium.
2. **Re-run MaxToki / Geneformer / ours52M on the high-confidence target** — their rankings exist only
   under the weak one, and every model re-run so far changed order.
3. **Validate edge direction** against TF binding-site presence or time-course data, where direction is
   set by physics rather than curation. The one untested positive.
4. **If wet lab is ever justified:** CUT&RUN on ~5 TFs in the matched cell type, genome-wide, with
   matched controls — never a knockdown RNA-seq panel.
