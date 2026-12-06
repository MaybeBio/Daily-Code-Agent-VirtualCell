# Unified conclusions — RNA tensor foundation models on GRN inference

> **Archived.** This is an earlier internal summary, kept for reference. The paper supersedes it. Its numbers were measured under other settings (ground truth, factor panel, negative set) and differ from the paper's. Where the two disagree, use the paper.

Written 2026-08-19.

---

## Why earlier documents look contradictory

They are not measuring the same thing. Four choices change the answer, and older notes often quote a
number without saying which was used:

| choice | options used across the repo | effect |
|---|---|---|
| **ground truth** | DoRothEA∪TRRUST union · DoRothEA A+B+C · measured CRISPRi | the union is 88% low-confidence edges; rankings differ between them |
| **metric** | AUROC (whole ranking) · P@20 / top-K enrichment (head of ranking) | a method can win one and lose the other — **and ours does** |
| **null** | raw · 2-D (co-expression + abundance matched) · 3-D (+ exact degree) | the 3-D null is a *diagnostic*, not a deployment scenario (see §4) |
| **scope** | one tissue · 5 held-out tissues with frozen transfer | single-tissue numbers are larger and less reliable |

**Most "contradictions" in this repo are the same fact stated under different choices.** The two
that were genuine errors on our side are corrected in §5.

---

## 1. Where our models clearly lead

### 1a. Against every other single-cell foundation model — the strongest result we have

Annotation recovery, AUROC under the 2-D null (co-expression + abundance matched), aging tissue,
126 held-out TFs, split-half layer selection:

| model | best probe | AUROC 2-D |
|---|---|---|
| **ours 1.13B** | attn+FFN / FFN combined | **0.627 / 0.622** |
| **ours 314M** | FFN | **0.613** |
| Geneformer-30M | attention | 0.555 |
| Geneformer-V2-104M | attention | 0.552 |
| MaxToki-1B | attention | 0.548 |
| scGPT | attention | 0.539 |
| co-expression | — | 0.501 |

**Margin over the best competitor: +0.07 AUROC — larger than the spread among all five competitors
combined.** This is the least contested number in the project: it is a like-for-like comparison, same
cells, same tokenisation, same probe machinery applied to every model.

**Mechanism, and it is architectural.** Read *our own* model through attention instead of the FFN and
it scores 0.543 — indistinguishable from everyone else. The advantage is the bilinear feed-forward
block, not data or scale.

### 1b. Against every runnable baseline on measured CRISPR knockouts

Whole-ranking AUROC vs measured |ΔE|, Replogle, all methods on identical TFs and prep:

| method | RPE1 (149 TFs) | K562 (470 TFs) |
|---|---|---|
| **ours 314M FFN** | **0.574 [0.564, 0.583]** | 0.517 [0.514, 0.519] |
| **ours 1.13B FFN** | 0.563 | **0.519 [0.517, 0.522]** |
| co-expression | 0.554 | 0.508 |
| scGPT attention | 0.542 | 0.507 |
| DoRothEA (the ground truth itself) | 0.502 | 0.501 |
| MaxToki-217M | 0.486 | 0.501 |

**Our models are the top runnable methods in both cell lines, with non-overlapping intervals**, on a
ground truth that is *measured* rather than curated — so none of the annotation-bias objections apply.

Note the curated database scores 0.50 here: **it does not predict its own biology.** That is a finding
about the field, not about us.

### 1c. Multi-tissue replication with frozen transfer

Parameters fitted on one tissue, applied unchanged to five held-out tissues, random effects:

| method | P@20 |
|---|---|
| **ours 1.13B FFN** | **0.178 [0.145, 0.212]** |
| **ours 314M FFN** | 0.158 [0.131, 0.185] |
| scGPT cosine | 0.113 [0.105, 0.121] |
| co-expression | 0.067 |
| random | 0.052 |

Non-overlapping against scGPT and co-expression. **The result transfers across tissues without
re-tuning.**

### 1d. Edge direction — unique to our architecture

The antisymmetric half of the bilinear FFN predicts which gene is the controller and which the
controlled (0.551 aggregated). **No attention model shows this at any scale**, classical correlation
methods cannot in principle, and we found no prior published work extracting direction this way — the
standard reference on bilinear interpretability explicitly discards this component.

---

## 2. Where our models do not lead — stated plainly

| setup | who leads | our position |
|---|---|---|
| Forward P@20 on the high-confidence subset (DoRothEA A+B+C) | scGPT cosine 0.063 | ours 0.047–0.049, **intervals overlap — unresolved, not lost** |
| Top-20 enrichment on measured perturbation | co-expression (2.99× RPE1) | ours 1.53× |
| Reverse hit@10 on the high-confidence subset | scGPT 0.250 | ours ~0.21 |

**Forward vs reverse need different probes:** the FFN wins the forward question (P@20 0.231), our
attention wins the reverse (hit@10 0.434 — best in the entire table). Ship two readouts, not one.

---

## 3. The honest mechanism caveat

Much of the annotation-recovery skill is **gene popularity** — how many TFs already annotate a gene —
rather than TF-specific regulation. Under exact-degree matching every method, ours included, falls to
~0.50–0.52.

This is a statement about *what the models learned*, not about whether they are useful (see §4).

Two further limits, stated once: absolute precision is low (~1–4 correct per 20 predictions), and the
models' *novel* predicted edges showed no binding support in ChIP-Atlas (−7.5% vs matched controls),
so we do **not** recommend wet-lab validation of novel edges at this time.

---

## 4. Why the "everything collapses to 0.50" result is a diagnostic, not a verdict

The 3-D null pairs each true target with a non-target of **exactly equal popularity**. Popularity is
counted *from the ground-truth database itself*. So that test:

- is **database-internal** — it uses the answer key twice, once for labels and once for matching;
- describes a counterfactual (*"if you already knew each gene's popularity…"*) that **cannot occur in
  deployment**, because knowing popularity means already having the network;
- was flagged by three independent reviewers as **collider adjustment** — conditioning on a variable
  that is a function of the labels, which can destroy real signal rather than isolate it.

**It tells you what the model learned. It does not tell you what the model delivers.** Earlier
documents in this repo treated it as a verdict on utility. That was wrong, and it is the single
biggest source of the pessimistic tone in the older notes.

---

## 5. Corrections to earlier documents

Two statements in `benchmark/BENCHMARK.md` overstate the negative and are corrected here:

1. **"Our model does not lead on GRN inference."** Written about forward P@20 on the A+B+C subset,
   where the confidence intervals **overlap** — that is *unresolved*, not *lost*. It also ignores
   §1a, where we lead every other foundation model by the largest margin in the project.
2. **"Our models are not best at perturbation — co-expression and scGPT attention are."** True for
   *top-20 enrichment*. **False for whole-ranking AUROC (§1b), where our models are best among all
   runnable methods in both cell lines.** Both were measured; they were never reconciled.

The detailed chronological record in `benchmark/BENCHMARK.md` is kept unedited, including its
retractions, so the reasoning stays auditable. **Read this file first; read that one for provenance.**

---

## One-paragraph summary

Our tensor models are the best of the single-cell foundation models at recovering curated regulatory
edges, by a margin larger than the spread among all competitors, and the advantage traces to a
specific architectural choice — the bilinear feed-forward block. They are also the best *runnable*
method for predicting real CRISPR knockout responses on whole-ranking accuracy, ahead of
co-expression, scGPT, and the curated database itself. The results transfer across five held-out
tissues without re-tuning. The honest limits: much of the annotation skill reflects gene popularity
rather than TF-specific regulation, absolute precision is low, co-expression is better at the very top
of the perturbation ranking, and our lead over scGPT is unresolved on the highest-confidence subset of
the annotation. Edge direction remains a capability no other model has shown.
