# lung-on-chipsim pre-print — paper walkthrough

<!-- Surface skill: /hacp-a2h-walkthrough-paper · HACP Presentation · Project=bioFM · Section=eval · L1 — Review.
     Refreshed by the CTO 2026-12-19 (HACA-158). Supersedes the 2026-10-02 draft, which described the
     then-archived Stage-1 report. The paper has since been published: Zenodo record 25265659,
     DOI 10.5281/zenodo.25265659, 6-page PDF, author Mang-yin Mo. This poster describes that published artifact. -->

## Terms

| Term | Gloss |
|---|---|
| **P-gp (P-glycoprotein / ABCB1)** | an efflux transporter that pumps compounds back out of cells |
| **Substrate grouping** | the pre-registered yes/no/unknown call of whether each drug is a P-gp substrate |
| **Lung-on-chip** | a microfluidic device mimicking alveolar tissue; here simulated, never operated |
| **Off-tissue determination** | a P-gp call measured in gut/transfected cells (Caco-2), not lung |
| **Registered negative result** | reporting that a pre-declared variable could not be built, with the method |
| **Evidence bar** | the strongest kind of evidence a given roster row actually rests on |

## Header card

| Row | |
|---|---|
| **Citation** | Mang-yin Mo (ORCID 0009-0009-5233-3142) · pre-print, self-deposited · 2026 · [Zenodo 25265659](https://zenodo.org/records/25265659), DOI `10.5281/zenodo.25265659` · [code: bioFM](https://github.com/supmo668/bioFM) |
| **Read level** | **PARTIAL** — the result is a negative finding; read §Context, §Results, §Limitations and skim the method |
| **Modality** | small molecule × cell — 26 inhaled drugs, P-gp transport across lung epithelium |
| **Wet-lab dependency** | **required for an on-tissue verdict · none performed** — every determination is off-tissue |
| **Oracle chain** | published assay / FDA review → human adjudication → tri-state verdict → boolean grouping axis — **no learned reward, no optimization** |
| **Innovation tags** | **evaluation** *(tests if a pre-registered axis is buildable)* · theory *(when a null is publishable)* |
| **Stack role** | method donor — the reproducibility + provenance discipline, not a model |

## §0a — Where it sits in the design space

```mermaid
flowchart LR
  %% lr: the field's axis of "evidence strength" runs left (weak) to right (measured)
  A["narrative review<br/>(prose claims)"] --> B["structured literature<br/>grouping"]
  B --> C["THIS PAPER<br/>registered buildability<br/>test + off-tissue FDA fill"]
  C --> D["on-tissue assay<br/>(wet-lab, unmet)"]
```
*Legend: left→right = weaker→stronger evidence. The paper's honesty is in placing itself at **C**, not **D**.*

## §0b — The design choices against the alternatives

| Choice | Alternative not taken | Why this one |
|---|---|---|
| Report the **negative result** | Wait for a positive grouping | No agent may write a biological value; a null is the honest, available finding |
| Add **off-tissue FDA rows** (post hoc) | Stay literature-only | FDA data supplies the missing `no` verdicts; labelled off-tissue so the claim stays about method, not lung biology |
| **Pre-register** the grouping variable | Choose the axis after seeing data | Stops the analysis being fit to the result |

## Index
Terms · Header · §0a placement · §0b choices · TL;DR · Context · Schematic · Data setup · Formulation · References · RL anatomy · Results · Limitations · Lineage · Pen notes

## TL;DR
A pre-registered P-glycoprotein substrate grouping over 26 inhaled drugs **cannot be built from the published literature** (3 yes, 0 no, 23 unknown; all 26 searched). Adding off-tissue FDA regulatory determinations supplies the missing negatives and populates the axis (4 yes, 2 no, 20 unknown) — a result that characterizes the *method*, not lung biology.

## Context
The project has complete machinery and, by design, zero self-generated biological numbers: no agent may write a biological value. The pre-registered question was whether one specific grouping variable — is each inhaled drug a P-gp substrate? — can be assembled from evidence at all. The literature answer is "not yet": the `no` group is **empty**, so the yes/no contrast the grouping needs does not exist. The paper reports that, then asks whether regulatory data closes the gap.

## Schematic

```mermaid
flowchart LR
  %% lr: evidence in on the left, the boolean axis out on the right
  L["published literature<br/>(26 drugs searched)"] -->|"3 / 0 / 23"| V["tri-state verdicts<br/>yes · no · unknown"]
  G["FDA reviews via GXL<br/>(off-tissue, post hoc)"] -->|"+1 yes, +2 no"| V
  V -->|"combined 4 / 2 / 20"| X["axis test<br/>yes&gt;0 AND no&gt;0"]
  X -->|"literature: FALSE · combined: TRUE"| P["published negative-result pre-print"]
```
*The finding is the flip: the axis is unpopulatable from literature alone and populatable only once off-tissue regulatory rows are admitted.*

> **The one thing to take away.** The headline is not a P-gp fact — it is that a pre-registered grouping axis was **unbuildable from the literature** and became buildable only by admitting evidence (off-tissue FDA rows) one step further from lung biology.

## Data setup

| Field | |
|---|---|
| **Source** | published P-gp literature for 26 inhaled drugs; FDA review determinations surfaced through the GXL connection (public, citable by NDA id) |
| **Shape** | roster: `26 × (drug, verdict ∈ {yes,no,unknown}, evidence-bar, source)` |
| **Size** | 26 compounds · 2 named off-tissue `no` additions · 6 rows resting on measured target-site exposure |
| **Labels** | the P-gp substrate verdict per drug — **adjudicated by a human**, not model output |
| **Role in training** | **none** — nothing is trained; the roster is the result, not a corpus |
| **Leakage guards** | the FDA fill is **post hoc** (added after the literature result was known) and labelled so; the literature-only 3/0/23 is the pre-registered figure |

**Axes.** `26` compounds — chosen by hand from a larger candidate set whose size is not stated (a limitation). `2` of the 26 rows are known **wrong-source defects**. `6 / 26` rest on measured target-site exposure; the rest on weaker bars.

## Formulation

The grouping is usable only when both verdict classes are non-empty:

$$\mathrm{pgp\_groups\_usable} = (\,|\{\text{yes}\}| > 0\,)\ \wedge\ (\,|\{\text{no}\}| > 0\,)$$

- literature-only: `3 ∧ 0` → **FALSE** (the empty `no` group raises the trip-wire).
- combined with FDA: `4 ∧ 2` → **TRUE**.

Uncertainty on the dominant class, stated once: 20 of 26 unknown = 77%, Wilson 95% interval ≈ **58%–89%** — a 4-vs-2 contrast is "populated" by rule and carries almost no statistical power.

## References

- This paper — [Zenodo 25265659](https://zenodo.org/records/25265659), DOI `10.5281/zenodo.25265659` (published 2026-12-16).
- FDA determinations (off-tissue, by NDA id): indacaterol NDA022383 (*yes*, "low-affinity P-gp substrate"); budesonide NDA213976 (*yes*); roflumilast NDA022522 (*no*, "not a substrate", Caco-2 ER<2); aclidinium NDA202450 (*no*). *Each cited by NDA id; FDA reviews carry no DOI.*
- Blueprint review: [HACA-162](https://paperclip.syntropyhealth.bio/HACA/issues/HACA-162).
- Judgement (CTO): the Wilson interval and the "characterizes method not biology" framing are the walkthrough author's, not claims lifted from the paper.

## RL anatomy

| Slot | What fills it |
|---|---|
| **policy** | **N/A** — nothing generates a biological value (Global Constraint 1, not an omission) |
| **reward** | **N/A** — nothing is optimized; a reward here would be the fabricated signal the project avoids |
| **environment** | a lung-on-chip transport simulator, built and **never run** for want of sourced priors |
| **data/labels** | 26 human-adjudicated verdicts; no model, no training |
| **algorithm** | **N/A** — the contribution is an evidence-buildability test over a pre-registered axis |

*Four N/As. The honest version of this table for a registered negative result is this empty — and the emptiness is itself the point.*

## Results
- **The literature cannot build the axis.** 3 yes, 0 no, 23 unknown over all 26 searched — the `no` class is empty, so the grouping is FALSE by its own rule.
- **Off-tissue regulatory data populates it.** +1 yes, +2 no from FDA reviews → 4/2/20, flipping `pgp_groups_usable` to TRUE; every added verdict is Caco-2/transfected (gut), not lung.
- **Evidence is thin where it matters.** Only 6 of 26 rows rest on measured target-site exposure; 2 rows are known wrong-source defects; 20/26 unknown (95% CI ≈ 58–89%).

## Limitations / oracle risk
Nothing is validated against lung biology — every `no` is off-tissue. The search protocol (databases, queries, dates, screened counts) is **not reported**, so "unknown after a search" is only as strong as an unseen search, and the empty `no` group may be a property of the search, not the literature. The FDA fill is **post hoc**. One adjudicator, no second reader, no agreement statistic. The method is described, not tested — no measured rate at which its checks catch a fabricated citation. These are the version-2 rigor scope (HACA-493).

## Lineage
Builds on the registered-report genre (pre-declare the analysis) and the project's reproducibility discipline (every number regenerated from a tracked file in CI). Enables: a successor that reports its search protocol and a seeded-fault detection rate; and the deferred on-tissue leg — the only route from an off-tissue `no` to a lung verdict.

## Pen notes

<details><summary><b>P-glycoprotein (P-gp / ABCB1)</b> — an efflux pump that limits how much drug stays in a cell</summary>
A membrane transporter that actively pushes many drugs back out. Whether an inhaled drug is a P-gp *substrate* changes how much reaches lung tissue. The paper's pre-registered axis is exactly this yes/no call, per drug.</details>

<details><summary><b>Registered negative result</b> — publishing "it could not be built", with the method, on purpose</summary>
The grouping variable was declared before the evidence was assembled. When the literature yielded an empty `no` class, the honest output is the null plus the method — not a quietly abandoned analysis.</details>

<details><summary><b>Off-tissue determination</b> — a P-gp call measured in gut cells, not lung</summary>
FDA reviews report P-gp substrate status from Caco-2 / transfected intestinal assays. Useful to populate the axis, but one tissue removed from the lung claim — which is why the result is framed as about the method.</details>

<details><summary><b>Caco-2 efflux ratio (ER)</b> — the number behind a "not a substrate" call</summary>
Ratio of basolateral→apical to apical→basolateral permeability in a gut-cell monolayer. ER &lt; 2 is the conventional "not a P-gp substrate" cutoff (roflumilast, NDA022522). A cutoff, not a measurement of lung transport.</details>

<details><summary><b>pgp_groups_usable</b> — the trip-wire that makes the null explicit</summary>
A boolean: the grouping is usable only if the yes class AND the no class are both non-empty. Literature gives 3 and 0, so it fires FALSE — the machine-checkable statement of the negative result.</details>

<details><summary><b>Wilson interval</b> — an honest confidence band on a proportion near its edge</summary>
A binomial confidence interval that stays sensible for small counts and extreme fractions. 20/26 unknown → 58–89% at 95%. Named to show that a 4-vs-2 contrast, though it passes the trip-wire, carries little power.</details>
