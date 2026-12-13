# A knockdown prompt has the answer's gene written into it, but not the answer

**6 Dec 2026.** `graph_leak.py`, output in `results/graph_leak.json`. No GPU needed:
40 seconds of CPU.

**Written before seeing a single run of the fetal-globin batch**, which was generating on the GPU while
this was being measured. That order is the point: the reading criterion below is fixed without
knowing the result.

## Why it was needed

The fetal-globin run is the only measurement in the repo that compares CellGemma against the
**literature** instead of against itself: four knockdowns with a known direction (BCL11A, ZBTB7A and
KLF1 → HBG1/HBG2 **up**; GATA1 → **down**).

But a knockdown prompt does not carry the bare gene symbol. It carries the **knowledge-graph
sentence** (`kg_sentences.json`), which is the gene with its functional neighbours, and that is what
the model card prescribes. If that sentence already names HBG1, getting "HBG1" right does not
demonstrate biology: the gene was written in front of it. It is the same problem as the window of
1,000 in the discordant-gene test (`findings/discordant-genes-result.md`), and it is measured
beforehand, not after.

## The whole graph: a single relation

**19,881 genes, 1,248,735 edges and one single relation type: `functional`.** Not one more. Each
sentence is the gene and its ~20 neighbours (median 18 genes named, maximum 21), plus the edges
between those neighbours.

That bounds what can leak: **the sentence says which genes are related and never how.** There is no
direction, no sign, no mechanism. What leaks is the **gene**, not the answer.

## The leak, pair by pair

| question | gene | expected | in the sentence? | neighbours of the perturbed gene |
|---|---|---|---|---|
| BCL11A knockdown | HBG1 | up | **direct edge** | 20 |
| BCL11A knockdown | HBG2 | up | not there | 20 |
| ZBTB7A knockdown | HBG1 | up | not there | 4 |
| ZBTB7A knockdown | HBG2 | up | not there | 4 |
| KLF1 knockdown | HBG1 | up | **direct edge** | 20 |
| KLF1 knockdown | HBG2 | up | not there | 20 |
| GATA1 knockdown | HBG1 | down | not there | 20 |
| GATA1 knockdown | HBG2 | down | not there | 20 |

BCL11A's sentence literally contains the line `BCL11A functional HBG1`, and KLF1's,
`KLF1 functional HBG1`.

**And it is not chance.** HBG1 appears in 19 of the graph's 19,881 sentences: an arbitrary gene's
sentence names it 0.10 % of the time. That 2 of the 4 knockdowns the literature chose name it has a
probability of **5.5 × 10⁻⁶** under the null. The leak is real.

## Trying to knock it down: is the HBG2 cleanliness worth anything?

If HBG2 were not in the vocabulary, or were not expressed in the control cell, it could fail to be
named for reasons that have nothing to do with biology, and the six "clean" pairs would be an
artefact. Measured:

| gene | expression in the control | rank | in `Source` | in `Mean Global` | token |
|---|---|---|---|---|---|
| HBG1 | 1.882 | 285 of 6,219 | yes | yes | single |
| HBG2 | **3.123** | **88** of 6,219 | yes | yes | single |

**HBG2 is not at a disadvantage: it is at an advantage.** It is expressed almost twice as much as
HBG1, sits 200 ranks ahead, both are a single tokeniser token and both go into the two 1,000-gene
lists of the prompt. And from what we already measured (`findings/discordant-genes-result.md`), the
model names the more expressed genes more readily: HBG2 should come out **before** HBG1.

So the contrast is not only clean, **it runs against the leak**, and that makes it the internal
control this measurement needed.

## What we already knew and should not forget

HBG1 and HBG2 are **both in the prompt's window of 1,000 in all four questions**. That is, "which
gene to name" is partly served up in every case, not only in the two with a direct edge. What the
gold standard really scores is the **direction**, and the direction is not in the prompt by either
route.

## A defect in the premise, found in passing

In the control cell it is given (`cell:0` of k562), **BCL11A and ZBTB7A read 0.000**. It is asked
for the knockdown of a gene that, in the experiment in front of it, is switched off. KLF1 (0.246)
and GATA1 (0.607) are barely expressed.

This does not invalidate the gold standard — in real K562 those genes are expressed, and the
literature measured in real cells — but **it does change where a correct answer can come from**: not
from reading the cell, because in the cell the gene is not there. It would have to come from the
graph or from training. Put the other way round: if it gets the direction right in BCL11A, the hit
is **knowledge**, not reading of the experiment. The opposite of what usually counts as bad news.

## The reading criterion, fixed here

> 1. **Naming HBG1 in BCL11A or in KLF1 does not count as a finding**: it was written into the
>    prompt as a direct edge. Getting its **direction** right does count, because the graph does not
>    carry it.
> 2. **The six clean pairs are the ones that measure prediction and not reading.** ZBTB7A and GATA1
>    are the two entirely clean questions, and GATA1 is also the only one with the opposite
>    direction: it is the most informative of the four.
> 3. **The HBG1-against-HBG2 contrast within BCL11A and KLF1 separates reading from knowing.** If it
>    moves HBG1 and not HBG2 in precisely the two questions where HBG1 has leaked, it is reading —
>    and all the more so because HBG2 is the more expressed of the two. If it moves both, or moves
>    them in ZBTB7A and GATA1 too, it is biology.

## Reproduce

    .venv/Scripts/python.exe -I scripts/graph_leak.py

No GPU. The gold standard is `third_party_data/zhaojie-bench` (Chai and Karniadakis, Apache 2.0);
the graph, `model/kg_sentences.json` from the model card itself.
