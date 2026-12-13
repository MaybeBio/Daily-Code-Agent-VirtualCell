# What fell apart when it was measured

Rule 3 of the repo says: *try to knock it down before reporting it, and if it falls, write down that
it fell, dated*. This is the complete record. **Nearly all of them are ours**, and that is why they
are here: a repo that only shows what came out right is not a measurement, it is a brochure.

Each one carries the date it fell and **what** knocked it over. Nothing has been deleted from the
repo: the old findings are still in `findings/` with their notice at the top.

## Ours

| # | what we said | what knocked it over | date |
|---|---|---|---|
| 1 | "The cosine floor is X" | It was not the floor of **their** metric, it was another one's | 4 Dec |
| 2 | "Citation bias falls to a third under permutation" (8.9× → 3.2×) | That figure is the **enhancement of the expressed top-300**, not the citation bias: two different quantities | 4 Dec |
| 3 | "The citation bias lives in the LLM, not in the prompt" | The comparison mixed **permuted** tahoe/A549 with **unpermuted** k562/K562. Matched: +0.036 against +0.115 | 5 Dec |
| 4 | "Baseline expression predicts better than the prior" | **Circular**: `baseline = max(0, ctrl + mean_delta)`, so the prior is inside the baseline. And the ordering flips depending on the threshold | 5 Dec |
| 5 | "In the genes where the two disagree, the baseline wins, AUC 0.594, p = 0.0021" | **Pseudoreplication**: it treated ~356 genes from 30 runs as independent. With the run as the unit, 17/30 (p = 0.58) | 5 Dec |
| 6 | **Both** truncation analyses (the one that said it explained it and the one that corrected it) | Both used the `termino` flag, **broken in batch generation**: "finished on its own" meant "longest in the batch" | 5 Dec |
| 7 | "The truncation is a degenerate loop" | Alternating signs are the model's **list format**, not a loop. 46 of 64 runs "alternated" and none repeated genes. The right filter is distinct genes / genes named | 5 Dec |
| 8 | "We screened 800 compounds for ATXN2 and measured the AUC" | **0 of 8** compounds mention ATXN2: it sits at rank 1,402 of the prior and the lists hold ~280. With 0 scorable, **the AUC does not exist**. It fell at the gate of 8, before spending GPU | 5 Dec |
| 9 | "Distance to the centroid measures how much the model learned about that gene" | The farthest are MYL2, CSRP3 and CYP11B1 (heart and adrenal), which are **in none of the training lines**. The distribution is unimodal | 6 Dec |
| 10 | "No decoder has information about the neural genes (percentile ~50 against 74–92)" | That percentile is largely the gene's **expression** percentile in that cell (ρ = +0.53 to +0.71). Controlled, 38–72 for everything | 6 Dec |
| 11 | "When choosing which genes to name it follows your cell" (+2.72 pt, p = 0.0011) | **It flips sign** in another batch with the same lists and the same cell: −1.72 pt, p = 0.039 | 6 Dec |
| 12 | "Two runs of the same compound share 4 % of the genes, so no screen fits" | The prompt was **badly formed** (no wrapper). Done properly it is **47 %**, and a per-compound screen does fit | 6 Dec |
| 13 | "CellGemma puts fetal globin among the downregulated no matter what" | That was the partial, 12 runs of 64. With the 16 replicates, KLF1 and BCL11A do not | 6 Dec |
| 14 | "For the direction of one gene, the file **beats** the model" (79 % against 70.6 %) | The 112 runs it was measured on went **without the turn wrapper** the model card requires. With a properly formed prompt, 88.0 % the file against 86.4 % the model: **p = 0.27, not significant**. What is left is that the model **does not improve on it**, which is a different sentence | 6 Dec |
| 15 | **"CellGemma reads chemical structure"** (ρ = +0.382, p = 0.0189) | **54 % power**: it was a hypothesis. The preregistered replication with 24 compounds gives ρ = +0.093, **inside its null** (p = 0.382), and +0.008 between non-analogues | 7 Dec |
| 16 | "In this gold standard, always answering 'up' **beats** CellGemma: it is not a tie" (13/20 against 11/20) | **There is no difference to report.** Over the same 20 pairs, exact McNemar in the case most favourable to the constant gives **p = 0.50**. The correct sentence, and the one already in the README, is that the test **cannot tell** a model from a constant. Corrected in its finding on 7 Dec | 7 Dec |
| 17 | "The turn wrapper raises sign agreement from 69.2 % to 86.4 %" | **The batches also differed in which compounds were prompted and in how long the lists are.** Holding both fixed (the same four compounds, the first 200 genes of each run) it is 74.7 % with the wrapper against 72.6 % and 73.4 % without it; what the format does change is the shape of the output and the agreement between replicates. [finding](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/format-or-compounds.md) | 7 Dec |

## Other people's

| what was going round | what we measured |
|---|---|
| "CellGemma has a sign bug in the decoder" | **It reproduces**, but the patch going round does not apply: the inverted sign is the decoder's, not a wiring error. [finding](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/sign-decoder-artefact.md) |
| "CellGemma predicts transcriptional responses to diverse perturbations" | It does not **beat** its own decoder's mean change: with a properly formed prompt, 86.4 % the model against 88.0 % the file for the direction of one gene (p = 0.27). It matches it, without improving on it. **But not everywhere:** four outside works measure it as we do and one measures it the other way — `radutanasa/cellgemma-lusc-bench` sees 0.5846 against 0.2793 **in domain**, 92 of 100. A candidate explanation is our ceiling row: where the data has reproducible specific signal (K562, +0.819) there is something to gain; where there is none (neurons, +0.002) there is not. **It is untested on their data**: we have measured no ceiling on SW900, so this explains nothing yet and by rule 1 it is not a claim. See [the comparison](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/compared-with-the-others.md) |
| `cellgemma-bench`'s gold standard as a yardstick | **It cannot tell a model from a constant**: always answering "up" scores 13/20, CellGemma 11/20, and the reference its table compares against **cannot win** any of the 6 "up" pairs. [finding](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/gold-standard-vs-a-constant.md) |

## The five lessons, in order of what they cost

1. **Faced with a pretty number, look first for how it could be an artefact.** Numbers 2, 3, 4 and 5
   would have reached a public PR if they had not been measured before being reported.
2. **The unit of analysis is the run, not the gene.** Numbers 5 and 11 are the same mistake seen
   twice: hundreds of genes coming out of thirty runs are not hundreds of observations.
3. **Measure power BEFORE reporting the headline, not after.** Numbers 11 and 15 are the two
   positives at 54 % power that did not replicate. Below 80 %, a finding is logged as **open** and
   not cited until it replicates.
4. **And the one that cost twice: a retracted headline stays alive wherever it was copied.** Number
   14 was corrected on 6 Dec in its own finding and still made it onto the front page on 7 Dec, in
   Spanish and in English. When something falls, you have to `grep` the whole repo for it, not just
   fix its finding.
5. **When criticising another group, the bar is your own, or higher.** Number 16 said a constant
   "wins" with 13 of 20 against 11 of 20, **with no test at all**, in the one finding of the repo
   that judges other people's work. Rule 1 ("every claim, a script") applies to the word *wins* too:
   with no test behind it, the sentence is "they cannot be told apart".
