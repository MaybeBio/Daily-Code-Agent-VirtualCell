# What of this had already been measured by someone else

Cold review of 7 Dec 2026, with the six public repos that audit `google/cellgemma-e4b` in front of
me. **The repo had a real problem: it cited only one of the six.** Claiming as our own something
someone else published first is the worst possible failure for a repo whose argument is rigour, so
this is the honest list.

## The six outside works

| repo / work | what it does | the strongest thing it claims |
|---|---|---|
| **`ZhaojieC/cellgemma-bench`** (Chai and Karniadakis, *Auditing CellGemma*, Apache 2.0) | 39 questions × 16 runs, `cgread` reader, 20-pair gold standard with primary sources | Reading rules: discard truncated answers, count "listed top k of n", and that **a gene the answer does not name receives the dataset's mean change anyway** |
| **`raphaelhauser/cellgemma-microglia-eval`** (MIT) | Zero-shot screen in human microglia, 298 prompts, 5 failure modes, 3 figures | **FM3**: the reconstruction stays anchored to `mean_delta_global` (cosine 0.425). **FM4**: replacing "Drug name" with `Unknown_Compound` keeping the SAME SMILES sinks the overlap to 0.028–0.151. **FM5**: two runs of the same prompt share a Jaccard of 0.124 |
| **`LiangClub/cellgemma-repro`** (in Chinese, with CPU CI) | Reproduction and fine-tuning, six "nailed-down" conclusions | **Hard 1,000-gene gate**; gene = a single token (18,238/18,238); **double `BatchNorm` in the reference decoder** (fixed, differs 3.3e-07 from the official); "the target gene does get placed in the list, but **the sign is not trustworthy**"; **the paper's magnitude advantage does not reproduce**: Norman r 0.19 against the reference's 0.38, K562 +0.009 |
| **`radutanasa/cellgemma-lusc-bench`** | Lung squamous carcinoma, 18 GEO studies, 5 references B1–B5 | **The counterexample:** in domain (SW900, 100 active drugs) CellGemma **does** win, Pearson Δ 0.5846 against the mean change's 0.2793, **92 of 100** |
| **`DrCiroSmith/OralCell-Perturb-Bench`** | Out-of-distribution falsification in oral cancer and periodontitis | There it **loses**: the reference 0.1868 against the model's 0.1343; it wins in 7 of 60 cells |
| **`phamlam25/CellGemma-OOD-Audit`** | Out-of-distribution audit, 5 cohorts, 225,517 cells | **Preregistration on OSF** (`osf.io/cp2zt`), SAP and SOP, manuscript and figures at 600 DPI |

## What in this repo was ALREADY measured by someone else

Nothing is withdrawn: it is measured and the script runs. But **priority is not ours** and that has
to be said next to each row.

| our row | who got there first | what we add, if anything |
|---|---|---|
| The window of the 1,000 most expressed genes (`preflight.py`) | **Chai** (`cgread shown`) and **LiangClub** (conclusion 2) | The gate with **exit code 1**, so it can be used in a script, and the 79-gene panel already put through it |
| The sign it emits is not trustworthy | **LiangClub** (conclusion 5) and `dsugurtuna/cellgemma-chemistry-bench` | The **mechanism**: the disagreement concentrates in genes with baseline ≈ 0, where the model card's formula collapses to ±1e-6. With \|delta\| > 0.1 the sign is right 70.5 % of the time. That is why **the "sign-clamp" going round does not apply** |
| It does not improve on the mean change | **LiangClub** (conclusion 6), **Hauser** (FM3), **DrCiroSmith** | Ours is only the **direction of one gene** (86.4 % against 88.0 %, p = 0.27) and is the weakest of the four versions |
| A gene not named receives the mean change | **Chai**, and it is equation 1 of their paper | Nothing |
| Replicates contradict each other | **Chai** (CD47 up in 6, down in 9) and **Hauser** (FM5, Jaccard 0.124) | Nothing, and **note the clash in the next section** |
| Truncated answers do not count | **Chai** (42 of 192 finished) | That the `termino` flag of batch generation is **broken** and has to be reconstructed |
| Gene tokens are a single token | **LiangClub** (conclusion 1) | That they are **new** (`<unusedNN>` slots), that they **do not copy their name**, and the linear probe of the prior |
| It does not read chemical structure | **Hauser** (FM4), by another route | An independent route (Tanimoto against signature Jaccard) that **agrees** with them: if the name weighs and not the SMILES, the structure is not being read |

## An unresolved clash, and it is ours

**Hauser measures that two runs of the same prompt share a Jaccard of 0.124; we measure 0.467.**
Both use the turn wrapper and temperature 0.7, and his `signed_deg_jaccard` over our same runs gives
0.511 ([output](https://github.com/alex00010/cellgemma-measured/blob/HEAD/findings/hauser-jaccard-same-runs.txt)), so it is not the metric. Two causes are left and not
separated: what was prompted (tahoe compounds against primary microglia) and list length (his runs
emit ~550–1,000 genes, ours at most 512). It stays
**open**, and our figure is what supports a per-compound screen fitting.

## What, as far as can be seen, nobody else has measured

Searched against the six repos, the model card and the paper. If any of this appears elsewhere, it
moves to the table above.

1. **Where the decoder's number comes from: the rank in the list moves it 17–23 times more than the
   cell.** On the counterfactual grid, **85–91 %** of the variance is the rank and **1 %** the cell
   (that split into two percentages meets its preregistered criterion in tahoe, interaction 7.2 %,
   and **not** in k562, ≈14 %; the comparison in delta units does not depend on that). That the
   decoder receives the rank is in the model card; **how much it weighs was not measured**. It is
   the repo's most useful claim, because it changes what should be read from an answer.
2. **8.9 % is how long the answer happened to be, nine times more than the cell**, and the same gene
   at the same rank **flips sign in 9 of the 13 decoders** if the list goes from 100 to 2,000.
   Practical consequence: compare fractions, never ranks.
3. **The reproducibility ceiling of the data the model is scored against.** In 184 perturbations of
   real human neurons, the correlation between two halves of the same cells is **+0.002**: there is
   no specific signal to score against. In K562 there is (**+0.819**). The ceiling is rarely reported next
   to the score (rciccone does, on Norman, in discussion #26 of the model page). It is a **candidate**
   explanation for why some works see the model lose and radutanasa sees it win, and nothing more:
   no ceiling has been measured on their evaluation data. It does not explain Hauser's brain result,
   where Tian is only in the fitting pool and the held-out scores use responsive targets.
4. **The public gold standard cannot tell a model from a constant.** On `cellgemma-bench`'s 20
   pairs, always answering **"up"** scores 13/20 and CellGemma 11/20; in the globin block the
   constant scores 6/8, and by construction only the 2 GATA1 pairs have resolution. It is a direct
   criticism of the yardstick of the most cited work on this list, and it checks without a GPU.
5. **`mean_delta_global` is reconstructed from the data at ρ = +0.935.** It is not a trained black
   box: it is a mean. That turns "the model is anchored to its prior" (Hauser FM3) from an
   observation into a mechanism.
6. **The 13 decoders do not resemble each other** (median of the 91 pairs +0.013), and the brain one
   correlates with none without being noise (two halves, +0.949).
7. **The reliable cut belongs to each decoder, not to the model**: 167 genes in tahoe, 62 in k562.
8. **The written signature identifies the compound** (Success 0.903, p = 0.0001) and **keeps
   identifying it with the cell swapped** (0.983 and 0.853). It is the only strong **positive**
   result on the whole list: the other repos look for failures.
9. **A gene's embedding predicts how much it moves** (ρ = 0.93) and **underneath the prior 81 % of
   Reactome's 2,069 pathways are left**, with an orthographic control.
10. **The turn wrapper changes the results, and four of our retractions come from it.** 112 of our
    runs went without it; properly formed, sign accuracy rises from 71 % to 86 % and reproducibility
    from 4 % to 47 %. **A warning for the other five repos**: if any generated without the wrapper,
    their negative numbers may have this cause.
11. **The record of our own sixteen retractions**, with the control that knocked each one over
    (`findings/what-fell-apart.md`). None of the six publishes theirs.

## Verdict

**It is useful and there is a niche of its own, but narrower than the front page said.** The niche
is not "auditing CellGemma" — that is done four times over and better funded — but **measuring the
apparatus from the inside and measuring the yardstick**: where the number comes from (1, 2, 7), how
much signal there is to gain (3), whether the gold standard resolves anything (4), and what the
prior really is (5). The others score the model; this measures the instrument.

What it does **not** contribute: an out-of-distribution audit (Hauser and phamlam25 have better
ones), a comparison against references B1–B5 (radutanasa), or cohort scale.
