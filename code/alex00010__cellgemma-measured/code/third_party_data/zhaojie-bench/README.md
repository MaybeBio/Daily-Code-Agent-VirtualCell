# The literature gold standard

From [`ZhaojieC/cellgemma-bench`](https://github.com/ZhaojieC/cellgemma-bench) (Chai and
Karniadakis), **Apache 2.0**. Download the five files into this folder:

    gh api -H "Accept: application/vnd.github.raw" \
      repos/ZhaojieC/cellgemma-bench/contents/<file> > <file>

| file | sha256 (16) | what it is |
|---|---|---|
| `ground_truth.json` | `4da846494bcfaf7e` | 16 entries (20 question-gene pairs) whose direction is backed by a primary source |
| `questions.json` | `1faf56e85daa995f` | the 34 questions of the article |
| `cellgemma_answers.csv` | `ed5bbbc03a0d474d` | their answers, as a table |
| `dataset_average.csv` | `5c2112345edd77e6` | the mean-change reference for each pair |
| `monocyte_baseline.json` | `4050e839cd5b758f` | pseudobulk of 4,292 classical monocytes, 18,330 genes, 5 profiles (CZ CELLxGENE, **CC BY 4.0**) |

**We do not run their scorer.** `scripts/score_gold_standard.py` is our own implementation of the
rule their README documents, and it reproduces their four published numbers, 4 of 4: monocyte
CellGemma 6/12, monocyte mean change 6/11, globin CellGemma 5/8, globin mean change 2/8. Check that
before using it:

    python -I scripts/score_gold_standard.py --validate third_party_data/zhaojie-bench

One detail that took a while to find: their `--none-below 0.05` is **optional**. With it on by
default the reference drops to 2 of 11, because their mean changes run from 0.009 to 0.17 and the
threshold swallows them. By default only the sign counts.

`monocyte_baseline.json` is a third control cell: the model ships control cells for only 2 of its
13 datasets (tahoe and k562).
