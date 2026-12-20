# Count the animals

> **Before this:** nothing in ML (basic Python is enough) · **Biology companion:** *Learn Genomics* Ch 00–01 · **Time:** 2–3 h

Most machine learning courses open with neural networks and equations. We start somewhere much more important: **how to tell whether a model actually learned biology, or merely cheated on the test.**

Imagine a colleague hands you a spreadsheet with 1,080 rows and a trained model scoring **99% accuracy**. It sounds like a breakthrough — until you find out the lab measured the same **72 mice** fifteen times each, and rows from the same mouse ended up in both training and testing. Tomorrow, a brand-new mouse arrives in the lab. What did that 99% score actually buy you?

In biological machine learning, **broken data splits destroy more projects than weak models**. Before you compute a single gradient or build a neural network, you need the habit of asking one question first: *what is the independent biological unit I am trying to generalize to?*

## What you'll be able to do

- Translate core machine learning terms — **features**, **labels**, **training/validation splits**, and **inference** — into plain programming concepts
- Spot **data leakage** when repeated measurements (technical replicates) of the same animal, patient, or sample are split across train and test
- Write a five-line **prediction contract** that locks down allowed inputs, target, inference moment, experimental unit, and evaluation unit
- Explain why feature preprocessing (imputation and standardization) must be fit **strictly on training data**, and test split integrity with a simple nearest-neighbor model

## The core idea

If you have written software before, machine learning is less mysterious than its vocabulary makes it sound. Here is the six-word dictionary for everything in Phase 1:

| ML term | Plain-English meaning | In software terms |
|---|---|---|
| **Features ($x$)** | The input measurements for one example (e.g. 77 protein levels) | Function arguments |
| **Label ($y$)** | The ground-truth answer we want to predict (e.g. `0` = control, `1` = trisomy) | Expected return value |
| **Model** | A rule or parameterized function that maps $x \to \hat{y}$ | The implementation under test |
| **Training set** | Labeled examples the model is allowed to learn from | Fixtures used to fit the function |
| **Validation / test set** | Held-out labeled examples hidden during training to score generalization | Your test suite |
| **Inference** | Running the finished model on brand-new, unlabeled real-world inputs | Production runtime |

Now here is the catch that separates real ML engineering from toy tutorials:

> **A test suite is worthless if the answers leaked into the code.** In biological ML, your validation split must mirror **inference** — the exact moment in the real world when a brand-new animal, patient, gene, or protein arrives.

---

## 1. Meet the mouse study

Units 01–03 use a real neuroscience dataset (`data/mice.csv.gz`) as a fast, concrete sandbox before we move on to human chromosomes, yeast RNA-seq, bacterial DNA, single cells, and 3D protein structures in Units 04–16.

Here is the biology behind the table:

- **The scientific question:** Researchers wanted to study how **Down syndrome** alters protein signaling in the brain. They used **72 mice**: roughly half were normal control mice (`y = 0`), and half were **Ts65Dn** mice (`y = 1`), a widely studied mouse model carrying an extra chromosomal segment (**trisomy**) that produces Down-syndrome-like features.
- **The measurements:** From each mouse's cerebral cortex (brain tissue), the lab measured the abundance of **77 nuclear proteins** — signaling kinases, receptors, and structural proteins such as `DYRK1A_N` and `SOD1_N`.
- **Why there are 1,080 rows:** Lab instruments have measurement noise. Rather than measuring each mouse's brain extract once, the researchers ran **15 repeated instrument readings (technical replicates)** per mouse:

$$72 \text{ mice} \times 15 \text{ technical replicates per mouse} = 1{,}080 \text{ spreadsheet rows}$$

Every row has 77 protein numbers and a binary label `0` or `1`. Look at the dataset casually and it seems like you have 1,080 independent samples. Look at the biology and you actually have **72**.

## 2. How a naive split fakes 99% accuracy

Draw the lab's measurement process as three nested boxes:

```
[ Animal (n = 72) ] ──▶ [ Tissue preparation ] ──▶ [ 15 technical replicates ]
```

Anything that varies near the top of that hierarchy — one mouse's individual biology, how its tissue was prepared, or the day's staining intensity — stamps a subtle **fingerprint** onto all 15 rows beneath it.

Now watch what happens under two ways of splitting the spreadsheet into training and validation sets:

1. **Random-row split (broken):** Shuffle all 1,080 rows and hold out ~180 for validation. Almost every mouse now has ~12–14 of its readings in the training set and ~1–3 in the validation set. A classifier does not need to learn anything general about trisomy — it simply recognizes *"this protein profile looks almost identical to Mouse #17 in training, whose label was `1`."* Accuracy shoots to **~99%**.
2. **Whole-mouse split (honest):** Put **all 15 readings** of 40 mice into training, and hold out **all 15 readings** of 12 completely unseen mice for validation (reserving the remaining 20 mice for calibration and final testing in Unit 16). Now the validation mice have **zero overlap** with training. The exact same model plunges from **~99% down to ~69%**.

That 30-percentage-point drop is **evaluation leakage** in action. The random-row score did not measure whether the model could diagnose a new mouse; it measured whether the model could recognize a mouse it had already memorized.

### A second trap: leaking metadata columns

There is an even sneakier way to fake 100% accuracy. The raw mouse spreadsheet also includes metadata columns — including a composite experiment label like `c-CS-m`, whose very first letter (`c` for control vs. `t` for trisomy) literally gives away the answer!

Even with a spotless whole-mouse split, accidentally feeding metadata into your model leaks the target. That is why every biological ML pipeline starts with an explicit **allow-list** of features guaranteed to be available at inference time. In this repo, `bioml/data.py` keeps only the 77 protein columns ending in `_N` and strips every metadata column before any model touches the table.

## 3. Write the prediction contract

Before writing model code, write a five-line **prediction contract** so every assumption is out in the open:

1. **Allowed features ($x$):** The 77 nuclear protein measurements (`x` is a vector of 77 numbers, written $x \in \mathbb{R}^{77}$). No metadata columns.
2. **Target ($y$):** Mouse genotype, `0` for control or `1` for Ts65Dn trisomy ($y \in \{0, 1\}$).
3. **Inference moment:** A brand-new mouse arrives, its cortex extract is measured, and we must predict its genotype without having ever seen this animal before.
4. **Experimental unit:** The **mouse** — the entity whose independent biological variation supports the scientific claim. A spreadsheet row is a *training example*; the mouse is the *experimental unit*.
5. **Evaluation unit:** **One pooled prediction per mouse.** Even after a proper whole-mouse split, scoring individual rows counts each mouse 15 times and mixes replicate noise into the metric. At inference time, we pool a mouse's replicate predictions into a single animal-level probability so every mouse carries equal weight.

## 4. Isolating the split with a no-weights model

To prove that the 99% → 69% drop comes purely from the **data split** — not from a buggy neural network or bad optimizer — this first lab uses the simplest classifier in machine learning: **1-nearest-neighbor (1-NN)**.

The rule has zero learned weights:

1. Given a validation row $a$, measure its distance to every row $b$ in the training set.
2. Find the single closest training row (or take a majority vote of the $k$ closest rows for $k$-NN).
3. Copy that neighbor's label as your prediction.

Distance between two 77-protein profiles $a$ and $b$ is ordinary **squared Euclidean distance** — the exact Pythagorean theorem you already know, summed across all 77 proteins:

$$d(a, b)^2 = \sum_{j=1}^{77} (a_j - b_j)^2$$

### Why feature scaling must be fit on training rows only

Watch what happens if two proteins sit on different numerical scales. Suppose Protein A varies between `0` and `100`, while Protein B varies between `0` and `1`. Because differences are **squared**, Protein A contributes $100^2 = 10{,}000\times$ more to the distance than Protein B — drowning out Protein B completely!

To put all 77 proteins on equal footing, we **standardize** each column $j$ by subtracting its mean $\mu_j$ and dividing by its standard deviation $\sigma_j$:

$$\tilde{x}_j = \frac{x_j - \mu_j}{\sigma_j}$$

And here is a subtle leakage rule you will reuse in every single unit of this course: **fit preprocessing strictly on training rows.**

1. Compute each column's median on **training rows only**, and fill any missing entries (`NaN`) with those training medians.
2. Compute each column's mean $\mu_j$ and standard deviation $\sigma_j$ on **training rows only**.
3. Apply those exact frozen training statistics to transform the training, validation, and future test rows.

Computing medians or means across the *entire* spreadsheet lets validation data whisper distributional information into training. Keeping preprocessing frozen on training is good hygiene from day one.

## 5. Preview: this exact trap across all of bio-AI

The mouse dataset teaches the habit in miniature, but the **exact same nested-unit failure** appears in every frontier area of biological AI. You do not need to memorize the biology jargon in this table today — treat it as a map of the course ahead, because you will build and audit every single row in Phase 2:

![The four mandatory biological holdout splits: animal/donor grouping, 8-mer protein homology clustering, contiguous genomic blocks with homology exclusion, and CATH/SCOP 3D fold-family splits.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-01-leakage-splits.svg)

| Biological modality | Naive (broken) split | Honest bio-AI split | Where you build it |
|---|---|---|---|
| **Repeated assays / cohorts** | Random rows | Whole animal, patient, donor, or clinic | Units 01–03, 16 |
| **Human genotypes & GWAS** | Random people from mixed clinics | Held-out ancestry, recruitment site, or chromosome | Unit 04 |
| **DNA & protein sequences** | Random windows or random sequences | Disjoint genomic blocks + homology clustering (no shared k-mers / similar genes) | Units 06, 07, 14 |
| **Single cells & 3D structures** | Random cells or random protein segments | Held-out donors, unseen perturbations, or unseen 3D protein fold families | Units 09, 10, 12, 13 |

Whenever you read a bio-AI paper (AlphaFold, ESM, Evo, scGPT, Virtual Cell Challenge), check this table first: *what is the independent unit, and could cousins of the test examples still be hiding in training?*

## At the bench

You can explore this unit in two complementary ways:

- **In the browser workshop above:** Click through **Predict → Build → Run → Evaluate** to run real local experiments and vary the neighbor count $k \in \{1, 3, 7\}$.
- **In your terminal below:** Run the CLI lab and write your first small numerical check in `practice/learner.py`.

```sh
python course.py doctor
python course.py run 1
python practice/check.py 1
```

1. `python course.py doctor` checks that Python, NumPy, PyTorch, and all bundled datasets are ready.
2. `python course.py run 1` runs the exact comparison on 600 training rows vs. 180 validation rows — first under a broken random-row split, then under a whole-mouse split holding out 12 unseen mice.
3. Open `practice/learner.py`, implement `overlap` (counting how many mouse IDs appear in both train and validation), and verify it with `python practice/check.py 1`.
4. Read `units` in `bioml/foundations.py` to see the clean ~30-line reference code. Then try changing the random row shuffle seed with `--seed 73 --out runs/01-repeat` (the whole-mouse split stays fixed at `SPLIT_SEED = 381`).

## Hand in

1. Write the five-line prediction contract for the mouse study: allowed features, target, inference moment, experimental unit, and evaluation unit.
2. Draw the three-level measurement hierarchy and record both the overlapping-mouse counts and row accuracies from your run.
3. Explain in two sentences why even the honest whole-mouse **row** accuracy still differs from a final **mouse-level** score.
4. Pick one biological problem you care about (for instance, diagnosing a rare genetic disease or predicting whether a protein mutation is harmful) and state what must be kept together when splitting train and test so the model cannot cheat.

<details><summary>Check your reasoning</summary>

When 12–14 of a mouse's 15 readings sit in training, predicting the remaining readings is mostly an identity lookup (~99% accuracy). Holding out 12 whole mice drops accuracy to ~69%, revealing how hard generalizing to a new animal really is. Zero overlapping mouse IDs establishes an honest animal split — though note it still cannot test whether the model transfers to a different laboratory or instrument! Finally, pooling all 15 replicate predictions into one animal-level probability gives every mouse equal weight and averages out per-reading instrument noise before scoring.

</details>
