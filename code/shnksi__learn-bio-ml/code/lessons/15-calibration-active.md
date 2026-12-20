# Calibration, abstention and active wet-lab design

> **Before this:** [Unit 14 · Adapt a pretrained model](#14-lora-transfer) · **Biology companion:** *Learn Genomics* Part 11 (Ch 55–56: clinical variant interpretation, ACMG tiers & cancer genomics) · **Time:** 3–5 h

A model output is not yet a decision. Knowing *what* a model predicts is only half the story — in real biology and medicine, knowing **how much to trust that prediction** drives the two highest-stakes actions a bio-AI system can take:

1. **Clinical safety & abstention** (ACMG genetic testing, biosecurity & clinical evals): recognizing *when a model does not know* so uncertain variants get routed to a human geneticist or confirmatory lab test instead of returning a confident wrong diagnosis.
2. **Closed-loop wet-lab discovery** (autonomous protein & drug-design labs like Lila Sciences): turning **uncertainty into exploration**, picking the next small batch of expensive wet-lab experiments so you find the true global optimum instead of getting stuck on a mediocre local peak.

## What you'll be able to do

- Define **calibration** and **strictly proper scoring rules** (Brier score and log loss), and fix overconfident logits with **temperature scaling** on a separate calibration split
- Derive an optimal **cost-sensitive decision threshold** ($p^*$) and audit **abstention** using both **coverage** and **selective accuracy**
- Calculate why high AUROC still yields low **precision** under rare clinical prevalence (and why Precision–Recall is mandatory)
- Implement **Upper Confidence Bound (UCB = $\mu + \beta\sigma$)** acquisition for closed-loop wet-lab active learning and explain why greedy exploitation ($\beta = 0$) gets trapped

## The core idea

Modern neural networks are famously **overconfident**: when they say *"95% sure"*, they might only be right 75% of the time.

If you just want to sort items from highest to lowest, overconfidence doesn't change the order. The moment you use predicted probabilities to make real-world decisions — *should we flag this patient? should we abstain? which 5 variants should we synthesize in the lab next week?* — **uncalibrated uncertainty leads to bad decisions.**

---

## 1. Calibration, proper scoring rules, and temperature scaling

A model is **calibrated** if its probabilities match reality: among all cases where it predicts $p = 0.80$, the event actually occurs ~80% of the time.

Notice how **Brier score** $\frac{1}{n}\sum (p_i - y_i)^2$ and **log loss** reward honesty: they are **strictly proper scoring rules**. If the true probability is $q$, expected Brier loss is $(p - q)^2 + q(1 - q)$, which is minimized *uniquely* when you report $p = q$ — inflating or shrinking your confidence always makes your score worse.

![Reliability diagram contrasting overconfident raw logits against temperature-scaled probabilities (z/T), paired with a cost-sensitive abstention band that routes ambiguous predictions to confirmatory wet-lab assays.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-15a-calibration-abstention.svg)

### Fixing overconfidence with one single number: temperature scaling

Often a neural network's logits $z$ are simply stretched too large (say $3h$ instead of $h$). **Temperature scaling** (Guo et al., 2017) fits **one positive scalar $T > 0$** on a **separate calibration split** to minimize log loss of $\sigma(z / T)$:
- Dividing by $T > 1$ softens extreme logits back toward `0` (pulling overconfident `0.99`s back toward `0.80`), **without changing ranking order or the `0.5` decision boundary**.
- **Know its limit:** A single temperature $T$ cannot fix a shift in **base-rate prevalence** (moving from a 50%-case research cohort to a 1%-prevalence clinical screening clinic requires recalibrating the intercept too), nor guarantee equal calibration inside every demographic subgroup.

## 2. Cost thresholds, abstention, and the rare-prevalence shock

In clinical genetics, false alarms and missed diagnoses do not cost the same! Suppose a **false positive** costs `1` unit (an extra follow-up assay) while a **false negative** costs `4` units (a missed pathogenic variant).
- Expected cost of calling positive: $1 \times (1 - p)$
- Expected cost of calling negative: $4 \times p$

They balance at the Bayes-optimal decision threshold:

$$1 - p = 4p \implies p^* = \mathbf{0.20}$$

That math *only* holds if $p$ is honestly calibrated!

### Abstaining when unsure

When the stakes are high, add an **abstention band** (for instance, automatically decide only when $p < 0.25$ or $p > 0.75$, and defer everything in $[0.25, 0.75]$ to a human or lab assay — just like ACMG "Variant of Uncertain Significance" [VUS] in *Learn Genomics* Ch 55). Always report **both** numbers together:
- **Coverage:** fraction of cases handled automatically ($1 - \text{coverage}$ is the workload sent for follow-up).
- **Selective accuracy:** accuracy on the accepted cases.

### Why AUROC fools you on rare diseases

Suppose only **10 out of 1,000** clinical variants are truly pathogenic (1% prevalence). A classifier with **80% recall** (catches 8 of 10 true positives) and just a **2% false-positive rate** (flags ~20 of 990 negatives) has a dazzling **AUROC of ~0.98**. Yet look at its **precision**:

$$\text{Precision} = \frac{8\text{ true positives}}{8\text{ TP} + 20\text{ FP}} = \mathbf{28.6\%}$$

More than **7 out of 10 clinical alerts are false alarms!** Whenever positives are rare, always report **Precision–Recall (Average Precision)** alongside AUROC (remember: chance Average Precision equals event prevalence, not `0.5`!).

## 3. Closed-loop active learning: turning uncertainty into wet-lab discovery

<div class="step-walkthrough" data-walkthrough="ml-active-learning"></div>

Now flip uncertainty from defense to offense. Suppose you have a library of **240 candidate protein variants** (or ASO sequences targeting *PPP2R2B* in SCA12), and wet-lab budget to test only **5 candidates per round for 6 rounds** (30 assays total). Your initial 8 pilot assays sit near a modest local peak (fitness `~1.0`), while a far stronger global peak (`~2.1`) hides across an untested valley.

![Closed-loop Lab-in-the-Loop active learning: Upper Confidence Bound (UCB = μ + βσ) explores uncertain high-upside regions of sequence space to escape local optima that trap greedy selection.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-15b-active-learning-loop.svg)

A surrogate model predicts both an expected fitness **mean $\mu(x)$** and an **epistemic uncertainty $\sigma(x)$** (how unfamiliar candidate $x$ is) for every untested variant. The **Upper Confidence Bound (UCB)** rule picks the next batch by adding an optimism bonus:

$$\text{UCB}(x) = \mu(x) + \beta\,\sigma(x)$$

Watch the three wet-lab policies compete over the exact same 30-assay budget when you run `course.py run 15`:
- **Greedy exploitation ($\beta = 0$):** Only tests near the highest known mean — stays **trapped at `~0.99`** on the local peak!
- **Random screening:** Wanders blindly and reaches `~1.69`.
- **Calibrated UCB ($\beta = 2.0$):** Combines promise ($\mu$) with curiosity ($\beta\sigma$), jumps the valley, and **hits the global optimum (`~2.13`)** within 30 assays!

Notice how the two halves of this unit connect: if your surrogate's uncertainty $\sigma(x)$ is **overconfident** (shrinking too fast far from measured data), UCB silently degenerates into greedy exploitation and misses the discovery.

## At the bench

After running the interactive workshop above, verify your UCB selector and inspect the calibration + active-learning code:

```sh
python practice/check.py 15
python course.py run 15
```

1. Open `practice/learner.py`, implement `ucb_select`, and verify with `python practice/check.py 15`.
2. Inspect `calibration` and `_active_learning_loop` in `bioml/uncertainty.py`.
3. In the workshop above, vary both the clinical abstention `cutoff ∈ {0.15, 0.25, 0.35}` and the active-learning exploration weight `beta ∈ {0.0, 2.0, 3.5}`.

## Hand in

1. Report matched and shifted raw vs. calibrated Brier, log loss, coverage, and selective accuracy across `cutoff ∈ {0.15, 0.25, 0.35}`, and build a 5-bin reliability table on matched data (count, mean predicted probability, observed frequency per bin).
2. Report `active_random_best`, `active_greedy_best`, and `active_ucb_best` for `beta ∈ {0.0, 2.0, 3.5}` and explain geometrically why $\beta = 0$ stayed trapped near the starting screen.
3. For a rare-variant pathogenicity classifier (prevalence `0.5%`, e.g., screening *PPP2R2B* or a Mendelian gene panel), calculate expected precision at 90% recall and 2% false-positive rate, propose a cost-justified abstention rule (mapping to ACMG VUS in *Learn Genomics* Ch 55), and name one real-world deployment change that would trigger fresh recalibration.

<details><summary>Check your reasoning</summary>

At `0.5%` prevalence across 10,000 variants (50 true positives, 9,950 negatives), 90% recall catches 45 TP while a 2% false-positive rate flags ~199 FP — giving precision of only $45 / 244 \approx \mathbf{18.4\%}$. Temperature scaling corrects logit inflation ($T \approx 2.6$ here) without shifting the `0.5` decision boundary, while UCB ($\mu + \beta\sigma$) turns calibrated epistemic uncertainty into sample-efficient wet-lab discovery.

</details>
