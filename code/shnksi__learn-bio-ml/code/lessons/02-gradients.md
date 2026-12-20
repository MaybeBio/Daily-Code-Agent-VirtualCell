# Differentiate a prediction

> **Before this:** [Unit 01 · Count the animals](#01-experimental-unit) · **Biology companion:** *Learn Genomics* Part 1 (Ch 02–08) & Statistics `S1`–`S2` · **Time:** 3–4 h

In Unit 01, our nearest-neighbor model had no learned weights at all — it just memorized the training table and looked up the closest row. Now we build our first **trained** model: **logistic regression**.

Why spend a whole unit on a simple linear model before touching neural networks? Two reasons. First, in real biological benchmarks (including Ahlmann-Eltze et al., *Nature Methods* 2025), well-regularized linear models routinely match or beat complex deep networks whenever independent animals, patients, or donors are scarce — so a linear model is the baseline every fancy architecture must earn its keep against. Second, logistic regression teaches the core engine behind **all** of deep learning: turning scores into probabilities, measuring error with a smooth loss, computing exact **gradients**, and unit-testing your calculus with finite differences.

## What you'll be able to do

- Explain what **weights**, **bias**, **logits**, and the **sigmoid** function do in plain English before reading their equations
- Explain why we train with **binary cross-entropy (log loss)** rather than raw accuracy, and avoid floating-point overflow with `np.logaddexp`
- Derive the exact logistic regression gradient $\nabla_w L(w) = \frac{1}{n} X^\top (p - y)$ and trace every array shape
- Verify any analytic gradient numerically using **central finite differences** before trusting a model fit

## The core idea

Training a model is just tuning knobs to make its predictions less wrong.

Think of logistic regression as a **weighted checklist** over the 77 mouse proteins. Each protein gets one knob — a **weight** $w_j$. A positive weight says *"higher levels of this protein push my guess toward trisomy"*; a negative weight pushes toward control; a weight near zero ignores that protein. One extra knob, the **bias** $b$, sets the baseline score when all standardized proteins are at zero.

To tune all 78 knobs automatically, we need three pieces:
1. A **forward pass** that turns 77 protein numbers into a predicted probability $p \in (0, 1)$.
2. A **loss function** that scores how badly $p$ disagreed with the true label $y \in \{0, 1\}$.
3. A **gradient** — the slope of the loss with respect to each knob — telling us which way to nudge every weight to make the loss smaller.

---

## 1. From a weighted sum to a probability

Suppose we have $n$ standardized training rows, each with $d = 77$ protein measurements. Stack them into a matrix $X \in \mathbb{R}^{n \times (d+1)}$, appending one extra column of `1`s on the right so the bias knob $b$ can live cleanly at the end of the same weight vector $w \in \mathbb{R}^{d+1}$ (so $w$ has $78$ numbers total).

One matrix-vector product computes the raw score — called a **logit** — for all $n$ rows at once:

$$z = Xw \in \mathbb{R}^n$$

Because $z_i$ is just a weighted sum, it can be any real number from $-\infty$ to $+\infty$. A positive $z_i$ leans toward `1` (trisomy); a negative $z_i$ leans toward `0` (control); $z_i = 0$ is a 50/50 toss-up.

To turn any raw score $z_i$ into a valid probability $p_i \in (0, 1)$, we squash it through the **logistic sigmoid** curve:

$$p_i = \sigma(z_i) = \frac{1}{1 + e^{-z_i}}$$

Check three anchor points to build intuition:
- At $z = 0$: $p = 1/(1 + 1) = \mathbf{0.50}$ (complete uncertainty).
- At $z = \ln 3 \approx +1.10$: the odds $p/(1-p) = 3$, so $p = \mathbf{0.75}$.
- At $z = -2.20$: $p \approx \mathbf{0.10}$ (confident control).

Increasing standardized protein $j$ by 1 unit shifts the **log-odds** $z$ by $w_j$, holding all other proteins fixed.

## 2. Measuring error with log loss (binary cross-entropy)

Why not optimize accuracy directly? Because accuracy is a flat staircase — nudging a weight by `0.001` rarely flips any `0/1` decision, so its slope is zero almost everywhere and gradient descent gets no signal about which way to move.

Instead, we ask a sharper probability question (*Learn Genomics* `S1`–`S2`): under our predicted probability $p_i$, how likely was the actual label $y_i \in \{0, 1\}$?
- If $y_i = 1$, our model assigned the true outcome probability $p_i$.
- If $y_i = 0$, our model assigned the true outcome probability $1 - p_i$.

Both cases combine into one compact expression: $p_i^{y_i}(1 - p_i)^{1 - y_i}$ (the **Bernoulli likelihood**). Taking the **negative natural log** converts multiplying probabilities across $n$ rows into summing errors, and turns a confident wrong guess ($p_i \to 0$ when $y_i = 1$) into a huge penalty:

$$\ell(z_i, y_i) = -\left[y_i \ln p_i + (1 - y_i)\ln(1 - p_i)\right] = \ln(1 + e^{z_i}) - y_i z_i$$

The right-hand form is algebraically identical — just substitute $p_i = 1/(1 + e^{-z_i})$ — and reveals a classic numerical software bug:

> **Overflow hazard:** In 64-bit floating point, `np.exp(1000)` overflows to `inf`, turning your loss into `NaN`. Use `np.logaddexp(0, z)` instead: it computes $\ln(1 + e^z)$ stably even at $z = \pm 1000$.

The dataset loss is simply the average over all $n$ training rows: $L(w) = \frac{1}{n}\sum_{i=1}^n \ell(z_i, y_i)$.

## 3. Finding which way is downhill: the exact gradient

The **gradient** $\nabla_w L(w)$ is a vector of the exact same shape as $w$ (`[78]`). Entry $j$ is the partial derivative $\partial L / \partial w_j$: if I nudge knob $w_j$ slightly upward, how fast does the loss go up or down?

Because the gradient points **uphill** (direction of steepest increase in loss), **gradient descent** steps in the *opposite* direction by a step size (**learning rate**) $\eta > 0$:

$$w \leftarrow w - \eta \nabla_w L(w)$$

Let's derive $\nabla_w L(w)$ in two clean steps using the chain rule.

**Step 1 — How does one row's loss change with its logit $z_i$?** Differentiate $\ell(z_i, y_i) = \ln(1 + e^{z_i}) - y_i z_i$:

$$\frac{\partial \ell_i}{\partial z_i} = \frac{e^{z_i}}{1 + e^{z_i}} - y_i = p_i - y_i$$

Pause and admire how clean that is! The slope with respect to the logit is literally **predicted probability minus true label**:
- If $y_i = 1$ and $p_i = 0.2$, the residual is $0.2 - 1 = -0.8$ (negative slope: raising $z_i$ reduces loss).
- If $y_i = 1$ and $p_i = 0.99$, the residual is $-0.01$ (nearly done, tiny tweak).

**Step 2 — How does $z_i$ change with weight $w_j$?** Since $z_i = \sum_k X_{ik} w_k$, we have $\partial z_i / \partial w_j = X_{ij}$. Multiply by Step 1 and average across all $n$ rows:

$$\nabla_w L(w) = \frac{1}{n} \sum_{i=1}^n (p_i - y_i)\, x_i = \frac{1}{n} X^\top (p - y) \in \mathbb{R}^{d+1}$$

Always verify your array shapes like types in a compiler:
- `X` has shape `[n, d+1]`, so `X.T` is `[d+1, n]`.
- `p - y` has shape `[n]`.
- `X.T @ (p - y)` has shape `[d+1]` — matching `w` identically!

### Work one step by hand

Check the sign with tiny numbers so you never get it backwards. Take one example with $x = 2$, true label $y = 1$, and starting weight $w = 0$:
1. Logit $z = 0 \cdot 2 = 0$, so $p = \sigma(0) = 0.5$ and initial loss is $\ln 2 \approx 0.693$.
2. Gradient is $(p - y)\cdot x = (0.5 - 1)\cdot 2 = -1.0$.
3. Gradient descent with learning rate $\eta = 0.1$ updates: $w \leftarrow 0 - 0.1(-1.0) = +0.1$.
4. New logit is $z = 0.1 \times 2 = 0.2$, new probability is $p = \sigma(0.2) \approx 0.550$, and loss drops from `0.693` to `0.598`.

If you accidentally **added** the gradient instead of subtracting it, $w$ would move to $-0.1$, pushing $p$ down to $0.450$ — moving *away* from the truth!

## 4. Unit-testing your calculus with finite differences

Calculus mistakes in ML code are notorious because a model with a subtly wrong gradient often *still trains* — just slightly worse than it should. Experienced researchers treat **numerical gradient checking** like a unit test before trusting any custom loss or layer.

Pick any random unit-length direction vector $u \in \mathbb{R}^{d+1}$ ($\|u\|_2 = 1$) and a tiny step $h = 10^{-5}$. Compare two completely independent ways of measuring the slope of $L$ along direction $u$:

![Logistic sigmoid decision probability p = σ(wᵀx) alongside the centered finite-difference directional gradient check verifying analytic derivatives to < 10⁻⁷ before fitting.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-02-logistic-grad-check.svg)

$$\underbrace{\nabla_w L(w) \cdot u}_{\text{your analytic formula}} \quad \text{versus} \quad \underbrace{\frac{L(w + hu) - L(w - hu)}{2h}}_{\text{finite-difference check (loss only)}}$$

Why step both forward ($+hu$) and backward ($-hu$)? By Taylor expansion, the first-order $O(h)$ error terms cancel out, leaving $O(h^2)$ accuracy. In `float64` at $h = 10^{-5}$, the two numbers match to around **$10^{-11}$–$10^{-12}$**!

Watch the lower limit too: if you shrink $h$ too far (say $10^{-12}$), $L(w + hu)$ and $L(w - hu)$ agree in almost all their significant digits, and subtracting two nearly equal floats wipes out precision (**catastrophic cancellation**).

## At the bench

After running the interactive workshop above, verify the exact NumPy math from your terminal:

```sh
python practice/check.py 2
python course.py run 2
python course.py run 2 --epochs 5 --out runs/02-short
```

1. Open `practice/learner.py`, implement `logistic_gradient`, and run `python practice/check.py 2`.
2. Inspect `gradients` in `bioml/foundations.py`: notice how training computes gradients over replicate rows while evaluation **pools** predicted probabilities per mouse before scoring accuracy on the 12 unseen development mice.
3. Record your directional derivative error, initial loss ($\ln 2 \approx 0.693$), final training loss, and development mouse accuracy.

## Hand in

1. Write the full forward-and-backward shape trace from `X [600, 78]` and `w [78]` through scalar loss `L []` back to `grad_w [78]`.
2. Build a finite-difference error table at a nonzero weight vector for $h \in \{10^{-1}, 10^{-3}, 10^{-5}, 10^{-10}\}$ along the same unit direction, and state which $h$ you trust and why.
3. Suppose two cortex proteins are $r = 0.99$ correlated across mice. Explain why gradient descent can achieve identical predictive loss with many different weight pairs $(w_a, w_b)$ — and why raw regression weights alone cannot prove which protein is the causal biochemical driver.

<details><summary>Check your reasoning</summary>

At $w = 0$, every prediction is $p = 0.5$ and mean binary cross-entropy is $\ln 2 \approx 0.693$. We subtract $\nabla L$ because the gradient points uphill toward higher loss. When two features are nearly collinear ($r = 0.99$), the loss only cares about their sum $w_a + w_b$; individual weights can trade off almost freely without changing predictions. Identifying which protein is truly causal requires biological perturbations or orthogonal evidence, not just predictive weights.

</details>
