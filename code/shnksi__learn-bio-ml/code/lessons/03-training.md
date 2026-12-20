# Make a network learn on purpose

> **Before this:** [Unit 02 · Differentiate a prediction](#02-gradients) · **Biology companion:** *Learn Genomics* Parts 2–3 & Statistics `S3`–`S4` · **Time:** 3–4 h

In Unit 02 you built a linear classifier in raw NumPy and derived its gradient by hand. That model has one structural limit: it scores each protein **independently** and adds up the votes.

Biology rarely works by simple addition. A signaling kinase often has no effect *unless* its substrate and regulatory subunit are expressed at the same time — an "A AND B" interaction that a straight weighted sum cannot represent. In this unit, you add a **hidden layer** to build your first **neural network** (a Multi-Layer Perceptron, or MLP), switch to **PyTorch** so automatic differentiation handles the chain rule for you, learn two cheap smoke tests that catch silent training bugs, and write your first from-scratch PyTorch builder.

## What you'll be able to do

- Explain intuitively what a **hidden layer** and a nonlinear **activation function** (ReLU, GELU) add to a linear model — and why omitting the nonlinearity collapses the network back into logistic regression
- Count the exact trainable parameters in a two-layer MLP and trace tensor shapes through every step
- Explain **minibatches**, **epochs**, **backpropagation**, and **AdamW**, and trace all five lines of a PyTorch training step
- Use a **tiny-batch memorization probe** and a **label-shuffle negative control** to tell training-loop bugs apart from limited biological signal
- Implement a clean, sample-weighted PyTorch training loop from scratch (`Builder 1: trainer`)

## The core idea

Think of a **hidden layer** as a bank of learned intermediate feature detectors. Instead of jumping straight from 77 raw proteins to one final logit, we first compute 48 intermediate "context scores" $h$, pass them through a smooth nonlinear gate, and then take a weighted vote of those 48 detectors to produce the final logit $z$:

$$h = \text{GELU}(x W_1^\top + b_1), \qquad z = h W_2^\top + b_2$$

Two things make this work:

- **Why the nonlinear gate (`GELU` or `ReLU`) is mandatory:** Without a bend between the two matrix multiplies, multiplying two linear layers together just produces one single linear layer: $(x W_1^\top) W_2^\top = x (W_2 W_1)^\top$. You would have thousands of extra numbers doing the exact same math as Unit 02! (In the workshop below, you can switch the activation to `Identity` and watch that collapse happen live.)
- **Counting every knob (parameter):** With 77 input proteins, 48 hidden detectors, and 1 output logit:
  - Layer 1 weights $W_1$: $77 \times 48 = 3{,}696$, plus 48 biases $b_1$
  - Layer 2 weights $W_2$: $48 \times 1 = 48$, plus 1 bias $b_2$
  - Total: **$3{,}793$ trainable parameters** — compared to just $78$ in Unit 02, all being fit on the same **40 training mice**!

> **More parameters make fitting the training table easier, not generalizing to new mice.** Learning to separate *optimization* ("is my loop working?") from *generalization* ("does it help on unseen animals?") is the main habit of this unit.

---

## 1. Training vocabulary in plain English

Before reading PyTorch code, pin down four words you will see in every deep learning paper:

- **Minibatch:** Instead of computing the gradient over all 600 training rows at once, we slice the dataset into small chunks (e.g., 32 rows at a time) and update the weights after each chunk. This is faster on GPUs and adds helpful noise that escapes shallow ruts.
- **Epoch:** One complete pass through all training rows (e.g., ~19 minibatches of 32 rows cover 600 rows).
- **Backpropagation (autograd):** Instead of deriving gradients by hand like Unit 02, PyTorch records every math operation you run during the forward pass into a temporary graph, then walks backward through that graph applying the chain rule automatically (`loss.backward()`).
- **Optimizer (`AdamW`):** Plain gradient descent uses the same fixed learning rate for every weight. `AdamW` keeps two running exponential averages per weight — momentum ($m_t$, smoothing noisy directions) and gradient scale ($v_t$, shrinking steps on noisy weights and boosting steps on quiet ones) — plus **decoupled weight decay** that gently pulls unused weights toward zero so they don't grow wildly.

## 2. Trace one PyTorch training step

Open `fit_binary` in `bioml/common.py` and match these five lines to the diagram below. Every PyTorch model you build in this course — from this MLP to Transformers and 3D Graph Networks — follows this exact five-step rhythm:

1. **Forward pass:** Feed a minibatch `x_b` of shape `[B, 77]` into the model to get raw logits `z` of shape `[B]`. **Bug trap:** never wrap `z` in `torch.sigmoid(z)` before passing it to `binary_cross_entropy_with_logits` — that applies sigmoid *twice* and silently breaks learning.
2. **Loss:** Compute the scalar mean binary cross-entropy over the minibatch (`F.binary_cross_entropy_with_logits(z, y_b)`).
3. **Clear old gradients:** Call `optimizer.zero_grad(set_to_none=True)`. By default, PyTorch **adds** new gradients onto whatever was already in `param.grad` (which we will use on purpose for microbatching in Unit 08). Forget to clear them and you silently pile up gradients from old steps!
4. **Backward pass:** Call `loss.backward()`. PyTorch walks the computation graph backward and fills `param.grad` for every parameter.
5. **Optimizer step:** Call `optimizer.step()` to update all 3,793 parameters using their freshly computed gradients.

![The five-step PyTorch optimization cycle (Builder 1) paired with the three canonical train-versus-dev loss curve regimes used to diagnose bias, generalization, and variance before scaling capacity.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-03-pytorch-step-diagnose.svg)

### Watch the uneven-batch averaging trap

Suppose an epoch has 80 rows split into a first batch of **64 rows** (mean loss `0.30`) and a leftover batch of **16 rows** (mean loss `0.90`).
- **Wrong (averaging the two batch means):** $(0.30 + 0.90) / 2 = \mathbf{0.60}$ — each row in the tiny leftover batch gets weighted $4\times$ too heavily!
- **Right (weighting by batch size):** $(64 \times 0.30 + 16 \times 0.90) / 80 = \mathbf{0.42}$.

Always accumulate `float(loss.detach()) * len(idx)` across batches and divide by total rows `len(x)` at the end of the epoch. Calling `.detach()` ensures you don't accidentally keep the entire autograd graph alive in RAM.

## 3. Two cheap smoke tests before trusting any model

Frontier ML engineers never debug a huge model by staring at noisy validation curves. Run two fast diagnostic probes first:

1. **Tiny-batch memorization probe:** Take just **16 balanced rows** and train the exact same model and loop on them. With 3,793 parameters and 16 rows, it *must* hit ~100% accuracy and near-zero loss. If it can't memorize 16 rows, stop — you have a bug in your plumbing! Common culprits: a shape mismatch where `[B, 1] - [B]` silently broadcasts to `[B, B]`, a double sigmoid, wrong target dtype, or a missing `zero_grad()`.
2. **Label-shuffle negative control:** Randomly scramble the training labels while keeping validation labels untouched. Training loss should still drop (confirming the network has enough capacity to memorize pure noise), while held-out mouse accuracy collapses toward 50% chance. If validation accuracy stays high on scrambled labels, you have a data leak!

Even on just 40 training mice, this 3,793-parameter MLP easily drives training loss below `0.01` by memorizing mouse fingerprints. Keep an eye on the **12 unseen development mice**: because there are only 12 of them, **a single mouse flipping right or wrong moves accuracy by $1/12 \approx 8.3$ percentage points!**

## At the bench

After running the interactive workshop above, test the numerical stability check and run the early/default/late training comparison from your terminal:

```sh
python practice/check.py 3
python course.py run 3
python course.py run 3 --epochs 2 --out runs/03-early
python course.py run 3 --epochs 32 --out runs/03-late
```

1. Open `practice/learner.py`, implement `stable_loss` (using the overflow-safe form from Unit 02 so logits of $\pm 1000$ never produce `inf`/`NaN`), and verify with `python practice/check.py 3`.
2. In the interactive workshop above, try two controlled experiments at fixed seed:
   - Switch **Hidden activation** from `GELU` to `Identity` (collapsing the MLP into a linear model).
   - Click **Try squared probability error** (`mean(square(sigmoid(z) - y))`) to compare how squared error behaves against binary cross-entropy.

## Builder 1: Write your own PyTorch training loop

This is the first of your **6 from-scratch PyTorch builds**. Open `practice/builders.py` and implement `train_epoch(model, optimizer, x, y, minibatches)`:
- Loop over the index tensors in `minibatches`.
- Compute raw logits `z = model(x[idx])` and scalar loss with `F.binary_cross_entropy_with_logits`.
- Zero gradients, run `loss.backward()`, and call `optimizer.step()`.
- Accumulate `float(loss.detach()) * len(idx)` and divide by `len(x)` so trailing short batches are weighted exactly.

Verify your loop against an automated uneven-batch numerical test and run it on the real mouse study:

```sh
python practice/build.py trainer
python practice/build.py trainer --reference
```

## Hand in

1. Build a three-row table comparing early (2 epochs), default (16 epochs), and late (32 epochs) runs: record final training BCE and held-out mouse accuracy for each.
2. Explain why switching activation to `Identity` turns a 3,793-parameter two-layer MLP into an overparameterized linear classifier — and report whether nonlinearity actually improved accuracy on the 12 unseen development mice.
3. Record the output of `python practice/build.py trainer` and confirm exact agreement on the uneven-batch test.

<details><summary>Check your reasoning</summary>

With only 12 unseen validation mice, accuracy moves in coarse steps of $1/12 \approx 8.3\%$, so a single borderline animal can swing the headline number dramatically. Memorizing the 16-row slice proves your forward pass, loss, shapes, and optimizer are wired correctly; weak held-out performance after tiny-batch success tells you the bottleneck is sample size, biological variability, or input representation — not a bug in your training loop.

</details>
