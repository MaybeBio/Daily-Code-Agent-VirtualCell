# Single-cell count VAEs and perturbation baselines

> **Before this:** [Unit 05 · Model how a count was observed](#05-counts) · **Biology companion:** *Learn Genomics* Part 10 (Ch 47–48) & `lab-09` (PBMC3k Scanpy analysis) · **Time:** 4–6 h

Two big questions drive the "virtual cell" frontier (**scVI**, **scGPT**, **STATE**, **Virtual Cell Challenge**):
1. **Denoising & representation:** Single-cell RNA-seq matrices are mostly zeros because each cell only captures a tiny random fraction of its mRNA molecules (**UMI counts**). Can a generative latent-variable model borrow strength across thousands of cells to learn clean co-expression structure while respecting each cell's sequencing depth?
2. **Predicting unseen perturbations:** If you knock down a gene or add a drug (like an antisense oligonucleotide targeting *PPP2R2B* in SCA12) in a **new cell type**, does a deep latent model actually beat a simple linear or control-mean baseline?

This unit runs on the **exact 2,700 real human blood cells (PBMCs)** from *Learn Genomics* Lab 09 (`data/pbmc_panel.npz`, 128 genes, 10x Genomics). You will build a miniature **scVI Negative-Binomial VAE** from scratch (`Builder 4`), beat two strong count baselines on held-out molecules, and then run a sobering **perturbation-holdout audit** inspired by Ahlmann-Eltze et al. (*Nature Methods*, 2025).

## What you'll be able to do

- Explain **binomial molecule thinning** — how to split real UMI counts cleanly into disjoint input and held-out target views (and why that still does not create a second donor!)
- Explain a **Variational Autoencoder (VAE)** in plain English: encoder → compressed latent bottleneck → decoder, plus why the **KL penalty** and **reparameterization trick** are needed
- Combine a VAE decoder with Unit 05's **exposure-offset Negative Binomial likelihood** to minimize the **Evidence Lower Bound (ELBO)**
- Explain why a model that excels at single-cell reconstruction can **lose decisively to a simple linear baseline** on unseen perturbations
- Build and verify `CountVAE` from scratch (`Builder 4: countvae`)

## The core idea

An **autoencoder** compresses each cell's 128 gene readings down into a compact bottleneck vector $z$ (say 16 numbers representing cell type and state), then reconstructs the 128 genes back from $z$. Because 16 numbers can't memorize 128 noisy genes individually, the bottleneck forces the network to learn **co-expression programs** (genes that turn on and off together).

A **Variational Autoencoder (VAE)** adds two twists so that $z$ forms a smooth, well-behaved biological map rather than scattered arbitrary points:
1. Instead of mapping cell $i$ to one rigid point, the encoder outputs a small Gaussian cloud $\mathcal{N}(\mu_i, \sigma_i^2)$ and samples $z_i = \mu_i + \sigma_i \odot \epsilon$ with $\epsilon \sim \mathcal{N}(0, I)$ (**the reparameterization trick**, which keeps gradients flowing cleanly back into $\mu_i$ and $\sigma_i$).
2. A gentle **KL divergence penalty** pulls each cell's cloud toward a standard normal $\mathcal{N}(0, I)$, preventing the encoder from stuffing cells infinitely far apart.

And just like Unit 05, the decoder does **not** predict raw counts directly — it outputs relative gene proportions $\rho_i$ summing to 1, then multiplies by each cell's total captured molecules $L_i$!

---

## 1. Binomial molecule thinning: an honest self-supervised target

If you feed a cell's UMI counts into a VAE and score how well it reconstructs those *exact same* counts, a wide network can just memorize the input noise. How do you test whether a model truly denoised real molecules when you don't have a clean ground-truth cell?

Flip a fair coin for every single captured molecule! For each cell $i$ and gene $g$ with observed integer count $c_{ig}$, draw:

$$a_{ig} \sim \text{Binomial}(c_{ig}, 0.5), \qquad b_{ig} = c_{ig} - a_{ig}$$

Every real UMI molecule lands in **either** input view $A$ **or** held-out target view $B$, never both. Under Poisson sampling, $A$ and $B$ are statistically independent given the cell's true underlying expression!

> **Keep the experimental unit straight:** Molecule thinning tests whether the VAE predicts unseen molecules *within the same donor*. PBMC3k contains **2,700 cells from 1 healthy person** (`donors = 1`), so it tells you zero about cross-donor transfer!

## 2. Mini-scVI: exposure-offset Negative Binomial ELBO

First, feed log-normalized input $\tilde{a}_{ig} = \ln(1 + 1000\,a_{ig} / \sum_k a_{ik})$ into the encoder to produce $(\mu_i, \ln \sigma_i^2) \in \mathbb{R}^{d_z}$ and sample $z_i$.

The decoder outputs relative gene frequencies $\rho_i = \text{softmax}(f_\theta(z_i))$ summing to $1$ across the 128 genes. Multiply by each cell's held-out library size $L_i = \sum_g b_{ig}$ to form expected counts $\mu_{ig} = L_i \rho_{ig}$, paired with a learned per-gene inverse dispersion $\theta_g > 0$.

![Binomial molecule thinning creating an honest held-out likelihood target (X_hold from X_in) paired with the Mini-scVI `CountVAE` architecture (Builder 4) multiplying simplex gene proportions ρ by cell library size Lᵢ.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-10-countvae-thinning.svg)

Training minimizes the negative **ELBO** (reconstruction error + KL regularization):

$$\mathcal{L}_{\text{ELBO}} = -\ln P_{\text{NB}}(b_i \mid L_i \rho_i, \theta) + \beta\, D_{\text{KL}}\!\big(\mathcal{N}(\mu_i, \sigma_i^2) \,\|\, \mathcal{N}(0, I)\big)$$

where the closed-form Gaussian KL divergence is:

$$D_{\text{KL}}\!\big(\mathcal{N}(\mu, \sigma^2) \,\|\, \mathcal{N}(0, I)\big) = -\frac{1}{2}\sum_{j=1}^{d_z}\left(1 + \ln \sigma_j^2 - \mu_j^2 - \sigma_j^2\right)$$

Check the zero case: when $\mu = 0$ and $\sigma^2 = 1$ ($\ln \sigma^2 = 0$), every term inside the sum is $1 + 0 - 0 - 1 = 0$, so $D_{\text{KL}} = 0$!

On the 540 held-out PBMC3k cells, always compare against **two simple baselines**:
1. **Population prior (`~4.592` nats/molecule):** predicts the training average gene proportions for every cell.
2. **Smoothed cell observation (`~4.562` nats/molecule):** blends cell $i$'s own input counts $a_i$ with 15 pseudomolecules from the prior (preventing $\ln 0 = -\infty$ on zero-count genes).
3. **Mini-scVI CountVAE (`~4.485` nats/molecule):** borrows co-expression structure across training cells, beating both baselines by ~0.077 nats/molecule ($\exp(0.077) \approx 1.08\times$ higher probability per molecule!).

## 3. The perturbation-holdout reality check

Now comes the plot twist. `bioml/singlecell.py` splits the real PBMC3k cells into two cell contexts along their leading expression PC, applies structured gene-module perturbations, and holds out **unseen `(context, perturbation)` pairs**. Compare three predictors on the held-out pairs:

- **Control-mean baseline** (just predict the unperturbed target cell state): MSE `~0.110`
- **Linear additive transfer** (take the target control mean and add the average gene shift $\Delta$ observed in the other context): MSE **`~0.024`**
- **Naive VAE latent arithmetic** (`decode(encode(ctrl_1) + Δz_0)` — adding the perturbation shift inside latent space): MSE **`~0.120`** (worse than doing nothing!)

This reproduces the landmark benchmark of Ahlmann-Eltze et al. (*Nature Methods*, 2025): **a VAE that wins cleanly on molecule reconstruction can lose badly to a one-line linear baseline on unseen perturbations**, because nonlinear encoder–decoder curvature warps naive latent-space vector addition! Never trust a virtual cell model without auditing it against control-mean and linear baselines.

## At the bench

After running the interactive workshop above, check your KL divergence math and run the full PBMC3k benchmark:

```sh
python practice/check.py 10
python course.py run 10
```

1. Open `practice/learner.py`, implement `kl_normal`, and verify with `python practice/check.py 10`.
2. In the workshop above, vary `bottleneck ∈ {4, 16, 32}` and toggle `likelihood` between `nb` and `poisson`. Inspect `median_gene_dispersion_theta`, molecule NLL, and the three perturbation MSEs.

## Builder 4: Build your own `CountVAE`

Open `practice/builders.py` and implement `CountVAE(genes=128, latent=16, hidden=64)`:
- Implement `forward(x_log) -> (log_rho, mu, logvar)` and `loss(x_log, y_counts, beta=0.05) -> (scalar_loss, log_rho)` combining exposure-scaled count likelihood with Gaussian KL.
- Verify simplex normalization, gradient flow, and held-out PBMC3k molecule NLL:

```sh
python practice/build.py countvae
python practice/build.py countvae --reference
```

## Hand in

1. Report the prior, smoothed, and CountVAE held-out nats/molecule for both `nb` and `poisson` likelihoods across `latent ∈ {4, 16, 32}`.
2. Report all three perturbation MSEs (`control_mean`, `linear`, `vae`) and explain in three sentences *why* a strong reconstruction VAE failed at latent-space perturbation arithmetic — plus one architectural change (such as explicit perturbation conditioning or residual $\Delta$ prediction) needed to beat linear transfer.
3. State the true independent sample size for a cross-donor claim in PBMC3k (`donors = 1`), and design a multi-donor split for testing an ASO perturbation screen in cerebellar neurons (SCA12).

<details><summary>Check your reasoning</summary>

PBMC3k comes from a single healthy donor, so 540 held-out cells only test within-donor transfer; cross-donor generalization cannot be estimated from $n = 1$ donor. On perturbations, additive gene-program effects transfer cleanly by linear $\Delta$-addition, whereas compressing into a 16-D bottleneck trained only on unperturbed reconstruction discards perturbation directions unless the model is explicitly conditioned or trained on perturbation shifts.

</details>
