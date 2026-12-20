# Conditional flow matching and denoising

> **Before this:** [Unit 03 · Make a network learn on purpose](#03-training) · **Biology companion:** *Learn Genomics* Part 8 (Ch 36–38: molecular methods, microscopy & screens) · **Time:** 4–5 h

Up to now, every model we built was **discriminative**: given an input, predict a label or a count. Now we enter **generative** biological AI — models that **create** brand-new 3D protein backbones or restore noisy microscope images from pure randomness.

Frontier structure and microscopy tools (**AlphaFold 3**, **Boltz-2**, **Chai-1**, **RFdiffusion**, **CAREamics**) all rely on one remarkably clean idea: corrupt real data into Gaussian noise, then train a neural network to walk backward from noise to realistic structure. Two closely related flavors dominate the field: **conditional flow matching** and **diffusion (DDPM / DDIM)**.

In this unit you train and compare **both** directly on **real 3D Protein Data Bank (PDB) backbone fragments** (`data/fold_windows.npz`, held out by PDB chain), check whether generated backbones obey real peptide-bond geometry, and inspect a 2D microscopy denoising montage (`phantoms.pgm`) showing how low average pixel error can quietly erase dim biological structures.

## What you'll be able to do

- Explain **flow matching** intuitively as learning a straight-line velocity compass from Gaussian noise back to clean 3D coordinates
- Derive the rectified flow velocity target $dx_t/dt = \epsilon - x_0$ and integrate it backward in $S$ simple Euler steps
- Contrast **rectified flow matching** with **variance-preserving diffusion (DDIM)**, including why low-signal noise inversion amplifies error
- Audit generative models beyond average MSE using **physical bond-length checks** (~3.80 Å Cα–Cα) and **visual inspection for erased faint structures**

## The core idea

Imagine holding a neatly folded 3D protein backbone in your hands (`t = 0`), then smoothly sliding every atom along a straight line into a random Gaussian cloud (`t = 1`).

Playing that movie **forward** is trivial — just interpolate between the clean backbone $x_0$ and random noise $\epsilon$. Playing it **backward** is generation: start from pure random noise and ask a neural network at every step, *"Which direction should each atom move right now to get back onto a realistic protein fold?"*

If the forward paths are straight lines (**flow matching**), the reverse journey is also nearly straight — so you can integrate from noise to a clean fold in far fewer steps than curved random-walk diffusion!

---

## 1. Two ways to turn noise back into structure

<div class="step-walkthrough" data-walkthrough="ml-flow-matching"></div>

![Conditional Flow Matching straight-line transport xₜ = (1 − t)x₀ + t·x₁ learning velocity v_θ(xₜ, t) ≈ x₁ − x₀ integrated via ODE steps, alongside the physical validity checks every structural generator must pass.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-09-flow-matching-ode.svg)

![Three-stage generative flow-matching progression transforming disordered prior Gaussian noise (left) along smooth learned vector streamlines (centre) into a compact folded protein ribbon with teal α-helices and amber β-sheets (right).](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/art-ml-09-flow-denoising.jpg)

### Method 1: Rectified flow matching (straight-line transport)

Take a clean 5-residue 3D backbone fragment $x_0 \in \mathbb{R}^{5 \times 3}$, a conditioning label $c \in \{0, 1\}$ (`0` = β-sheet, `1` = α-helix), random Gaussian noise $\epsilon \sim \mathcal{N}(0, I)$, and a random time $t \sim \text{Uniform}(0, 1)$. Blend them linearly from clean data ($t = 0$) to pure noise ($t = 1$):

$$x_t = (1 - t)\,x_0 + t\,\epsilon$$

Differentiate with respect to $t$. Along a straight line, the speed and direction (**velocity**) are constant at every instant:

$$\frac{dx_t}{dt} = \epsilon - x_0$$

Train a neural network $v_\theta(x_t, t, c)$ with plain Mean Squared Error to predict that velocity from the noisy coordinates $x_t$, time $t$, and desired fold class $c$:

$$\mathcal{L}_{\text{FM}}(\theta) = \mathbb{E}_{x_0, \epsilon, t}\!\left[\big\|v_\theta(x_t, t, c) - (\epsilon - x_0)\big\|^2\right]$$

- **To generate a brand-new 3D backbone:** Sample pure noise $x_1 \sim \mathcal{N}(0, I)$ and walk backward from $t = 1$ down to $t = 0$ in $S$ small Euler steps of size $\Delta t = 1/S$:
  $$x_{t - \Delta t} = x_t - \Delta t\, v_\theta(x_t, t, c)$$
- **To denoise a corrupted fragment $x_t$ in one jump:** Step straight back by $t$: $\hat{x}_0 = x_t - t\,v_\theta(x_t, t, c)$.

### Method 2: Variance-preserving diffusion (DDPM / DDIM)

Classic diffusion mixes clean signal and noise using square-root weights so total variance stays constant at `1`: pick a signal fraction $\bar{\alpha} \in (0, 1)$ and form $x_t = \sqrt{\bar{\alpha}}\,x_0 + \sqrt{1 - \bar{\alpha}}\,\epsilon$. Train a network $\epsilon_\theta(x_t, \bar{\alpha}, c)$ to predict the injected noise $\epsilon$, then algebraically invert for the clean estimate:

$$\hat{x}_0 = \frac{x_t - \sqrt{1 - \bar{\alpha}}\,\epsilon_\theta(x_t, \bar{\alpha}, c)}{\sqrt{\bar{\alpha}}}$$

Notice the numerical catch: when $\bar{\alpha}$ is tiny (very noisy input), dividing by $\sqrt{\bar{\alpha}}$ amplifies any noise-prediction error $\delta$ by $\sqrt{(1 - \bar{\alpha})/\bar{\alpha}}\,|\delta|$, making one-shot recovery twitchy at high noise levels.

## 2. Physical validity vs. plausible hallucinations

A generated protein or denoised microscope frame can look smooth to the eye — and score well on average coordinate error — while quietly violating chemistry or deleting faint biological objects! That is why this unit runs **three independent audits**:

1. **Paired 3D denoising RMSD (Å):** On held-out corrupted PDB fragments, does denoising cut root-mean-square deviation from `~2.20 Å` down to `~1.75 Å`?
2. **Physical bond geometry on freshly generated backbones:** In real proteins, neighboring alpha-carbon (Cα) atoms are locked tightly around **3.80 Å** apart by the rigid peptide bond. Check `generated_ca_bond_angstrom` — our compact 16-step rectified flow lands near **~3.93 Å** straight from Gaussian noise! At frontier labs, you also check steric clashes, Ramachandran backbone angles, and *designability* (folding a designed sequence back with ESMFold/AF2 to verify self-consistency).
3. **2D microscopy montage (`phantoms.pgm`):** Inspect all four rows top-to-bottom: clean targets, noisy inputs, denoised restorations, and newly generated images. Look closely at a **dim spot sitting beside a bright one** — a denoiser can improve overall MSE by smoothing the faint spot right out of existence!

![Physical validity versus plausible hallucinations in generative structure models: checking Cα–Cα bond length (3.8 Å), zero steric clashes, Ramachandran geometry, and chirality catches broken structures that low coordinate MSE misses.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-09b-valid-vs-hallucination.svg)

## At the bench

After running the interactive workshop above, check the flow-target math and open the microscopy montage from your terminal:

```sh
python practice/check.py 9
python course.py run 9
open runs/09/phantoms.pgm
```

1. Open `practice/learner.py`, implement `flow_target`, and verify with `python practice/check.py 9`.
2. Inspect `denoising` and `_backbone_generative` in `bioml/imaging.py`.
3. In the workshop above, toggle `method` between `flow_matching` and `ddim`, and vary the 2D denoiser kernel (`1, 3, 5`).

## Hand in

1. Compare `flow_matching` and `ddim` on held-out 3D PDB RMSD (Å) and generated Cα–Cα bond length (Å) relative to the real PDB average (`3.80 Å`).
2. Inspect `phantoms.pgm` (or the workshop montage) and point to one faint spot where pixel MSE underestimates scientific loss. Propose a biology-aware evaluation metric (such as spot recall or centroid error) and explain how evaluation changes when real microscopy has no noise-free ground truth.
3. Notice that our `BackboneFlowNet` flattens `[5, 3]` coordinates into a 15-element vector. What 3D physical symmetry is missing compared to AlphaFold 3 or RFdiffusion? *(Hint: you build the exact solution in Unit 13!)*

<details><summary>Check your reasoning</summary>

Flattening 3D coordinates into a 15-number vector is **not rotation-equivariant**: rotating the input protein in 3D space changes the predicted velocity differently from rotating the output vector. Frontier 3D generative models (AlphaFold 3, Boltz-2, RFdiffusion) pair diffusion or flow matching with SE(3)-equivariant or frame-invariant architectures (or random SO(3) augmentation on invariant pair representations) so generation obeys 3D physics identically in every orientation.

</details>
