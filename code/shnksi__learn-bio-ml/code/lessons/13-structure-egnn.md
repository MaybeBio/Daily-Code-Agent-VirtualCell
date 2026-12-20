# 3D protein geometry and SE(3) equivariance

> **Before this:** [Unit 11 · Pass messages between neighboring cells](#11-graphs) · **Biology companion:** Revisit *Learn Genomics* Ch 08 (protein folding) & optional Part D (`D1`–`D2`: PP2A structure in SCA12) · **Time:** 4–6 h

Open any 3D protein structure and rotate it on screen. Does an $\alpha$-helix turn into a $\beta$-sheet? Does the drug-binding affinity change? Of course not — the physics of a molecule never depends on which way the coordinate axes are pointing! Meanwhile, the 3D positions of its atoms and any forces acting on them **rotate right along with the protein**.

That simple physical fact governs every frontier 3D structural-biology model (**Chai-1**, **Boltz-2**, **AlphaFold 3**, **ProteinMPNN**, **EGNN**). In this unit you work directly on **real Protein Data Bank (PDB) alpha-carbon backbones** (`data/fold_windows.npz`: 1,628 five-residue windows from 11 real PDB entries, split with 8 training chains and 3 held-out chains `1GFL`, `1RBL`, `1UBQ`), compare four models side by side, and build an exact 3D-equivariant **EGNNLayer** from scratch (`Builder 5`).

## What you'll be able to do

- Explain **SE(3)**, **invariance**, and **equivariance** in plain English — and state which biological outputs need invariance vs. equivariance
- Explain why flattening raw `(x, y, z)` coordinates into a standard MLP breaks catastrophically under 3D rotation
- Derive why an **E(n)-Equivariant Graph Neural Network (EGNN)** achieves exact scalar invariance and 3D coordinate equivariance in three short equations
- Distinguish **E(3)** (distances, blind to mirror reflections) from **SO(3)** (proper rotations, sensitive to protein chirality), and audit **PDB chain splits vs. fold-family splits**
- Build and verify `EGNNLayer` from scratch (`Builder 5: egnn`)

## The core idea

Don't let the physics acronym **SE(3)** intimidate you — it is just the name for **every 3D rigid motion** (any 3D rotation $R$ plus any 3D shift $t$, without stretching or mirror-flipping):

- **SE(3)-invariant (for scalar answers):** Rotate or shift the protein, and the answer **stays identical**: $f(XR + t) = f(X)$. Examples: *"is this a helix or a sheet?"*, binding energy $\Delta G$, melting temperature.
- **SE(3)-equivariant (for 3D vector or coordinate answers):** Rotate or shift the input protein, and the output coordinates or force arrows **rotate and shift by the exact same amount**: $g(XR + t) = g(X)R + t$. Examples: denoised 3D atom positions, atomic forces, docked ligand poses.

Build that symmetry right into the architecture and the model never wastes data re-learning the same protein at 10,000 different orientations!

---

## 1. Why distances work — and why raw `(x, y, z)` breaks

<div class="step-walkthrough" data-walkthrough="ml-egnn-rotation"></div>

Take five consecutive backbone alpha-carbon (Cα) coordinates $X \in \mathbb{R}^{5 \times 3}$. Subtract any two atoms and translations vanish: $(x_i + t) - (x_j + t) = x_i - x_j$. Take the length (Euclidean norm) and rotations vanish too: $\|R(x_i - x_j)\|_2 = \|x_i - x_j\|_2$.

So all $\binom{5}{2} = 10$ pairwise distances between the 5 atoms are **100% invariant to rigid 3D motion**!

Before training any neural network, run the simplest possible physical baseline: **just the single end-to-end distance $\|x_4 - x_0\|_2$** from residue 1 to residue 5. Because $\alpha$-helices coil tightly (~6 Å across 5 residues) while $\beta$-strands stretch out (~13 Å), that **one single number** already achieves **~96.8% balanced accuracy** across held-out PDB chains!

Now contrast that with feeding raw flattened `(x, y, z)` coordinates into an ordinary MLP: spin the exact same protein in 3D space and its output logit jumps wildly (`raw_xyz_rotation_logit_diff > 5` logit units — completely flipping its prediction!).

## 2. How an EGNN layer achieves exact 3D equivariance

Distances alone work great for scalar classification, but what if you need to **update 3D coordinates directly** (for folding, structure refinement, or generative flow matching)?

An **EGNN layer** (Satorras et al., 2021) solves this in 25 lines of PyTorch using three crisp equations:

![Commutative E(3)-equivariance contract (f(Rx + t) = R·f(x) + t) and the three equations inside one `EGNNLayer` (Builder 5), ensuring invariant scalar messages and equivariant 3D coordinate updates to < 10⁻⁴ Å.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-13-egnn-equivariance.svg)

![Geometric intuition of E(3) rotational equivariance on a 3D protein graph: rotating the backbone and α-carbon nodes by 60° preserves every pairwise edge length strictly while rotating every 3D coordinate-update vector identically.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/art-ml-13-3d-graph-equivariance.jpg)

1. **Invariant edge messages:** Each pair of atoms $(i, j)$ computes a message using *only* invariant ingredients — their scalar node states $h_i, h_j$ and their squared distance $\|x_i - x_j\|_2^2$:
   $$m_{ij} = \phi_e\!\Big(h_i,\; h_j,\; \|x_i - x_j\|_2^2\Big)$$
2. **Equivariant 3D coordinate update:** Move atom $i$ along the **relative displacement vectors** $(x_i - x_j)$ pointing from its neighbors, scaled by learned scalar weights $\phi_x(m_{ij})$:
   $$x_i' = x_i + \frac{1}{N - 1}\sum_{j \neq i} (x_i - x_j)\,\phi_x(m_{ij})$$
3. **Invariant node-feature update:** Average incoming messages and update each atom's scalar state residually:
   $$h_i' = h_i + \phi_h\!\Big(h_i,\; \frac{1}{N - 1}\sum_{j \neq i} m_{ij}\Big)$$

### Check the algebra in two lines

Apply any 3D rotation $R$ and shift $t$ to the inputs ($x_i \mapsto R x_i + t$):
- Every squared distance $\|x_i - x_j\|_2^2$ stays identical $\implies$ every message $m_{ij}$ and scalar weight $\phi_x(m_{ij})$ stays **100% invariant**.
- Every relative arrow rotates cleanly: $(R x_i + t) - (R x_j + t) = R(x_i - x_j)$ $\implies$ the updated position is $R x_i + t + R \Delta x_i = R x_i' + t$ (**exact SE(3) coordinate equivariance**!).

In `bioml/structure.py`, verify both numbers under a nontrivial 3D rotation + translation: `egnn.scalar_invariance_error` and `egnn.coord_equivariance_error_angstrom` both sit **below $10^{-5}$** — six orders of magnitude tighter than the broken raw-XYZ MLP!

> **Subtle chemistry note (E(3) vs. SO(3)):** Pairwise distances are also unchanged by **mirror reflections** ($\det Q = -1$), meaning standard EGNN is actually **E(3)-equivariant** (rotations + shifts + mirrors). For chiral tasks — like telling natural right-handed L-amino-acid helices apart from mirror-image D-amino-acid helices — you need an orientation-sensitive feature such as a signed triple product $(v_1 \times v_2) \cdot v_3$.

## 3. Audit the structural split: PDB chain ID vs. fold family

Although `1GFL`, `1RBL`, and `1UBQ` are three completely held-out PDB entries contributing 449 evaluation windows, every structural-biology lab (Chai, DeepMind, Baker Lab) audits two deeper traps:
1. **Per-protein imbalance:** `1RBL` contributes 259 windows while `1UBQ` contributes only 47 — always inspect `accuracy_by_entry`, not just pooled window accuracy.
2. **Fold-level homology:** Two different PDB IDs can still be 90%-identical homologs sharing the exact same 3D fold! Frontier benchmarks split by sequence identity ($\le 30\text{–}40\%$) or structural fold families (**CATH / SCOP** or **Foldseek / TM-score** clusters).

![Structural split audit: splitting PDB structures randomly by chain ID leaks near-identical homologous folds across train and test, whereas holding out entire CATH/SCOP fold families forces true 3D physical generalization.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-13b-chain-vs-fold-split.svg)

## At the bench

After running the interactive workshop above, verify your pairwise-distance helper and run the 4-model PDB comparison:

```sh
python practice/check.py 13
python course.py run 13
```

1. Open `practice/learner.py`, implement `pairwise_distances`, and verify with `python practice/check.py 13`.
2. Inspect `structure` and `EGNNLayer` in `bioml/structure.py`. In the workshop above, vary `width ∈ {16, 32, 48}` and `layers ∈ {1, 2, 3}`, comparing `end_to_end.balanced_accuracy`, `egnn.balanced_accuracy`, `raw_xyz_rotation_logit_diff`, and `egnn.coord_equivariance_error_angstrom`.

## Builder 5: Build your own `EGNNLayer`

Open `practice/builders.py` and implement `EGNNLayer(width=32)`:
- Compute pairwise relative vectors `diff = x[:, :, None, :] - x[:, None, :, :]` and squared distances `dist2`.
- Mask out self-edges (`i == j`), update 3D coordinates equivariantly along `diff`, and update scalar node features invariantly.
- Run the exact SO(3) rotation + translation equivariance test on real PDB backbones:

```sh
python practice/build.py egnn
python practice/build.py egnn --reference
```

## Hand in

1. Tabulate balanced accuracy and per-entry accuracies (`1GFL`, `1RBL`, `1UBQ`) for all four models: 1-distance baseline, 10-distance MLP, raw-XYZ MLP (unrotated vs. rotated + max logit drift), and 2-layer EGNN (including scalar and 3D coordinate equivariance errors).
2. Explain why pairwise distances cannot distinguish a right-handed $\alpha$-helix from its left-handed mirror image, and write the signed triple product that breaks reflection symmetry while staying invariant to proper 3D rotations.
3. Describe the exact split strategy (sequence identity + structural TM-score / CATH superfamily holdout) you would require before claiming a binding-affinity predictor generalizes to an unseen phosphatase regulatory subunit like PP2A B55β (*PPP2R2B* in SCA12).

<details><summary>Check your reasoning</summary>

A mirror reflection $Q$ ($\det Q = -1$) preserves every Euclidean distance $\|Qv\|_2 = \|v\|_2$, so distance-only features and standard EGNN layers are E(3)-invariant (blind to handedness). Adding the signed scalar triple product $(v_1 \times v_2) \cdot v_3$ breaks reflection symmetry (it flips sign in a mirror) while staying strictly invariant under proper 3D rotations ($\det R = +1$).

</details>
