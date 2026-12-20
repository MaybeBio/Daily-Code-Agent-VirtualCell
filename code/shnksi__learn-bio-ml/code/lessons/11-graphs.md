# Pass messages between neighboring cells

> **Before this:** [Unit 03 · Make a network learn on purpose](#03-training) · **Biology companion:** *Learn Genomics* Part 10 (Ch 48–50: spatial transcriptomics & tissue architecture) · **Time:** 3–4 h

In Unit 10, every single cell was analyzed as if it floated alone in a tube. Real biology happens in **tissue neighborhoods** — like the cerebellar Purkinje-cell layer selectively degenerating in SCA12 (*Learn Genomics* D1), where each cell's behavior depends on the signals coming from the cells physically touching or surrounding it.

How do you feed a tissue slice into a neural network? Cells don't sit on a neat rectangular pixel grid (so an image CNN doesn't fit), and the order in which cells are listed in a CSV file is completely arbitrary (so concatenating them into an MLP falsely treats "Row 1" and "Row 2" as fixed slots).

A **Graph Neural Network (GNN)** — used in spatial biology tools like **GraphSAGE** and **NicheCompass** — represents tissue as a **graph** of cells (**nodes**) linked to their physical neighbors (**edges**), and applies the exact same local update rule to every cell.

## What you'll be able to do

- Represent a tissue slice as a **node feature matrix** $X$ and a **row-normalized adjacency matrix** $A$, and explain why $AX$ computes every cell's average neighbor profile in one matrix multiply
- Explain **message passing** in plain English, and state why choosing $k$-NN vs. radius vs. contact graphs encodes a biological hypothesis
- Prove algebraically and verify numerically why spatial GNNs are **permutation-equivariant** (reordering rows reorders outputs identically) and **rotation-invariant** (spinning a tissue slide doesn't change scalar predictions)
- Explain **oversmoothing**, **graph misspecification**, and why real 100,000-cell spatial atlases must use sparse edge lists instead of dense $N \times N$ matrices

## The core idea

**Message passing** sounds abstract, but one round is just two everyday steps for every cell $i$:
1. **Listen to your neighbors:** Average the feature vectors of your $k$ nearest physical neighbors.
2. **Update yourself:** Concatenate your own feature vector $x_i$ with that neighbor average, and feed the combined vector through one small shared MLP $\phi_\theta$.

Because the exact same function $\phi_\theta$ runs at every cell and only depends on *which* cells are neighbors (never on row numbers or slide orientation), the model automatically respects the geometry of tissue!

---

## 1. Building the graph is part of your scientific hypothesis

Place one **node** at each cell $i \in \{1, \dots, N\}$ with feature vector $x_i \in \mathbb{R}^C$. Connect each cell to its $k$ closest neighbors by Euclidean distance (excluding itself). Note one detail: a **$k$-nearest-neighbor ($k$-NN) graph** is **directed** — cell B can be one of cell A's 5 closest neighbors even if cell B sits in a dense cluster where A isn't among B's 5 closest.

Store the edges in a **row-normalized adjacency matrix** $A \in \mathbb{R}^{N \times N}$, putting weight $1/k$ in entry $A_{ij}$ whenever $j$ is one of $i$'s $k$ neighbors (and `0` elsewhere). Now watch what one matrix multiplication $AX \in \mathbb{R}^{N \times C}$ computes: row $i$ of $AX$ is literally the **mean feature vector of cell $i$'s $k$ neighbors**!
- Quick sanity check: if cell $i$'s 5 neighbors have values `[1, −1, 3, 0, 2]`, row $i$ of $AX$ equals `(1 - 1 + 3 + 0 + 2) / 5 = 1.0`.

Concatenate each cell's own state with its neighborhood message and apply a shared MLP $\phi_\theta$:

$$h_i^{(1)} = \phi_\theta\!\big([x_i \,\|\, (AX)_i]\big)$$

Stacking $L$ layers lets signals travel $L$ hops across the tissue — but stacking too many layers causes **oversmoothing**, where every cell averages over so much of the slide that distinct neighboring cell types (like Purkinje neurons and adjacent Bergmann glia) blur together into one mushy average.

Notice that how you define "neighbor" is not mere plumbing — it is a **biological assumption**:
- **$k$-NN graph:** Guarantees every cell has $k$ neighbors, even across empty tissue lumens or gaps.
- **Radius graph:** Connects cells within a physical diffusion distance (paracrine signaling), producing variable neighbor counts — mean pooling throws away local cell density, while sum pooling preserves it!
- **Cell-contact / Delaunay graph:** Connects only physically touching cells (juxtacrine signaling like Notch–Delta).

## 2. Exact symmetries: permutation and rotation

Because tissue files have arbitrary row order and microscope slides sit at arbitrary angles, a spatial GNN must pass two exact symmetry checks:

![Spatial tissue k-NN message-passing neural network (MPNN): symmetric neighborhood summation guarantees exact node-permutation equivariance while scaling as O(|E|) instead of O(N²) across 100,000-cell spatial atlases.](https://github.com/shnksi/learn-bio-ml/raw/HEAD/figures/ml-11-graph-mpnn-symmetries.svg)

1. **Permutation equivariance (reindexing cells):** Let $P$ be any row-shuffling matrix. Shuffling the cells turns features into $PX$ and shuffles both rows and columns of the adjacency matrix into $PAP^\top$. Multiply them:
   $$(PAP^\top)(PX) = P(AX)$$
   Every cell gets the exact same prediction, just moved to its new row index!
2. **Rigid-motion invariance (rotating the slide):** Rotating 2D coordinates by any orthogonal matrix $R$ preserves every pairwise distance $\|R c_i - R c_j\|_2 = \|c_i - c_j\|_2$, so the $k$-NN graph $A$ and every scalar prediction stay strictly unchanged (up to floating-point roundoff). *(Note: if you want to predict a 3D vector or force instead of a scalar, scalar invariance isn't enough — you'll build 3D vector equivariance in Unit 13!)*

## 3. Memory scaling on real spatial atlases

In `bioml/spatial.py`, each slide has $N = 48$ cells, so building a dense $48 \times 48$ pairwise distance matrix is tiny and easy to read. Now scale up to a real Visium HD or MERFISH brain slice with **$N = 100{,}000$ cells**:
- One dense FP32 distance matrix would occupy $100{,}000^2 \times 4 = \mathbf{40\text{ GB}}$ before training even starts!
- Real spatial pipelines avoid dense $N \times N$ matrices entirely, storing sparse edge lists of shape `[2, E]` built via KD-trees or ball trees and sampling local subgraphs per minibatch.

## At the bench

After running the interactive workshop above, check your message-passing function and inspect the symmetry tests:

```sh
python practice/check.py 11
python course.py run 11
```

1. Open `practice/learner.py`, implement `message`, and verify with `python practice/check.py 11`.
2. The lab trains on 64 independent tissue slides and evaluates on 24 held-out slides where the true label depends mostly on a 5-neighbor average plus a weak cell-intrinsic term.
3. Before running, predict what should happen under three tests: (a) rotating held-out slides by 90°, (b) permuting cell order, and (c) **scrambling neighbor edges** while keeping each cell's own features intact. Then vary `neighbors ∈ {2, 5, 12}` in the workshop to see **graph misspecification** in action.

## Hand in

1. Report `new_slide_accuracy`, `shuffled_neighbors_accuracy`, `rotation_max_error`, and `permutation_max_error` for `neighbors ∈ {2, 5, 12}`.
2. Explain why `rotation_max_error` stays near zero even when `neighbors = 2` hurts accuracy — distinguishing *exact geometric symmetry* from *correct biological interaction scale*.
3. Sketch a real histological boundary (for example, a tumor–stroma margin or the cerebellar Purkinje–molecular layer interface) where a fixed $k$-NN graph wrongly connects cells across a physical barrier, and specify a graph rule that prevents cross-compartment leakage.

<details><summary>Check your reasoning</summary>

Reindexing consistently updates features (`X → PX`) and both adjacency axes (`A → PAPᵀ`) together, keeping predictions identical to floating-point precision (`~10⁻⁶`). Scrambling neighbor edges destroys spatial correspondence and drops accuracy from ~99% toward ~56% (leaving only the weak cell-intrinsic signal). Even near-perfect accuracy on synthetic slides only proves the GNN recovers the assumed neighborhood rule — real cell-cell signaling claims still require physical ligand–receptor or perturbation evidence.

</details>
