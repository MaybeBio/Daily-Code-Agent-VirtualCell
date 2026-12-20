"""Embed all 22 visual figures (20 SVGs + 2 3D hero illustrations) into learn-bio-ml lessons & roadmap."""
from __future__ import annotations
import re
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent.parent
FIG_DIR = ROOT / "figures"

# (doc_rel_path, target_h2_substring, figure_filename, caption)
PLACEMENTS: list[tuple[str, str, str, str]] = [
    (
        "COMBINED-PATH.md",
        "The six synchronized phases",
        "ml-00-combined-roadmap.svg",
        "Six-phase synchronized curriculum interlocking Learn Genomics (Ch 00–58, D1–D5, S1–S7) with Frontier Bio-AI (Units 01–16 and all 6 from-scratch PyTorch builders).",
    ),
    (
        "lessons/01-experimental-unit.md",
        "The four bio-AI leakage splits",
        "ml-01-leakage-splits.svg",
        "The four mandatory biological holdout splits: animal/donor grouping, 8-mer protein homology clustering, contiguous genomic blocks with homology exclusion, and CATH/SCOP 3D fold-family splits.",
    ),
    (
        "lessons/02-gradients.md",
        "Verify derivatives numerically",
        "ml-02-logistic-grad-check.svg",
        "Logistic sigmoid decision probability p = σ(wᵀx) alongside the centered finite-difference directional gradient check verifying analytic derivatives to < 10⁻⁷ before fitting.",
    ),
    (
        "lessons/03-training.md",
        "Trace one PyTorch training step",
        "ml-03-pytorch-step-diagnose.svg",
        "The five-step PyTorch optimization cycle (Builder 1) paired with the three canonical train-versus-dev loss curve regimes used to diagnose bias, generalization, and variance before scaling capacity.",
    ),
    (
        "lessons/04-ancestry-shift.md",
        "Projecting out nuisance axes",
        "ml-04-pca-ancestry-shift.svg",
        "Ancestry confounding on chromosome 22 genotypes: a raw classifier splits along genetic PC1 and collapses under ancestry shift, whereas projecting out nuisance PCs forces the model onto the invariant biological axis.",
    ),
    (
        "lessons/05-counts.md",
        "Why Poisson fails on real biological replicates",
        "ml-05-poisson-vs-nb.svg",
        "Mean–variance scaling on biological RNA-seq replicates (Negative Binomial Var = μ + αμ² versus Poisson Var = μ) and the exposure-offset GLM separating sequencing depth Lᵢ from true log fold-change.",
    ),
    (
        "lessons/06-sequence-transformer.md",
        "Self-attention and Rotary Positional Embeddings",
        "ml-06a-transformer-rope.svg",
        "Pre-Norm `SequenceTransformer` block (Builder 2) and Rotary Positional Embeddings (RoPE) rotating Qₘ and Kₙ in 2D subspaces so attention scores depend purely on relative residue distance (m − n).",
    ),
    (
        "lessons/06-sequence-transformer.md",
        "Masked language modeling and zero-shot",
        "ml-06b-mlm-delta-llr.svg",
        "Zero-shot variant effect prediction via masked language modeling: masking residue i and scoring ΔLLR = log P(alt | x₋ᵢ) − log P(ref | x₋ᵢ) separates tolerated conservative substitutions from deleterious radical changes.",
    ),
    (
        "lessons/07-regulatory-dna.md",
        "Encode double-stranded symmetry directly",
        "ml-07a-rc-equivariant-cnn.svg",
        "Reverse-complement equivariant dilated CNN (Builder 3): sharing weights across both forward and reverse-complement strands enforces |f(x) − f(RC(x))| < 10⁻⁵, while exponentially growing dilations span distal enhancers.",
    ),
    (
        "lessons/07-regulatory-dna.md",
        "In-Silico Mutagenesis (ISM)",
        "ml-07b-ism-saliency.svg",
        "In-Silico Mutagenesis (ISM) sensitivity profile across a regulatory DNA window: saturating single-base edits reveal a sharp core transcription-factor binding motif standing cleanly above neutral flanking bases.",
    ),
    (
        "lessons/08-systems.md",
        "Account for every byte before you train",
        "ml-08-memory-and-contracts.svg",
        "Byte-level GPU VRAM accounting for FP32 AdamW versus mixed-precision BF16 activations, paired with the two exactness contracts verified in Unit 08: microbatch gradient accumulation and activation checkpointing.",
    ),
    (
        "lessons/09-flow-matching.md",
        "Two ways to invert noise into structure",
        "art-ml-09-flow-denoising.jpg",
        "Three-stage generative flow-matching progression transforming disordered prior Gaussian noise (left) along smooth learned vector streamlines (centre) into a compact folded protein ribbon with teal α-helices and amber β-sheets (right).",
    ),
    (
        "lessons/09-flow-matching.md",
        "Two ways to invert noise into structure",
        "ml-09-flow-matching-ode.svg",
        "Conditional Flow Matching straight-line transport xₜ = (1 − t)x₀ + t·x₁ learning velocity v_θ(xₜ, t) ≈ x₁ − x₀ integrated via ODE steps, alongside the physical validity checks every structural generator must pass.",
    ),
    (
        "lessons/10-single-cell.md",
        "Mini-scVI: exposure-offset Negative Binomial ELBO",
        "ml-10-countvae-thinning.svg",
        "Binomial molecule thinning creating an honest held-out likelihood target (X_hold from X_in) paired with the Mini-scVI `CountVAE` architecture (Builder 4) multiplying simplex gene proportions ρ by cell library size Lᵢ.",
    ),
    (
        "lessons/11-graphs.md",
        "Verify exact permutation and rotation symmetries",
        "ml-11-graph-mpnn-symmetries.svg",
        "Spatial tissue k-NN message-passing neural network (MPNN): symmetric neighborhood summation guarantees exact node-permutation equivariance while scaling as O(|E|) instead of O(N²) across 100,000-cell spatial atlases.",
    ),
    (
        "lessons/12-contrastive.md",
        "Construct positives, negatives, and symmetric InfoNCE",
        "ml-12-infonce-alignment.svg",
        "Symmetric InfoNCE cross-modal similarity matrix (pulling matched diagonal pairs together while pushing off-diagonal negatives apart) and three biology-specific failure modes: batch shortcuts, homolog false negatives, and collapse.",
    ),
    (
        "lessons/13-structure-egnn.md",
        "Invariant distances vs. equivariant 3D message passing",
        "art-ml-13-3d-graph-equivariance.jpg",
        "Geometric intuition of E(3) rotational equivariance on a 3D protein graph: rotating the backbone and α-carbon nodes by 60° preserves every pairwise edge length strictly while rotating every 3D coordinate-update vector identically.",
    ),
    (
        "lessons/13-structure-egnn.md",
        "Invariant distances vs. equivariant 3D message passing",
        "ml-13-egnn-equivariance.svg",
        "Commutative E(3)-equivariance contract (f(Rx + t) = R·f(x) + t) and the three equations inside one `EGNNLayer` (Builder 5), ensuring invariant scalar messages and equivariant 3D coordinate updates to < 10⁻⁴ Å.",
    ),
    (
        "lessons/14-lora-transfer.md",
        "Low-Rank Adaptation (LoRA): math and zero-init contract",
        "ml-14-lora-architecture.svg",
        "`LoRALinear` forward pass (Builder 6) adding a rank-r adapter (α/r)·B(Ax) in parallel with frozen pretrained weights W₀: initializing B = 0 preserves pretrained ESM-2 behavior at step 0 while slashing trainable parameters by >95%.",
    ),
    (
        "lessons/15-calibration-active.md",
        "Proper scoring rules and temperature scaling",
        "ml-15a-calibration-abstention.svg",
        "Reliability diagram contrasting overconfident raw logits against temperature-scaled probabilities (z/T), paired with a cost-sensitive abstention band that routes ambiguous predictions to confirmatory wet-lab assays.",
    ),
    (
        "lessons/15-calibration-active.md",
        "Closed-loop active learning",
        "ml-15b-active-learning-loop.svg",
        "Closed-loop Lab-in-the-Loop active learning: Upper Confidence Bound (UCB = μ + βσ) explores uncertain high-upside regions of sequence space to escape local optima that trap greedy selection.",
    ),
    (
        "lessons/16-capstone.md",
        "Part 1: Register and freeze the analysis",
        "ml-16-frozen-study-pipeline.svg",
        "Preregistered five-stage capstone workflow — locking cohort splits, thresholds, calibration, untouched test evaluation, and bit-for-bit shuffled CSV replay — plus the three Frontier Bio-AI Capstone Tracks.",
    ),
    (
        "lessons/07-regulatory-dna.md",
        "Dilated convolutions vs. bag-of-k-mers",
        "ml-07c-cnn-vs-kmer-bag.svg",
        "Dilated CNNs versus bag-of-k-mers: bag-of-k-mers discards motif order and spacing (scoring cooperative 10-bp dimers identically to flipped 200-bp hits), whereas dilated filters learn regulatory motif syntax and helical phasing.",
    ),
    (
        "lessons/09-flow-matching.md",
        "Physical validity vs. plausible hallucinations",
        "ml-09b-valid-vs-hallucination.svg",
        "Physical validity versus plausible hallucinations in generative structure models: checking Cα–Cα bond length (3.8 Å), zero steric clashes, Ramachandran geometry, and chirality catches broken structures that low coordinate MSE misses.",
    ),
    (
        "lessons/13-structure-egnn.md",
        "Audit the structural split: chain ID vs. fold family",
        "ml-13b-chain-vs-fold-split.svg",
        "Structural split audit: splitting PDB structures randomly by chain ID leaks near-identical homologous folds across train and test, whereas holding out entire CATH/SCOP fold families forces true 3D physical generalization.",
    ),
]


def upsert_figure(text: str, rel_src: str, h2_sub: str, caption: str) -> tuple[str, str]:
    # If already embedded, update caption in place cleanly
    pat = re.compile(r"!\[[^\n]*\]\(" + re.escape(rel_src) + r"\)")
    new_line = f"![{caption}]({rel_src})"
    if pat.search(text):
        updated = pat.sub(lambda _: new_line, text, count=1)
        return updated, "updated caption" if updated != text else "unchanged"

    lines = text.splitlines(keepends=True)
    heading_idx = None
    for i, ln in enumerate(lines):
        if ln.startswith("## ") and h2_sub.lower() in ln.lower():
            heading_idx = i
            break
    if heading_idx is None:
        for i, ln in enumerate(lines):
            if ln.startswith("# "):
                heading_idx = i
                break
    if heading_idx is None:
        raise ValueError(f"Heading containing {h2_sub!r} not found")

    j = heading_idx + 1
    while j < len(lines) and lines[j].strip() == "":
        j += 1
    insert_at = j
    if j < len(lines):
        first = lines[j].lstrip()
        is_special = first.startswith(("#", "|", "```", ">", "- ", "* ", "![", "<")) or re.match(r"^\d+\.\s", first) is not None
        if not is_special:
            k = j
            while k < len(lines) and lines[k].strip() != "":
                k += 1
            insert_at = k

    fig_block = f"\n{new_line}\n"
    if insert_at > 0 and lines[insert_at - 1].strip() == "":
        fig_block = f"{new_line}\n"
    if insert_at < len(lines) and lines[insert_at].strip() != "":
        fig_block += "\n"

    return "".join(lines[:insert_at] + [fig_block] + lines[insert_at:]), f"inserted at line {insert_at + 1}"


def main() -> int:
    disk_figs = sorted(p.name for p in FIG_DIR.iterdir() if p.suffix in {".svg", ".png", ".jpg"})
    declared = sorted(p[2] for p in PLACEMENTS)
    if set(declared) != set(disk_figs):
        raise RuntimeError(f"Mismatch! missing={set(declared)-set(disk_figs)} unused={set(disk_figs)-set(declared)}")

    changed = 0
    for doc_rel, h2_sub, fig_file, caption in PLACEMENTS:
        doc_path = ROOT / doc_rel
        rel_prefix = "../figures/" if "/" in doc_rel else "figures/"
        rel_src = f"{rel_prefix}{fig_file}"
        orig = doc_path.read_text(encoding="utf-8")
        updated, status = upsert_figure(orig, rel_src, h2_sub, caption)
        if updated != orig:
            doc_path.write_text(updated, encoding="utf-8")
            changed += 1
        print(f"  {doc_rel} <- {fig_file}: {status}")
    print(f"\nDone: {changed} updated across {len(PLACEMENTS)} placements.")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
