"""Publication-grade SVG figures for learn-bio-ml Units 09–16 (9 SVGs)."""
from __future__ import annotations
import math
from pathlib import Path
from svg_kit import (
    Canvas, INK, SOFT, FAINT, RULE, RULE_LT, PANEL, SUNK,
    TEAL, TEAL_DK, TEAL_BG, AMBER, AMBER_BG, BLUE, BLUE_DK, BLUE_BG,
    ROSE, ROSE_DK, ROSE_BG, PURPLE, PURPLE_BG, GREEN, GREEN_BG, normal_pdf,
)


def fig_ml_09(out: Path):
    c = Canvas(760, 355, "Conditional Flow Matching: straight-line transport from noise to 3D structure",
               "Instead of noisy stochastic reverse diffusion, flow matching learns a direct velocity field v_θ(x_t, t) ≈ x₁ − x₀")
    # Left: Straight-line interpolation & ODE integration
    c.panel_box(24, 72, 430, 264, "Interpolation path x_t = (1 − t) x₀ + t x₁  →  target velocity u_t = x₁ − x₀")
    # Noise blob x0 on left
    c.circle(102, 198, 44, fill=BLUE_BG, stroke=BLUE, sw=1.6, dash="4,3")
    c.text(102, 138, "Prior noise x₀ ~ N(0, I)", size=9.5, weight="700", fill=BLUE_DK, anchor="middle")
    pts0 = [(84, 182), (112, 178), (94, 206), (118, 214), (86, 218)]
    pts1 = [(356, 174), (376, 186), (366, 208), (388, 216), (362, 224)]
    for (x0, y0), (x1, y1) in zip(pts0, pts1):
        c.circle(x0, y0, 4.5, fill=BLUE)
        c.line(x0 + 6, y0, x1 - 8, y1, stroke=TEAL, sw=1.6, marker="ml-arr-teal")
        c.circle(x1, y1, 4.5, fill=TEAL)
    # Target manifold x1 on right
    c.ellipse(372, 198, 42, 46, fill=TEAL_BG, stroke=TEAL, sw=1.8)
    c.text(372, 138, "Valid 3D backbone x₁", size=9.5, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(238, 166, "Learned ODE velocity v_θ(x_t, t)", size=9.5, weight="700", fill=TEAL_DK, anchor="middle")
    c.rect(48, 268, 382, 52, fill="#ffffff", stroke=RULE, rx=7)
    c.multiline(239, 286, [
        "Training loss:  E_{t, x₀, x₁} [ ‖ v_θ(x_t, t) − (x₁ − x₀) ‖² ]",
        "Sampling: integrate dx/dt = v_θ(x, t) from t = 0 → 1 in 20–50 steps!",
    ], size=9.2, lh=16, fill=SOFT, anchor="middle", mono=True)

    # Right: Physical validity audit
    c.panel_box(472, 72, 264, 264, "Visual plausibility ≠ physical validity")
    c.box(486, 108, 236, 98, "What every bio generator must check", [
        "• Cα–Cα bond length ≈ 3.8 Å",
        "• Zero steric clashes (< 2.5 Å)",
        "• Valid Ramachandran (φ, ψ) angles",
        "• Kabsch-aligned RMSD vs. ground truth",
    ], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=9.8, body_size=9.1)

    c.box(486, 220, 236, 100, "Frontier family", [
        "Same core math powers RFdiffusion,",
        "FrameFlow, AlphaFold3 diffusion,",
        "Chai-1, and Boltz-1/2 structure heads.",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=9.2)
    c.save(out / "ml-09-flow-matching-ode.svg")


def fig_ml_10(out: Path):
    c = Canvas(760, 360, "Single-cell generative modeling: binomial thinning and Mini-scVI (CountVAE)",
               "Thinning UMI counts creates an honest held-out likelihood target; CountVAE separates library size from latent cell state")
    # Top: Binomial molecule thinning
    c.panel_box(24, 72, 712, 92, "Honest self-supervised evaluation: Binomial molecule thinning (zero label leakage)")
    c.pill(44, 112, 162, 32, "Observed UMI counts X", fill=PANEL, stroke=INK, text_fill=INK, size=9.5)
    c.arrow(208, 128, 256, 128, color="amber", sw=1.8)
    c.text(232, 116, "Bin(X, p)", size=8.5, weight="700", fill=AMBER, anchor="middle", mono=True)
    c.pill(260, 106, 174, 24, "Model input: X_in (~70%)", fill=TEAL_BG, stroke=TEAL, text_fill=TEAL_DK, size=9)
    c.pill(260, 134, 174, 24, "Held-out target: X_hold (~30%)", fill=ROSE_BG, stroke=ROSE, text_fill=ROSE_DK, size=9)
    c.multiline(456, 118, [
        "Score predicted gene proportions ρ̂ on X_hold",
        "in nats/molecule — prevents trivial identity",
        "memorization that fools naive reconstruction MSE!",
    ], size=9.2, lh=14, fill=SOFT)

    # Bottom: Mini-scVI CountVAE architecture (Builder 4)
    c.panel_box(24, 178, 712, 166, "Mini-scVI CountVAE architecture (Builder 4) — Exposure-offset Negative Binomial ELBO")
    c.box(42, 214, 126, 78, "Encoder q_φ(z|x)", ["log1p(x) → MLP", "outputs (μ_z, σ_z)"], fill=BLUE_BG, stroke=BLUE, title_fill=BLUE_DK, title_size=9.8, body_size=9.0)
    c.arrow(170, 253, 196, 253, color="blue", sw=1.8)
    c.box(200, 214, 118, 78, "Latent z ~ N", ["z = μ + σ ⊙ ε", "KL(q ‖ N(0,I))"], fill=PURPLE_BG, stroke=PURPLE, title_fill=PURPLE, title_size=9.8, body_size=9.0)
    c.arrow(320, 253, 346, 253, color="purple", sw=1.8)
    c.box(350, 214, 146, 78, "Decoder p_θ(ρ|z)", ["Softmax simplex ρ", "Σ_g ρ_ig = 1"], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=9.0)
    c.arrow(498, 253, 524, 253, color="teal", sw=1.8)
    c.box(528, 214, 190, 78, "NB Likelihood", ["μ_ig = L_i · ρ_ig", "Var = μ + μ²/θ_g"], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=9.8, body_size=9.0)
    c.text(380, 322, "Library size L_i enters as a fixed multiplier → latent z captures biology, not sequencing depth! Always test on held-out perturbations.", size=9.1, weight="600", fill=SOFT, anchor="middle")
    c.save(out / "ml-10-countvae-thinning.svg")


def fig_ml_11(out: Path):
    c = Canvas(760, 355, "Spatial & molecular graphs: permutation-invariant message passing (MPNN)",
               "Graph construction is a scientific hypothesis; symmetric sum/mean neighborhood aggregation guarantees exact permutation invariance")
    # Left: Spatial cell graph with central node i receiving messages
    c.panel_box(24, 72, 346, 264, "Spatial k-NN / radius tissue graph (message passing)")
    cx, cy = 196, 198
    nbrs = [(118, 146, "j₁", BLUE), (274, 142, "j₂", AMBER), (288, 232, "j₃", PURPLE),
            (192, 276, "j₄", BLUE), (104, 234, "j₅", AMBER)]
    for nx, ny, lbl, col in nbrs:
        c.line(nx, ny, cx, cy, stroke=RULE, sw=1.8)
        # Message arrow halfway
        mx, my = (nx + cx) / 2, (ny + cy) / 2
        c.arrow(nx + (cx - nx) * 0.25, ny + (cy - ny) * 0.25, mx, my, color="teal", sw=1.8)
        c.circle(nx, ny, 16, fill=PANEL, stroke=col, sw=2)
        c.text(nx, ny + 4, lbl, size=10, weight="700", fill=col, anchor="middle")
    c.circle(cx, cy, 22, fill=TEAL_BG, stroke=TEAL, sw=2.4)
    c.text(cx, cy + 4, "Node i", size=9.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(196, 318, "Edge e_ij = (distance, ligand–receptor pair, contact)", size=9.2, weight="600", fill=SOFT, anchor="middle")

    # Right: Equations & memory scaling
    c.panel_box(388, 72, 348, 264, "MPNN update rule & O(|E|) sparse scaling")
    c.box(404, 108, 316, 100, "Permutation-equivariant layer", [
        "m_ij = φ_e(h_i, h_j, e_ij)   (edge message)",
        "m_i  = Σ_{j ∈ N(i)} m_ij     (order-invariant!)",
        "h_i' = φ_h(h_i, m_i)         (node update)",
        "Permuting node IDs changes output by < 10⁻⁴!",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=10.2, body_size=9.2)

    c.box(404, 222, 316, 100, "Why sparse graphs matter on spatial atlases", [
        "100,000 cells in a Visium/MERFISH slice:",
        "• Dense N×N attention: 10¹⁰ edges → OOM!",
        "• Sparse k=12 k-NN graph: 1.2×10⁶ edges → fits",
        "  easily on a single laptop GPU (O(N·k)).",
    ], fill=BLUE_BG, stroke=BLUE, title_fill=BLUE_DK, title_size=10.2, body_size=9.2)
    c.save(out / "ml-11-graph-mpnn-symmetries.svg")


def fig_ml_12(out: Path):
    c = Canvas(760, 355, "Biological contrastive learning: symmetric InfoNCE and its failure modes",
               "Aligning paired biological modalities pulls matching pairs together on the hypersphere while pushing non-pairs apart")
    # Left: Similarity matrix (N x N) with hot diagonal
    c.panel_box(24, 72, 340, 264, "Symmetric InfoNCE cosine-similarity matrix S_ij / τ")
    gx0, gy0, cs = 98, 120, 34
    for i in range(5):
        c.text(gx0 - 12, gy0 + i * cs + 21, f"a{i+1}", size=9.5, weight="700", fill=TEAL_DK, anchor="end", mono=True)
        c.text(gx0 + i * cs + 17, gy0 - 8, f"b{i+1}", size=9.5, weight="700", fill=BLUE_DK, anchor="middle", mono=True)
        for j in range(5):
            diag = i == j
            c.rect(gx0 + j * cs, gy0 + i * cs, cs - 3, cs - 3,
                   fill=TEAL if diag else ROSE_BG, stroke=TEAL_DK if diag else RULE, sw=1.2, rx=4)
            c.text(gx0 + j * cs + 15.5, gy0 + i * cs + 20, "+" if diag else "−",
                   size=12, weight="700", fill="#ffffff" if diag else ROSE_DK, anchor="middle")
    c.text(194, 314, "Cross-entropy along BOTH rows (a→b) and columns (b→a)!", size=9.1, weight="700", fill=INK, anchor="middle")

    # Right: Bio-specific failure modes
    c.panel_box(384, 72, 352, 264, "Three biological failure modes of InfoNCE")
    cards = [
        (106, "1. Batch-effect shortcut", ROSE, ROSE_BG, [
            "Model aligns lab/plate/donor ID instead of biology",
            "if positives always come from the same batch!",
        ]),
        (182, "2. False negatives (homologs / same cell type)", AMBER, AMBER_BG, [
            "Two cells of the same type in one minibatch get",
            "pushed apart as 'negatives' → fragments clusters.",
        ]),
        (258, "3. Representation collapse", PURPLE, PURPLE_BG, [
            "Bad temperature τ or tiny batch → all embeddings",
            "collapse onto one point. Always track retrieval top-1!",
        ]),
    ]
    for y, title, col, bg, lines in cards:
        c.box(400, y, 320, 66, title, lines, fill=bg, stroke=col, title_fill=col, title_size=10, body_size=9.2)
    c.save(out / "ml-12-infonce-alignment.svg")


def fig_ml_13(out: Path):
    c = Canvas(760, 360, "E(3)-Equivariant Graph Neural Network (EGNN): invariant scalars, equivariant 3D coordinates",
               "Using squared distances ‖xᵢ − xⱼ‖² inside edge messages guarantees exact 3D rotation & translation equivariance (Builder 5)")
    # Left: Commutative equivariance diagram
    c.panel_box(24, 72, 356, 268, "Equivariance contract: f(R·x + t) = R·f(x) + t")
    c.box(42, 112, 134, 62, "Input (h, x)", ["3D Cα coords x", "residue features h"], fill=BLUE_BG, stroke=BLUE, title_fill=BLUE_DK, title_size=9.8, body_size=8.8)
    c.box(226, 112, 134, 62, "Rotated (h, Rx+t)", ["Same distances!", "Rotated frame"], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=9.8, body_size=8.8)
    c.box(42, 234, 134, 66, "Output (h', x')", ["Updated h' &", "3D coords x'"], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=8.8)
    c.box(226, 234, 134, 66, "Output (h', Rx'+t)", ["h' INVARIANT", "x' EQUIVARIANT"], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=8.8)
    c.arrow(178, 143, 224, 143, color="amber", sw=1.8)
    c.text(201, 134, "R, t", size=9.2, weight="700", fill=AMBER, anchor="middle", mono=True)
    c.arrow(109, 176, 109, 232, color="teal", sw=1.8)
    c.text(72, 208, "EGNN", size=9, weight="700", fill=TEAL_DK, anchor="middle")
    c.arrow(293, 176, 293, 232, color="teal", sw=1.8)
    c.text(328, 208, "EGNN", size=9, weight="700", fill=TEAL_DK, anchor="middle")
    c.arrow(178, 267, 224, 267, color="amber", sw=1.8)
    c.text(201, 258, "R, t", size=9.2, weight="700", fill=AMBER, anchor="middle", mono=True)
    c.text(202, 322, "Verified numerically in Unit 13: error < 10⁻⁴ Å!", size=9.4, weight="700", fill=TEAL_DK, anchor="middle")

    # Right: The 3 EGNN equations
    c.panel_box(398, 72, 338, 268, "Inside one EGNNLayer (Builder 5)")
    c.box(414, 106, 306, 62, "1. Invariant edge message", [
        "m_ij = φ_e( h_i, h_j, ‖x_i − x_j‖², e_ij )",
        "Distances are unchanged by any 3D rotation R!",
    ], fill=BLUE_BG, stroke=BLUE, title_fill=BLUE_DK, title_size=9.8, body_size=9.0)
    c.box(414, 180, 306, 68, "2. Equivariant 3D coordinate update", [
        "x_i' = x_i + (1/|N|) Σ_j (x_i − x_j) · φ_x(m_ij)",
        "Radial vector (x_i − x_j) rotates cleanly with R!",
    ], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=9.8, body_size=9.0)
    c.box(414, 260, 306, 64, "3. Invariant scalar node update", [
        "h_i' = φ_h( h_i, Σ_j m_ij )",
        "Always evaluate on fold-family splits, not PDB ID!",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=9.0)
    c.save(out / "ml-13-egnn-equivariance.svg")


def fig_ml_14(out: Path):
    c = Canvas(760, 355, "Low-Rank Adaptation (LoRA): zero-init contract and data-efficient bio transfer",
               "Freezing pretrained weights W₀ and learning a rank-r bottleneck B·A prevents overfitting on scarce homology-split bio labels")
    # Left: LoRA parallel path diagram (Builder 6)
    c.panel_box(24, 72, 376, 264, "LoRALinear forward pass: y = W₀x + (α/r) · B(Ax)")
    c.pill(160, 298, 104, 24, "Input x (d_in)", fill=PANEL, stroke=INK, text_fill=INK, size=9.2, mono=True)
    # Left branch: Frozen W0
    c.arrow(194, 296, 118, 250, color="ink", sw=1.8)
    c.rect(54, 152, 128, 94, fill=BLUE_BG, stroke=BLUE, sw=2.0, rx=8)
    c.text(118, 192, "Frozen W₀", size=11, weight="700", fill=BLUE_DK, anchor="middle")
    c.text(118, 209, "(d_out × d_in)", size=9, fill=SOFT, anchor="middle", mono=True)
    c.text(118, 225, "requires_grad=False", size=8.3, fill=BLUE_DK, anchor="middle", mono=True)
    # Right branch: Trainable A -> r -> B
    c.arrow(230, 296, 306, 268, color="teal", sw=1.8)
    c.rect(254, 224, 104, 42, fill=TEAL_BG, stroke=TEAL, sw=1.8, rx=7)
    c.text(306, 243, "A (r × d_in)", size=9.5, weight="700", fill=TEAL_DK, anchor="middle", mono=True)
    c.text(306, 258, "Kaiming init", size=8.5, fill=SOFT, anchor="middle")
    c.arrow(306, 222, 306, 196, color="teal", sw=1.8)
    c.rect(254, 150, 104, 44, fill=AMBER_BG, stroke=AMBER, sw=1.8, rx=7)
    c.text(306, 170, "B (d_out × r)", size=9.5, weight="700", fill=AMBER, anchor="middle", mono=True)
    c.text(306, 185, "B = 0 at step 0!", size=8.5, weight="700", fill=ROSE_DK, anchor="middle")
    # Sum node at top
    c.arrow(118, 150, 196, 124, color="blue", sw=1.8)
    c.arrow(306, 148, 228, 124, color="amber", sw=1.8)
    c.circle(212, 120, 15, fill=TEAL_BG, stroke=TEAL, sw=2)
    c.text(212, 124.5, "+", size=14, weight="700", fill=TEAL_DK, anchor="middle")

    # Right: Why LoRA wins on homology splits (ESM-2 transfer)
    c.panel_box(418, 72, 318, 264, "Why LoRA beats full fine-tuning on bio datasets")
    c.box(434, 106, 286, 86, "Zero-init contract (B = 0)", [
        "At step 0: ΔW = B·A = 0 exactly →",
        "preserves 100% of pretrained ESM-2 knowledge",
        "before the first gradient step!",
    ], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=10, body_size=9.2)

    c.box(434, 206, 286, 114, "Parameter efficiency & regularization", [
        "• Rank r = 4 on d = 512 cuts trainable weights",
        "  from 262,144 → 4,096 (~1.5% of parameters!).",
        "• Full fine-tuning overfits small homology splits;",
        "• LoRA achieves lower dev Brier score on unseen",
        "  protein families (Unit 14 empirical check).",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=10, body_size=9.1)
    c.save(out / "ml-14-lora-architecture.svg")


def fig_ml_15a(out: Path):
    c = Canvas(760, 355, "Probability calibration (temperature scaling) and cost-sensitive abstention",
               "High AUROC ≠ trustworthy probabilities; temperature scaling fixes overconfidence and abstention routes grey cases to wet labs")
    # Left: Reliability diagram
    c.panel_box(24, 72, 348, 264, "Reliability diagram: predicted p̂ vs. observed accuracy")
    x0, y0, pw, ph = 70, 276, 270, 158
    c.axes(x0, y0, pw, ph, xlabel="Predicted confidence p̂", ylabel="True accuracy",
           xticks=[(0.0, "0.5"), (0.5, "0.75"), (1.0, "1.0")],
           yticks=[(0.0, "0.5"), (0.5, "0.75"), (1.0, "1.0")])
    # Perfect diagonal
    c.line(x0, y0, x0 + pw, y0 - ph, stroke=INK, sw=1.5, dash="4,3")
    c.text(x0 + pw - 6, y0 - ph + 14, "Perfect", size=8.8, fill=FAINT, anchor="end")
    # Overconfident curve (below diagonal)
    over = [(0.1, 0.08), (0.3, 0.22), (0.5, 0.34), (0.7, 0.48), (0.9, 0.64)]
    c.polyline([(x0 + fx * pw, y0 - fy * ph) for fx, fy in over], stroke=ROSE, sw=2.6)
    c.text(x0 + 0.78 * pw, y0 - 0.44 * ph, "Raw (overconfident)", size=8.8, weight="700", fill=ROSE_DK, anchor="middle")
    # Temperature-scaled curve (hugs diagonal)
    cal = [(0.1, 0.11), (0.3, 0.29), (0.5, 0.51), (0.7, 0.69), (0.9, 0.89)]
    c.polyline([(x0 + fx * pw, y0 - fy * ph) for fx, fy in cal], stroke=TEAL, sw=2.6)
    c.text(x0 + 0.36 * pw, y0 - 0.52 * ph, "Calibrated (z/T)", size=8.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(198, 322, "Fit scalar T > 0 on held-out calibration split (preserves AUROC!).", size=9, fill=SOFT, anchor="middle")

    # Right: Cost-sensitive abstention band
    c.panel_box(390, 72, 346, 264, "Decision rule with clinical/experimental abstention")
    # Horizontal probability bar 0 -> 1 split into 3 zones
    c.rect(414, 146, 98, 42, fill=BLUE_BG, stroke=BLUE, sw=1.6, rx=5)
    c.text(463, 165, "Call Negative", size=9.5, weight="700", fill=BLUE_DK, anchor="middle")
    c.text(463, 180, "p < τ_low", size=8.8, fill=SOFT, anchor="middle", mono=True)
    c.rect(514, 146, 102, 42, fill=AMBER_BG, stroke=AMBER, sw=1.8, rx=5)
    c.text(565, 165, "ABSTAIN", size=10, weight="700", fill=AMBER, anchor="middle")
    c.text(565, 180, "Run wet-lab assay", size=8.5, fill=SOFT, anchor="middle")
    c.rect(618, 146, 94, 42, fill=ROSE_BG, stroke=ROSE, sw=1.6, rx=5)
    c.text(665, 165, "Call Positive", size=9.5, weight="700", fill=ROSE_DK, anchor="middle")
    c.text(665, 180, "p > τ_high", size=8.8, fill=SOFT, anchor="middle", mono=True)

    c.box(406, 212, 314, 108, "Why PR-AUC beats ROC-AUC under rare prevalence", [
        "When true hits are 1% of screened compounds/variants:",
        "• 95% specificity still yields >80% false positives!",
        "• Precision–Recall curves expose false-discovery burden;",
        "• Selective abstention maximizes wet-lab hit rate.",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=9.1)
    c.save(out / "ml-15a-calibration-abstention.svg")


def fig_ml_15b(out: Path):
    c = Canvas(760, 355, "Closed-loop active learning: turning uncertainty into wet-lab discovery",
               "Upper Confidence Bound (UCB = μ + βσ) explores uncertain high-upside regions instead of getting trapped by greedy exploitation")
    # Left: 1D surrogate + uncertainty band + UCB peak vs Greedy peak
    c.panel_box(24, 72, 412, 264, "Surrogate mean μ(x) ± uncertainty σ(x): UCB escapes local optima")
    x0, y0, pw, ph = 64, 274, 348, 158
    c.axes(x0, y0, pw, ph, xlabel="Design / sequence space x", ylabel="Activity")
    # Mean curve: modest peak at x=0.25 (sampled!), uncertain higher region around x=0.76
    xs = [k / 80.0 for k in range(81)]
    def mu(u): return 0.35 + 0.30 * math.exp(-((u - 0.26) / 0.14) ** 2) + 0.24 * math.exp(-((u - 0.76) / 0.16) ** 2)
    def sig(u):
        # Low near observed points (0.20, 0.28, 0.36), wide elsewhere!
        d = min(abs(u - 0.20), abs(u - 0.28), abs(u - 0.36))
        return 0.04 + 0.22 * (1 - math.exp(-16 * d * d))
    top_pts = [(x0 + u * pw, y0 - min(0.96, mu(u) + sig(u)) * ph) for u in xs]
    bot_pts = [(x0 + u * pw, y0 - max(0.04, mu(u) - sig(u)) * ph) for u in reversed(xs)]
    c.polygon(top_pts + bot_pts, fill=BLUE_BG, stroke="none", opacity=0.8)
    c.polyline([(x0 + u * pw, y0 - mu(u) * ph) for u in xs], stroke=BLUE, sw=2.4)
    c.polyline(top_pts, stroke=TEAL, sw=2.0, dash="4,3")
    # Observed points
    for ou in (0.20, 0.28, 0.36):
        c.circle(x0 + ou * pw, y0 - mu(ou) * ph, 4.5, fill=INK)
    # Greedy pick vs UCB pick
    c.circle(x0 + 0.26 * pw, y0 - mu(0.26) * ph, 6, fill="none", stroke=AMBER, sw=2.2)
    c.text(x0 + 0.26 * pw, y0 - 0.78 * ph, "Greedy stuck here", size=8.8, weight="700", fill=AMBER, anchor="middle")
    c.circle(x0 + 0.76 * pw, y0 - (mu(0.76) + sig(0.76)) * ph, 6, fill=TEAL, stroke="#ffffff", sw=1.5)
    c.text(x0 + 0.76 * pw, y0 - 0.89 * ph, "UCB explores here!", size=9, weight="700", fill=TEAL_DK, anchor="middle")

    # Right: Closed-loop cycle
    c.panel_box(454, 72, 282, 264, "Lab-in-the-loop discovery cycle")
    nodes = [
        (110, "1. Fit surrogate ensemble", "Predict mean μ(x) & spread σ(x)", BLUE, BLUE_BG),
        (166, "2. Rank by UCB = μ + βσ", "Balance exploitation + exploration", TEAL, TEAL_BG),
        (222, "3. Wet-lab assay batch", "Measure top-K designed molecules", AMBER, AMBER_BG),
        (278, "4. Append data & retrain", "Shrink σ(x) & discover global peak!", PURPLE, PURPLE_BG),
    ]
    for y, t, d, col, bg in nodes:
        c.rect(470, y, 250, 44, fill=bg, stroke=col, sw=1.4, rx=7)
        c.text(484, y + 18, t, size=9.8, weight="700", fill=col)
        c.text(484, y + 34, d, size=8.8, fill=SOFT)
    c.save(out / "ml-15b-active-learning-loop.svg")


def fig_ml_16(out: Path):
    c = Canvas(760, 355, "Frozen capstone study: preregistered evaluation, cluster bootstrap, and replay",
               "Lock every split, hyperparameter, and metric BEFORE touching the test fold — then prove exact bit-for-bit inference replay")
    steps = [
        (24, "1. Preregister", BLUE, BLUE_BG, [
            "Freeze cohort split,",
            "primary metric &",
            "decision threshold",
            "before touching test.",
        ]),
        (170, "2. Train & Dev", TEAL, TEAL_BG, [
            "Fit model on train",
            "(40 mice); tune",
            "regularization on",
            "dev (12 mice).",
        ]),
        (316, "3. Calibrate", AMBER, AMBER_BG, [
            "Fit temperature T",
            "on calibration fold",
            "(10 mice) without",
            "peeking at test.",
        ]),
        (462, "4. Final Test", ROSE, ROSE_BG, [
            "Evaluate ONCE on",
            "untouched 10 test",
            "mice + cluster",
            "bootstrap 95% CI.",
        ]),
        (608, "5. Replay & Card", PURPLE, PURPLE_BG, [
            "Shuffle columns/rows",
            "→ verify replay < 10⁻⁶",
            "& ship Model Card",
            "with failure modes.",
        ]),
    ]
    for i, (x, title, col, bg, lines) in enumerate(steps):
        c.box(x, 78, 128, 146, title, lines, fill=bg, stroke=col, title_fill=col, title_size=10.5, body_size=9.1)
        if i < 4:
            c.arrow(x + 130, 151, x + 144, 151, color="ink", sw=1.8)

    # Bottom: 3 Frontier Bio-AI Capstone Tracks
    c.panel_box(24, 240, 712, 98, "Choose a Frontier Bio-AI Capstone Track (portfolio pieces for Chai / Anthropic / OpenAI / Lila)")
    tracks = [
        (40, "Track A · Regulatory DNA & SCA12", "Fine-tune/ISM on PPP2R2B 5′ locus", TEAL, TEAL_BG),
        (274, "Track B · Protein VEP & Structure", "ESM-2 LoRA + EGNN on B55β / PP2A", BLUE, BLUE_BG),
        (508, "Track C · Perturbation & Active Lab", "CountVAE + UCB closed-loop screening", AMBER, AMBER_BG),
    ]
    for x, t, d, col, bg in tracks:
        c.rect(x, 272, 212, 52, fill=bg, stroke=col, sw=1.4, rx=7)
        c.text(x + 106, 293, t, size=9.5, weight="700", fill=col, anchor="middle")
        c.text(x + 106, 311, d, size=8.8, fill=SOFT, anchor="middle")
    c.save(out / "ml-16-frozen-study-pipeline.svg")


def build_all(out: Path):
    for fn in [fig_ml_09, fig_ml_10, fig_ml_11, fig_ml_12, fig_ml_13,
               fig_ml_14, fig_ml_15a, fig_ml_15b, fig_ml_16]:
        fn(out)
    print("Generated 9 SVGs for learn-bio-ml (Units 09–16)")
