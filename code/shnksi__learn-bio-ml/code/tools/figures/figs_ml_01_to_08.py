"""Publication-grade SVG figures for learn-bio-ml Roadmap + Units 01–08 (11 SVGs)."""
from __future__ import annotations
import math
from pathlib import Path
from svg_kit import (
    Canvas, INK, SOFT, FAINT, RULE, RULE_LT, PANEL, SUNK,
    TEAL, TEAL_DK, TEAL_BG, AMBER, AMBER_BG, BLUE, BLUE_DK, BLUE_BG,
    ROSE, ROSE_DK, ROSE_BG, PURPLE, PURPLE_BG, GREEN, GREEN_BG, normal_pdf,
)


def fig_ml_00(out: Path):
    c = Canvas(760, 365, "Synchronized two-course itinerary: Learn Genomics ↔ Frontier Bio-AI",
               "Six interleaved phases connect molecular biology and statistics directly to PyTorch models, builders, and SCA12 research")
    phases = [
        (24, "Phase 1 · Foundations", TEAL, TEAL_BG,
         "Bio: Ch 00–08, S1–S5", "ML: Units 01–03", "Leakage splits, gradients,\nBuilder 1 (PyTorch loop)"),
        (268, "Phase 2 · PopGen & Counts", BLUE, BLUE_BG,
         "Bio: Ch 26–32, 47, S6–S7", "ML: Units 04–05", "PCA ancestry shift, Poisson\nvs. Negative Binomial MLE"),
        (512, "Phase 3 · Sequence & DNA", AMBER, AMBER_BG,
         "Bio: Ch 16–25, 39–45", "ML: Units 06–08", "RoPE Transformer, RC-CNN,\nISM, Builders 2 & 3, GPU"),
        (24, "Phase 4 · Cells & Graphs", PURPLE, PURPLE_BG,
         "Bio: Ch 48–50", "ML: Units 09–12", "Flow matching, Mini-scVI,\nBuilder 4, MPNN, InfoNCE"),
        (268, "Phase 5 · 3D & Adaptation", ROSE, ROSE_BG,
         "Bio: Ch 08, 34, 54–56", "ML: Units 13–15", "E(3)-EGNN, LoRA/ESM-2,\nBuilders 5 & 6, Active Loop"),
        (512, "Phase 6 · SCA12 Capstone", TEAL_DK, GREEN_BG,
         "Bio: Ch D1–D5 (SCA12)", "ML: Unit 16 Capstone", "Frozen study, model card &\nFrontier Bio-AI portfolio"),
    ]
    for i, (x, title, col, bg, bio, ml, desc) in enumerate(phases):
        y = 74 if i < 3 else 218
        c.rect(x, y, 224, 126, fill=bg, stroke=col, sw=1.5, rx=10)
        c.text(x + 112, y + 21, title, size=10.8, weight="700", fill=col, anchor="middle")
        c.pill(x + 14, y + 32, 196, 20, bio, fill="#ffffff", stroke=col, text_fill=INK, size=8.8)
        c.pill(x + 14, y + 58, 196, 20, ml, fill="#ffffff", stroke=col, text_fill=col, size=8.8)
        c.multiline(x + 112, y + 96, desc.split("\n"), size=9.2, lh=14, fill=SOFT, anchor="middle")
    # Arrows across top and bottom
    c.arrow(250, 136, 266, 136, color="ink", sw=1.8)
    c.arrow(494, 136, 510, 136, color="ink", sw=1.8)
    c.arrow(250, 280, 266, 280, color="ink", sw=1.8)
    c.arrow(494, 280, 510, 280, color="ink", sw=1.8)
    c.save(out / "ml-00-combined-roadmap.svg")


def fig_ml_01(out: Path):
    c = Canvas(760, 365, "The four bio-AI leakage splits: why naive random splits lie",
               "In biology, rows are rarely independent — your test split must sever the biological unit that creates shared information")
    splits = [
        (24, 72, "1. Replicates → Group by animal / donor", TEAL, TEAL_BG, [
            "Naive random row split: same mouse sits in",
            "train AND test (15 slices/mouse) → fake 99%!",
            "Honest split: 40 train / 12 dev / 10 cal / 10 test",
            "distinct mice — zero overlapping individuals.",
        ]),
        (388, 72, "2. Proteins → Cluster by sequence homology", BLUE, BLUE_BG, [
            "Naive random protein split: 90%-identical",
            "paralogs leak memorized motifs across splits.",
            "Honest split: 8-mer / MMseqs2 clustering so",
            "train and dev share ZERO 8-mer substrings.",
        ]),
        (24, 218, "3. Genomes → Contiguous blocks + exclusion", AMBER, AMBER_BG, [
            "Naive window split: overlapping/duplicated",
            "genomic windows inflate regulatory AUROC.",
            "Honest split: held-out chromosomes or blocks",
            "PLUS exact k-mer homology exclusion filter.",
        ]),
        (388, 218, "4. 3D Structures → Split by fold family", ROSE, ROSE_BG, [
            "Naive chain-ID split: identical domains from",
            "different PDB entries leak the exact 3D fold.",
            "Honest split: CATH / SCOP fold-family holdout",
            "testing true physical generalization (Unit 13).",
        ]),
    ]
    for x, y, title, col, bg, lines in splits:
        c.box(x, y, 348, 128, title, lines, fill=bg, stroke=col, title_fill=col, title_size=10.5, body_size=9.5)
    c.save(out / "ml-01-leakage-splits.svg")


def fig_ml_02(out: Path):
    c = Canvas(760, 355, "Logistic log-likelihood and directional finite-difference gradient verification",
               "Analytic gradients ∇L(w) = Xᵀ(σ(Xw) − y)/n + λw must agree with centered finite differences to < 10⁻⁷ before training")
    # Left: Sigmoid & BCE loss intuition
    c.panel_box(24, 72, 344, 264, "Linear score z = wᵀx → probability p = σ(z)")
    x0, y0, pw, ph = 66, 268, 274, 148
    c.axes(x0, y0, pw, ph, xlabel="Logit score z = wᵀx + b", ylabel="p = σ(z)",
           xticks=[(0.0, "-4"), (0.5, "0"), (1.0, "+4")],
           yticks=[(0.0, "0"), (0.5, "0.5"), (1.0, "1.0")])
    pts = []
    for k in range(81):
        z = -4.5 + 9.0 * k / 80
        p = 1.0 / (1.0 + math.exp(-z))
        pts.append((x0 + (k / 80) * pw, y0 - p * ph))
    c.polyline(pts, stroke=TEAL, sw=2.8)
    c.line(x0 + pw / 2, y0 - ph, x0 + pw / 2, y0, stroke=RULE, sw=1.2, dash="3,3")
    c.circle(x0 + pw / 2, y0 - 0.5 * ph, 4.5, fill=AMBER)
    c.text(x0 + pw * 0.78, y0 - 0.80 * ph, "Slope = p(1−p)", size=9.2, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(196, 322, "Gradient residual is simply (pᵢ − yᵢ) · xᵢ!", size=9.5, weight="700", fill=INK, anchor="middle")

    # Right: Centered finite difference check on a 1D slice L(w + t·v)
    c.panel_box(388, 72, 348, 264, "Centered finite-difference directional check")
    gx0, gy0, gpw, gph = 434, 252, 274, 132
    c.axes(gx0, gy0, gpw, gph, xlabel="Step t along random unit direction v", ylabel="Loss L(w+tv)")
    # Parabola-like loss slice
    lpts = []
    for k in range(61):
        u = -1.0 + 2.0 * k / 60
        val = 0.22 + 0.52 * (u + 0.22) ** 2
        lpts.append((gx0 + (k / 60) * gpw, gy0 - min(0.96, val) * gph))
    c.polyline(lpts, stroke=BLUE, sw=2.6)
    # Secant through -eps and +eps around u=0.15
    u0, eps = 0.18, 0.28
    def ly(u): return gy0 - (0.22 + 0.52 * (u + 0.22) ** 2) * gph
    def lx(u): return gx0 + ((u + 1.0) / 2.0) * gpw
    c.line(lx(u0 - eps), ly(u0 - eps), lx(u0 + eps), ly(u0 + eps), stroke=ROSE, sw=2.2, dash="4,3")
    c.circle(lx(u0 - eps), ly(u0 - eps), 4.5, fill=ROSE)
    c.circle(lx(u0 + eps), ly(u0 + eps), 4.5, fill=ROSE)
    c.circle(lx(u0), ly(u0), 4.5, fill=TEAL)
    c.text(562, 130, "Secant ≈ tangent to O(ε²)", size=9.5, weight="700", fill=ROSE_DK, anchor="middle")
    c.rect(404, 294, 316, 32, fill=TEAL_BG, stroke=TEAL, sw=1.2, rx=6)
    c.text(562, 314, "| (L(w+εv)−L(w−εv))/2ε − ∇L·v | < 10⁻⁷  → PASS", size=9.2, weight="700", fill=TEAL_DK, anchor="middle", mono=True)
    c.save(out / "ml-02-logistic-grad-check.svg")


def fig_ml_03(out: Path):
    c = Canvas(760, 365, "One PyTorch training step and diagnosing loss curves before scaling capacity",
               "Verify the 5-line gradient cycle works and inspect train vs. dev curves before ever adding wider layers")
    # Top strip: 5-step PyTorch loop
    c.panel_box(24, 72, 712, 92, "Anatomy of one PyTorch optimization step (Builder 1)")
    steps = [
        (40, "1. zero_grad()", "Clear old grads", BLUE, BLUE_BG),
        (178, "2. logits = f(x)", "Forward pass", TEAL, TEAL_BG),
        (316, "3. loss = L(y,ŷ)", "Scalar objective", AMBER, AMBER_BG),
        (454, "4. loss.backward()", "Autograd dL/dθ", PURPLE, PURPLE_BG),
        (592, "5. opt.step()", "Update weights", ROSE, ROSE_BG),
    ]
    for i, (x, t, d, col, bg) in enumerate(steps):
        c.rect(x, 102, 122, 48, fill=bg, stroke=col, sw=1.5, rx=7)
        c.text(x + 61, 122, t, size=9.5, weight="700", fill=col, anchor="middle", mono=True)
        c.text(x + 61, 139, d, size=8.8, fill=SOFT, anchor="middle")
        if i < 4:
            c.arrow(x + 123, 126, x + 136, 126, color="ink", sw=1.6)

    # Bottom: 3 diagnostic loss curves
    def draw_curve(x, title, col, tr_fn, dv_fn, note):
        c.panel_box(x, 178, 224, 168, title, header_fill=col)
        bx0, by0, bpw, bph = x + 32, 312, 174, 90
        c.line(bx0, by0 - bph, bx0, by0, stroke=SOFT, sw=1.2)
        c.line(bx0, by0, bx0 + bpw, by0, stroke=SOFT, sw=1.2)
        tpts = [(bx0 + bpw * k / 30, by0 - tr_fn(k / 30) * bph) for k in range(31)]
        dpts = [(bx0 + bpw * k / 30, by0 - dv_fn(k / 30) * bph) for k in range(31)]
        c.polyline(tpts, stroke=TEAL, sw=2.2)
        c.polyline(dpts, stroke=ROSE, sw=2.2, dash="4,2")
        c.text(bx0 + bpw - 4, by0 - bph + 12, "— train  -- dev", size=8.2, fill=FAINT, anchor="end")
        c.text(x + 112, 334, note, size=9, weight="700", fill=col, anchor="middle")

    draw_curve(24, "Underfit (high bias)", AMBER,
               lambda t: 0.78 - 0.16 * t, lambda t: 0.84 - 0.15 * t,
               "Both stay high → add capacity / LR")
    draw_curve(268, "Healthy generalization", TEAL,
               lambda t: 0.85 * math.exp(-3.0 * t) + 0.10, lambda t: 0.88 * math.exp(-2.6 * t) + 0.16,
               "Train & dev drop together cleanly")
    draw_curve(512, "Overfit (high variance)", ROSE,
               lambda t: 0.85 * math.exp(-3.8 * t) + 0.04, lambda t: 0.82 * math.exp(-4.5 * t) + 0.16 + 0.45 * max(0, t - 0.35),
               "Dev rebounds → weight decay / stop")
    c.save(out / "ml-03-pytorch-step-diagnose.svg")


def fig_ml_04(out: Path):
    c = Canvas(760, 355, "Ancestry shift: why raw classifiers latch onto population PC1",
               "Projecting out top genetic PCs prevents a model from exploiting ancestry shortcuts — at a real bias–variance trade-off")
    # Left: Raw feature space (confounded by ancestry PC1)
    c.panel_box(24, 72, 346, 264, "Raw model: learns ancestry PC1 shortcut (fails on shift!)")
    x0, y0, pw, ph = 66, 276, 276, 158
    c.axes(x0, y0, pw, ph, xlabel="Genetic PC1 (ancestry axis)", ylabel="Biological signal")
    # Pop A (left, mostly cases=teal) and Pop B (right, mostly controls=blue)
    popA = [(0.14, 0.65), (0.20, 0.78), (0.24, 0.56), (0.18, 0.42), (0.28, 0.72), (0.22, 0.62)]
    popB = [(0.74, 0.35), (0.80, 0.24), (0.84, 0.48), (0.72, 0.28), (0.86, 0.38), (0.78, 0.52)]
    for fx, fy in popA:
        c.circle(x0 + fx * pw, y0 - fy * ph, 5, fill=TEAL)
    for fx, fy in popB:
        c.circle(x0 + fx * pw, y0 - fy * ph, 5, fill=BLUE)
    # Wrong vertical boundary on PC1
    c.line(x0 + 0.50 * pw, y0 - ph, x0 + 0.50 * pw, y0, stroke=ROSE, sw=2.4, dash="5,3")
    c.text(x0 + 0.50 * pw, y0 - ph + 14, "Raw boundary uses PC1!", size=9, weight="700", fill=ROSE_DK, anchor="middle")
    c.text(196, 322, "Shifted ancestry flips PC1 → accuracy collapses!", size=9.2, weight="700", fill=ROSE_DK, anchor="middle")

    # Right: Residualized space (PC1 projected out -> learns horizontal bio signal)
    c.panel_box(390, 72, 346, 264, "PC-residualized model: learns true biological axis")
    rx0, ry0 = 432, 276
    c.axes(rx0, ry0, pw, ph, xlabel="PC1 projected out (X_res = X − U·UᵀX)", ylabel="Biological signal")
    for fx, fy in [(0.42, 0.70), (0.48, 0.80), (0.54, 0.66), (0.46, 0.74), (0.58, 0.76), (0.50, 0.62)]:
        c.circle(rx0 + fx * pw, ry0 - fy * ph, 5, fill=TEAL)
    for fx, fy in [(0.44, 0.30), (0.50, 0.22), (0.56, 0.36), (0.48, 0.26), (0.60, 0.32), (0.52, 0.42)]:
        c.circle(rx0 + fx * pw, ry0 - fy * ph, 5, fill=BLUE)
    # Clean horizontal boundary on true signal
    c.line(rx0 + 14, ry0 - 0.50 * ph, rx0 + pw - 14, ry0 - 0.50 * ph, stroke=TEAL, sw=2.4)
    c.text(rx0 + pw - 14, ry0 - 0.54 * ph, "Invariant boundary", size=9, weight="700", fill=TEAL_DK, anchor="end")
    c.text(563, 322, "Trade-off: drops in-dist accuracy slightly, wins big under shift!", size=9.1, weight="700", fill=TEAL_DK, anchor="middle")
    c.save(out / "ml-04-pca-ancestry-shift.svg")


def fig_ml_05(out: Path):
    c = Canvas(760, 355, "Biological count likelihoods: exposure offsets and Negative Binomial dispersion",
               "Raw counts confound library depth with expression; biological replicates exceed Poisson variance quadratically (μ + αμ²)")
    # Left: Mean-Variance curve (Poisson diagonal vs NB quadratic)
    c.panel_box(24, 72, 360, 264, "Mean–variance law on real yeast RNA-seq replicates")
    x0, y0, pw, ph = 70, 276, 286, 160
    c.axes(x0, y0, pw, ph, xlabel="Mean count μ (log scale)", ylabel="Variance (log)",
           xticks=[(0.0, "1"), (0.33, "10"), (0.67, "100"), (1.0, "1000")],
           yticks=[(0.0, "1"), (0.33, "10"), (0.67, "100"), (1.0, "10⁴")])
    # Poisson line (slope 1)
    c.line(x0, y0, x0 + pw, y0 - 0.72 * ph, stroke=BLUE, sw=2.2, dash="5,3")
    c.text(x0 + pw - 4, y0 - 0.63 * ph, "Poisson: Var = μ", size=9, weight="700", fill=BLUE_DK, anchor="end")
    # NB curve (rises steeper quadratically at high mu)
    nbpts = []
    for k in range(61):
        u = k / 60.0
        v = 0.72 * u + 0.28 * (u ** 2.4)
        nbpts.append((x0 + u * pw, y0 - min(0.98, v) * ph))
    c.polyline(nbpts, stroke=ROSE, sw=2.8)
    c.text(x0 + pw * 0.62, y0 - 0.88 * ph, "NB: Var = μ + αμ²", size=9.2, weight="700", fill=ROSE_DK, anchor="end")
    # Simulated empirical yeast dots hugging NB curve
    for u, dy in [(0.12, 0.02), (0.25, -0.02), (0.38, 0.04), (0.50, -0.01), (0.62, 0.05), (0.76, -0.02), (0.88, 0.02)]:
        v = min(0.95, max(0.05, 0.72 * u + 0.28 * (u ** 2.4) + dy))
        c.circle(x0 + u * pw, y0 - v * ph, 3.8, fill=TEAL)

    # Right: Exposure-offset GLM equations
    c.panel_box(402, 72, 334, 264, "Exposure-offset GLM separates depth from biology")
    c.box(418, 108, 302, 92, "Log-rate link with known exposure offset Lᵢ", [
        "log μᵢ = log Lᵢ  +  β₀  +  β₁ · conditionᵢ",
        "Offset log Lᵢ has fixed slope = 1 (never fitted!).",
        "β₁ directly estimates true log fold-change.",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=10, body_size=9.3)

    c.box(418, 216, 302, 104, "Why Poisson fails on biological replicates", [
        "• Technical noise is Poisson (Var = μ).",
        "• Biological variability adds αμ² overdispersion.",
        "• Fitting Poisson yields tiny fake p-values;",
        "  Negative Binomial NLL beats Poisson cleanly!",
    ], fill=ROSE_BG, stroke=ROSE, title_fill=ROSE_DK, title_size=10, body_size=9.3)
    c.save(out / "ml-05-poisson-vs-nb.svg")


def fig_ml_06a(out: Path):
    c = Canvas(760, 360, "Pre-Norm Sequence Transformer block with Rotary Positional Embeddings (RoPE)",
               "RoPE rotates query and key pairs by position angles so attention scores depend purely on relative residue distance (m − n)")
    # Left: Pre-Norm Transformer block (Builder 2)
    c.panel_box(24, 72, 336, 268, "Pre-Norm SequenceTransformer Block (Builder 2)")
    c.pill(114, 304, 156, 24, "Token Embeddings x (B, L, d)", fill=PANEL, stroke=INK, text_fill=INK, size=9)
    c.arrow(192, 302, 192, 282, color="ink", sw=1.6)
    c.rect(74, 232, 236, 48, fill=TEAL_BG, stroke=TEAL, sw=1.6, rx=8)
    c.text(192, 252, "LayerNorm → Multi-Head Attn + RoPE", size=9.6, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(192, 268, "Residual: x ← x + Attn(LN(x))", size=8.8, fill=SOFT, anchor="middle", mono=True)
    c.arrow(192, 230, 192, 206, color="teal", sw=1.6)
    c.rect(74, 156, 236, 48, fill=BLUE_BG, stroke=BLUE, sw=1.6, rx=8)
    c.text(192, 176, "LayerNorm → Feed-Forward MLP (GELU)", size=9.6, weight="700", fill=BLUE_DK, anchor="middle")
    c.text(192, 192, "Residual: x ← x + MLP(LN(x))", size=8.8, fill=SOFT, anchor="middle", mono=True)
    c.arrow(192, 154, 192, 130, color="blue", sw=1.6)
    c.pill(114, 104, 156, 24, "Contextual h (B, L, d) → Head", fill=AMBER_BG, stroke=AMBER, text_fill=AMBER, size=9)

    # Right: RoPE 2D rotation geometry
    c.panel_box(378, 72, 358, 268, "RoPE: rotating Qₘ and Kₙ in 2D subspaces")
    cx, cy = 502, 194
    c.circle(cx, cy, 62, fill="#ffffff", stroke=RULE, sw=1.3)
    c.line(cx - 70, cy, cx + 70, cy, stroke=RULE_LT, sw=1)
    c.line(cx, cy - 70, cx, cy + 70, stroke=RULE_LT, sw=1)
    # K_n at 25 deg, Q_m at 72 deg
    a1, a2 = math.radians(22), math.radians(74)
    c.arrow(cx, cy, cx + 56 * math.cos(a1), cy - 56 * math.sin(a1), color="blue", sw=2.4)
    c.arrow(cx, cy, cx + 56 * math.cos(a2), cy - 56 * math.sin(a2), color="teal", sw=2.4)
    c.text(cx + 62 * math.cos(a1) + 4, cy - 62 * math.sin(a1), "R(nθ)Kₙ", size=9.2, weight="700", fill=BLUE_DK, mono=True)
    c.text(cx + 56 * math.cos(a2) + 8, cy - 56 * math.sin(a2) - 4, "R(mθ)Qₘ", size=9.2, weight="700", fill=TEAL_DK, mono=True)
    c.text(cx + 28, cy - 28, "(m−n)θ", size=9, weight="700", fill=ROSE_DK, mono=True)

    c.box(394, 270, 326, 56, "Why RoPE powers ESM-2, Evo & AlphaFold-style LMs", [
        "(R(mθ)q)ᵀ(R(nθ)k) = qᵀ R((n−m)θ) k",
        "→ Exact relative distance encoding, zero extra params!",
    ], fill=PURPLE_BG, stroke=PURPLE, title_fill=PURPLE, title_size=9.5, body_size=9.0)
    c.save(out / "ml-06a-transformer-rope.svg")


def fig_ml_06b(out: Path):
    c = Canvas(760, 350, "Masked language modeling (MLM) and zero-shot variant scoring (ΔLLR)",
               "A protein language model trained only on evolutionary sequences scores missense mutations without any clinical labels")
    # Top: Sequence with masked residue i
    c.panel_box(24, 72, 712, 114, "Masking site i exposes evolutionary constraint learned across homologous protein families")
    seq = ["M", "K", "V", "L", "[MASK]", "G", "A", "D", "R", "S"]
    for idx, tok in enumerate(seq):
        bx = 44 + idx * 66
        is_m = tok == "[MASK]"
        c.rect(bx, 110, 58, 32, fill=ROSE_BG if is_m else TEAL_BG, stroke=ROSE if is_m else TEAL, sw=1.8 if is_m else 1.2, rx=5)
        c.text(bx + 29, 130, tok, size=10 if not is_m else 9, weight="700", fill=ROSE_DK if is_m else TEAL_DK, anchor="middle", mono=True)
    c.text(380, 166, "Model predicts probability distribution P(aa | surrounding context) at the masked position", size=9.5, weight="600", fill=SOFT, anchor="middle")

    # Bottom: Bar chart of probabilities + delta LLR
    c.panel_box(24, 200, 344, 136, "Predicted amino-acid probabilities at site i")
    bars = [("Ile (ref)", 0.56, TEAL), ("Val (cons.)", 0.28, BLUE), ("Leu (cons.)", 0.12, BLUE), ("Pro (rad.)", 0.008, ROSE)]
    for i, (lbl, p, col) in enumerate(bars):
        y = 232 + i * 24
        c.text(38, y + 11, lbl, size=9.3, weight="700", fill=col)
        c.rect(128, y, max(6, p * 260), 14, fill=col, rx=3)
        c.text(128 + max(6, p * 260) + 6, y + 11, f"p = {p:.3f}", size=8.8, fill=SOFT, mono=True)

    c.box(388, 200, 348, 136, "Zero-shot Variant Effect Prediction (VEP)", [
        "ΔLLR = log P(alt | x₋ᵢ) − log P(ref | x₋ᵢ)",
        "",
        "• Conservative I→V: log(0.28/0.56) = −0.69 (tolerated)",
        "• Radical I→P: log(0.008/0.56) = −4.25 (deleterious!)",
        "Same formula powers ESM-1v / ESM-2 clinical VEP.",
    ], fill=AMBER_BG, stroke=AMBER, title_fill=AMBER, title_size=10.5, body_size=9.4)
    c.save(out / "ml-06b-mlm-delta-llr.svg")


def fig_ml_07a(out: Path):
    c = Canvas(760, 360, "Reverse-complement equivariant dilated CNN for double-stranded DNA",
               "Running shared dilated convolutions over both x and RC(x) guarantees f(x) = f(RC(x)) to machine precision (< 10⁻⁵)")
    # Left: RC-equivariant dual-strand branch
    c.panel_box(24, 72, 366, 268, "Exact double-stranded symmetry (Builder 3)")
    c.pill(46, 110, 140, 26, "Forward: 5′-ATGCA-3′", fill=TEAL_BG, stroke=TEAL, text_fill=TEAL_DK, size=9, mono=True)
    c.pill(226, 110, 146, 26, "RC(x): 5′-TGCAT-3′", fill=BLUE_BG, stroke=BLUE, text_fill=BLUE_DK, size=9, mono=True)
    c.arrow(116, 138, 116, 166, color="teal", sw=1.8)
    c.arrow(299, 138, 299, 166, color="blue", sw=1.8)
    c.rect(46, 170, 326, 44, fill=PURPLE_BG, stroke=PURPLE, sw=1.8, rx=8)
    c.text(209, 190, "Shared Dilated Conv1D Tower (exact same weights θ)", size=9.6, weight="700", fill=PURPLE, anchor="middle")
    c.text(209, 205, "d = 1, 2, 4, 8  →  global average/max pool", size=8.8, fill=SOFT, anchor="middle", mono=True)
    c.arrow(116, 216, 176, 246, color="teal", sw=1.8)
    c.arrow(299, 216, 239, 246, color="blue", sw=1.8)
    c.pill(94, 250, 230, 28, "Symmetric average: ½ (h(x) + h(RC(x)))", fill=AMBER_BG, stroke=AMBER, text_fill=AMBER, size=9.2)
    c.text(209, 306, "Guaranteed: | f(x) − f(RC(x)) | < 10⁻⁵ by construction!", size=9.5, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(209, 322, "(Unlike data augmentation, which only approximates symmetry)", size=8.8, fill=SOFT, anchor="middle")

    # Right: Dilated receptive field expansion
    c.panel_box(408, 72, 328, 268, "Dilated convolutions grow receptive field exponentially")
    # 3 layers of nodes showing dilation d=1, d=2, d=4
    ys = [278, 214, 150]
    for r, y in enumerate(ys):
        c.text(422, y + 4, f"d={2**r}", size=9, weight="700", fill=FAINT, mono=True)
        for j in range(9):
            cx = 468 + j * 28
            active = (r == 2 and j == 4) or (r == 1 and j in (2, 4, 6)) or (r == 0 and j in (0, 2, 4, 6, 8))
            c.circle(cx, y, 7, fill=TEAL if active else PANEL, stroke=TEAL if active else RULE, sw=1.4)
    # Connect dilated edges
    for j in (2, 4, 6):
        c.line(468 + 4 * 28, 157, 468 + j * 28, 207, stroke=TEAL, sw=1.6)
    for j_top, js in [(2, (0, 2, 4)), (4, (2, 4, 6)), (6, (4, 6, 8))]:
        for j_bot in js:
            c.line(468 + j_top * 28, 221, 468 + j_bot * 28, 271, stroke=BLUE, sw=1.2, opacity=0.7)
    c.text(572, 118, "Output sees distal enhancer + promoter", size=9.5, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(572, 314, "Same architecture family as Basenji / Enformer / Borzoi.", size=9.2, fill=SOFT, anchor="middle")
    c.save(out / "ml-07a-rc-equivariant-cnn.svg")


def fig_ml_07b(out: Path):
    c = Canvas(760, 345, "In-Silico Mutagenesis (ISM): discovering TF binding motifs from model logits",
               "Mutating every single base across an input window exposes the exact regulatory motif driving the model's prediction")
    c.panel_box(24, 72, 712, 256, "Per-position sensitivity |Δlogit| across a 16-bp regulatory sequence (core motif vs. neutral flanks)")
    bases = list("ACGT") + list("TATAAT") + list("CGGATC")
    scores = [0.08, 0.06, 0.11, 0.09, 0.86, 0.94, 0.78, 0.91, 0.84, 0.74, 0.12, 0.07, 0.09, 0.06, 0.08, 0.05]
    x0, y0, ph = 54, 242, 124
    c.line(44, y0, 714, y0, stroke=SOFT, sw=1.4)
    # Highlight core motif zone
    c.rect(x0 + 4 * 40 - 4, y0 - ph - 8, 6 * 40 + 4, ph + 36, fill=AMBER_BG, stroke=AMBER, sw=1.3, dash="4,3", rx=6)
    c.text(x0 + 7 * 40 - 4, y0 - ph + 6, "Discovered core motif (high |Δlogit|!)", size=9.5, weight="700", fill=AMBER, anchor="middle")
    for i, (b, sc) in enumerate(zip(bases, scores)):
        bx = x0 + i * 40
        bh = sc * (ph - 18)
        in_core = 4 <= i <= 9
        col = ROSE if in_core else BLUE
        c.rect(bx + 6, y0 - bh, 24, bh, fill=col, opacity=0.85, rx=3)
        c.text(bx + 18, y0 + 18, b, size=11, weight="700", fill=ROSE_DK if in_core else INK, anchor="middle", mono=True)
    c.text(380, 294, "Core-to-flank sensitivity ratio >> 1.3 proves the model learned real cis-regulatory grammar (not GC-content shortcuts).", size=9.6, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(380, 312, "Same ISM principle interprets non-coding disease variants in AlphaGenome, Enformer, and SpliceAI.", size=9.1, fill=SOFT, anchor="middle")
    c.save(out / "ml-07b-ism-saliency.svg")


def fig_ml_08(out: Path):
    c = Canvas(760, 360, "GPU memory accounting and the two exactness contracts of large-scale training",
               "AdamW states + activations dominate memory; gradient accumulation & activation checkpointing trade compute for exact VRAM savings")
    # Left: Memory bar for 1B parameter model (FP32 vs Mixed BF16)
    c.panel_box(24, 72, 348, 268, "Optimizer & parameter memory (bytes per parameter)")
    # Stacked horizontal bars: FP32 (16 B/param) vs Mixed Precision (16 B + smaller acts)
    c.text(42, 114, "FP32 AdamW (16 bytes / param):", size=9.8, weight="700", fill=INK)
    segs = [("Weights (4B)", 76, TEAL), ("Grads (4B)", 76, BLUE), ("Adam m (4B)", 76, AMBER), ("Adam v (4B)", 76, ROSE)]
    sx = 42
    for lbl, w, col in segs:
        c.rect(sx, 124, w, 28, fill=col, stroke="#ffffff", sw=1, rx=3)
        c.text(sx + w / 2, 142, lbl, size=8.2, weight="700", fill="#ffffff", anchor="middle")
        sx += w

    c.text(42, 178, "BF16 forward + activations (2× smaller activations!):", size=9.8, weight="700", fill=INK)
    c.rect(42, 188, 152, 24, fill=TEAL_BG, stroke=TEAL, sw=1.5, rx=4)
    c.text(118, 204, "Activations ~ O(B·L·d·layers)", size=8.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.rect(200, 188, 146, 24, fill=PURPLE_BG, stroke=PURPLE, sw=1.5, rx=4)
    c.text(273, 204, "Long DNA L = killer!", size=8.8, weight="700", fill=PURPLE, anchor="middle")

    c.multiline(198, 242, [
        "Rule of thumb for 1B-param Transformer:",
        "• Weights + grads + AdamW ≈ 16 GB BEFORE batch!",
        "• Self-attention activations scale O(B · H · L²)",
        "  unless using FlashAttention (O(L) memory).",
    ], size=9.3, lh=16, fill=SOFT, anchor="middle")

    # Right: 2 exactness contracts
    c.panel_box(388, 72, 348, 268, "Two exactness contracts verified in Unit 08")
    c.box(404, 108, 316, 100, "1. Gradient accumulation (microbatches)", [
        "Split large batch B into K microbatches of B/K.",
        "Divide each loss by K; call backward() K times,",
        "then ONE opt.step().",
        "Exact match to full batch (< 10⁻⁴ param diff)!",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=10.2, body_size=9.2)

    c.box(404, 222, 316, 102, "2. Activation checkpointing + deterministic restart", [
        "Drop intermediate activations during forward pass;",
        "recompute them on the fly during backward pass.",
        "Saves ~60–80% activation VRAM at ~33% extra FLOPs,",
        "with exact gradient equivalence (< 10⁻⁵ error)!",
    ], fill=BLUE_BG, stroke=BLUE, title_fill=BLUE_DK, title_size=10.2, body_size=9.2)
    c.save(out / "ml-08-memory-and-contracts.svg")


def build_all(out: Path):
    for fn in [fig_ml_00, fig_ml_01, fig_ml_02, fig_ml_03, fig_ml_04, fig_ml_05,
               fig_ml_06a, fig_ml_06b, fig_ml_07a, fig_ml_07b, fig_ml_08]:
        fn(out)
    print("Generated 11 SVGs for learn-bio-ml (Roadmap + Units 01–08)")
