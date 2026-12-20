"""Contrast SVG diagrams for learn-bio-ml (3 A-vs-B comparison figures for Units 07, 09, 13)."""
from __future__ import annotations
import math
from pathlib import Path
from svg_kit import (
    Canvas, INK, SOFT, FAINT, RULE, RULE_LT, PANEL, SUNK,
    TEAL, TEAL_DK, TEAL_BG, AMBER, AMBER_BG, BLUE, BLUE_DK, BLUE_BG,
    ROSE, ROSE_DK, ROSE_BG, PURPLE, PURPLE_BG, GREEN, GREEN_BG,
)


def fig_ml_07c(out: Path):
    c = Canvas(760, 350, "Dilated CNNs vs. Bag-of-k-mers: why motif spacing and syntax matter",
               "Bag-of-k-mers destroys position information; dilated convolutions preserve motif order, strand orientation, and enhancer spacing")
    # Left: Bag-of-k-mers (blind to order/spacing!)
    c.panel_box(24, 72, 344, 260, "Bag-of-k-mers (position-blind histogram)")
    # Two totally different enhancers -> IDENTICAL k-mer counts!
    c.line(46, 126, 344, 126, stroke=INK, sw=2.4)
    c.rect(74, 114, 54, 24, fill=TEAL_BG, stroke=TEAL, sw=1.5, rx=4)
    c.text(101, 130, "Motif A", size=8.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.rect(142, 114, 54, 24, fill=AMBER_BG, stroke=AMBER, sw=1.5, rx=4)
    c.text(169, 130, "Motif B", size=8.8, weight="700", fill=AMBER, anchor="middle")
    c.text(276, 130, "10 bp gap (ACTIVE)", size=8.5, weight="700", fill=TEAL_DK, anchor="middle")

    c.line(46, 174, 344, 174, stroke=INK, sw=2.4)
    c.rect(62, 162, 54, 24, fill=AMBER_BG, stroke=AMBER, sw=1.5, rx=4)
    c.text(89, 178, "Motif B", size=8.8, weight="700", fill=AMBER, anchor="middle")
    c.rect(256, 162, 54, 24, fill=TEAL_BG, stroke=TEAL, sw=1.5, rx=4)
    c.text(283, 178, "Motif A", size=8.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.text(186, 166, "200 bp flipped (OFF)", size=8.5, weight="700", fill=ROSE_DK, anchor="middle")

    c.rect(44, 212, 304, 102, fill=ROSE_BG, stroke=ROSE, sw=1.4, rx=7)
    c.multiline(196, 232, [
        "Bag-of-k-mers produces the EXACT SAME vector:",
        "count(A) = 1,  count(B) = 1",
        "Cannot distinguish cooperative TF dimers at 10 bp",
        "spacing from random uncoupled hits 200 bp apart!",
    ], size=9.2, lh=16, fill=ROSE_DK, anchor="middle")

    # Right: Dilated CNN (learns spatial syntax!)
    c.panel_box(392, 72, 344, 260, "Dilated CNN (learns motif order + spacing syntax)")
    c.line(414, 166, 712, 166, stroke=INK, sw=2.4)
    c.rect(444, 154, 54, 24, fill=TEAL_BG, stroke=TEAL, sw=1.6, rx=4)
    c.text(471, 170, "Motif A", size=8.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.rect(522, 154, 54, 24, fill=AMBER_BG, stroke=AMBER, sw=1.6, rx=4)
    c.text(549, 170, "Motif B", size=8.8, weight="700", fill=AMBER, anchor="middle")
    # Dilated filter bridging A and B
    c.path("M 471 152 Q 510 112, 549 152", stroke=PURPLE, sw=2.4)
    c.pill(464, 102, 108, 22, "Conv filter sees Δx", fill=PURPLE_BG, stroke=PURPLE, text_fill=PURPLE, size=8.8)
    c.text(650, 170, "Predicts ON!", size=9.2, weight="700", fill=TEAL_DK, anchor="middle")

    c.rect(412, 212, 304, 102, fill=TEAL_BG, stroke=TEAL, sw=1.4, rx=7)
    c.multiline(564, 232, [
        "Layer 1 detects local motifs (6–12 bp PWMs).",
        "Dilated Layers 2–4 combine motifs at exact distances",
        "(10 bp helical phasing, enhancer–promoter grammar).",
        "Always benchmark against a bag-of-k-mers baseline!",
    ], size=9.2, lh=16, fill=TEAL_DK, anchor="middle")
    c.save(out / "ml-07c-cnn-vs-kmer-bag.svg")


def fig_ml_09b(out: Path):
    c = Canvas(760, 355, "Physical validity vs. plausible hallucinations in generative structure models",
               "A generated protein can achieve low coordinate MSE yet remain physically impossible — always audit geometry, not just loss")
    # Left: Physically valid backbone
    c.panel_box(24, 72, 344, 264, "Physically Valid 3D Backbone (passes all checks)")
    # Clean zigzag C-alpha chain with uniform 3.8A spacing
    pts = [(68, 170), (118, 134), (168, 170), (218, 134), (268, 170), (318, 134)]
    c.polyline(pts, stroke=TEAL, sw=3.2)
    for x, y in pts:
        c.circle(x, y, 8, fill=TEAL_BG, stroke=TEAL, sw=2)
    c.text(143, 144, "3.8 Å", size=8.8, weight="700", fill=TEAL_DK, anchor="middle", mono=True)
    c.text(243, 144, "3.8 Å", size=8.8, weight="700", fill=TEAL_DK, anchor="middle", mono=True)

    c.box(40, 206, 312, 114, "Physical invariants satisfied", [
        "✓ Cα–Cα peptide bond length: 3.80 ± 0.1 Å",
        "✓ Minimum non-bonded distance > 3.0 Å (0 clashes)",
        "✓ Backbone (φ, ψ) angles inside Ramachandran zones",
        "✓ Right-handed α-helices (correct chirality!)",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=10, body_size=9.2)

    # Right: Hallucination (clashes + stretched bond!)
    c.panel_box(392, 72, 344, 264, "Plausible Hallucination (low MSE, physically broken!)")
    # Clashing overlapping atoms + stretched 6.2A bond
    bpts = [(432, 164), (478, 136), (488, 146), (598, 166), (642, 136), (694, 168)]
    c.polyline(bpts, stroke=ROSE, sw=3.0)
    for x, y in bpts:
        c.circle(x, y, 8, fill=ROSE_BG, stroke=ROSE, sw=2)
    c.circle(483, 141, 16, fill="none", stroke=ROSE, sw=1.8, dash="3,2")
    c.text(483, 118, "Steric clash!", size=8.8, weight="700", fill=ROSE_DK, anchor="middle")
    c.text(544, 146, "6.2 Å broken bond!", size=8.8, weight="700", fill=AMBER, anchor="middle")

    c.box(408, 206, 312, 114, "Failure modes missed by raw MSE / RMSD", [
        "✕ Atoms pass through each other (d < 2.5 Å clash)",
        "✕ Stretched/compressed covalent bonds (unphysical)",
        "✕ Mirror-image left-handed helices (wrong chirality)",
        "→ Always report clash %, bond error & designability!",
    ], fill=ROSE_BG, stroke=ROSE, title_fill=ROSE_DK, title_size=10, body_size=9.2)
    c.save(out / "ml-09b-valid-vs-hallucination.svg")


def fig_ml_13b(out: Path):
    c = Canvas(760, 355, "Structural split audit: PDB Chain ID split vs. CATH Fold-Family split",
               "Splitting PDB structures by chain ID leaks near-identical homologous folds across train and test; fold splits test real physics")
    # Left: Leaky Chain-ID split
    c.panel_box(24, 72, 344, 264, "Leaky Split: Random by PDB Chain ID")
    c.rect(42, 108, 142, 92, fill=BLUE_BG, stroke=BLUE, sw=1.5, rx=7)
    c.text(113, 128, "Train Chains", size=9.8, weight="700", fill=BLUE_DK, anchor="middle")
    c.multiline(113, 148, ["1A3N_A (globin)", "2DHB_A (globin)", "1TIM_A (TIM barrel)"], size=8.8, lh=15, fill=SOFT, anchor="middle", mono=True)

    c.rect(208, 108, 142, 92, fill=ROSE_BG, stroke=ROSE, sw=1.5, rx=7)
    c.text(279, 128, "Test Chains", size=9.8, weight="700", fill=ROSE_DK, anchor="middle")
    c.multiline(279, 148, ["1HHO_A (globin!)", "4HHB_B (globin!)", "7TIM_A (barrel!)"], size=8.8, lh=15, fill=ROSE_DK, anchor="middle", mono=True)
    c.arrow(186, 154, 206, 154, color="rose", sw=2.2)
    c.box(42, 214, 308, 106, "Why Chain-ID scores are inflated", [
        "• Different PDB IDs often share >80% identity &",
        "  the EXACT same 3D backbone fold!",
        "• Model memorizes template shapes instead of",
        "  learning generalizable 3D physical interactions.",
    ], fill=ROSE_BG, stroke=ROSE, title_fill=ROSE_DK, title_size=9.8, body_size=9.1)

    # Right: Honest Fold-Family split
    c.panel_box(392, 72, 344, 264, "Honest Split: Held-out CATH / SCOP Fold Family")
    c.rect(410, 108, 142, 92, fill=TEAL_BG, stroke=TEAL, sw=1.5, rx=7)
    c.text(481, 128, "Train Families", size=9.8, weight="700", fill=TEAL_DK, anchor="middle")
    c.multiline(481, 148, ["ALL Globins", "ALL TIM barrels", "ALL Rossmann"], size=8.8, lh=15, fill=SOFT, anchor="middle")

    c.rect(576, 108, 142, 92, fill=AMBER_BG, stroke=AMBER, sw=1.5, rx=7)
    c.text(647, 128, "Unseen Test Fold", size=9.8, weight="700", fill=AMBER, anchor="middle")
    c.multiline(647, 148, ["β-Propellers ONLY", "(e.g. PP2A B55β!)", "Zero fold overlap"], size=8.8, lh=15, fill=AMBER, anchor="middle")
    c.line(564, 108, 564, 200, stroke=TEAL, sw=2.2, dash="4,3")
    c.box(410, 214, 308, 106, "What Fold-Family holdout proves", [
        "• Zero homologous templates in training set.",
        "• Accuracy drops to honest physical performance —",
        "  the exact benchmark frontier labs (Chai, DeepMind,",
        "  Baker lab) demand for any 3D structure model!",
    ], fill=TEAL_BG, stroke=TEAL, title_fill=TEAL_DK, title_size=9.8, body_size=9.1)
    c.save(out / "ml-13b-chain-vs-fold-split.svg")


def build_all(out: Path):
    for fn in [fig_ml_07c, fig_ml_09b, fig_ml_13b]:
        fn(out)
    print("Generated 3 contrast SVGs for learn-bio-ml (Units 07, 09, 13)")
