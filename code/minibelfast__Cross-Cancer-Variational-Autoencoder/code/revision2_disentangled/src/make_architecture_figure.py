"""Draw the HD-CC-VAE architecture without result-dependent claims."""
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, FancyArrowPatch

OUT = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled/figures")
OUT.mkdir(exist_ok=True)


def box(ax, xy, width, height, text, color, fontsize=10):
    patch = FancyBboxPatch(xy, width, height, boxstyle="round,pad=0.02,rounding_size=0.02",
                           facecolor=color, edgecolor="#333333", linewidth=1.2)
    ax.add_patch(patch)
    ax.text(xy[0] + width / 2, xy[1] + height / 2, text, ha="center", va="center",
            fontsize=fontsize, linespacing=1.35)


def arrow(ax, start, end):
    ax.add_patch(FancyArrowPatch(start, end, arrowstyle="-|>", mutation_scale=13,
                                 linewidth=1.2, color="#444444"))


def main():
    fig, ax = plt.subplots(figsize=(16, 9))
    ax.set_xlim(0, 1); ax.set_ylim(0, 1); ax.axis("off")
    ax.text(0.5, 0.96, "Hierarchical disentangled CC-VAE (HD-CC-VAE)", ha="center",
            fontsize=20, fontweight="bold")
    box(ax, (0.03, 0.62), 0.15, 0.18, "Raw integer counts\nobserved library size\nsample and cancer IDs", "#E8E8E8", 11)
    for y, label, color, dim in [(0.74, "z_shared\nshared biological state", "#C9E7F5", 14),
                                 (0.50, "z_cancer\ncancer-associated variation", "#FBE1B8", 3),
                                 (0.26, "z_sample\nsample residual effects", "#E4D8EF", 3)]:
        box(ax, (0.28, y), 0.16, 0.14, f"Branch encoder\n2 × 128, BN", "#F5F5F5")
        box(ax, (0.51, y), 0.19, 0.14, f"{label}\n({dim} dimensions)", color)
        arrow(ax, (0.18, 0.71), (0.28, y + 0.07)); arrow(ax, (0.44, y + 0.07), (0.51, y + 0.07))
    box(ax, (0.51, 0.06), 0.19, 0.11, "Hierarchical prior\nN(μb,c, σb²I)\nμb,c = W(Eb ⊙ Ec)", "#E4D8EF", 9)
    arrow(ax, (0.60, 0.26), (0.60, 0.17))
    box(ax, (0.78, 0.60), 0.18, 0.20, "Residual ZINB decoder\nlog μ = log ℓ\n+ log-softmax(fsc)\n+ 0.2 tanh(fb)", "#DCEADD", 10)
    arrow(ax, (0.70, 0.81), (0.78, 0.72)); arrow(ax, (0.70, 0.57), (0.78, 0.69)); arrow(ax, (0.70, 0.33), (0.78, 0.63))
    box(ax, (0.78, 0.29), 0.18, 0.16, "Corrected expression\nshared + cancer decoder\nsample residual omitted", "#DCEADD", 10)
    arrow(ax, (0.87, 0.60), (0.87, 0.45))
    box(ax, (0.03, 0.29), 0.17, 0.22, "Ablatable objectives\n• within-cancer GRL\n• cross-branch de-leakage\n• retention classifiers\n• expression neighbors\n• cross-covariance", "#FFF2CC", 9)
    box(ax, (0.03, 0.05), 0.17, 0.15, "Evaluation only\nindependent markers\ndonor/slide holdouts\nshuffled-ID controls", "#F4CCCC", 9)
    ax.text(0.5, 0.015, "No cell-type or marker labels are used for training; perfect batch–biology confounding remains non-identifiable.",
            ha="center", fontsize=10, color="#444444")
    fig.tight_layout()
    fig.savefig(OUT / "Figure1_HD_CC_VAE_architecture.png", dpi=400, bbox_inches="tight")
    fig.savefig(OUT / "Figure1_HD_CC_VAE_architecture.svg", bbox_inches="tight")
    plt.close(fig)


if __name__ == "__main__":
    main()
