from pathlib import Path
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Rectangle
from PIL import Image

OUT_PATH = Path("docs/assets/og-preview.png")
OUT_PATH.parent.mkdir(parents=True, exist_ok=True)

fig = plt.figure(figsize=(12.0, 6.3), dpi=100)
ax = fig.add_axes([0, 0, 1, 1])
ax.set_xlim(0, 1200)
ax.set_ylim(0, 630)
ax.axis("off")

BG = "#FAF9F6"; CARD_BG = "#FFFFFF"; NAVY = "#1B2A4A"; INK = "#111827"; MUTED = "#4B5563"
SUBTLE = "#64748B"; CRIMSON = "#B83A2D"; TEAL = "#1F6E6C"; BORDER = "#D8DEE6"

ax.add_patch(Rectangle((0, 0), 1200, 630, facecolor=BG, edgecolor="none"))
ax.add_patch(Rectangle((0, 621), 820, 9, facecolor=NAVY, edgecolor="none"))
ax.add_patch(Rectangle((820, 621), 380, 9, facecolor=CRIMSON, edgecolor="none"))

pill = FancyBboxPatch((72, 526), 372, 30, boxstyle="round,pad=0,rounding_size=5",
                      facecolor="#E6F2F1", edgecolor="#B7DAD7", linewidth=1.0)
ax.add_patch(pill)
ax.text(86, 541, "OPEN BENCHMARK  ·  CELLGEMMA (E4B)", fontsize=11.5, fontweight="bold", color=TEAL,
        va="center", ha="left", family="sans-serif")

for txt, y in [("Auditing CellGemma", 472), ("on Cancer Persister", 422), ("Pre-Sensitization", 372)]:
    ax.text(72, y, txt, fontsize=33, fontweight="bold", color=INK, va="center", ha="left", family="serif")

ax.add_patch(Rectangle((72, 336), 96, 3.5, facecolor=CRIMSON, edgecolor="none"))
ax.text(72, 304, "108 A549 runs  ·  Paired HDACi OOD cliff", fontsize=14.5, color=MUTED, va="center", ha="left", family="sans-serif")
ax.text(72, 276, "SMILES name-blinding  ·  Trimetazidine audit", fontsize=14.5, color=MUTED, va="center", ha="left", family="sans-serif")

stats = [(72, 180, "13.7-pt", "Control Gradient", NAVY),
         (264, 180, "0.563", "Blindfold Jaccard", CRIMSON),
         (456, 192, "+6.21 vs +0.05", "HDACi OOD Cliff", TEAL)]
for sx, sw, val, lbl, col in stats:
    ax.add_patch(FancyBboxPatch((sx, 168), sw, 72, boxstyle="round,pad=0,rounding_size=7",
                                facecolor=CARD_BG, edgecolor=BORDER, linewidth=1.1))
    ax.text(sx + 14, 214, val, fontsize=15.5 if len(val) < 10 else 13.5, fontweight="bold", color=col,
            va="center", ha="left", family="sans-serif")
    ax.text(sx + 14, 187, lbl, fontsize=10.5, color=SUBTLE, va="center", ha="left", family="sans-serif")

ax.plot([72, 648], [134, 134], color=BORDER, linewidth=1.0)
ax.text(72, 105, "Mohamed Hossam Zahran", fontsize=13.5, fontweight="bold", color=NAVY, va="center", ha="left", family="sans-serif")
ax.text(372, 105, "·  ORCID 0009-0008-2561-8858", fontsize=11, color=SUBTLE, va="center", ha="left", family="monospace")
ax.text(72, 76, "DOI: 10.5281/zenodo.25075424   ·   CC BY 4.0 / Apache-2.0", fontsize=11, fontweight="bold",
        color=TEAL, va="center", ha="left", family="monospace")

ax.add_patch(FancyBboxPatch((682, 62), 446, 500, boxstyle="round,pad=0,rounding_size=10",
                            facecolor=CARD_BG, edgecolor=BORDER, linewidth=1.3))
ax.text(706, 534, "STAGE 2 MULTI-SEED AUDIT  (A549 · 5 µM)", fontsize=10.5, fontweight="bold", color=NAVY, va="center", ha="left", family="sans-serif")
ax.text(706, 511, "Mean Delta vs. Inert Controls with 95% CI", fontsize=9.5, color=SUBTLE, va="center", ha="left", family="sans-serif")
ax.plot([706, 1104], [496, 496], color="#E5E7EB", linewidth=1.0)

X_MIN_PX, X_MAX_PX = 714.0, 1102.0
V_MIN, V_MAX = -5.5, 12.0
def vx(v):
    return X_MIN_PX + ((v - V_MIN) / (V_MAX - V_MIN)) * (X_MAX_PX - X_MIN_PX)

ax.add_patch(Rectangle((vx(-0.47), 156), vx(1.11) - vx(-0.47), 328, facecolor="#F1F5F9", edgecolor="none", zorder=1))
ax.plot([vx(0.0), vx(0.0)], [156, 484], color="#94A3B8", linestyle="--", linewidth=1.0, zorder=2)
for t in (-4, 4, 8):
    ax.plot([vx(t), vx(t)], [156, 484], color="#F1F5F9", linewidth=0.9, zorder=1)

rows = [("Niclosamide (In-Tahoe)", 9.43, 8.00, 10.93, TEAL, False, "o"),
        ("Belinostat (In-Tahoe Ctrl)", 4.60, 3.62, 5.55, NAVY, False, "o"),
        ("Trimetazidine · Blindfold", 4.18, 3.95, 4.48, CRIMSON, True, "D"),
        ("Trimetazidine · Unseen", 3.24, 2.78, 3.78, CRIMSON, True, "o"),
        ("Aspirin (Inert Neg)", 0.39, -0.47, 1.11, SUBTLE, False, "o"),
        ("Trametinib (DTP Inducer)", -4.23, -4.56, -3.85, "#475569", False, "s")]
y_positions = [450, 398, 346, 294, 242, 190]
for (label, mean, lo, hi, col, is_bold, mk), y in zip(rows, y_positions):
    if "Blindfold" in label:
        ax.add_patch(FancyBboxPatch((704, y - 13), 402, 42, boxstyle="round,pad=0,rounding_size=5",
                                    facecolor="#FEF2F2", edgecolor="#FECACA", linewidth=0.8, zorder=1))
    ax.text(712, y + 16, label, fontsize=10.5, fontweight="bold" if is_bold else "normal",
            color=CRIMSON if is_bold else INK, va="center", ha="left", family="sans-serif", zorder=4)
    ax.text(1098, y + 16, f"{mean:+.2f}", fontsize=10.5, fontweight="bold", color=col, va="center", ha="right", family="monospace", zorder=4)
    ax.plot([vx(0.0), vx(mean)], [y, y], color=col, alpha=0.25, linewidth=4.5, solid_capstyle="butt", zorder=3)
    ax.plot([vx(lo), vx(hi)], [y, y], color=col, linewidth=2.4, solid_capstyle="round", zorder=4)
    ax.scatter([vx(mean)], [y], color=col, s=58 if mk != "D" else 64, marker=mk, edgecolor="#FFFFFF", linewidth=0.9, zorder=5)

ax.plot([X_MIN_PX, X_MAX_PX], [156, 156], color=BORDER, linewidth=1.0, zorder=3)
for t in (-4, 0, 4, 8):
    ax.plot([vx(t), vx(t)], [151, 156], color=SUBTLE, linewidth=1.0)
    ax.text(vx(t), 139, f"{t:+d}" if t != 0 else "0", fontsize=9, color=SUBTLE, va="center", ha="center", family="monospace")

ax.add_patch(FancyBboxPatch((706, 76), 398, 44, boxstyle="round,pad=0,rounding_size=6",
                            facecolor="#F8FAFC", edgecolor=BORDER, linewidth=0.9))
ax.add_patch(Rectangle((706, 76), 4.5, 44, facecolor=CRIMSON, edgecolor="none"))
ax.text(720, 105, "SMILES-only Compound_X held signal (+4.18, 3/3)", fontsize=9.0, fontweight="bold", color=INK, va="center", ha="left", family="sans-serif")
ax.text(720, 87, "Raw JSONL checkpoints & full limitations archived openly", fontsize=9.0, color=SUBTLE, va="center", ha="left", family="sans-serif")

fig.savefig(OUT_PATH, dpi=100)
plt.close(fig)

im = Image.open(OUT_PATH).convert("RGB")
assert im.size == (1200, 630), f"Unexpected size: {im.size}"
im.save(OUT_PATH, format="PNG", optimize=True)
if OUT_PATH.stat().st_size > 240_000:
    im.quantize(colors=256, method=Image.Quantize.FASTOCTREE, dither=Image.Dither.NONE).save(OUT_PATH, format="PNG", optimize=True)

size_kb = OUT_PATH.stat().st_size / 1024
assert size_kb < 300, f"OG image too large for WhatsApp/fast unfurl: {size_kb:.1f} KB"
print(f"OK: {OUT_PATH} -> {im.size[0]}x{im.size[1]} px, {size_kb:.1f} KB")
