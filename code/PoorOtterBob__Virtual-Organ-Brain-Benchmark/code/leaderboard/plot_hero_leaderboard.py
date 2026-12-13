import os
import colorsys
import numpy as np
from PIL import Image
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.patches as mpatches
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.offsetbox import OffsetImage, AnnotationBbox

LOGO_DIR = "/Users/mjm/Papers/Canchen/nanoBrain/NovaBrain_tex/figs/logos"
OUT_PNG  = "/Users/mjm/.gemini/antigravity/brain/4620e20a-2b85-4454-a507-68bfa6869879/fig_hero_leaderboard.png"
OUT_PDF  = "/Users/mjm/.gemini/antigravity/brain/4620e20a-2b85-4454-a507-68bfa6869879/scratch/overleaf_novabrain/figs/fig_hero_leaderboard.pdf"

plt.rcParams.update({
    "font.family": "sans-serif",
    "font.sans-serif": ["Helvetica Neue", "Helvetica", "Arial"],
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Exact strictly FM-ONLY re-ranked medal scores across all 9 zero-shot tables (Tables 4-12):
# Ranked purely among open-weight Foundation Models (non-FM baselines excluded before ranking):
# 1st = +3, 2nd = +2, 3rd = +1 (one primary entry per model per table)
DATA = [
    ("NovaBrain (Ours)",    220, "ours",      "#0066FF"),
    ("BMFM-RNA (BERT)",      82, "ibm",       "#1F70C1"),
    ("Stack (Large)",        46, "arc",       "#2B6E7D"),
    ("scCello",              44, "mila",      "#6B3FA0"),
    ("BMFM-RNA (LLaMA)",     29, "ibm",       "#468BD1"),
    ("Tahoe-x1 (3B)",        29, "tahoe",     "#DF6B3B"),
    ("Tahoe-x1 (70M)",       25, "tahoe",     "#E58255"),
    ("scGPT-spatial",        24, "utoronto",  "#1B4079"),
    ("Tahoe-x1 (1B)",        23, "tahoe",     "#EA9872"),
    ("SCimilarity",          21, "genentech", "#1E66A8"),
    ("State",                19, "arc",       "#4B8996"),
    ("scPRINT-2",            12, "pasteur",   "#0E8A91"),
    ("Novae (Brain)",        11, "saclay",    "#7A1C54"),
    ("CellWhisperer",         9, "cemm",      "#C23B3B"),
    ("BrainBeacon",           8, "cas",       "#2563B0"),
    ("sCellTransformer",      6, "instadeep", "#1E9B6E"),
    ("tGPT",                  6, "tmu",       "#0E7490"),
    ("TranscriptFormer",      5, "czi",       "#3B82F6"),
]

N = len(DATA)
xs = np.arange(N, dtype=float)
xs[1:] += 0.32

fig, ax = plt.subplots(figsize=(15.5, 4.75), dpi=300, facecolor="#FFFFFF")
ax.set_facecolor("#FFFFFF")

ax.yaxis.grid(True, linestyle="--", linewidth=0.65, color="#E2E8F0", zorder=0)
ax.set_axisbelow(True)

x_min, x_max = -0.78, xs[-1] + 0.92
floor_poly = np.array([
    [x_min, 0.0],
    [x_max, 0.0],
    [x_max + 0.22, 6.5],
    [x_min + 0.22, 6.5],
])
ax.add_patch(mpatches.Polygon(floor_poly, closed=True, facecolor="#F1F5F9", edgecolor="none", alpha=0.80, zorder=1))
ax.plot([x_min + 0.22, x_max + 0.22], [6.5, 6.5], color="#CBD5E1", lw=0.7, alpha=0.7, zorder=1)

def desaturate_rgb(hex_col, sat_scale=0.55, val_lift=0.12):
    r, g, b = to_rgb(hex_col)
    h, s, v = colorsys.rgb_to_hsv(r, g, b)
    s = s * sat_scale
    v = min(1.0, v + val_lift * (1.0 - v))
    return colorsys.hsv_to_rgb(h, s, v)

def fill_polygon_gradient(ax, poly_xy, cmap, zorder=5, alpha=1.0):
    poly = np.asarray(poly_xy, dtype=float)
    x0, x1 = poly[:, 0].min(), poly[:, 0].max()
    y0, y1 = poly[:, 1].min(), poly[:, 1].max()
    if (x1 - x0) < 1e-6 or (y1 - y0) < 1e-6:
        return None
    grad = np.linspace(0, 1, 256).reshape(256, 1)
    im = ax.imshow(
        grad, aspect="auto", cmap=cmap, origin="lower",
        extent=[x0, x1, y0, y1], zorder=zorder, alpha=alpha, interpolation="bicubic"
    )
    patch = mpatches.Polygon(poly, closed=True, facecolor="none", edgecolor="none")
    ax.add_patch(patch)
    im.set_clip_path(patch)
    return im

def draw_hero_frustum(ax, xc, h, w_bot=0.84, w_top=0.70, dx=0.18, dy=5.8):
    for ox, oy, al in [
        (dx + 0.18, -1.2, 0.042),
        (dx + 0.12, -0.6, 0.068),
        (dx + 0.06,  0.0, 0.095),
    ]:
        sh = np.array([
            [xc - w_bot/2 + ox, 0.0],
            [xc + w_bot/2 + ox, 0.0],
            [xc + w_top/2 + ox, h + dy + oy],
            [xc - w_top/2 + ox, h + dy + oy],
        ])
        ax.add_patch(mpatches.Polygon(sh, closed=True, facecolor="#1E293B", edgecolor="none", alpha=al, zorder=2))

    fl_b = (xc - w_bot/2, 0.0)
    fr_b = (xc + w_bot/2, 0.0)
    fr_t = (xc + w_top/2, h)
    fl_t = (xc - w_top/2, h)
    br_b = (xc + w_bot/2 + dx, dy * 0.65)
    br_t = (xc + w_top/2 + dx, h + dy)
    bl_t = (xc - w_top/2 + dx, h + dy)

    nb_front = LinearSegmentedColormap.from_list("nb_f", ["#5B4CF5", "#2B56FA", "#0274F2", "#00A8D6", "#00D4B4"])
    nb_side  = LinearSegmentedColormap.from_list("nb_s", ["#382BA8", "#1837B8", "#0052A8", "#007F91"])
    nb_top   = LinearSegmentedColormap.from_list("nb_t", ["#4CE8D2", "#9CF6EE", "#D6FCF9"])

    fill_polygon_gradient(ax, [fl_b, fr_b, fr_t, fl_t], nb_front, zorder=5, alpha=1.0)
    fill_polygon_gradient(ax, [fr_b, br_b, br_t, fr_t], nb_side,  zorder=5, alpha=1.0)
    fill_polygon_gradient(ax, [fl_t, fr_t, br_t, bl_t], nb_top,   zorder=6, alpha=1.0)

    ax.plot([fl_t[0], fr_t[0], br_t[0]], [fl_t[1], fr_t[1], br_t[1]], color="#FFFFFF", lw=1.15, alpha=0.88, zorder=7)
    ax.plot([fr_b[0], fr_t[0]], [fr_b[1], fr_t[1]], color="#FFFFFF", lw=0.75, alpha=0.45, zorder=7)
    ax.add_patch(mpatches.Polygon([fl_b, fr_b, br_b, br_t, bl_t, fl_t], closed=True,
                                  facecolor="none", edgecolor="#1E3A8A", lw=0.65, alpha=0.35, zorder=8))

def draw_competitor_frustum(ax, xc, h, hex_col, w_bot=0.66, dx=0.14, dy=4.4, alpha=0.76):
    r, g, b = desaturate_rgb(hex_col, sat_scale=0.55, val_lift=0.12)
    c_bot  = (0.76 + 0.24 * r, 0.76 + 0.24 * g, 0.76 + 0.24 * b)
    c_top  = (r, g, b)
    c_sbot = (0.58 + 0.25 * r, 0.58 + 0.25 * g, 0.58 + 0.25 * b)
    c_stop = (0.74 * r, 0.74 * g, 0.74 * b)
    c_cap1 = (0.42 + 0.58 * r, 0.42 + 0.58 * g, 0.42 + 0.58 * b)
    c_cap2 = (0.68 + 0.32 * r, 0.68 + 0.32 * g, 0.68 + 0.32 * b)

    taper = min(0.05, 0.05 * (h / 20.0)) if h < 20 else 0.05
    wt = w_bot - 2 * taper
    dy_eff = min(dy, max(2.8, h * 0.42))

    fl_b = (xc - w_bot/2, 0.0)
    fr_b = (xc + w_bot/2, 0.0)
    fr_t = (xc + wt/2, h)
    fl_t = (xc - wt/2, h)
    br_b = (xc + w_bot/2 + dx, dy_eff * 0.58)
    br_t = (xc + wt/2 + dx, h + dy_eff)
    bl_t = (xc - wt/2 + dx, h + dy_eff)

    f_cmap = LinearSegmentedColormap.from_list("cf", [c_bot, c_top])
    s_cmap = LinearSegmentedColormap.from_list("cs", [c_sbot, c_stop])
    t_cmap = LinearSegmentedColormap.from_list("ct", [c_cap1, c_cap2])

    fill_polygon_gradient(ax, [fl_b, fr_b, fr_t, fl_t], f_cmap, zorder=4, alpha=alpha)
    fill_polygon_gradient(ax, [fr_b, br_b, br_t, fr_t], s_cmap, zorder=4, alpha=alpha)
    fill_polygon_gradient(ax, [fl_t, fr_t, br_t, bl_t], t_cmap, zorder=5, alpha=min(0.88, alpha + 0.08))

    ax.plot([fl_t[0], fr_t[0], br_t[0]], [fl_t[1], fr_t[1], br_t[1]], color="#FFFFFF", lw=0.8, alpha=0.65, zorder=6)
    ax.add_patch(mpatches.Polygon([fl_b, fr_b, br_b, br_t, bl_t, fl_t], closed=True,
                                  facecolor="none", edgecolor=c_stop, lw=0.45, alpha=0.45, zorder=7))
    return dy_eff

def add_logo(ax, xc, y_pos, logo_name, zoom=0.20):
    lp = os.path.join(LOGO_DIR, f"{logo_name}.png")
    if not os.path.exists(lp):
        return
    img = Image.open(lp).convert("RGBA")
    arr = np.asarray(img)
    oi = OffsetImage(arr, zoom=zoom, interpolation="lanczos")
    ab = AnnotationBbox(oi, (xc, y_pos), frameon=False, pad=0.0, box_alignment=(0.5, 0.0), zorder=12)
    ax.add_artist(ab)

for i, (name, sc, logo, col) in enumerate(DATA):
    xc = xs[i]
    if i == 0:
        draw_hero_frustum(ax, xc, sc, w_bot=0.84, w_top=0.70, dx=0.18, dy=5.8)
        ax.text(xc + 0.05, sc + 9.5, str(sc), ha="center", va="bottom",
                fontsize=15.5, fontweight="bold", fontname="DIN Alternate", color="#0B47D6", zorder=11)
        add_logo(ax, xc + 0.05, sc + 24.0, logo, zoom=0.27)
    else:
        dy_eff = draw_competitor_frustum(ax, xc, sc, col, w_bot=0.66, dx=0.14, dy=4.4, alpha=0.76)
        ax.text(xc + 0.05, sc + dy_eff + 2.5, str(sc), ha="center", va="bottom",
                fontsize=10.6, fontweight="bold", fontname="DIN Alternate", color="#334155", zorder=11)
        add_logo(ax, xc + 0.05, sc + dy_eff + 13.0, logo, zoom=0.185)

ax.set_xticks(xs + 0.04)
ax.set_xticklabels([d[0] for d in DATA], rotation=32, ha="right", fontsize=9.8, color="#1E293B")
ax.get_xticklabels()[0].set_fontweight("bold")
ax.get_xticklabels()[0].set_color("#0B47D6")
ax.get_xticklabels()[0].set_fontsize(10.8)

ax.set_xlim(x_min, x_max + 0.25)
ax.set_ylim(0, 278)
ax.set_yticks([0, 50, 100, 150, 200, 250])
ax.tick_params(axis="y", labelsize=9.6, colors="#475569")
ax.tick_params(axis="x", length=0, pad=5)
ax.set_ylabel("Aggregate Zero-Shot Medal Score", fontsize=11.5, fontweight="bold", color="#0F172A", labelpad=8)

ax.spines["top"].set_visible(False)
ax.spines["right"].set_visible(False)
ax.spines["left"].set_color("#94A3B8")
ax.spines["left"].set_linewidth(1.0)
ax.spines["bottom"].set_color("#334155")
ax.spines["bottom"].set_linewidth(1.2)

plt.tight_layout(pad=0.5)
fig.savefig(OUT_PNG, dpi=300, facecolor="#FFFFFF")
fig.savefig(OUT_PDF, facecolor="#FFFFFF")
print("SAVED FM-ONLY 2.5D HERO LEADERBOARD (220 vs 82)")
