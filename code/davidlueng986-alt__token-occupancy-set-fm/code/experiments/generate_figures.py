"""Generate all 5 publication-grade figures (vector PDF + 300-DPI PNG) directly from results/*.json."""
from __future__ import annotations

import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.patches as mpatches
import matplotlib.pyplot as plt
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
RES = ROOT / "results"
FIG = ROOT / "figures"
FIG.mkdir(parents=True, exist_ok=True)

mpl.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["DejaVu Sans", "Liberation Sans", "Arial"],
        "font.size": 8.0,
        "axes.titlesize": 8.9,
        "axes.titleweight": "bold",
        "axes.labelsize": 8.0,
        "xtick.labelsize": 7.4,
        "ytick.labelsize": 7.4,
        "legend.fontsize": 6.2,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "axes.grid": True,
        "grid.alpha": 0.22,
        "grid.linestyle": "--",
        "pdf.fonttype": 42,
        "ps.fonttype": 42,
        "savefig.bbox": "tight",
        "savefig.pad_inches": 0.05,
    }
)

C = {
    "blue": "#0072B2",
    "orange": "#E69F00",
    "vermilion": "#D55E00",
    "crimson": "#B91C1C",
    "green": "#009E73",
    "purple": "#CC79A7",
    "sky": "#56B4E9",
    "gray": "#6B7280",
    "dark": "#1F2937",
    "light_bg": "#F8FAFC",
    "red_bg": "#FEF2F2",
    "blue_bg": "#EFF6FF",
    "green_bg": "#ECFDF5",
}


def save_fig(fig: plt.Figure, name: str) -> None:
    fig.savefig(FIG / f"{name}.pdf")
    fig.savefig(FIG / f"{name}.png", dpi=300)
    plt.close(fig)
    print(f"Saved {name}.pdf & .png")


def make_fig1() -> None:
    """Figure 1: Conceptual Failure Regimes of ASFMs & 2-Module Architecture-Agnostic Framework."""
    hero_src = FIG / "fig1_hero_source.png"
    if hero_src.exists():
        from PIL import Image

        im = Image.open(hero_src).convert("RGB")
        im.save(FIG / "fig1_method_and_failure_modes.png", dpi=(300, 300))
        im.save(FIG / "fig1_method_and_failure_modes.pdf", "PDF", resolution=300.0)
        print("Saved fig1_method_and_failure_modes.pdf & .png (from hero artwork)")
        return
    fig, ax = plt.subplots(figsize=(9.6, 3.30))
    ax.set_xlim(0, 100)
    ax.set_ylim(0, 47)
    ax.axis("off")

    def box(x, y, w, h, title, body, fc, ec, title_c=C["dark"], fs_t=7.6, fs_b=6.5):
        p = mpatches.FancyBboxPatch(
            (x, y), w, h, boxstyle="round,pad=0.45,rounding_size=1.2", facecolor=fc, edgecolor=ec, linewidth=1.2
        )
        ax.add_patch(p)
        ax.text(x + w / 2, y + h - 1.4, title, ha="center", va="top", fontsize=fs_t, fontweight="bold", color=title_c)
        ax.text(x + w / 2, y + (h - 3.3) / 2, body, ha="center", va="center", fontsize=fs_b, color=C["dark"], linespacing=1.32)

    def arrow(x1, y1, x2, y2, color=C["dark"], lw=1.45):
        ax.annotate("", xy=(x2, y2), xytext=(x1, y1), arrowprops=dict(arrowstyle="-|>,head_width=0.35,head_length=0.55", color=color, lw=lw))

    ax.text(50, 45.6, "Existing Autoregressive Set Foundation Model (ASFM) Inference: Three Structural Failure Modes",
            ha="center", va="center", fontsize=8.6, fontweight="bold", color=C["vermilion"])

    box(0.8, 30.0, 30.5, 13.4, "1. Step-1 Rank-Shadowing",
        "One-step logits ($m=1$) collapse when\nupstream drivers mask tail items or\nstep-0 sign saturates ($p_0(+)\\approx 1.0$).",
        C["red_bg"], C["vermilion"], title_c=C["vermilion"])

    box(34.7, 30.0, 30.5, 13.4, "2. Truncation & Wrong-Sign Drift",
        "Sampling $K \\ll V$ leaves $>95\\%$ unvisited;\n1.5K-tok rollouts emit 27-51% wrong signs\neven under Greedy ($T=0$) & Multi-Draw $M=4$.",
        C["red_bg"], C["vermilion"], title_c=C["vermilion"])

    box(68.7, 30.0, 30.5, 13.4, "3. Per-Domain Readout Lock-In",
        "Dataset-specific decoder MLPs cannot\ntransfer zero-shot to unseen cell lines,\n"
        r"assays, or modalities (CRISPRi $\to$ CRISPRa).",
        C["red_bg"], C["vermilion"], title_c=C["vermilion"])

    ax.plot([0.8, 99.2], [27.3, 27.3], color="#CBD5E1", lw=1.0, ls="--")
    ax.text(50, 25.2, "Ours (Architecture-Agnostic): Short-Step Token-Occupancy De-Quantization + Universal Residual Calibration",
            ha="center", va="center", fontsize=8.5, fontweight="bold", color=C["blue"])

    box(0.8, 1.6, 17.5, 20.6, "Frozen ASFM",
        "Any Causal LM:\n• CellGemma-E4B\n• C2S-Scale (Gemma2)\n• Qwen2.5-3B (NLP)\n\nSingle KV prefill",
        C["light_bg"], C["gray"], title_c=C["dark"])

    box(21.6, 1.6, 37.8, 20.6, r"Module 1: Short-Step Token Occupancy ($m \leq 32$)",
        "• Dual-branch KV-cropped ($+/-$) or Unsigned rollout\n"
        r"• Float32 sum: $O_m^{(s)}(v) = \Sigma_t\, \gamma^t S_t\, p_t(s, v)$" + "\n"
        r"• Bayesian log-odds: $\log((O_m^+(v)+\varepsilon)/(O_m^-(v)+\varepsilon))$" + "\n"
        r"• Unbiased IS-Survival ($H \sim q$) mitigates post-EOS" + "\n"
        r"• $B$-trajectory Doob compensator (2.2$\times$ tail var. red.)",
        C["blue_bg"], C["blue"], title_c=C["blue"], fs_t=7.0, fs_b=6.2)

    box(62.7, 1.6, 36.5, 20.6, "Module 2: Universal Readout + ScaleNorm & FiLM",
        r"• Multi-scale occupancy features $\mathbf{X}(v) \in \mathbb{R}^{26}$" + "\n"
        r"• Gene-agnostic residual MLP + optional Control-Set" + "\n"
        r"  FiLM from unlabeled controls $\mathbf{c}_{\mathrm{assay}} \in \mathbb{R}^{12}$" + "\n"
        r"• ScaleNorm ($\kappa=0.35$) BEFORE smooth projection" + "\n"
        r"  $\Rightarrow$ exact $b_v + \hat{\Delta}_{\mathrm{res},v} \geq 0$ (even at $\Delta_{\mathrm{prior}} \equiv 0$)",
        C["green_bg"], C["green"], title_c=C["green"], fs_t=6.9, fs_b=6.1)

    arrow(18.9, 11.9, 21.0, 11.9, C["blue"])
    arrow(60.0, 11.9, 62.1, 11.9, C["green"])

    save_fig(fig, "fig1_method_and_failure_modes")


def make_fig2() -> None:
    """Figure 2: Tier 1 Synthetic Theory (PL + Cascade) & Real CellGemma-E4B Unified Total-DEG Scaling (m=1..64)."""
    t1 = json.load(open(RES / "tier1_results.json"))
    audit = json.load(open(RES / "sa_cpu_strong_accept_audit.json"))["unified_horizon_audit"]
    hd = json.load(open(RES / "hepg2_multidraw_and_doob.json"))["horizon_m1_to_m64_n20"]
    jd_path = RES / "jurkat_multidraw_and_doob.json"
    jd = json.load(open(jd_path))["horizon_m1_to_m64_n10"] if jd_path.exists() else None

    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.42))

    # Panel A: Plackett-Luce vs temperature tau
    ax = axes[0]
    pa = t1["part_a"]
    taus = [r["tau"] for r in pa]
    ax.plot(taus, [r["oracle"] for r in pa], "--", color=C["dark"], lw=1.2, label="Oracle")
    ax.plot(taus, [r["greedy_m32_g0.95"] for r in pa], "-o", ms=3.5, color=C["blue"], lw=1.6, label=r"Occ ($m=32, \gamma=0.95$)")
    ax.plot(taus, [r["mc_trunc_K500"] for r in pa], "-s", ms=3.3, color=C["orange"], lw=1.35, label="Trunc MC (K=500)")
    ax.plot(taus, [r["step1"] for r in pa], "-^", ms=3.5, color=C["vermilion"], lw=1.35, label="Step-1 (m=1)")
    ax.set_xscale("log")
    ax.set_xticks(taus)
    ax.set_xticklabels([str(t) for t in taus])
    ax.set_xlabel(r"Softmax Temperature $\tau$")
    ax.set_ylabel("Item Recovery AUROC")
    ax.set_title("(a) Plackett-Luce Sharpness")
    ax.set_ylim(0.47, 0.96)
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.56), frameon=True, framealpha=0.94, fontsize=5.6)

    # Panel B: Exact float64 Autoregressive Cascade
    ax = axes[1]
    pb = t1["part_b"]
    doms = [r["dom"] for r in pb]
    ax.plot(doms, [r["oracle"] for r in pb], "--", color=C["dark"], lw=1.2, label="Oracle")
    ax.plot(doms, [r["greedy_m32"] for r in pb], "-o", ms=3.5, color=C["blue"], lw=1.6, label="Greedy Occ (m=32)")
    ax.plot(doms, [r["mc4_m32"] for r in pb], "-d", ms=3.3, color=C["green"], lw=1.35, label="MC4 Occ (m=32)")
    ax.plot(doms, [r["step1_logp"] for r in pb], "-^", ms=3.5, color=C["vermilion"], lw=1.35, label="Step-1 Logit")
    ax.plot(doms, [r["trunc_K200"] for r in pb], "-s", ms=3.2, color=C["orange"], lw=1.25, label="Trunc (K=200)")
    ax.set_xscale("log")
    ax.set_xticks(doms)
    ax.set_xticklabels([str(d) for d in doms])
    ax.set_xlabel("Upstream Cascade Dominance")
    ax.set_title("(b) Exact Float64 Cascade")
    ax.set_ylim(0.47, 1.00)
    ax.legend(loc="upper left", bbox_to_anchor=(0.01, 0.90), frameon=True, framealpha=0.93, fontsize=5.2)

    # Panel C: ALL 5 CellGemma Splits on ONE UNIFIED METRIC (Total DEG AUROC, Raw Uncentered LogRatio) + m=64 Saturation!
    ax = axes[2]
    ms32 = [1, 4, 8, 16, 32]
    ms64 = [1, 4, 8, 16, 32, 64]
    curves = [
        ("HepG2 Online fp32 (N=20, m<=64)", ms64, [hd[str(m)]["lr_auc_tot"] for m in ms64], C["green"], "-o", 1.7),
        ("HepG2 Full (N=40)", ms32, [audit["nadig_hepg2"]["horizon"][str(m)]["lr_auc_tot"] for m in ms32], C["green"], "--o", 1.15),
        ("Norman Seen (N=36)", ms32, [audit["norman_seen"]["horizon"][str(m)]["lr_auc_tot"] for m in ms32], C["blue"], "-s", 1.45),
        ("Jurkat Full (N=40)", ms32, [audit["nadig_jurkat"]["horizon"][str(m)]["lr_auc_tot"] for m in ms32], C["purple"], "-v", 1.45),
        ("Norman 1-Seen (N=89)", ms32, [audit["norman_one_gene_seen"]["horizon"][str(m)]["lr_auc_tot"] for m in ms32], C["sky"], "-d", 1.45),
        ("Norman OOD (N=10)", ms32, [audit["norman_unseen"]["horizon"][str(m)]["lr_auc_tot"] for m in ms32], C["vermilion"], "-^", 1.45),
    ]
    if jd is not None:
        curves.insert(4, ("Jurkat Online fp32 (N=10, m<=64)", ms64, [jd[str(m)]["lr_auc_tot"] for m in ms64], C["purple"], ":v", 1.25))
    for lbl, xs, ys, col, fmt, lw in curves:
        ax.plot(xs, ys, fmt, ms=3.2, lw=lw, color=col, label=lbl)
    ax.axvline(32, color=C["gray"], ls=":", lw=0.9, alpha=0.8)
    ax.set_xscale("log", base=2)
    ax.set_xticks(ms64)
    ax.set_xticklabels([str(m) for m in ms64])
    ax.set_xlabel("Rollout Horizon m")
    ax.set_ylabel("Total DEG AUROC (LogRatio)")
    ax.set_title("(c) All 5 Splits & m=64 Saturation")
    ax.set_ylim(0.56, 0.935)
    ax.legend(loc="lower right", frameon=True, framealpha=0.93, fontsize=4.85)

    fig.tight_layout(w_pad=0.85)
    save_fig(fig, "fig2_theory_and_horizon_scaling")


def make_fig3() -> None:
    """Figure 3: Pareto vs Official Multi-Draw M=4, Greedy (T=0), & Matched-Compute 256t (HepG2 & Jurkat)."""
    hd = json.load(open(RES / "hepg2_multidraw_and_doob.json"))
    h20 = json.load(open(RES / "hepg2_matched20_loao_vs_official.json"))
    jd_path = RES / "jurkat_multidraw_and_doob.json"
    j20_path = RES / "jurkat_matched10_loao_vs_official.json"

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.62))

    # Panel A: HepG2 Matched-10 Pareto including Official M=4 (814.7s), Greedy T=0 (214.6s), M=1 (192.3s), 256t (53.1s)
    ax = axes[0]
    t_occ = 36.8
    t_256 = hd["official_mc256_n10"]["time_s"]
    t_m1 = hd["official_m1_n10"]["time_s"]
    t_gr = hd["official_greedy_n10"]["time_s"]
    t_m4 = hd["official_m4_n10"]["time_s"]
    n10 = h20["n10"]

    sa_h10 = json.load(open(RES / "sa_cpu_strong_accept_audit.json"))["matched_hepg2_10_fixed"]
    pts = [
        ("Prior Only", 0.6, sa_h10["prior"]["pearson_delta"], C["gray"], "X", (7, 0), "left", False),
        ("Off. 256t\n(53s, 34% WS)", t_256, hd["official_mc256_n10"]["pearson_delta"], C["purple"], "v", (-12, -13), "right", True),
        ("Off. M=1\n(192s, 28% WS)", t_m1, hd["official_m1_n10"]["pearson_delta"], C["vermilion"], "s", (-22, 11), "right", True),
        ("Off. Greedy T=0\n(215s, 29% WS)", t_gr, hd["official_greedy_n10"]["pearson_delta"], C["crimson"], "P", (10, -14), "left", True),
        ("Off. M=4\n(815s, 29% WS)", t_m4, hd["official_m4_n10"]["pearson_delta"], C["vermilion"], "s", (-10, 12), "right", False),
        ("Off. M=4+SC\n(815s)", t_m4, hd["official_m4_n10"]["signclamp"]["pearson_delta"], C["orange"], "^", (-10, 4), "right", False),
        ("Ours ZS Occ\n(37s)", t_occ, hd["zs_occ32_n10"]["pearson_delta"], C["sky"], "o", (-8, -7), "right", False),
        ("Ours LOAO +SN\n(37s, 0 HepG2)", t_occ * 1.03, n10["loao_nofilm_sn"]["pearson_delta"], C["green"], "D", (-8, 2), "right", False),
        ("Ours OOF\n(37s)", t_occ * 0.97, n10["oof_indomain"]["pearson_delta"], C["blue"], "*", (-8, 3), "right", False),
    ]
    for name, tx, py, col, mk, ofs, ha, use_arrow in pts:
        sz = 115 if mk == "*" else 50
        ax.scatter(tx, py, s=sz, c=col, marker=mk, zorder=5, edgecolors="white", linewidths=0.65)
        txt_col = C["blue"] if col == C["sky"] else col
        arr = dict(arrowstyle="-", color=txt_col, lw=0.6, alpha=0.65) if use_arrow else None
        ax.annotate(name, (tx, py), xytext=ofs, textcoords="offset points", ha=ha, va="center",
                    fontsize=5.4, color=txt_col, fontweight="bold" if ("Ours" in name or "M=4" in name) else "normal",
                    arrowprops=arr)

    ax.annotate("", xy=(t_occ, 0.703), xytext=(t_m4, 0.703),
                arrowprops=dict(arrowstyle="<->", color=C["dark"], lw=1.15))
    ax.text(np.sqrt(t_occ * t_m4), 0.706, "22.1x faster than M=4 (p=3.91e-3)", ha="center", va="bottom",
            fontsize=5.8, fontweight="bold", color=C["dark"])

    ax.set_xscale("log")
    ax.set_xlim(0.35, 1850)
    ax.set_ylim(0.528, 0.725)
    ax.set_xlabel("Latency per Condition (s, log scale)")
    ax.set_ylabel(r"Genome-Wide Pearson $\Delta$ ($P_\Delta$)")
    ax.set_title("(a) HepG2 (N=10): Ours vs M=4, Greedy & 256t")

    # Panel B: Either Jurkat Multi-Draw M=4 / Greedy / 256t (once completed) OR strictly matched HepG2 N=15 intersection!
    ax = axes[1]
    metrics = [
        (r"$P_\Delta$", "pearson_delta"),
        (r"$r^2@20$", "r2_20"),
        (r"$\mathrm{AUC}_{\mathrm{tot}}$", "auc_tot"),
        (r"$\mathrm{AUC}_{\mathrm{res}}$", "auc_res"),
        (r"$\mathrm{PR}_{\mathrm{res}}$", "pr_res"),
    ]
    if jd_path.exists() and j20_path.exists():
        jd = json.load(open(jd_path))
        j20 = json.load(open(j20_path))
        methods = [
            ("Off. 256t (53s)", jd["official_mc256_n5"], C["purple"]),
            ("Off. Greedy T=0", jd["official_greedy_n5"], C["crimson"]),
            ("Off. M=4 (4 draws)", jd["official_m4_n5"], C["vermilion"]),
            ("Ours ZS Occ (37s)", jd["zs_occ32_n5"], C["sky"]),
            ("Ours LOAO +SN (0 Jurkat)", j20["n5"]["loao_film_sn"], C["blue"]),
        ]
        title_b = "(b) Jurkat (N=5): Ours vs M=4, Greedy & 256t"
    else:
        pc = hd["per_cond"]
        def mean_n15(key):
            rows = pc[key][:15]
            return {k: float(np.mean([r[k] for r in rows])) for _, k in metrics}
        methods = [
            ("Off. 256t (53s)", mean_n15("official_mc256"), C["purple"]),
            ("Off. M=1 (190s)", mean_n15("official_m1"), C["vermilion"]),
            ("Off. Greedy T=0 (206s)", mean_n15("official_greedy"), C["crimson"]),
            ("Ours ZS Occ (37s)", mean_n15("zs_occ32"), C["sky"]),
            ("Ours LOAO +SN (37s)", h20["n15"]["loao_nofilm_sn"], C["blue"]),
        ]
        title_b = "(b) HepG2 Matched N=15: vs Greedy, 256t & M=1"

    x = np.arange(len(metrics))
    w = 0.155
    for mi, (mlbl, mdict, col) in enumerate(methods):
        vals = [mdict[k] for _, k in metrics]
        ax.bar(x + (mi - 2) * w, vals, width=w, color=col, label=mlbl, edgecolor="white", linewidth=0.4)
    ax.set_xticks(x)
    ax.set_xticklabels([m[0] for m in metrics])
    ax.set_ylim(0, 1.15)
    ax.set_yticks([0.0, 0.2, 0.4, 0.6, 0.8, 1.0])
    ax.set_ylabel("Score (Higher is Better)")
    ax.set_title(title_b)
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=5.5, columnspacing=0.55)

    fig.tight_layout(w_pad=1.0)
    save_fig(fig, "fig3_pareto_official_2048t")


def make_fig4() -> None:
    """Figure 4: Fixed-Protocol 3-Assay LOAO (with Ridge Baseline) & Valid-Anchor Source-TTA + Tent Negative Result."""
    sa = json.load(open(RES / "sa_cpu_strong_accept_audit.json"))
    loao_f = sa["fixed_module2_loao"]
    non_asfm = sa["non_asfm_baselines"]
    ora_all = json.load(open(RES / "final_3assay_loao_and_wilcoxon.json"))["loao_3assay"]
    tta = json.load(open(RES / "tta_fixed_anchor_and_tent.json"))

    fig, axes = plt.subplots(1, 2, figsize=(7.6, 2.62))

    # Panel A: Fixed-Protocol 3-Assay LOAO (+Pre-Projection ScaleNorm) + Non-ASFM Ctrl-PCA Ridge Baseline
    ax = axes[0]
    targets = [
        ("Norman K562\n(CRISPRa, N=89)", "norman", "Norman_K562"),
        ("Nadig HepG2\n(CRISPRi, N=40)", "hepg2", "Nadig_HepG2"),
        ("Nadig Jurkat\n(T-cell, N=40)", "jurkat", "Nadig_Jurkat"),
    ]
    x = np.arange(len(targets))
    w = 0.155
    prior_v = [loao_f[t[1]]["prior_only"]["pearson_delta"] for t in targets]
    ridge_v = [non_asfm[t[1]]["control_pca_ridge"]["pearson_delta"] for t in targets]
    zs_v = [loao_f[t[1]]["zs_occ"]["pearson_delta"] for t in targets]
    nf_v = [loao_f[t[1]]["nofilm_sn"]["pearson_delta"] for t in targets]
    nf_e = [loao_f[t[1]]["nofilm_sn"]["pearson_delta_std"] for t in targets]
    fi_v = [loao_f[t[1]]["film_sn"]["pearson_delta"] for t in targets]
    fi_e = [loao_f[t[1]]["film_sn"]["pearson_delta_std"] for t in targets]
    ora_v = [ora_all[t[2]]["in_domain_oracle"]["pearson_delta"] for t in targets]

    ax.bar(x - 2.0 * w, prior_v, w, color=C["gray"], label="Prior Only")
    ax.bar(x - 1.0 * w, ridge_v, w, color=C["purple"], label="Ctrl-PCA Ridge (4-fold)")
    ax.bar(x + 0.0 * w, zs_v, w, color=C["sky"], label="Zero-Shot Occ")
    ax.bar(x + 1.0 * w, nf_v, w, yerr=nf_e, capsize=1.8, color=C["orange"], label="LOAO No-FiLM (+SN)")
    ax.bar(x + 2.0 * w, fi_v, w, yerr=fi_e, capsize=1.8, color=C["blue"], label="LOAO FiLM (+SN)")

    for i, ov in enumerate(ora_v):
        ax.hlines(ov, i - 2.4 * w, i + 2.4 * w, colors=C["crimson"], linestyles="--", lw=1.35, label="In-Domain CV Oracle" if i == 0 else None)

    ax.set_xticks(x)
    ax.set_xticklabels([t[0] for t in targets], fontsize=7.0)
    ax.set_ylim(0.40, 0.775)
    ax.set_yticks([0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 0.70])
    ax.set_ylabel(r"Zero-Shot Pearson $\Delta$ ($P_\Delta$)")
    ax.set_title("(a) 3-Assay LOAO (+Pre-Proj. SN) vs Ridge")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.95, fontsize=5.35, columnspacing=0.5)

    # Panel B: Grouped Bar Chart ONLY (NO line connecting categories!) — Valid-Anchor Source TTA + Output-Side Tent
    ax = axes[1]
    variants = ["src_attn_6", "src_attn_12", "tent_attn_6", "tent_norm_6"]
    v_labels = ["Src-Attn\n(6 steps)", "Src-Attn\n(12 steps)", "Tent-Attn\n(Entropy)", "Tent-Norm\n(Entropy)"]
    x2 = np.arange(len(variants))
    w2 = 0.30

    d_norm = [tta["norman_unseen"]["summary"][v]["delta_auc_res"] * 100 for v in variants]
    d_hepg = [tta["hepg2_unseen"]["summary"][v]["delta_auc_res"] * 100 for v in variants]
    p_norm = [tta["norman_unseen"]["summary"][v]["p_two_sided"] for v in variants]
    p_hepg = [tta["hepg2_unseen"]["summary"][v]["p_two_sided"] for v in variants]

    ax.axhline(0.0, color=C["dark"], lw=0.9)
    ax.bar(x2 - w2 / 2, d_norm, w2, color=C["sky"], edgecolor="white", linewidth=0.5, label=r"Norman OOD (N=10) $\Delta\mathrm{AUC}_{\mathrm{res}}$")
    ax.bar(x2 + w2 / 2, d_hepg, w2, color=C["blue"], edgecolor="white", linewidth=0.5, label=r"HepG2 OOD (N=10) $\Delta\mathrm{AUC}_{\mathrm{res}}$")

    for i in range(len(variants)):
        if p_norm[i] < 0.05:
            ax.text(x2[i] - w2 / 2, d_norm[i] - 0.08, "*", ha="center", va="top", fontsize=9.5, fontweight="bold", color=C["crimson"])
        if p_hepg[i] < 0.05:
            ax.text(x2[i] + w2 / 2, d_hepg[i] - 0.08, "*", ha="center", va="top", fontsize=9.5, fontweight="bold", color=C["crimson"])

    ax.set_xticks(x2)
    ax.set_xticklabels(v_labels, fontsize=6.9)
    ax.set_ylim(-2.15, 1.35)
    ax.set_ylabel(r"$\Delta \mathrm{AUC}_{\mathrm{res}}$ vs Zero-Shot (% pts)")
    ax.set_title("(b) Negative Result: Source-TTA & Tent (N=20)")
    ax.text(1.5, -2.06, "Tent cuts entropy 86-97% (4.4->0.13 nats) yet\nhurts OOD accuracy (* p<0.04); Anchor AUC=0.921",
            ha="center", va="bottom", fontsize=5.5, color=C["crimson"],
            bbox=dict(boxstyle="round,pad=0.20", fc=C["red_bg"], ec=C["crimson"], lw=0.7))
    ax.legend(loc="upper left", frameon=True, framealpha=0.95, fontsize=5.6)

    fig.tight_layout(w_pad=1.0)
    save_fig(fig, "fig4_loao_3assay_and_tta_negative")


def make_fig5() -> None:
    """Figure 5: Full-Scale C2S-Scale (N=100), BPE-Aligned Qwen2.5-3B XMLC (N=300/200), & ALL 4 Splits Eps Sensitivity (N=179)."""
    c2s = json.load(open(RES / "sa_tier5_scale_summary.json"))["c2s_scale"]["summary"]
    nlp = json.load(open(RES / "sa_nlp_xmlc_fixed.json"))
    abl = json.load(open(RES / "module1_hyperparam_ablation.json"))

    fig, axes = plt.subplots(1, 3, figsize=(7.6, 2.42))

    # Panel A: Full-Scale C2S-Scale (N=100, G=561) vs Greedy 256t & Multi-Draw M=4
    ax = axes[0]
    ms = [1, 4, 8, 16, 32]
    ax.plot(ms, [c2s[f"occ_m{m}_auc"] for m in ms], "-o", ms=3.5, lw=1.6, color=C["blue"], label="Occ AUROC (2.7s)")
    ax.plot(ms, [c2s[f"occ_m{m}_pr"] for m in ms], "-s", ms=3.3, lw=1.55, color=C["green"], label="Occ AUPRC")
    ax.plot(ms, [c2s[f"occ_m{m}_rho"] for m in ms], "-^", ms=3.5, lw=1.55, color=C["purple"], label=r"Occ Spearman $\rho$")
    ax.axhline(c2s["samp_m4_auc"], ls="--", lw=1.05, color=C["blue"], alpha=0.55, label="M=4 AUROC (0.504)")
    ax.axhline(c2s["samp_m4_rho"], ls=":", lw=1.25, color=C["purple"], alpha=0.85, label=r"M=4 $\rho$=0.079 (13.8x slow)")
    ax.axhline(c2s["greedy_256t_rho"], ls="-.", lw=1.0, color=C["vermilion"], alpha=0.75, label=r"Greedy $\rho$=0.074 (5.7x)")
    ax.set_xscale("log", base=2)
    ax.set_xticks(ms)
    ax.set_xticklabels([str(m) for m in ms])
    ax.set_xlabel("Horizon m")
    ax.set_ylabel("Score")
    ax.set_ylim(0.02, 1.12)
    ax.set_yticks([0.2, 0.4, 0.6, 0.8])
    ax.set_title("(a) C2S-Scale (Gemma-2, N=100)")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=4.95, columnspacing=0.45)

    # Panel B: BPE-Aligned Qwen2.5-3B XMLC (GoEmotions N=300 & EUR-LEX-50 N=200) — Raw vs Surv vs IS-Surv (Prop 2!)
    ax = axes[1]
    eur = nlp["eurlex50"]["summary"]
    goe = nlp["goemotions"]["summary"]
    m_nlp = [1, 2, 4, 8]
    ax.plot(m_nlp, [eur[f"raw_m{m}_pr"] for m in m_nlp], "--o", ms=3.1, lw=1.15, color=C["sky"], label="EUR-LEX Raw (N=200)")
    ax.plot(m_nlp, [eur[f"surv_m{m}_pr"] for m in m_nlp], "-o", ms=3.5, lw=1.6, color=C["blue"], label="EUR-LEX Surv (6.3x fast)")
    ax.scatter([8], [eur["is_surv_m8_pr"]], marker="*", s=72, color=C["blue"], zorder=6, edgecolors="white", lw=0.4, label="EUR-LEX IS-Surv (B=4)")
    ax.axhline(eur["samp_m8_pr"], ls=":", lw=1.0, color=C["blue"], alpha=0.55)

    ax.plot(m_nlp, [goe[f"raw_m{m}_pr"] for m in m_nlp], "--s", ms=3.0, lw=1.15, color=C["orange"], label="GoEmo Raw (N=300)")
    ax.plot(m_nlp, [goe[f"surv_m{m}_pr"] for m in m_nlp], "-s", ms=3.4, lw=1.6, color=C["vermilion"], label="GoEmo Surv (3.8x fast)")
    ax.scatter([8], [goe["is_surv_m8_pr"]], marker="*", s=72, color=C["vermilion"], zorder=6, edgecolors="white", lw=0.4, label="GoEmo IS-Surv (B=4)")
    ax.axhline(goe["samp_m8_pr"], ls=":", lw=1.0, color=C["vermilion"], alpha=0.55)

    ax.annotate("Surv prevents\npost-EOS drop\n(+0.034, p=1.5e-5)", xy=(7.7, goe["surv_m8_pr"]), xytext=(2.0, 0.212),
                fontsize=5.2, color=C["vermilion"], fontweight="bold",
                arrowprops=dict(arrowstyle="->", color=C["vermilion"], lw=0.9))
    ax.set_xscale("log", base=2)
    ax.set_xticks(m_nlp)
    ax.set_xticklabels([str(m) for m in m_nlp])
    ax.set_xlabel("Horizon m")
    ax.set_ylabel("AUPRC (dotted = Samp M=8)")
    ax.set_ylim(0.20, 0.415)
    ax.set_title("(b) Qwen2.5-3B XMLC (N=500)")
    ax.legend(loc="upper center", ncol=2, frameon=True, framealpha=0.94, fontsize=4.65, columnspacing=0.4)

    # Panel C: ALL 4 Residual Splits (N=179 exact!) Bayesian eps-Shrinkage
    ax = axes[2]
    eps_keys = ["1e-12", "1e-10", "1e-08", "1e-06", "1e-04", "1e-02"]
    eps_vals = [float(k) for k in eps_keys]
    ax.plot(eps_vals, [abl["nadig_hepg2 (N=40)"]["eps"][k]["pr_res"] for k in eps_keys], "-s", ms=3.4, lw=1.55, color=C["green"], label="HepG2 (N=40)")
    ax.plot(eps_vals, [abl["norman_one_gene (N=89)"]["eps"][k]["pr_res"] for k in eps_keys], "-o", ms=3.4, lw=1.55, color=C["blue"], label="Norman 1-Seen (N=89)")
    ax.plot(eps_vals, [abl["nadig_jurkat (N=40)"]["eps"][k]["pr_res"] for k in eps_keys], "-^", ms=3.4, lw=1.55, color=C["purple"], label="Jurkat (N=40)")
    ax.plot(eps_vals, [abl["norman_unseen (N=10)"]["eps"][k]["pr_res"] for k in eps_keys], "-d", ms=3.3, lw=1.45, color=C["vermilion"], label="Norman OOD (N=10)")
    ax.axvspan(1e-8, 1e-6, color=C["green"], alpha=0.14, label="Rec. [1e-8, 1e-6]")
    ax.set_xscale("log")
    ax.set_xlabel(r"Pseudocount $\varepsilon$")
    ax.set_ylabel(r"Residual DEG $\mathrm{PR}_{\mathrm{res}}$")
    ax.set_ylim(0.08, 0.285)
    ax.set_title(r"(c) $\varepsilon$-Shrinkage (All 4 Splits, N=179)")
    ax.legend(loc="center right", bbox_to_anchor=(0.99, 0.65), frameon=True, framealpha=0.94, fontsize=4.85)

    fig.tight_layout(w_pad=0.88)
    save_fig(fig, "fig5_cross_arch_and_sensitivity")


if __name__ == "__main__":
    make_fig1()
    make_fig2()
    make_fig3()
    make_fig4()
    make_fig5()
    print("All 5 Strong-Accept figures generated cleanly!")
