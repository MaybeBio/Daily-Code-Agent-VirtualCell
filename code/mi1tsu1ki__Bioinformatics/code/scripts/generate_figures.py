"""Generate 7 publication-grade bioinformatics figures from locally measured experiment_summary.json."""

from __future__ import annotations

import json
import sys
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.paths import configure_local_caches

configure_local_caches()

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import torch
from sklearn.decomposition import PCA

from scbridge_fm.data import align_matrix_to_vocab, load_normalized_h5ad
from scbridge_fm.hardware import detect_hardware
from scbridge_fm.pipeline import load_checkpoint
from scbridge_fm.train import predict_embeddings_and_logits

# Configure clean Chinese + academic typography (includes macOS face-0 CJK fonts)
plt.rcParams["font.sans-serif"] = [
    "Microsoft YaHei",
    "SimHei",
    "Hiragino Sans GB",
    "PingFang HK",
    "PingFang SC",
    "Heiti TC",
    "STHeiti",
    "Songti SC",
    "Arial Unicode MS",
    "DejaVu Sans",
]
plt.rcParams["axes.unicode_minus"] = False
plt.rcParams["figure.dpi"] = 300
plt.rcParams["savefig.dpi"] = 300
plt.rcParams["axes.spines.top"] = False
plt.rcParams["axes.spines.right"] = False

TEAL = "#0f766e"
EMERALD = "#10b981"
BLUE = "#2563eb"
VIOLET = "#7c3aed"
AMBER = "#d97706"
SLATE = "#64748b"
RED = "#dc2626"


def fig1_cross_platform_benchmarks(summary: dict[str, Any], out_dir: Path) -> None:
    bench = summary.get("cross_platform_benchmarks", {})
    organs = [k for k in ("hpancreas", "myeloid", "ms") if k in bench]
    if not organs:
        return

    organ_labels = {
        "hpancreas": "Human Pancreas\n(跨平台胰腺)",
        "myeloid": "Pan-Cancer Myeloid\n(跨癌种髓系免疫)",
        "ms": "Multiple Sclerosis\n(健康→病变脑图谱)",
    }
    methods = [
        ("PCA+kNN (Scanpy-style)", "PCA+kNN", "#94a3b8"),
        ("Logistic Regression", "LogReg", "#60a5fa"),
        ("Linear SVM", "Linear SVM", "#818cf8"),
        ("Deep MLP", "Deep MLP", "#f59e0b"),
        ("scBridge-FM (Scratch)", "scBridge (Scratch)", "#14b8a6"),
        ("scBridge-FM (Pan-Organ Base)", "scBridge-FM (Full)", "#0f766e"),
    ]

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.2))
    x = np.arange(len(organs))
    width = 0.13

    for ax, metric_key, title in [
        (axes[0], "macro_f1", "(a) 跨平台/跨队列注释 Macro-F1 对比"),
        (axes[1], "rare_recall", "(b) 稀有细胞亚群平均召回率 (Rare Recall) 对比"),
    ]:
        for idx, (m_key, short, color) in enumerate(methods):
            vals = [bench[o].get(m_key, {}).get(metric_key, 0.0) * 100.0 for o in organs]
            offset = (idx - (len(methods) - 1) / 2.0) * width
            bars = ax.bar(x + offset, vals, width=width * 0.92, label=short, color=color, edgecolor="white", linewidth=0.5)
            if idx == len(methods) - 1:
                for b, v in zip(bars, vals):
                    ax.text(b.get_x() + b.get_width() / 2, v + 0.8, f"{v:.1f}", ha="center", va="bottom", fontsize=7.5, fontweight="bold", color=TEAL)
        ax.set_xticks(x)
        ax.set_xticklabels([organ_labels[o] for o in organs], fontsize=9.5)
        ax.set_ylabel("得分 (%)", fontsize=10)
        ax.set_ylim(0, 106)
        ax.set_title(title, fontsize=11, fontweight="bold", pad=10)
        ax.grid(axis="y", linestyle="--", alpha=0.35)

    handles, labels = axes[0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=6, frameon=False, fontsize=8.8, bbox_to_anchor=(0.5, -0.02))
    fig.tight_layout(rect=(0, 0.06, 1, 1))
    fig.savefig(out_dir / "fig1_cross_platform_benchmarks.png", bbox_inches="tight")
    plt.close(fig)


def fig2_ablation_and_scaling(summary: dict[str, Any], out_dir: Path) -> None:
    ab = summary.get("ablations_hpancreas", {})
    sc = summary.get("scaling_law_hpancreas", {})
    if not ab:
        return

    fig, axes = plt.subplots(1, 2, figsize=(14.0, 5.8), gridspec_kw={"width_ratios": [1.35, 1.0]})

    # Left: Horizontal ablation bar chart
    items = sorted(ab.items(), key=lambda kv: kv[1].get("macro_f1", 0.0))
    names = [k for k, _ in items]
    f1s = [v.get("macro_f1", 0.0) * 100.0 for _, v in items]
    colors = [TEAL if "Full (" in n else (AMBER if "LoRA" in n else "#64748b") for n in names]

    y = np.arange(len(names))
    bars = axes[0].barh(y, f1s, color=colors, height=0.68)
    axes[0].set_yticks(y)
    axes[0].set_yticklabels(names, fontsize=8.3)
    axes[0].set_xlabel("Human Pancreas 测试集 Macro-F1 (%)", fontsize=9.5)
    axes[0].set_title("(a) 预训练、生物先验、域对齐与微调策略系统消融", fontsize=10.5, fontweight="bold")
    axes[0].set_xlim(max(0, min(f1s) - 8), min(102, max(f1s) + 5))
    axes[0].grid(axis="x", linestyle="--", alpha=0.35)
    for b, v in zip(bars, f1s):
        axes[0].text(v + 0.35, b.get_y() + b.get_height() / 2, f"{v:.2f}%", va="center", fontsize=8)

    # Right: Scaling Law on RTX 4060 (Light 512 -> Base 1024 -> Large 2048)
    tiers = [("light_512", "Light\n(512基因, 4L)"), ("base_1024", "Base\n(1024基因, 6L)"), ("large_2048", "Large\n(2048基因, 8L)")]
    valid_tiers = [(k, lbl) for k, lbl in tiers if k in sc]
    if valid_tiers:
        tx = np.arange(len(valid_tiers))
        tf1 = [sc[k]["macro_f1"] * 100.0 for k, _ in valid_tiers]
        trare = [sc[k]["rare_recall"] * 100.0 for k, _ in valid_tiers]
        pre_map = {"light_512": "pan_organ_light", "base_1024": "pan_organ_base_full", "large_2048": "pan_organ_large"}
        tvram = [summary.get("pretraining", {}).get(pre_map[k], {}).get("peak_vram_gb", sc[k].get("peak_vram_gb", 0.0)) for k, _ in valid_tiers]

        ax2 = axes[1]
        l1 = ax2.plot(tx, tf1, marker="o", linewidth=2.3, color=TEAL, label="Macro-F1 (%)")
        l2 = ax2.plot(tx, trare, marker="s", linewidth=2.0, linestyle="--", color=VIOLET, label="稀有细胞 Recall (%)")
        for i, (f1v, rv) in enumerate(zip(tf1, trare)):
            if i == 1:
                y_off, va_align = 8, "bottom"
            else:
                y_off, va_align = -14, "top"
            ax2.annotate(
                f"{f1v:.1f}%",
                (i, f1v),
                textcoords="offset points",
                xytext=(0, y_off),
                ha="center",
                va=va_align,
                fontsize=8.5,
                color=TEAL,
                fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.15", fc="white", ec="none", alpha=0.86),
            )
        ax2.set_xticks(tx)
        ax2.set_xticklabels([lbl for _, lbl in valid_tiers], fontsize=9)
        ax2.set_ylabel("跨平台注释指标 (%)", fontsize=9.5)
        ax2.set_ylim(66, 98.5)
        ax2.set_title("(b) 模型与基因词表规模缩放律 (RTX 4060 8GB)", fontsize=10.5, fontweight="bold")
        ax2.grid(axis="y", linestyle="--", alpha=0.35)

        ax2r = ax2.twinx()
        ax2r.spines["top"].set_visible(False)
        b3 = ax2r.bar(tx, tvram, width=0.32, alpha=0.22, color=AMBER, label="预训练峰值显存 (GB)")
        ax2r.set_ylabel("峰值 VRAM (GB)", fontsize=9.5, color=AMBER)
        ax2r.set_ylim(0, 9.0)
        ax2r.axhline(8.0, color=RED, linestyle=":", linewidth=1.1, alpha=0.75)
        ax2r.text(len(valid_tiers) - 1.05, 8.2, "RTX 4060 8GB 上限", color=RED, fontsize=7.8, ha="right")

        lines = l1 + l2 + [b3]
        ax2.legend(lines, [l.get_label() for l in lines], loc="lower center", fontsize=8, frameon=True, framealpha=0.92)

    fig.tight_layout()
    fig.savefig(out_dir / "fig2_ablation_and_scaling.png", bbox_inches="tight")
    plt.close(fig)


def fig3_few_shot_and_pretrain_curves(summary: dict[str, Any], out_dir: Path) -> None:
    pre = summary.get("pretraining", {})
    fs = summary.get("few_shot_hpancreas", {})

    fig, axes = plt.subplots(1, 2, figsize=(13.2, 4.9))

    # Left: Stage-1 Masked Gene Imputation PCC curves
    curve_specs = [
        ("pan_organ_large", "Pan-Organ Large (2048)", TEAL, "-"),
        ("pan_organ_base_full", "Pan-Organ Base (1024)", BLUE, "-"),
        ("pan_organ_light", "Pan-Organ Light (512)", EMERALD, "--"),
        ("single_organ_base", "Single-Organ Base (1024)", AMBER, ":"),
    ]
    for key, lbl, col, ls in curve_specs:
        hist = pre.get(key, {}).get("history", [])
        if hist:
            eps = [h["epoch"] for h in hist]
            pccs = [h["val_imputation_pcc"] for h in hist]
            axes[0].plot(eps, pccs, marker="o", markersize=4, linewidth=2.0, color=col, linestyle=ls, label=lbl)
    axes[0].set_xlabel("自监督预训练 Epoch", fontsize=9.5)
    axes[0].set_ylabel("留出基因表达补全 Pearson r", fontsize=9.5)
    axes[0].set_title("(a) Stage-1 掩码基因重建收敛曲线", fontsize=10.5, fontweight="bold")
    axes[0].grid(linestyle="--", alpha=0.35)
    axes[0].legend(fontsize=8.3, frameon=True)

    # Right: Few-Shot Label Efficiency Curve
    order = ["1pct", "5pct", "10pct", "25pct", "100pct"]
    valid = [k for k in order if k in fs]
    if valid:
        xs = np.arange(len(valid))
        scr = [fs[k]["scratch"]["macro_f1"] * 100.0 for k in valid]
        ptr = [fs[k]["pretrained"]["macro_f1"] * 100.0 for k in valid]
        axes[1].plot(xs, scr, marker="s", linewidth=2.0, linestyle="--", color=SLATE, label="无预训练 (From Scratch)")
        axes[1].plot(xs, ptr, marker="o", linewidth=2.4, color=TEAL, label="泛器官自监督预训练 (scBridge-FM)")
        axes[1].fill_between(xs, scr, ptr, where=np.array(ptr) >= np.array(scr), color=EMERALD, alpha=0.14)
        offsets = [(-10, 9), (-14, 8), (-6, 8), (0, 8), (0, 8)]
        for i, (sv, pv) in enumerate(zip(scr, ptr)):
            ox, oy = offsets[i] if i < len(offsets) else (0, 8)
            axes[1].annotate(
                f"+{pv - sv:.1f}%",
                (i, max(sv, pv)),
                textcoords="offset points",
                xytext=(ox, oy),
                ha="center",
                fontsize=8.2,
                color=TEAL,
                fontweight="bold",
                bbox=dict(boxstyle="round,pad=0.14", fc="white", ec="none", alpha=0.85),
            )
        axes[1].set_xlim(-0.35, len(valid) - 0.65)
        axes[1].set_ylim(10, 99)
        axes[1].set_xticks(xs)
        axes[1].set_xticklabels([k.replace("pct", "%") for k in valid], fontsize=9.5)
        axes[1].set_xlabel("带标注训练细胞比例", fontsize=9.5)
        axes[1].set_ylabel("跨平台测试集 Macro-F1 (%)", fontsize=9.5)
        axes[1].set_title("(b) 少样本标签效率曲线 (Few-Shot Transfer)", fontsize=10.5, fontweight="bold")
        axes[1].grid(linestyle="--", alpha=0.35)
        axes[1].legend(fontsize=8.5, frameon=True)

    fig.tight_layout()
    fig.savefig(out_dir / "fig3_few_shot_and_pretrain_curves.png", bbox_inches="tight")
    plt.close(fig)


def fig4_umap_alignment(summary: dict[str, Any], paths, out_dir: Path) -> None:
    ckpt = paths.checkpoints / "scbridge_hpancreas_base.pt"
    p_tr = paths.data_raw / "hpancreas" / "demo_train.h5ad"
    p_te = paths.data_raw / "hpancreas" / "demo_test.h5ad"
    if not (ckpt.exists() and p_tr.exists() and p_te.exists()):
        print(
            "[INFO] Skipping fig4_umap_alignment_hpancreas.png regeneration "
            "(requires scbridge_hpancreas_base.pt + data/raw/hpancreas/{demo_train,demo_test}.h5ad; "
            "existing figure preserved if present)."
        )
        return

    hw = detect_hardware()
    device = torch.device(hw.device)
    model, meta = load_checkpoint(ckpt, device)
    vocab = meta["gene_vocab"]

    m_tr, g_tr, ct_tr, _ = load_normalized_h5ad(p_tr)
    m_te, g_te, ct_te, _ = load_normalized_h5ad(p_te)

    rng = np.random.default_rng(42)
    idx_tr = rng.choice(m_tr.shape[0], size=min(1200, m_tr.shape[0]), replace=False)
    idx_te = rng.choice(m_te.shape[0], size=min(1200, m_te.shape[0]), replace=False)

    x_tr = align_matrix_to_vocab(m_tr[idx_tr], g_tr, vocab)
    x_te = align_matrix_to_vocab(m_te[idx_te], g_te, vocab)
    x_all = np.concatenate([x_tr, x_te], axis=0)
    ct_all = np.concatenate([ct_tr[idx_tr], ct_te[idx_te]])
    dom_all = np.array(["Source Ref (训练平台)"] * len(x_tr) + ["Target Query (未见平台)"] * len(x_te))

    z_all, _, _ = predict_embeddings_and_logits(model, x_all, device=device, batch_size=64)

    import umap

    raw_2d = umap.UMAP(n_neighbors=15, min_dist=0.35, metric="cosine", random_state=42).fit_transform(
        PCA(n_components=30, random_state=42).fit_transform(x_all)
    )
    lat_2d = umap.UMAP(n_neighbors=15, min_dist=0.35, metric="cosine", random_state=42).fit_transform(z_all)

    fig, axes = plt.subplots(2, 2, figsize=(13.2, 10.2))
    uniq_ct = sorted(set(ct_all.tolist()))
    cmap_ct = plt.get_cmap("tab20")

    for row, (coords, prefix) in enumerate([(raw_2d, "校正前 (Raw PCA+UMAP)"), (lat_2d, "校正后 (scBridge-FM Latent UMAP)")]):
        # Left: color by cell type
        ax_l = axes[row, 0]
        for i, ct in enumerate(uniq_ct):
            mask = ct_all == ct
            ax_l.scatter(coords[mask, 0], coords[mask, 1], s=5, alpha=0.72, color=cmap_ct(i % 20), label=ct)
        ax_l.set_title(f"{prefix} · 按细胞类型着色", fontsize=10.5, fontweight="bold")
        ax_l.set_xticks([]); ax_l.set_yticks([])

        # Right: color by platform domain
        ax_r = axes[row, 1]
        for dom, col in [("Source Ref (训练平台)", BLUE), ("Target Query (未见平台)", AMBER)]:
            mask = dom_all == dom
            ax_r.scatter(coords[mask, 0], coords[mask, 1], s=5, alpha=0.52, color=col, label=dom)
        ax_r.set_title(f"{prefix} · 按测序平台域着色", fontsize=10.5, fontweight="bold")
        ax_r.set_xticks([]); ax_r.set_yticks([])
        ax_r.legend(markerscale=3.0, fontsize=8.5, frameon=True, loc="upper right")

    handles, labels = axes[0, 0].get_legend_handles_labels()
    fig.legend(handles, labels, loc="lower center", ncol=7, markerscale=2.5, frameon=False, fontsize=8.2, bbox_to_anchor=(0.5, -0.01))
    fig.tight_layout(rect=(0, 0.05, 1, 1))
    fig.savefig(out_dir / "fig4_umap_alignment_hpancreas.png", bbox_inches="tight")
    plt.close(fig)


def fig5_marker_attribution_and_dotplot(summary: dict[str, Any], paths, out_dir: Path) -> None:
    attr = summary.get("marker_attribution", {})
    if not attr:
        return

    fig, axes = plt.subplots(1, 2, figsize=(13.8, 5.2), gridspec_kw={"width_ratios": [1.0, 1.45]})

    # Left: Quantitative Marker Hit Rate@10 across 3 models
    m_names = ["Deep MLP\n(Input×Grad)", "scBridge-FM\n(Scratch)", "scBridge-FM\n(Pan-Organ Full)"]
    m_vals = [
        attr.get("deep_mlp", {}).get("mean_marker_hit_rate", 0.0) * 100.0,
        attr.get("scbridge_scratch", {}).get("mean_marker_hit_rate", 0.0) * 100.0,
        attr.get("scbridge_full", {}).get("mean_marker_hit_rate", 0.0) * 100.0,
    ]
    bars = axes[0].bar(m_names, m_vals, color=[SLATE, BLUE, TEAL], width=0.52)
    for b, v in zip(bars, m_vals):
        axes[0].text(b.get_x() + b.get_width() / 2, v + 1.0, f"{v:.1f}%", ha="center", va="bottom", fontweight="bold", fontsize=9.5)
    axes[0].set_ylabel("经典标志基因平均命中率 Hit@10 (%)", fontsize=9.5)
    axes[0].set_ylim(0, max(m_vals + [40]) * 1.25)
    axes[0].set_title("(a) 归因驱动基因对经典 Marker 命中率对比", fontsize=10.5, fontweight="bold")
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)

    # Right: Classic Single-Cell DotPlot on Human Pancreas test set (fallback to bundled stratified demo slice)
    p_te = paths.data_raw / "hpancreas" / "demo_test.h5ad"
    if not p_te.exists():
        p_te = paths.data_demo / "hpancreas_demo.h5ad"
    if not p_te.exists():
        plt.close(fig)
        return
    if p_te.exists():
        mat, genes, ct, _ = load_normalized_h5ad(p_te)
        g_map = {g: i for i, g in enumerate(genes)}
        show_ct = [c for c in ["beta", "alpha", "delta", "PP", "acinar", "ductal", "PSC", "endothelial", "epsilon", "mast"] if c in set(ct.tolist())]
        show_genes = [g for g in ["INS", "IAPP", "GCG", "TTR", "SST", "PPY", "PRSS1", "CPA1", "KRT19", "SPP1", "COL1A1", "PLVAP", "GHRL", "TPSAB1"] if g in g_map]

        xs, ys, sizes, cols = [], [], [], []
        for yi, c in enumerate(show_ct):
            sub = mat[ct == c]
            for xi, g in enumerate(show_genes):
                vals = sub[:, g_map[g]].toarray().ravel()
                pct = float((vals > 0).mean())
                mean_e = float(vals.mean())
                xs.append(xi); ys.append(yi); sizes.append(max(pct * 220, 6)); cols.append(mean_e)

        sc = axes[1].scatter(xs, ys, s=sizes, c=cols, cmap="viridis", edgecolors="#1e293b", linewidths=0.4)
        axes[1].set_xticks(range(len(show_genes)))
        axes[1].set_xticklabels(show_genes, rotation=42, ha="right", fontsize=8.5, fontweight="bold")
        axes[1].set_yticks(range(len(show_ct)))
        axes[1].set_yticklabels(show_ct, fontsize=9)
        axes[1].set_title("(b) 胰腺各细胞亚群 Top 经典标志基因表达点图 (DotPlot)", fontsize=10.5, fontweight="bold")
        cbar = fig.colorbar(sc, ax=axes[1], fraction=0.04, pad=0.02)
        cbar.set_label("平均 log1p 表达量", fontsize=8.5)

    fig.tight_layout()
    fig.savefig(out_dir / "fig5_marker_attribution_and_dotplot.png", bbox_inches="tight")
    plt.close(fig)


def fig6_in_silico_knockout(summary: dict[str, Any], out_dir: Path) -> None:
    ko = summary.get("in_silico_knockout", {})
    cts = [c for c in ("beta", "alpha", "acinar") if c in ko]
    if not cts:
        return

    fig, axes = plt.subplots(1, 2, figsize=(13.5, 5.0))

    # Left: Canonical Marker vs Random Control knockout shift comparison
    x = np.arange(len(cts))
    w = 0.34
    m_vals = [ko[c]["mean_marker_shift"] for c in cts]
    c_vals = [ko[c]["mean_control_shift"] for c in cts]
    b1 = axes[0].bar(x - w / 2, m_vals, width=w, color=TEAL, label="经典细胞标志基因敲除")
    b2 = axes[0].bar(x + w / 2, c_vals, width=w, color=SLATE, label="随机非标志对照基因敲除 (n=25)")
    for i, c in enumerate(cts):
        fe = ko[c]["fold_enrichment"]
        pv = ko[c]["p_value"]
        top_y = max(m_vals[i], c_vals[i])
        axes[0].text(i, top_y * 1.07, f"{fe:.1f}x\n(p={pv:.1e})", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=RED)
    axes[0].set_xticks(x)
    axes[0].set_xticklabels([f"{c} 细胞" for c in cts], fontsize=9.5)
    axes[0].set_ylabel("潜空间平均状态漂移 Δz", fontsize=9.5)
    axes[0].set_ylim(0, max(m_vals + c_vals) * 1.32)
    axes[0].set_title("(a) 虚拟敲除验证：经典 Marker vs 随机对照基因", fontsize=10.5, fontweight="bold")
    axes[0].grid(axis="y", linestyle="--", alpha=0.35)
    axes[0].legend(fontsize=8.5, frameon=True)

    # Right: Combinatorial Double-Gene Knockout Synergy
    syn_cts = [c for c in cts if ko[c].get("double_gene_synergy")]
    if syn_cts:
        sx = np.arange(len(syn_cts))
        sw = 0.24
        sa = [ko[c]["double_gene_synergy"]["shift_a"] for c in syn_cts]
        sb = [ko[c]["double_gene_synergy"]["shift_b"] for c in syn_cts]
        sab = [ko[c]["double_gene_synergy"]["shift_ab"] for c in syn_cts]
        axes[1].bar(sx - sw, sa, width=sw, color="#38bdf8", label="单敲 Gene A")
        axes[1].bar(sx, sb, width=sw, color="#818cf8", label="单敲 Gene B")
        bars_ab = axes[1].bar(sx + sw, sab, width=sw, color=RED, label="双基因协同敲除 (A+B)")
        for b, v in zip(bars_ab, sab):
            axes[1].text(b.get_x() + b.get_width() / 2, v + max(sab) * 0.02, f"{v:.3f}", ha="center", va="bottom", fontsize=8.2, fontweight="bold", color=RED)
        lbls = [
            f"{c}\n({ko[c]['double_gene_synergy']['gene_a']}+{ko[c]['double_gene_synergy']['gene_b']})"
            for c in syn_cts
        ]
        axes[1].set_xticks(sx)
        axes[1].set_xticklabels(lbls, fontsize=9)
        axes[1].set_ylabel("潜空间状态漂移 Δz", fontsize=9.5)
        axes[1].set_ylim(0, max(sab) * 1.25)
        axes[1].set_title("(b) 单基因与双基因协同虚拟敲除漂移效应对比", fontsize=10.5, fontweight="bold")
        axes[1].grid(axis="y", linestyle="--", alpha=0.35)
        axes[1].legend(fontsize=8.5, frameon=True)

    fig.tight_layout()
    fig.savefig(out_dir / "fig6_in_silico_knockout_and_synergy.png", bbox_inches="tight")
    plt.close(fig)


def fig7_openset_and_gptcelltype(summary: dict[str, Any], out_dir: Path) -> None:
    oset = summary.get("open_set_discovery", {}).get("hpancreas_holdout_delta", {})
    gpt = summary.get("gptcelltype_32b", {})

    fig, axes = plt.subplots(1, 2, figsize=(13.6, 5.0))

    # Left: Open-Set Held-Out 'delta' Top-10 Wilcoxon DEGs
    degs = oset.get("top_degs", [])[:10]
    if degs:
        genes = [d["gene"] for d in degs][::-1]
        lfcs = [d["logfc"] for d in degs][::-1]
        canon = {"SST", "RBP4", "HHEX", "LEPR", "PRG4", "BCHE", "SEC11C", "PCSK1", "SERPINA1"}
        cols = [TEAL if g in canon else "#94a3b8" for g in genes]
        bars = axes[0].barh(genes, lfcs, color=cols, height=0.65)
        for b, v in zip(bars, lfcs):
            axes[0].text(v + 0.05, b.get_y() + b.get_height() / 2, f"{v:.2f}", va="center", fontsize=8.3)
        axes[0].set_xlabel("差异表达对数倍变化 (logFC vs. 已知细胞背景)", fontsize=9.2)
        axes[0].set_title(
            f"(a) 开放集未见亚群 (留出 delta) 检出与 DEG 挖掘\n"
            f"AUROC={oset.get('auroc_combined', 0):.4f} · AUPRC={oset.get('auprc_combined', 0):.4f}",
            fontsize=10.2,
            fontweight="bold",
        )
        axes[0].grid(axis="x", linestyle="--", alpha=0.35)

    # Right: GPTCelltype 32B Zero-Shot Naming Accuracy (MLP genes vs scBridge-FM genes)
    engines = [("离线 Marker 知识库", gpt.get("offline_kb_baseline", {}))]
    for m_name, m_data in gpt.get("ollama_32b_results", {}).items():
        engines.append((m_name, m_data))

    if len(engines) >= 1 and engines[0][1]:
        ex = np.arange(len(engines))
        ew = 0.34
        mlp_acc = [e[1].get("mlp_genes", {}).get("accuracy", 0.0) * 100.0 for e in engines]
        sc_acc = [e[1].get("scbridge_genes", {}).get("accuracy", 0.0) * 100.0 for e in engines]

        b1 = axes[1].bar(ex - ew / 2, mlp_acc, width=ew, color=SLATE, label="输入 Deep MLP Top-10 归因基因")
        b2 = axes[1].bar(ex + ew / 2, sc_acc, width=ew, color=VIOLET, label="输入 scBridge-FM Top-10 归因基因")
        for bars_g in (b1, b2):
            for b in bars_g:
                h = b.get_height()
                axes[1].text(b.get_x() + b.get_width() / 2, h + 1.2, f"{h:.1f}%", ha="center", va="bottom", fontsize=8.8, fontweight="bold")
        axes[1].set_xticks(ex)
        axes[1].set_xticklabels([e[0] for e in engines], fontsize=9.2)
        axes[1].set_ylabel("零样本细胞类型命名准确率 (%)", fontsize=9.5)
        axes[1].set_ylim(0, 114)
        axes[1].set_title("(b) 本地 32B 模型 GPTCelltype 零样本基因命名评测", fontsize=10.2, fontweight="bold")
        axes[1].grid(axis="y", linestyle="--", alpha=0.35)
        axes[1].legend(fontsize=8.5, frameon=True)

    fig.tight_layout()
    fig.savefig(out_dir / "fig7_openset_and_gptcelltype_32b.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    paths = configure_local_caches()
    summary_path = paths.outputs_summary / "experiment_summary.json"
    if not summary_path.exists():
        raise FileNotFoundError(f"Missing {summary_path}. Run scripts/run_experiments.py first.")
    summary = json.loads(summary_path.read_text(encoding="utf-8"))
    out_dir = paths.outputs_figures
    out_dir.mkdir(parents=True, exist_ok=True)

    print("Generating 7 publication-grade bioinformatics figures...")
    fig1_cross_platform_benchmarks(summary, out_dir)
    fig2_ablation_and_scaling(summary, out_dir)
    fig3_few_shot_and_pretrain_curves(summary, out_dir)
    fig4_umap_alignment(summary, paths, out_dir)
    fig5_marker_attribution_and_dotplot(summary, paths, out_dir)
    fig6_in_silico_knockout(summary, out_dir)
    fig7_openset_and_gptcelltype(summary, out_dir)
    print(f"All figures saved -> {out_dir}")


if __name__ == "__main__":
    main()
