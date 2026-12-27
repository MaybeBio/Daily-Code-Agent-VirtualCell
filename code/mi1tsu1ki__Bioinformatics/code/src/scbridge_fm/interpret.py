"""Biological interpretability: Integrated Gradients marker attribution, In-Silico Knockout, and Open-Set Discovery."""

from __future__ import annotations

from typing import Any

import numpy as np
import scipy.stats as stats
import torch
import torch.nn as nn
import torch.nn.functional as F
from sklearn.metrics import average_precision_score, roc_auc_score, silhouette_score
from sklearn.neighbors import NearestNeighbors

from scbridge_fm.hardware import amp_context
from scbridge_fm.markers import compute_marker_hit_rate, get_canonical_markers
from scbridge_fm.model import ScBridgeFM


def compute_integrated_gradients_scbridge(
    model: ScBridgeFM,
    expr_batch: np.ndarray,
    target_class: int,
    device: torch.device,
    steps: int = 12,
    batch_size: int = 32,
) -> tuple[np.ndarray, np.ndarray]:
    """Compute per-gene Integrated Gradients attribution and CLS attention for a cell group."""
    model.eval()
    n_cells, n_genes = expr_batch.shape
    ig_accum = np.zeros(n_genes, dtype=np.float64)
    attn_accum = np.zeros(n_genes, dtype=np.float64)

    alphas = np.linspace(1.0 / steps, 1.0, steps, dtype=np.float32)

    for start in range(0, n_cells, batch_size):
        sub = torch.from_numpy(expr_batch[start : start + batch_size]).to(device=device, dtype=torch.float32)
        grad_sum = torch.zeros_like(sub)

        for alpha in alphas:
            scaled = (sub * float(alpha)).detach().requires_grad_(True)
            out = model.forward_classify(scaled, return_cls_attn=False)
            logits = out["logits"]
            score = logits[:, target_class].sum()
            grads = torch.autograd.grad(score, scaled, retain_graph=False)[0]
            grad_sum = grad_sum + grads.detach()

        ig = (sub * (grad_sum / steps)).clamp(min=0.0)
        ig_accum += ig.sum(dim=0).cpu().numpy()

        with torch.no_grad():
            out_a = model.forward_classify(sub, return_cls_attn=True)
            if out_a["cls_attn"] is not None:
                attn_accum += out_a["cls_attn"].sum(dim=0).cpu().numpy()

    ig_mean = (ig_accum / max(n_cells, 1)).astype(np.float32)
    attn_mean = (attn_accum / max(n_cells, 1)).astype(np.float32)
    return ig_mean, attn_mean


def compute_input_grad_mlp(
    mlp: nn.Module,
    expr_batch: np.ndarray,
    target_class: int,
    device: torch.device,
) -> np.ndarray:
    """Input x Gradient gene attribution for baseline MLP (for quantitative Marker Hit Rate comparison)."""
    mlp.eval()
    x = torch.from_numpy(expr_batch).to(device=device, dtype=torch.float32).requires_grad_(True)
    logits, _ = mlp(x)
    score = logits[:, target_class].sum()
    grads = torch.autograd.grad(score, x)[0]
    attr = (x * grads).clamp(min=0.0).mean(dim=0).detach().cpu().numpy()
    return attr.astype(np.float32)


def evaluate_marker_attribution_suite(
    model: ScBridgeFM,
    x_test: np.ndarray,
    y_test: np.ndarray,
    gene_vocab: list[str],
    class_names: list[str],
    device: torch.device,
    max_cells_per_class: int = 48,
    top_k: int = 10,
    steps: int = 10,
) -> dict[str, Any]:
    """Extract Top-15 attributed driver genes per class and validate Marker Hit Rate@K."""
    per_class: dict[str, Any] = {}
    hit_rates: list[float] = []
    hit_any_list: list[float] = []
    precisions: list[float] = []

    for cid, cname in enumerate(class_names):
        idx = np.where(y_test == cid)[0]
        if len(idx) == 0:
            continue
        sub = x_test[idx[:max_cells_per_class]]
        ig, attn = compute_integrated_gradients_scbridge(
            model, sub, target_class=cid, device=device, steps=steps, batch_size=24
        )
        # Blend normalized IG (biological directional gradient) + CLS attention
        ig_n = ig / (ig.max() + 1e-8)
        at_n = attn / (attn.max() + 1e-8)
        combined = 0.75 * ig_n + 0.25 * at_n

        order = np.argsort(combined)[::-1]
        top_genes = [gene_vocab[i] for i in order[:15]]
        top_scores = [round(float(combined[i]), 4) for i in order[:15]]
        hit = compute_marker_hit_rate(top_genes, cname, top_k=top_k)

        per_class[cname] = {
            "n_cells_evaluated": int(len(sub)),
            "top_genes": [
                {
                    "gene": g,
                    "score": s,
                    "is_canonical": g.upper() in {m.upper() for m in get_canonical_markers(cname)},
                }
                for g, s in zip(top_genes, top_scores)
            ],
            "marker_validation": hit,
        }
        if hit["canonical_count"] > 0:
            hit_rates.append(float(hit["hit_rate"]))
            hit_any_list.append(1.0 if hit["hit_any"] else 0.0)
            precisions.append(float(hit["precision_at_k"]))

    return {
        "top_k": top_k,
        "mean_marker_hit_rate": round(float(np.mean(hit_rates)), 4) if hit_rates else 0.0,
        "any_marker_hit_ratio": round(float(np.mean(hit_any_list)), 4) if hit_any_list else 0.0,
        "mean_precision_at_k": round(float(np.mean(precisions)), 4) if precisions else 0.0,
        "evaluated_classes_with_kb": len(hit_rates),
        "per_class": per_class,
    }


@torch.no_grad()
def run_in_silico_knockout(
    model: ScBridgeFM,
    x_cells: np.ndarray,
    gene_vocab: list[str],
    knockout_genes: list[str],
    target_class_idx: int,
    device: torch.device,
    ref_embeddings: np.ndarray | None = None,
    ref_umap: np.ndarray | None = None,
    batch_size: int = 64,
) -> dict[str, Any]:
    """Perform single- or combinatorial multi-gene in-silico knockout and project latent drift to UMAP."""
    model.eval()
    gene_map = {g.upper(): i for i, g in enumerate(gene_vocab)}
    cleaned_req = [g.strip() for g in knockout_genes if g and g.strip()]
    ko_indices: list[int] = []
    ko_valid_names: list[str] = []
    missing_genes: list[str] = []
    seen: set[str] = set()
    for g in cleaned_req:
        up = g.upper()
        if up in seen:
            continue
        seen.add(up)
        if up in gene_map:
            idx = gene_map[up]
            ko_indices.append(idx)
            ko_valid_names.append(gene_vocab[idx])
        else:
            missing_genes.append(g)
    if not ko_indices:
        raise ValueError(
            f"请求敲除的基因 {cleaned_req} 均不在当前模型词表（{len(gene_vocab)} 基因）中，"
            "请切换至 Base/Large 档位或输入词表内基因。"
        )

    x_wt = np.ascontiguousarray(x_cells, dtype=np.float32)
    x_ko = x_wt.copy()
    x_ko[:, ko_indices] = 0.0

    def _infer(arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
        embs, probs, recons = [], [], []
        for s in range(0, len(arr), batch_size):
            xb = torch.from_numpy(arr[s : s + batch_size]).to(device)
            with amp_context(device, enabled=True):
                out = model.forward_classify(xb, return_recon=True)
            z = F.normalize(out["cell_emb"].float(), dim=-1).cpu().numpy()
            p = F.softmax(out["logits"].float(), dim=-1).cpu().numpy()
            r = out["recon_expr"].float().cpu().numpy()
            embs.append(z)
            probs.append(p)
            recons.append(r)
        return np.concatenate(embs, axis=0), np.concatenate(probs, axis=0), np.concatenate(recons, axis=0)

    z_wt, p_wt, r_wt = _infer(x_wt)
    z_ko, p_ko, r_ko = _infer(x_ko)

    shifts = np.linalg.norm(z_ko - z_wt, axis=1)
    prob_wt = p_wt[:, target_class_idx]
    prob_ko = p_ko[:, target_class_idx]
    prob_delta = prob_ko - prob_wt

    # Co-regulated downstream gene shifts (excluding the knocked-out genes themselves)
    recon_delta = (r_ko - r_wt).mean(axis=0)
    abs_recon = np.abs(recon_delta)
    for gi in ko_indices:
        abs_recon[gi] = -1.0
    top_aff_idx = np.argsort(abs_recon)[::-1][:12]
    top_affected = [
        {
            "gene": gene_vocab[i],
            "delta_expr": round(float(recon_delta[i]), 4),
            "abs_delta": round(float(abs_recon[i]), 4),
        }
        for i in top_aff_idx
        if abs_recon[i] >= 0
    ]

    result: dict[str, Any] = {
        "knocked_out_genes": ko_valid_names,
        "missing_genes": missing_genes,
        "n_cells": int(len(x_wt)),
        "mean_latent_shift": round(float(shifts.mean()), 5),
        "std_latent_shift": round(float(shifts.std()), 5),
        "mean_prob_wt": round(float(prob_wt.mean()), 4),
        "mean_prob_ko": round(float(prob_ko.mean()), 4),
        "mean_prob_delta": round(float(prob_delta.mean()), 4),
        "top_affected_genes": top_affected,
    }

    # Optional UMAP perturbation vector field via kNN barycentric projection
    if ref_embeddings is not None and ref_umap is not None and len(ref_embeddings) > 0:
        ref_norm = ref_embeddings / (np.linalg.norm(ref_embeddings, axis=1, keepdims=True) + 1e-8)
        n_nb = min(15, len(ref_norm))
        nn_idx = NearestNeighbors(n_neighbors=n_nb, metric="cosine").fit(ref_norm)

        def _project_umap(z_q: np.ndarray) -> np.ndarray:
            dists, inds = nn_idx.kneighbors(z_q)
            w = 1.0 / (dists + 1e-4)
            w = w / w.sum(axis=1, keepdims=True)
            return np.einsum("ij,ijk->ik", w, ref_umap[inds])

        u_wt = _project_umap(z_wt)
        u_ko = _project_umap(z_ko)
        du = u_ko - u_wt
        result["umap_vectors"] = {
            "x": np.round(u_wt[:, 0], 3).tolist(),
            "y": np.round(u_wt[:, 1], 3).tolist(),
            "dx": np.round(du[:, 0], 3).tolist(),
            "dy": np.round(du[:, 1], 3).tolist(),
        }

    return result


def run_systematic_knockout_screen(
    model: ScBridgeFM,
    x_cells: np.ndarray,
    gene_vocab: list[str],
    cell_type_name: str,
    target_class_idx: int,
    device: torch.device,
    n_random_controls: int = 25,
    seed: int = 42,
) -> dict[str, Any]:
    """Compare knockout latent drift of canonical markers vs. random non-marker genes (Mann-Whitney U)."""
    vocab_upper = {g.upper(): i for i, g in enumerate(gene_vocab)}
    canonical = [g.upper() for g in get_canonical_markers(cell_type_name) if g.upper() in vocab_upper]
    canonical_set = set(canonical)

    # Pick random expressed non-marker control genes
    mean_expr = x_cells.mean(axis=0)
    non_markers = [
        gene_vocab[i]
        for i in range(len(gene_vocab))
        if gene_vocab[i].upper() not in canonical_set and mean_expr[i] > 0.05
    ]
    rng = np.random.default_rng(seed)
    if len(non_markers) > n_random_controls:
        controls = rng.choice(non_markers, size=n_random_controls, replace=False).tolist()
    else:
        controls = non_markers

    marker_results = []
    for g in canonical[:10]:
        res = run_in_silico_knockout(model, x_cells, gene_vocab, [g], target_class_idx, device)
        marker_results.append({"gene": g, "group": "canonical_marker", "latent_shift": res["mean_latent_shift"], "prob_delta": res["mean_prob_delta"]})

    control_results = []
    for g in controls:
        res = run_in_silico_knockout(model, x_cells, gene_vocab, [g], target_class_idx, device)
        control_results.append({"gene": g, "group": "random_control", "latent_shift": res["mean_latent_shift"], "prob_delta": res["mean_prob_delta"]})

    m_shifts = [r["latent_shift"] for r in marker_results]
    c_shifts = [r["latent_shift"] for r in control_results]
    if len(m_shifts) >= 2 and len(c_shifts) >= 2:
        u_stat, p_val = stats.mannwhitneyu(m_shifts, c_shifts, alternative="greater")
    else:
        u_stat, p_val = 0.0, 1.0

    # Combinatorial double-gene synergy test on top-2 canonical markers
    synergy = None
    if len(marker_results) >= 2:
        top2 = sorted(marker_results, key=lambda r: r["latent_shift"], reverse=True)[:2]
        g_a, g_b = top2[0]["gene"], top2[1]["gene"]
        res_ab = run_in_silico_knockout(model, x_cells, gene_vocab, [g_a, g_b], target_class_idx, device)
        synergy = {
            "gene_a": g_a,
            "gene_b": g_b,
            "shift_a": top2[0]["latent_shift"],
            "shift_b": top2[1]["latent_shift"],
            "shift_ab": res_ab["mean_latent_shift"],
            "synergy_delta": round(res_ab["mean_latent_shift"] - (top2[0]["latent_shift"] + top2[1]["latent_shift"]), 5),
            "prob_delta_ab": res_ab["mean_prob_delta"],
            "top_affected_genes": res_ab["top_affected_genes"][:8],
        }

    return {
        "cell_type": cell_type_name,
        "marker_knockouts": sorted(marker_results, key=lambda r: r["latent_shift"], reverse=True),
        "control_knockouts": sorted(control_results, key=lambda r: r["latent_shift"], reverse=True),
        "mean_marker_shift": round(float(np.mean(m_shifts)), 5) if m_shifts else 0.0,
        "mean_control_shift": round(float(np.mean(c_shifts)), 5) if c_shifts else 0.0,
        "fold_enrichment": round(float(np.mean(m_shifts)) / max(float(np.mean(c_shifts)), 1e-6), 2) if m_shifts and c_shifts else 0.0,
        "mann_whitney_u": round(float(u_stat), 2),
        "p_value": float(p_val),
        "double_gene_synergy": synergy,
    }


def evaluate_open_set_novelty_and_deg(
    z_train: np.ndarray,
    y_train: np.ndarray,
    z_query: np.ndarray,
    x_query: np.ndarray,
    is_unseen_true: np.ndarray,
    gene_vocab: list[str],
    n_known_classes: int,
) -> dict[str, Any]:
    """Detect unseen cell types via cosine prototype + Mahalanobis latent novelty and extract Wilcoxon DEGs."""
    z_tr = z_train / (np.linalg.norm(z_train, axis=1, keepdims=True) + 1e-8)
    z_q = z_query / (np.linalg.norm(z_query, axis=1, keepdims=True) + 1e-8)

    # Known class prototypes in normalized latent space
    protos = []
    for c in range(n_known_classes):
        zc = z_tr[y_train == c]
        if len(zc) > 0:
            p = zc.mean(axis=0)
            protos.append(p / (np.linalg.norm(p) + 1e-8))
        else:
            protos.append(np.zeros(z_tr.shape[1], dtype=np.float32))
    proto_mat = np.stack(protos, axis=0)  # (C, D)

    max_cos = (z_q @ proto_mat.T).max(axis=1)
    cos_novelty = 1.0 - max_cos

    # Regularized tied-covariance Mahalanobis distance in latent space
    residuals = []
    for c in range(n_known_classes):
        zc = z_tr[y_train == c]
        if len(zc) > 1:
            residuals.append(zc - proto_mat[c])
    res_all = np.concatenate(residuals, axis=0)
    cov = np.cov(res_all, rowvar=False) + 0.05 * np.eye(z_tr.shape[1], dtype=np.float64)
    prec = np.linalg.inv(cov)

    maha_min = np.full(len(z_q), np.inf, dtype=np.float64)
    for c in range(n_known_classes):
        diff = z_q - proto_mat[c]
        d2 = np.einsum("ij,jk,ik->i", diff, prec, diff)
        maha_min = np.minimum(maha_min, np.sqrt(np.maximum(d2, 0.0)))

    # Standardized combined novelty score
    s_cos = (cos_novelty - cos_novelty.mean()) / (cos_novelty.std() + 1e-6)
    s_maha = (maha_min - maha_min.mean()) / (maha_min.std() + 1e-6)
    novelty_score = 0.6 * s_cos + 0.4 * s_maha

    auroc_cos = float(roc_auc_score(is_unseen_true, cos_novelty))
    auroc_maha = float(roc_auc_score(is_unseen_true, maha_min))
    auroc_comb = float(roc_auc_score(is_unseen_true, novelty_score))
    auprc_comb = float(average_precision_score(is_unseen_true, novelty_score))

    # Extract top-15 Wilcoxon DEGs on top-novelty detected cells vs. known background
    thresh = np.percentile(novelty_score, 100.0 * (1.0 - max(float(is_unseen_true.mean()), 0.03)))
    detected_mask = novelty_score >= thresh
    bg_mask = ~detected_mask

    deg_list: list[dict[str, Any]] = []
    if detected_mask.sum() >= 5 and bg_mask.sum() >= 10:
        x_nov = x_query[detected_mask]
        x_bg = x_query[bg_mask]
        mean_nov = x_nov.mean(axis=0)
        mean_bg = x_bg.mean(axis=0)
        logfc = mean_nov - mean_bg
        cand_idx = np.argsort(logfc)[::-1][:40]
        for gi in cand_idx:
            _, pval = stats.mannwhitneyu(x_nov[:, gi], x_bg[:, gi], alternative="greater")
            deg_list.append(
                {
                    "gene": gene_vocab[gi],
                    "logfc": round(float(logfc[gi]), 4),
                    "mean_novel": round(float(mean_nov[gi]), 4),
                    "mean_bg": round(float(mean_bg[gi]), 4),
                    "p_value": float(pval),
                }
            )
        deg_list.sort(key=lambda d: (d["p_value"], -d["logfc"]))

    return {
        "n_query_cells": int(len(z_q)),
        "n_true_unseen": int(is_unseen_true.sum()),
        "auroc_cosine": round(auroc_cos, 4),
        "auroc_mahalanobis": round(auroc_maha, 4),
        "auroc_combined": round(auroc_comb, 4),
        "auprc_combined": round(auprc_comb, 4),
        "detected_novel_cells": int(detected_mask.sum()),
        "top_degs": deg_list[:15],
    }


def compute_batch_bio_metrics(
    embeddings: np.ndarray,
    cell_labels: np.ndarray,
    batch_labels: np.ndarray,
    max_samples: int = 4000,
    seed: int = 42,
) -> dict[str, float]:
    """Compute scIB-style Bio-Conservation (ASW_cell) and Batch-Mixing (1 - |ASW_batch|) metrics."""
    n = len(embeddings)
    if n > max_samples:
        rng = np.random.default_rng(seed)
        idx = rng.choice(n, size=max_samples, replace=False)
        emb = embeddings[idx]
        c_lab = cell_labels[idx]
        b_lab = batch_labels[idx]
    else:
        emb, c_lab, b_lab = embeddings, cell_labels, batch_labels

    bio_asw = 0.0
    if len(np.unique(c_lab)) >= 2:
        bio_asw = float((silhouette_score(emb, c_lab, metric="cosine") + 1.0) / 2.0)

    batch_mix = 1.0
    if len(np.unique(b_lab)) >= 2:
        raw_b = float(silhouette_score(emb, b_lab, metric="cosine"))
        batch_mix = float(1.0 - abs(raw_b))

    overall = 0.6 * bio_asw + 0.4 * batch_mix
    return {
        "bio_asw": round(bio_asw, 4),
        "batch_mixing": round(batch_mix, 4),
        "scib_composite": round(overall, 4),
    }
