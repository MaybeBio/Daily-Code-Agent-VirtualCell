"""Portable inference, annotation, attribution, and in-silico perturbation pipeline."""

from __future__ import annotations

import json
import re
import threading
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import torch
import torch.nn.functional as F
from sklearn.decomposition import PCA

from scbridge_fm.configs import BENCHMARK_METADATA
from scbridge_fm.data import align_matrix_to_vocab, load_normalized_h5ad
from scbridge_fm.hardware import HardwareProfile, amp_context, detect_hardware
from scbridge_fm.interpret import (
    compute_integrated_gradients_scbridge,
    run_in_silico_knockout,
)
from scbridge_fm.markers import compute_marker_hit_rate, get_canonical_markers
from scbridge_fm.model import ScBridgeConfig, ScBridgeFM, apply_lora_to_backbone
from scbridge_fm.ollama_bio import (
    gptcelltype_explain_perturbation,
    gptcelltype_name_cluster,
    list_ollama_models,
)
from scbridge_fm.paths import configure_local_caches


_DEPLOYABLE_CKPT_RE = re.compile(r"^scbridge_([a-z0-9]+)_(light|base|large)\.pt$")


def load_checkpoint(ckpt_path: Path, device: torch.device) -> tuple[ScBridgeFM, dict[str, Any]]:
    payload = torch.load(ckpt_path, map_location="cpu", weights_only=False)
    cfg = ScBridgeConfig(**payload["cfg"])
    coexpr = payload.get("coexpr_bias")
    bias_t = torch.from_numpy(coexpr) if (coexpr is not None and cfg.use_graph_bias) else None

    model = ScBridgeFM(cfg, coexpr_bias=bias_t)
    if cfg.n_classes > 0:
        model.set_classifier(cfg.n_classes, prototypical=bool(payload.get("use_prototypical", True)))
    if payload.get("finetune_mode") == "lora":
        apply_lora_to_backbone(model, rank=int(payload.get("lora_rank", 8)))

    model.load_state_dict(payload["state_dict"], strict=False)
    model = model.to(device)
    model.eval()
    return model, payload


class ScBridgePipeline:
    """High-level cross-platform single-cell inference and biological analysis engine."""

    def __init__(self, prefer_device: str | None = None) -> None:
        self.paths = configure_local_caches()
        self.hw: HardwareProfile = detect_hardware(prefer_device=prefer_device)
        self.device = torch.device(self.hw.device)
        self._models: dict[str, tuple[ScBridgeFM, dict[str, Any]]] = {}
        self._vocab_cache: dict[str, set[str]] = {}
        self._perturb_ref_cache: dict[tuple[str, str], tuple[np.ndarray, np.ndarray]] = {}
        self._infer_lock = threading.RLock()

    def available_checkpoints(self) -> list[dict[str, Any]]:
        items: list[dict[str, Any]] = []
        for p in sorted(self.paths.checkpoints.glob("scbridge_*.pt")):
            m = _DEPLOYABLE_CKPT_RE.match(p.name)
            if not m:
                continue
            ds, tier = m.group(1), m.group(2)
            items.append(
                {
                    "name": p.stem,
                    "dataset": ds,
                    "tier": tier,
                    "path": str(p),
                    "size_mb": round(p.stat().st_size / (1024**2), 2),
                }
            )
        return items

    def select_default_checkpoint(self, dataset: str = "hpancreas") -> Path:
        tier_pref = (
            ["base", "large", "light"]
            if self.hw.recommended_tier == "large"
            else (["base", "light"] if self.hw.recommended_tier == "base" else ["light", "base"])
        )
        # Try hardware-preferred tiers first, then any remaining deployable tier for the SAME organ only
        ordered_tiers = list(dict.fromkeys(tier_pref + ["base", "light", "large"]))
        for t in ordered_tiers:
            cand = self.paths.checkpoints / f"scbridge_{dataset}_{t}.pt"
            if cand.exists():
                return cand
        raise FileNotFoundError(
            f"未找到数据集 '{dataset}' 的可用权重文件 (scbridge_{dataset}_{{light|base|large}}.pt)。"
            "请先运行 `python scripts/download_weights.py --repo mi1tsu1ki/Bioinformatics --tag v0.1.0` 拉取收敛权重。"
        )

    def _get_checkpoint_vocab_upper(self, ckpt_path: Path) -> set[str]:
        resolved = str(ckpt_path.resolve())
        if resolved in self._vocab_cache:
            return self._vocab_cache[resolved]
        if resolved in self._models:
            v = {g.upper() for g in self._models[resolved][1]["gene_vocab"]}
            self._vocab_cache[resolved] = v
            return v
        payload = torch.load(ckpt_path, map_location="cpu", weights_only=False)
        v = {g.upper() for g in payload.get("gene_vocab", [])}
        self._vocab_cache[resolved] = v
        return v

    def _resolve_checkpoint_path(
        self,
        dataset: str = "hpancreas",
        tier: str | None = None,
        required_genes: list[str] | None = None,
    ) -> tuple[Path, str, bool]:
        if tier:
            p = self.paths.checkpoints / f"scbridge_{dataset}_{tier}.pt"
            if p.exists():
                return p, tier, False
            fb = self.select_default_checkpoint(dataset)
            m = _DEPLOYABLE_CKPT_RE.match(fb.name)
            return fb, (m.group(2) if m else "base"), True

        default_p = self.select_default_checkpoint(dataset)
        m_def = _DEPLOYABLE_CKPT_RE.match(default_p.name)
        def_tier = m_def.group(2) if m_def else "base"

        req_upper = {g.strip().upper() for g in (required_genes or []) if g and g.strip()}
        if not req_upper:
            return default_p, def_tier, False

        def_cov = len(req_upper & self._get_checkpoint_vocab_upper(default_p))
        if def_cov == len(req_upper):
            return default_p, def_tier, False

        # Auto-mode: pick the lightest same-organ checkpoint maximizing coverage of requested genes
        best_p, best_tier, best_cov = default_p, def_tier, def_cov
        for cand_tier in ("base", "large", "light"):
            cand = self.paths.checkpoints / f"scbridge_{dataset}_{cand_tier}.pt"
            if not cand.exists() or cand.resolve() == default_p.resolve():
                continue
            cov = len(req_upper & self._get_checkpoint_vocab_upper(cand))
            if cov > best_cov:
                best_p, best_tier, best_cov = cand, cand_tier, cov
                if best_cov == len(req_upper):
                    break
        return best_p, best_tier, False

    def get_model(
        self,
        dataset: str = "hpancreas",
        tier: str | None = None,
        required_genes: list[str] | None = None,
    ) -> tuple[ScBridgeFM, dict[str, Any]]:
        with self._infer_lock:
            p, loaded_tier, tier_fallback = self._resolve_checkpoint_path(
                dataset=dataset, tier=tier, required_genes=required_genes
            )
            key = str(p.resolve())
            if key not in self._models:
                loaded = load_checkpoint(p, self.device)
                self._models[key] = loaded
                self._vocab_cache[key] = {g.upper() for g in loaded[1].get("gene_vocab", [])}
            model, payload = self._models[key]
            meta = dict(payload)
            meta["_checkpoint_name"] = p.stem
            meta["_loaded_tier"] = loaded_tier
            meta["_tier_fallback"] = tier_fallback
            return model, meta

    def _find_predicted_indices(self, model: ScBridgeFM, x: np.ndarray, cid: int, limit: int = 1024) -> np.ndarray:
        n_scan = min(len(x), limit)
        bs = self.hw.recommended_batch_size
        matched: list[int] = []
        with torch.no_grad():
            for s in range(0, n_scan, bs):
                xb = torch.from_numpy(x[s : s + bs]).to(self.device)
                with amp_context(self.device, enabled=True):
                    logits = model.forward_classify(xb, return_cls_attn=False)["logits"]
                preds = logits.argmax(dim=-1).cpu().numpy()
                hits = np.where(preds == cid)[0] + s
                matched.extend(hits.tolist())
        return np.array(matched, dtype=np.int64)

    @torch.no_grad()
    def annotate_h5ad(
        self,
        h5ad_path: Path,
        dataset: str = "hpancreas",
        tier: str | None = None,
        output_h5ad: Path | None = None,
        max_cells: int = 2500,
    ) -> dict[str, Any]:
        """Annotate cells in an .h5ad file, compute latent novelty, and return UMAP coordinates."""
        with self._infer_lock:
            if max_cells < 1:
                raise ValueError("max_cells 必须为正整数（>= 1）。")
            model, meta = self.get_model(dataset=dataset, tier=tier)
            gene_vocab: list[str] = meta["gene_vocab"]
            class_names: list[str] = meta["class_names"]

            mat_full, src_genes, true_ct_full, batches_full = load_normalized_h5ad(
                h5ad_path, prefer_multivalue_batch=True
            )
            n_total = mat_full.shape[0]
            if n_total == 0:
                raise ValueError("输入的 .h5ad 文件不包含任何细胞（0 cells），请检查数据切片。")
            matched_genes = len(set(src_genes) & set(gene_vocab))
            if matched_genes == 0:
                raise ValueError(
                    "输入数据的基因名与当前模型词表无任何交集（0 匹配基因），"
                    "请确认物种为人类且 var_names（或 gene_name 列）为标准 HGNC 基因符号。"
                )
            bs = self.hw.recommended_batch_size

            def _infer_matrix(arr: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray, np.ndarray]:
                embs_l, probs_l, cos_l = [], [], []
                for s in range(0, len(arr), bs):
                    xb = torch.from_numpy(arr[s : s + bs]).to(self.device)
                    with amp_context(self.device, enabled=True):
                        out = model.forward_classify(xb, return_cls_attn=False)
                    embs_l.append(F.normalize(out["cell_emb"].float(), dim=-1).cpu().numpy())
                    probs_l.append(F.softmax(out["logits"].float(), dim=-1).cpu().numpy())
                    if out["cos_sim"] is not None:
                        cos_l.append(out["cos_sim"].float().cpu().numpy())
                z_out = np.concatenate(embs_l, axis=0)
                p_out = np.concatenate(probs_l, axis=0)
                conf_out = p_out.max(axis=1)
                nov_out = (1.0 - np.concatenate(cos_l, axis=0).max(axis=1)) if cos_l else (1.0 - conf_out)
                return z_out, p_out, conf_out, nov_out

            def _compute_2d(x_in: np.ndarray, z_in: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
                n_in = len(x_in)
                r_2d = PCA(n_components=2, random_state=42).fit_transform(x_in) if n_in >= 4 else np.zeros((n_in, 2))
                try:
                    import umap

                    if n_in >= 20:
                        reducer = umap.UMAP(n_neighbors=min(15, n_in - 1), min_dist=0.3, metric="cosine", random_state=42)
                        l_2d = reducer.fit_transform(z_in)
                    else:
                        l_2d = PCA(n_components=2, random_state=42).fit_transform(z_in) if n_in >= 4 else np.zeros((n_in, 2))
                except Exception:
                    l_2d = PCA(n_components=2, random_state=42).fit_transform(z_in) if n_in >= 4 else np.zeros((n_in, 2))
                return r_2d, l_2d

            if output_h5ad is not None:
                # Run inference on ALL cells and preserve original AnnData metadata intact
                x_full = align_matrix_to_vocab(mat_full, src_genes, gene_vocab)
                z_full, p_full, conf_full, novelty_full = _infer_matrix(x_full)
                pred_ids_full = p_full.argmax(axis=1)
                pred_labels_full = [class_names[i] for i in pred_ids_full]

                if n_total > max_cells:
                    vis_idx = np.linspace(0, n_total - 1, max_cells, dtype=np.int64)
                    x_vis, z_vis = x_full[vis_idx], z_full[vis_idx]
                    pred_labels_vis = [pred_labels_full[i] for i in vis_idx]
                    true_ct_vis = true_ct_full[vis_idx]
                    batches_vis = batches_full[vis_idx]
                    conf_vis, novelty_vis = conf_full[vis_idx], novelty_full[vis_idx]
                else:
                    x_vis, z_vis = x_full, z_full
                    pred_labels_vis = pred_labels_full
                    true_ct_vis = true_ct_full
                    batches_vis = batches_full
                    conf_vis, novelty_vis = conf_full, novelty_full

                raw_2d, latent_2d = _compute_2d(x_vis, z_vis)

                adata_out = ad.read_h5ad(h5ad_path)
                adata_out.obs["scbridge_pred"] = pred_labels_full
                adata_out.obs["scbridge_confidence"] = conf_full
                adata_out.obs["scbridge_novelty"] = novelty_full
                adata_out.obsm["X_scbridge"] = z_full
                if n_total <= max_cells:
                    adata_out.obsm["X_umap_scbridge"] = latent_2d
                output_h5ad.parent.mkdir(parents=True, exist_ok=True)
                adata_out.write_h5ad(output_h5ad)

                counts: dict[str, int] = {}
                for lbl in pred_labels_full:
                    counts[lbl] = counts.get(lbl, 0) + 1

                return {
                    "n_cells": int(n_total),
                    "n_vis_cells": int(len(x_vis)),
                    "n_vocab_genes": len(gene_vocab),
                    "matched_genes": int(matched_genes),
                    "gene_overlap_ratio": round(matched_genes / max(len(gene_vocab), 1), 4),
                    "checkpoint_name": meta["_checkpoint_name"],
                    "loaded_tier": meta["_loaded_tier"],
                    "requested_tier": tier or "auto",
                    "tier_fallback": bool(meta["_tier_fallback"]),
                    "class_names": class_names,
                    "predicted_counts": dict(sorted(counts.items(), key=lambda kv: -kv[1])),
                    "mean_confidence": round(float(conf_full.mean()), 4),
                    "mean_novelty": round(float(novelty_full.mean()), 4),
                    "points": {
                        "raw_x": np.round(raw_2d[:, 0], 3).tolist(),
                        "raw_y": np.round(raw_2d[:, 1], 3).tolist(),
                        "umap_x": np.round(latent_2d[:, 0], 3).tolist(),
                        "umap_y": np.round(latent_2d[:, 1], 3).tolist(),
                        "pred_label": pred_labels_vis,
                        "true_label": [str(v) for v in true_ct_vis.tolist()],
                        "batch": [str(v) for v in batches_vis.tolist()],
                        "confidence": np.round(conf_vis, 4).tolist(),
                        "novelty": np.round(novelty_vis, 4).tolist(),
                    },
                }

            # Interactive Web preview mode: subsample before inference for fast response
            if n_total > max_cells:
                idx = np.linspace(0, n_total - 1, max_cells, dtype=np.int64)
                mat = mat_full[idx]
                true_ct = true_ct_full[idx]
                batches = batches_full[idx]
            else:
                mat, true_ct, batches = mat_full, true_ct_full, batches_full

            x = align_matrix_to_vocab(mat, src_genes, gene_vocab)
            z, p, conf, novelty = _infer_matrix(x)
            pred_ids = p.argmax(axis=1)
            pred_labels = [class_names[i] for i in pred_ids]
            n_cells = len(x)
            raw_2d, latent_2d = _compute_2d(x, z)

            counts = {}
            for lbl in pred_labels:
                counts[lbl] = counts.get(lbl, 0) + 1

            return {
                "n_cells": int(n_cells),
                "n_vocab_genes": len(gene_vocab),
                "matched_genes": int(matched_genes),
                "gene_overlap_ratio": round(matched_genes / max(len(gene_vocab), 1), 4),
                "checkpoint_name": meta["_checkpoint_name"],
                "loaded_tier": meta["_loaded_tier"],
                "requested_tier": tier or "auto",
                "tier_fallback": bool(meta["_tier_fallback"]),
                "class_names": class_names,
                "predicted_counts": dict(sorted(counts.items(), key=lambda kv: -kv[1])),
                "mean_confidence": round(float(conf.mean()), 4),
                "mean_novelty": round(float(novelty.mean()), 4),
                "points": {
                    "raw_x": np.round(raw_2d[:, 0], 3).tolist(),
                    "raw_y": np.round(raw_2d[:, 1], 3).tolist(),
                    "umap_x": np.round(latent_2d[:, 0], 3).tolist(),
                    "umap_y": np.round(latent_2d[:, 1], 3).tolist(),
                    "pred_label": pred_labels,
                    "true_label": [str(v) for v in true_ct.tolist()],
                    "batch": [str(v) for v in batches.tolist()],
                    "confidence": np.round(conf, 4).tolist(),
                    "novelty": np.round(novelty, 4).tolist(),
                },
            }

    def attribute_cell_type(
        self,
        h5ad_path: Path,
        cell_type: str,
        dataset: str = "hpancreas",
        tier: str | None = None,
        max_cells: int = 32,
        top_k: int = 15,
    ) -> dict[str, Any]:
        with self._infer_lock:
            if top_k < 1:
                raise ValueError("top_k 必须为正整数（>= 1）。")
            effective_tier = tier
            if effective_tier is None and (self.paths.checkpoints / f"scbridge_{dataset}_base.pt").exists():
                effective_tier = "base"
            model, meta = self.get_model(dataset=dataset, tier=effective_tier)
            gene_vocab: list[str] = meta["gene_vocab"]
            class_names: list[str] = meta["class_names"]
            eff_top_k = min(int(top_k), len(gene_vocab))
            eff_max_cells = min(max_cells, 16) if self.device.type == "cpu" else max_cells
            ig_steps = 6 if self.device.type == "cpu" else 10
            if cell_type not in class_names:
                raise ValueError(f"Unknown cell type '{cell_type}'. Available: {class_names}")
            cid = class_names.index(cell_type)

            mat, src_genes, true_ct, _ = load_normalized_h5ad(h5ad_path)
            x = align_matrix_to_vocab(mat, src_genes, gene_vocab)
            mask = np.array([str(c) == cell_type for c in true_ct], dtype=bool)
            if mask.sum() == 0:
                # Fall back to cells predicted as this cell type; never silently slice wrong cells
                mask_idx = self._find_predicted_indices(model, x, cid, limit=1024)
                if len(mask_idx) == 0:
                    raise ValueError(
                        f"当前切片中不存在真实或预测为 '{cell_type}' 的细胞，请选择该切片中包含的细胞亚群。"
                    )
                sub = x[mask_idx[:eff_max_cells]]
            else:
                sub = x[np.where(mask)[0][:eff_max_cells]]

            ig, attn = compute_integrated_gradients_scbridge(model, sub, target_class=cid, device=self.device, steps=ig_steps)
            ig_n = ig / (ig.max() + 1e-8)
            at_n = attn / (attn.max() + 1e-8)
            comb = 0.75 * ig_n + 0.25 * at_n
            order = np.argsort(comb)[::-1][:eff_top_k]

            canonical_set = {m.upper() for m in get_canonical_markers(cell_type)}
            genes_out = []
            for idx in order:
                g = gene_vocab[idx]
                expr_vals = sub[:, idx]
                genes_out.append(
                    {
                        "gene": g,
                        "score": round(float(comb[idx]), 4),
                        "ig_score": round(float(ig_n[idx]), 4),
                        "attn_score": round(float(at_n[idx]), 4),
                        "mean_expr": round(float(expr_vals.mean()), 3),
                        "pct_expressed": round(float((expr_vals > 1e-6).mean()), 3),
                        "is_canonical": g.upper() in canonical_set,
                    }
                )
            hit = compute_marker_hit_rate([g["gene"] for g in genes_out], cell_type, top_k=min(10, eff_top_k))
            return {
                "cell_type": cell_type,
                "n_cells": int(len(sub)),
                "checkpoint_name": meta["_checkpoint_name"],
                "loaded_tier": meta["_loaded_tier"],
                "top_genes": genes_out,
                "marker_validation": hit,
            }

    def perturb_genes(
        self,
        h5ad_path: Path,
        cell_type: str,
        knockout_genes: list[str],
        dataset: str = "hpancreas",
        tier: str | None = None,
        use_llm: bool = False,
        ollama_model: str | None = None,
        max_cells: int = 80,
    ) -> dict[str, Any]:
        with self._infer_lock:
            cleaned_genes = [g.strip() for g in (knockout_genes or []) if g and g.strip()]
            if not cleaned_genes:
                raise ValueError("请至少输入 1 个要敲除的基因符号。")
            model, meta = self.get_model(dataset=dataset, tier=tier, required_genes=cleaned_genes)
            gene_vocab: list[str] = meta["gene_vocab"]
            class_names: list[str] = meta["class_names"]
            eff_max_cells = min(max_cells, 32) if self.device.type == "cpu" else max_cells
            ref_cap = 160 if self.device.type == "cpu" else 600
            if cell_type not in class_names:
                raise ValueError(f"Unknown cell type '{cell_type}'. Available: {class_names}")
            cid = class_names.index(cell_type)

            mat, src_genes, true_ct, _ = load_normalized_h5ad(h5ad_path)
            x_all = align_matrix_to_vocab(mat, src_genes, gene_vocab)
            mask = np.array([str(c) == cell_type for c in true_ct], dtype=bool)
            if mask.sum() == 0:
                mask_idx = self._find_predicted_indices(model, x_all, cid, limit=1024)
                if len(mask_idx) == 0:
                    raise ValueError(
                        f"当前切片中不存在真实或预测为 '{cell_type}' 的细胞，无法执行该亚群的虚拟敲除。"
                    )
                x_sub = x_all[mask_idx[:eff_max_cells]]
            else:
                x_sub = x_all[np.where(mask)[0][:eff_max_cells]]

            # Cache reference embeddings and PCA projection per (slice, checkpoint) for fast repeated knockouts
            ref_cache_key = (str(h5ad_path.resolve()), meta["_checkpoint_name"])
            if ref_cache_key in self._perturb_ref_cache:
                z_ref, ref_2d = self._perturb_ref_cache[ref_cache_key]
            else:
                ref_sub = x_all[: min(len(x_all), ref_cap)]
                with torch.no_grad():
                    z_ref_list = []
                    for s in range(0, len(ref_sub), 64):
                        xb = torch.from_numpy(ref_sub[s : s + 64]).to(self.device)
                        out = model.forward_classify(xb)
                        z_ref_list.append(F.normalize(out["cell_emb"].float(), dim=-1).cpu().numpy())
                    z_ref = np.concatenate(z_ref_list, axis=0)
                ref_2d = (
                    PCA(n_components=2, random_state=42).fit_transform(z_ref)
                    if len(z_ref) >= 4
                    else np.zeros((len(z_ref), 2), dtype=np.float32)
                )
                self._perturb_ref_cache[ref_cache_key] = (z_ref, ref_2d)

            res = run_in_silico_knockout(
                model=model,
                x_cells=x_sub,
                gene_vocab=gene_vocab,
                knockout_genes=cleaned_genes,
                target_class_idx=cid,
                device=self.device,
                ref_embeddings=z_ref,
                ref_umap=ref_2d,
            )
            res["cell_type"] = cell_type
            res["checkpoint_name"] = meta["_checkpoint_name"]
            res["loaded_tier"] = meta["_loaded_tier"]

        if use_llm:
            bio_exp = gptcelltype_explain_perturbation(
                cell_type=cell_type,
                knocked_out_genes=res["knocked_out_genes"],
                latent_shift=res["mean_latent_shift"],
                confidence_drop=res["mean_prob_delta"],
                top_affected_genes=[g["gene"] for g in res["top_affected_genes"]],
                tissue=BENCHMARK_METADATA.get(dataset, {}).get("tissue", f"Human ({dataset})"),
                model=ollama_model,
                keep_alive=0,
            )
            res["bio_reasoning"] = bio_exp
        else:
            res["bio_reasoning"] = {
                "mode": "offline_kb",
                "summary_zh": (
                    f"在 {cell_type} 细胞群中虚拟敲除 {', '.join(res['knocked_out_genes'])} 引起潜空间状态漂移 "
                    f"Δz={res['mean_latent_shift']:.4f}，身份置信度变化 {res['mean_prob_delta']:+.2%}；"
                    f"受共表达网络牵连变化最显著的基因包括 "
                    f"{', '.join(g['gene'] for g in res['top_affected_genes'][:6])}。"
                ),
            }
        return res

    def name_genes_gptcelltype(
        self,
        genes: list[str],
        tissue: str = "Human Pancreas",
        model: str | None = None,
    ) -> dict[str, Any]:
        return gptcelltype_name_cluster(genes=genes, tissue=tissue, model=model, keep_alive=0)

    def system_status(self) -> dict[str, Any]:
        ollama_models = list_ollama_models()
        summary_file = self.paths.outputs_summary / "experiment_summary.json"
        has_summary = summary_file.exists()
        return {
            "hardware": self.hw.to_dict(),
            "checkpoints": self.available_checkpoints(),
            "ollama_available": len(ollama_models) > 0,
            "ollama_models": [m for m in ollama_models if "vl" not in m.lower()],
            "has_experiment_summary": has_summary,
        }
