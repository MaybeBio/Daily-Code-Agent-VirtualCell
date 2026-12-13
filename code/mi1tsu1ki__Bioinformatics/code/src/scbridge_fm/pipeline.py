"""Portable inference, annotation, attribution, and in-silico perturbation pipeline."""

from __future__ import annotations

import json
from pathlib import Path
from typing import Any

import anndata as ad
import numpy as np
import torch
import torch.nn.functional as F
from sklearn.decomposition import PCA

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

    def available_checkpoints(self) -> list[dict[str, Any]]:
        items: list[dict[str, Any]] = []
        for p in sorted(self.paths.checkpoints.glob("*.pt")):
            if "pretrain" in p.name:
                continue
            items.append({"name": p.stem, "path": str(p), "size_mb": round(p.stat().st_size / 1e6, 2)})
        return items

    def select_default_checkpoint(self, dataset: str = "hpancreas") -> Path:
        tier_pref = (
            ["base", "large", "light"]
            if self.hw.recommended_tier == "large"
            else (["base", "light"] if self.hw.recommended_tier == "base" else ["light", "base"])
        )
        for t in tier_pref:
            cand = self.paths.checkpoints / f"scbridge_{dataset}_{t}.pt"
            if cand.exists():
                return cand
        for p in sorted(self.paths.checkpoints.glob(f"*{dataset}*.pt")):
            if "pretrain" not in p.name:
                return p
        cands = [p for p in sorted(self.paths.checkpoints.glob("*.pt")) if "pretrain" not in p.name]
        if cands:
            return cands[0]
        raise FileNotFoundError(
            f"No fine-tuned scBridge-FM checkpoint found in {self.paths.checkpoints}. "
            "Run `python scripts/download_weights.py` or `python scripts/run_experiments.py` first."
        )

    def get_model(self, dataset: str = "hpancreas", tier: str | None = None) -> tuple[ScBridgeFM, dict[str, Any]]:
        key = f"{dataset}:{tier or 'auto'}"
        if key in self._models:
            return self._models[key]

        if tier:
            p = self.paths.checkpoints / f"scbridge_{dataset}_{tier}.pt"
            if not p.exists():
                p = self.select_default_checkpoint(dataset)
        else:
            p = self.select_default_checkpoint(dataset)

        loaded = load_checkpoint(p, self.device)
        self._models[key] = loaded
        return loaded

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
        model, meta = self.get_model(dataset=dataset, tier=tier)
        gene_vocab: list[str] = meta["gene_vocab"]
        class_names: list[str] = meta["class_names"]

        mat, src_genes, true_ct, batches = load_normalized_h5ad(h5ad_path)
        if mat.shape[0] > max_cells:
            idx = np.linspace(0, mat.shape[0] - 1, max_cells, dtype=np.int64)
            mat = mat[idx]
            true_ct = true_ct[idx]
            batches = batches[idx]

        x = align_matrix_to_vocab(mat, src_genes, gene_vocab)
        matched_genes = len(set(src_genes) & set(gene_vocab))

        embs, probs, cos_sims = [], [], []
        bs = self.hw.recommended_batch_size
        for s in range(0, len(x), bs):
            xb = torch.from_numpy(x[s : s + bs]).to(self.device)
            with amp_context(self.device, enabled=True):
                out = model.forward_classify(xb, return_cls_attn=False)
            embs.append(F.normalize(out["cell_emb"].float(), dim=-1).cpu().numpy())
            probs.append(F.softmax(out["logits"].float(), dim=-1).cpu().numpy())
            if out["cos_sim"] is not None:
                cos_sims.append(out["cos_sim"].float().cpu().numpy())

        z = np.concatenate(embs, axis=0)
        p = np.concatenate(probs, axis=0)
        pred_ids = p.argmax(axis=1)
        pred_labels = [class_names[i] for i in pred_ids]
        conf = p.max(axis=1)

        if cos_sims:
            novelty = 1.0 - np.concatenate(cos_sims, axis=0).max(axis=1)
        else:
            novelty = 1.0 - conf

        # Fast 2D embedding for interactive visualization (PCA-2D fallback or UMAP if installed)
        n_cells = len(x)
        raw_2d = PCA(n_components=2, random_state=42).fit_transform(x) if n_cells >= 4 else np.zeros((n_cells, 2))
        try:
            import umap

            if n_cells >= 20:
                reducer = umap.UMAP(n_neighbors=min(15, n_cells - 1), min_dist=0.3, metric="cosine", random_state=42)
                latent_2d = reducer.fit_transform(z)
            else:
                latent_2d = PCA(n_components=2, random_state=42).fit_transform(z)
        except Exception:
            latent_2d = PCA(n_components=2, random_state=42).fit_transform(z) if n_cells >= 4 else np.zeros((n_cells, 2))

        if output_h5ad is not None:
            adata_out = ad.AnnData(X=x)
            adata_out.var_names = gene_vocab
            adata_out.obs["scbridge_pred"] = pred_labels
            adata_out.obs["scbridge_confidence"] = conf
            adata_out.obs["scbridge_novelty"] = novelty
            adata_out.obs["batch"] = batches.astype(str)
            adata_out.obsm["X_scbridge"] = z
            adata_out.obsm["X_umap_scbridge"] = latent_2d
            output_h5ad.parent.mkdir(parents=True, exist_ok=True)
            adata_out.write_h5ad(output_h5ad)

        counts: dict[str, int] = {}
        for lbl in pred_labels:
            counts[lbl] = counts.get(lbl, 0) + 1

        return {
            "n_cells": int(n_cells),
            "n_vocab_genes": len(gene_vocab),
            "matched_genes": int(matched_genes),
            "gene_overlap_ratio": round(matched_genes / max(len(gene_vocab), 1), 4),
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
        model, meta = self.get_model(dataset=dataset, tier=tier)
        gene_vocab: list[str] = meta["gene_vocab"]
        class_names: list[str] = meta["class_names"]
        if cell_type not in class_names:
            raise ValueError(f"Unknown cell type '{cell_type}'. Available: {class_names}")
        cid = class_names.index(cell_type)

        mat, src_genes, true_ct, _ = load_normalized_h5ad(h5ad_path)
        x = align_matrix_to_vocab(mat, src_genes, gene_vocab)
        mask = np.array([str(c) == cell_type for c in true_ct], dtype=bool)
        if mask.sum() == 0:
            # Fall back to cells predicted as this cell type
            with torch.no_grad():
                logits = model.forward_classify(torch.from_numpy(x[:512]).to(self.device))["logits"]
                preds = logits.argmax(dim=-1).cpu().numpy()
            mask_idx = np.where(preds == cid)[0]
            sub = x[mask_idx[:max_cells]] if len(mask_idx) > 0 else x[:max_cells]
        else:
            sub = x[np.where(mask)[0][:max_cells]]

        ig, attn = compute_integrated_gradients_scbridge(model, sub, target_class=cid, device=self.device, steps=10)
        ig_n = ig / (ig.max() + 1e-8)
        at_n = attn / (attn.max() + 1e-8)
        comb = 0.75 * ig_n + 0.25 * at_n
        order = np.argsort(comb)[::-1][:top_k]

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
        hit = compute_marker_hit_rate([g["gene"] for g in genes_out], cell_type, top_k=min(10, top_k))
        return {
            "cell_type": cell_type,
            "n_cells": int(len(sub)),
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
        model, meta = self.get_model(dataset=dataset, tier=tier)
        gene_vocab: list[str] = meta["gene_vocab"]
        class_names: list[str] = meta["class_names"]
        if cell_type not in class_names:
            raise ValueError(f"Unknown cell type '{cell_type}'. Available: {class_names}")
        cid = class_names.index(cell_type)

        mat, src_genes, true_ct, _ = load_normalized_h5ad(h5ad_path)
        x_all = align_matrix_to_vocab(mat, src_genes, gene_vocab)
        mask = np.array([str(c) == cell_type for c in true_ct], dtype=bool)
        x_sub = x_all[np.where(mask)[0][:max_cells]] if mask.sum() > 0 else x_all[:max_cells]

        # Build reference UMAP coordinates on demo slice for perturbation vector field
        ref_sub = x_all[: min(len(x_all), 600)]
        with torch.no_grad():
            z_ref_list = []
            for s in range(0, len(ref_sub), 64):
                xb = torch.from_numpy(ref_sub[s : s + 64]).to(self.device)
                out = model.forward_classify(xb)
                z_ref_list.append(F.normalize(out["cell_emb"].float(), dim=-1).cpu().numpy())
            z_ref = np.concatenate(z_ref_list, axis=0)
        ref_2d = PCA(n_components=2, random_state=42).fit_transform(z_ref)

        res = run_in_silico_knockout(
            model=model,
            x_cells=x_sub,
            gene_vocab=gene_vocab,
            knockout_genes=knockout_genes,
            target_class_idx=cid,
            device=self.device,
            ref_embeddings=z_ref,
            ref_umap=ref_2d,
        )
        res["cell_type"] = cell_type

        if use_llm:
            bio_exp = gptcelltype_explain_perturbation(
                cell_type=cell_type,
                knocked_out_genes=res["knocked_out_genes"],
                latent_shift=res["mean_latent_shift"],
                confidence_drop=res["mean_prob_delta"],
                top_affected_genes=[g["gene"] for g in res["top_affected_genes"]],
                tissue=f"Human ({dataset})",
                model=ollama_model,
                keep_alive="2m",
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
        return gptcelltype_name_cluster(genes=genes, tissue=tissue, model=model, keep_alive="2m")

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
