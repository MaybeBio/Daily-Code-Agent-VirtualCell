"""Master RTX 4060 experiment suite for scBridge-FM (Fully Epoch-Level & Stage-Level Resumable):
1. Multi-Organ (71k+ cells) Self-Supervised Pretraining + Scaling Law (Light 512 / Base 1024 / Large 2048)
2. Cross-Platform / Cross-Cohort Benchmarks (hPancreas, Pan-Cancer Myeloid, MS CNS)
3. Full Architectural, Alignment, and LoRA/Full Fine-Tuning Ablations
4. Few-Shot Label Efficiency Curve (1% - 100%)
5. Biological Validation: Marker Hit Rate@10, In-Silico Knockout Screen & Synergy, Open-Set Discovery + DEG
6. Curated Demo .h5ad Slice Export for Instant Cross-Platform Web Workbench

Interrupt safely at any time (Ctrl+C); re-running `python scripts/run_experiments.py` automatically resumes
from the last finished epoch / stage with zero lost progress.
"""

from __future__ import annotations

import argparse
import json
import sys
import time
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parents[1]
if str(ROOT / "src") not in sys.path:
    sys.path.insert(0, str(ROOT / "src"))

from scbridge_fm.paths import configure_local_caches

configure_local_caches()

import anndata as ad
import numpy as np
import torch

from scbridge_fm.baselines import run_all_baselines
from scbridge_fm.configs import MODEL_TIERS
from scbridge_fm.data import (
    BenchmarkSplit,
    build_benchmark_split,
    build_pan_organ_pretrain_corpus,
    compute_coexpression_prior,
    load_normalized_h5ad,
    select_hvg_vocab,
)
from scbridge_fm.hardware import cleanup_gpu_memory, detect_hardware
from scbridge_fm.interpret import (
    compute_input_grad_mlp,
    evaluate_marker_attribution_suite,
    evaluate_open_set_novelty_and_deg,
    run_systematic_knockout_screen,
)
from scbridge_fm.markers import compute_marker_hit_rate
from scbridge_fm.model import ScBridgeConfig
from scbridge_fm.train import (
    finetune_cross_platform,
    predict_embeddings_and_logits,
    pretrain_foundation_model,
)


def _save_summary(path: Path, data: dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(".json.tmp")
    tmp.write_text(json.dumps(data, ensure_ascii=False, indent=2), encoding="utf-8")
    tmp.replace(path)


def _load_or_init_summary(path: Path, hw_dict: dict[str, Any], load_existing: bool = True) -> dict[str, Any]:
    base: dict[str, Any] = {
        "hardware": hw_dict,
        "pretraining": {},
        "cross_platform_benchmarks": {},
        "ablations_hpancreas": {},
        "scaling_law_hpancreas": {},
        "few_shot_hpancreas": {},
        "marker_attribution": {},
        "in_silico_knockout": {},
        "open_set_discovery": {},
    }
    if load_existing and path.exists():
        try:
            existing = json.loads(path.read_text(encoding="utf-8"))
            for k, v in existing.items():
                base[k] = v
            base["hardware"] = hw_dict
            print(f"[RESUME] Loaded existing experiment summary from {path}", flush=True)
        except Exception as exc:
            print(f"[WARN] Could not parse existing summary ({exc}), starting fresh.", flush=True)
    return base


def _export_demo_slice(
    h5ad_src: Path,
    dest: Path,
    max_cells: int = 750,
    seed: int = 42,
    min_per_class: int = 5,
    force: bool = False,
) -> None:
    if dest.exists() and not force:
        print(f"[RESUME-SKIP] Demo slice already exists: {dest.name}", flush=True)
        return
    adata = ad.read_h5ad(h5ad_src)
    rng = np.random.default_rng(seed)
    if adata.n_obs > max_cells:
        label_col = next(
            (c for c in ("Celltype", "cell_type", "celltype", "str_labels", "label") if c in adata.obs.columns),
            None,
        )
        if label_col is None:
            idx = np.sort(rng.choice(adata.n_obs, size=max_cells, replace=False))
        else:
            labels = adata.obs[label_col].astype(str).to_numpy()
            uniq_labels = sorted(set(labels.tolist()))
            class_indices = {lbl: np.where(labels == lbl)[0] for lbl in uniq_labels}
            # Guarantee representation for every class (preserving rare cell types)
            alloc: dict[str, int] = {
                lbl: min(len(class_indices[lbl]), min_per_class) for lbl in uniq_labels
            }
            base_total = sum(alloc.values())
            if base_total > max_cells:
                # Extreme fallback when class count * min_per_class exceeds max_cells
                alloc = {lbl: 1 for lbl in uniq_labels}
                base_total = sum(alloc.values())
            remaining_budget = max_cells - base_total
            leftovers = {lbl: len(class_indices[lbl]) - alloc[lbl] for lbl in uniq_labels}
            total_leftover = sum(leftovers.values())
            if remaining_budget > 0 and total_leftover > 0:
                exact_add = {
                    lbl: remaining_budget * (leftovers[lbl] / total_leftover) for lbl in uniq_labels
                }
                int_add = {lbl: min(leftovers[lbl], int(np.floor(exact_add[lbl]))) for lbl in uniq_labels}
                rem = remaining_budget - sum(int_add.values())
                frac_order = sorted(
                    uniq_labels,
                    key=lambda lbl: (exact_add[lbl] - int_add[lbl], leftovers[lbl] - int_add[lbl]),
                    reverse=True,
                )
                for lbl in frac_order:
                    if rem <= 0:
                        break
                    if int_add[lbl] < leftovers[lbl]:
                        int_add[lbl] += 1
                        rem -= 1
                for lbl in uniq_labels:
                    alloc[lbl] += int_add[lbl]
            chosen = []
            for lbl in uniq_labels:
                pool = class_indices[lbl]
                k = alloc[lbl]
                if k >= len(pool):
                    chosen.append(pool)
                else:
                    chosen.append(rng.choice(pool, size=k, replace=False))
            idx = np.sort(np.concatenate(chosen))
        adata = adata[idx].copy()
    dest.parent.mkdir(parents=True, exist_ok=True)
    adata.write_h5ad(dest, compression="gzip")
    print(
        f"[DEMO] Exported {dest.name}: {adata.n_obs} cells x {adata.n_vars} genes ({dest.stat().st_size / 1e6:.2f} MB)",
        flush=True,
    )


def _make_cfg(tier_name: str, use_rank: bool = True, use_graph: bool = True) -> ScBridgeConfig:
    t = MODEL_TIERS[tier_name]
    return ScBridgeConfig(
        n_genes=t.n_genes,
        d_model=t.d_model,
        n_layers=t.n_layers,
        n_heads=t.n_heads,
        ffn_mult=t.ffn_mult,
        dropout=t.dropout,
        use_rank_encoding=use_rank,
        use_graph_bias=use_graph,
        use_grad_checkpoint=t.use_grad_checkpoint,
    )


def main() -> None:
    parser = argparse.ArgumentParser(description="scBridge-FM Master Experiment Suite")
    parser.add_argument(
        "--fresh",
        action="store_true",
        help="Ignore pre-existing summary JSON and re-run all stages from scratch",
    )
    args = parser.parse_args()
    resume_mode = not args.fresh

    t_global = time.time()
    paths = configure_local_caches()
    hw = detect_hardware()
    device = torch.device(hw.device)
    print(
        f"=== scBridge-FM Master Experiment Suite ({'Fresh' if args.fresh else 'Resumable'}) | Device: {hw.device_name} ({hw.device}) | RAM: {hw.system_ram_gb} GB ===",
        flush=True,
    )

    raw = paths.data_raw
    p_pan_tr = raw / "hpancreas" / "demo_train.h5ad"
    p_pan_te = raw / "hpancreas" / "demo_test.h5ad"
    p_mye_tr = raw / "myeloid" / "reference_adata.h5ad"
    p_mye_te = raw / "myeloid" / "query_adata.h5ad"
    p_ms_tr = raw / "ms" / "c_data.h5ad"
    p_ms_te = raw / "ms" / "filtered_ms_adata.h5ad"
    p_lung = raw / "lung" / "Lung.h5ad"
    p_pbmc = raw / "pbmc10k" / "PBMC_10K.h5ad"

    required_raw = [p_pan_tr, p_pan_te, p_mye_tr, p_mye_te, p_ms_tr, p_ms_te, p_lung, p_pbmc]
    missing_raw = [p.relative_to(paths.root).as_posix() for p in required_raw if not p.exists()]
    if missing_raw:
        print("[ERROR] 缺少以下原始单细胞图谱文件，无法启动全量训练与复现实验：", flush=True)
        for rel in missing_raw:
            print(f"        - {rel}", flush=True)
        print("        请先运行: python scripts/download_datasets.py", flush=True)
        raise SystemExit(1)

    summary_path = paths.outputs_summary / "experiment_summary.json"
    has_local_run_artifacts = resume_mode and (
        any(paths.outputs_runs.glob("*.pt"))
        or any(paths.outputs_runs.glob("*.done"))
        or (paths.checkpoints / "pretrain_panorgan_base.pt").exists()
    )
    summary = _load_or_init_summary(summary_path, hw.to_dict(), load_existing=has_local_run_artifacts)

    # [0/6] Export curated compact demo slices for Web Workbench & Mac portability
    print("\n[0/6] Exporting compact real demo .h5ad slices...", flush=True)
    _export_demo_slice(p_pan_te, paths.data_demo / "hpancreas_demo.h5ad", max_cells=750, force=args.fresh)
    _export_demo_slice(p_mye_te, paths.data_demo / "myeloid_demo.h5ad", max_cells=700, force=args.fresh)
    _export_demo_slice(p_ms_te, paths.data_demo / "ms_demo.h5ad", max_cells=700, force=args.fresh)

    # [1/6] Load sparse matrices once in 32GB RAM for deterministic vocabulary selection
    print("\n[1/6] Loading multi-organ atlases into RAM & building gene vocabularies...", flush=True)
    pan_tr_m, pan_tr_g, _, _ = load_normalized_h5ad(p_pan_tr)
    mye_tr_m, mye_tr_g, _, _ = load_normalized_h5ad(p_mye_tr)
    ms_tr_m, ms_tr_g, _, _ = load_normalized_h5ad(p_ms_tr)
    lung_m, lung_g, _, _ = load_normalized_h5ad(p_lung)
    pbmc_m, pbmc_g, _, _ = load_normalized_h5ad(p_pbmc)

    vocab_pan_512 = select_hvg_vocab([(pan_tr_m, pan_tr_g), (lung_m, lung_g), (mye_tr_m, mye_tr_g)], n_genes=512)
    vocab_pan_1024 = select_hvg_vocab([(pan_tr_m, pan_tr_g), (lung_m, lung_g), (mye_tr_m, mye_tr_g)], n_genes=1024)
    vocab_pan_2048 = select_hvg_vocab([(pan_tr_m, pan_tr_g), (lung_m, lung_g), (mye_tr_m, mye_tr_g)], n_genes=2048)
    vocab_mye_1024 = select_hvg_vocab([(mye_tr_m, mye_tr_g), (lung_m, lung_g), (pbmc_m, pbmc_g)], n_genes=1024)
    vocab_ms_1024 = select_hvg_vocab([(ms_tr_m, ms_tr_g), (lung_m, lung_g)], n_genes=1024)

    del pan_tr_m, mye_tr_m, ms_tr_m, lung_m, pbmc_m
    cleanup_gpu_memory()

    all_organ_paths = [p_pan_tr, p_lung, p_mye_tr, p_ms_tr, p_pbmc]
    cfg_base = _make_cfg("base", use_rank=True, use_graph=True)
    cfg_light = _make_cfg("light", use_rank=True, use_graph=True)
    cfg_large = _make_cfg("large", use_rank=True, use_graph=True)

    # =========================================================================
    # [2/6] Stage-1 Self-Supervised Pretraining (All Epoch-Resumable)
    # =========================================================================
    print("\n[2/6] Stage-1 Self-Supervised Pretraining (Pan-Organ vs Single-Organ & Scaling Law)...", flush=True)

    # 2A. Pan-Organ Base (1024 genes, 6L, d=256, MGM + Contrastive)
    ckpt_pan_base = paths.checkpoints / "pretrain_panorgan_base.pt"
    ckpt_mgm_only = paths.checkpoints / "pretrain_panorgan_base_mgmonly.pt"
    if resume_mode and ckpt_pan_base.exists() and ckpt_mgm_only.exists():
        b_meta = torch.load(ckpt_pan_base, map_location="cpu", weights_only=False)
        coexpr_1024 = b_meta["coexpr_bias"]
        summary["pretraining"]["pan_organ_base_full"] = b_meta["summary"]
        summary["pretraining"]["pan_organ_base_mgm_only"] = torch.load(ckpt_mgm_only, map_location="cpu", weights_only=False)["summary"]
        print("  [RESUME-SKIP] Pan-Organ Base (Full & MGM-Only) pretrain checkpoints already complete.", flush=True)
    else:
        x_corp_1024, oid_1024, vmask_1024 = build_pan_organ_pretrain_corpus(all_organ_paths, vocab_pan_1024, max_cells_per_file=6000)
        coexpr_1024 = compute_coexpression_prior(x_corp_1024, top_k_neighbors=32, max_cells=25000)
        print(f"  Pan-Organ Base corpus: {x_corp_1024.shape} across {len(vmask_1024)} organs", flush=True)

        if resume_mode and ckpt_pan_base.exists():
            b_meta = torch.load(ckpt_pan_base, map_location="cpu", weights_only=False)
            summary["pretraining"]["pan_organ_base_full"] = b_meta["summary"]
            print("  [RESUME-SKIP] Pan-Organ Base (Full) already complete.", flush=True)
        else:
            _, pre_pan_base_sum = pretrain_foundation_model(
                cfg=cfg_base,
                x_corpus=x_corp_1024,
                coexpr_bias=coexpr_1024,
                device=device,
                organ_ids=oid_1024,
                organ_valid_masks=vmask_1024,
                epochs=6,
                batch_size=MODEL_TIERS["base"].batch_size,
                grad_accum=MODEL_TIERS["base"].grad_accum,
                lr=1e-3,
                use_contrastive=True,
                save_path=ckpt_pan_base,
                gene_vocab=vocab_pan_1024,
                resume=resume_mode,
            )
            summary["pretraining"]["pan_organ_base_full"] = pre_pan_base_sum
            _save_summary(summary_path, summary)
            cleanup_gpu_memory()

        # 2B. Pan-Organ Base (MGM Only, w/o Contrastive)
        print("  Pretraining Pan-Organ Base (MGM Only, w/o Contrastive)...", flush=True)
        _, pre_mgm_only_sum = pretrain_foundation_model(
            cfg=cfg_base,
            x_corpus=x_corp_1024,
            coexpr_bias=coexpr_1024,
            device=device,
            organ_ids=oid_1024,
            organ_valid_masks=vmask_1024,
            epochs=6,
            batch_size=MODEL_TIERS["base"].batch_size,
            grad_accum=MODEL_TIERS["base"].grad_accum,
            lr=1e-3,
            use_contrastive=False,
            save_path=ckpt_mgm_only,
            gene_vocab=vocab_pan_1024,
            resume=resume_mode,
        )
        summary["pretraining"]["pan_organ_base_mgm_only"] = pre_mgm_only_sum
        del x_corp_1024, oid_1024, vmask_1024
        _save_summary(summary_path, summary)
        cleanup_gpu_memory()

    # 2C. Single-Organ Base (Pancreas only)
    ckpt_single = paths.checkpoints / "pretrain_single_base.pt"
    if resume_mode and ckpt_single.exists():
        summary["pretraining"]["single_organ_base"] = torch.load(ckpt_single, map_location="cpu", weights_only=False)["summary"]
        print("  [RESUME-SKIP] Single-Organ Base pretrain checkpoint already complete.", flush=True)
    else:
        print("  Pretraining Single-Organ Base (Pancreas only)...", flush=True)
        x_single_1024, oid_s, vmask_s = build_pan_organ_pretrain_corpus([p_pan_tr], vocab_pan_1024)
        coexpr_single_1024 = compute_coexpression_prior(x_single_1024, top_k_neighbors=32)
        _, pre_single_sum = pretrain_foundation_model(
            cfg=cfg_base,
            x_corpus=x_single_1024,
            coexpr_bias=coexpr_single_1024,
            device=device,
            organ_ids=oid_s,
            organ_valid_masks=vmask_s,
            epochs=6,
            batch_size=MODEL_TIERS["base"].batch_size,
            grad_accum=MODEL_TIERS["base"].grad_accum,
            lr=1e-3,
            use_contrastive=True,
            save_path=ckpt_single,
            gene_vocab=vocab_pan_1024,
            resume=resume_mode,
        )
        summary["pretraining"]["single_organ_base"] = pre_single_sum
        del x_single_1024
        _save_summary(summary_path, summary)
        cleanup_gpu_memory()

    # 2D. Pan-Organ Light (512 genes, 4L, d=128 — Scaling Law + Mac CPU/8GB tier)
    ckpt_light = paths.checkpoints / "pretrain_panorgan_light.pt"
    if resume_mode and ckpt_light.exists():
        l_meta = torch.load(ckpt_light, map_location="cpu", weights_only=False)
        coexpr_512 = l_meta["coexpr_bias"]
        summary["pretraining"]["pan_organ_light"] = l_meta["summary"]
        print("  [RESUME-SKIP] Pan-Organ Light (512) pretrain checkpoint already complete.", flush=True)
    else:
        print("  Pretraining Pan-Organ Light (512 genes, 4L, d=128, full multi-organ corpus)...", flush=True)
        x_corp_512, oid_512, vmask_512 = build_pan_organ_pretrain_corpus(all_organ_paths, vocab_pan_512)
        coexpr_512 = compute_coexpression_prior(x_corp_512, top_k_neighbors=24, max_cells=25000)
        _, pre_light_sum = pretrain_foundation_model(
            cfg=cfg_light,
            x_corpus=x_corp_512,
            coexpr_bias=coexpr_512,
            device=device,
            organ_ids=oid_512,
            organ_valid_masks=vmask_512,
            epochs=8,
            batch_size=MODEL_TIERS["light"].batch_size,
            grad_accum=MODEL_TIERS["light"].grad_accum,
            lr=1.2e-3,
            use_contrastive=True,
            save_path=ckpt_light,
            gene_vocab=vocab_pan_512,
            resume=resume_mode,
        )
        summary["pretraining"]["pan_organ_light"] = pre_light_sum
        del x_corp_512, oid_512, vmask_512
        _save_summary(summary_path, summary)
        cleanup_gpu_memory()

    # 2E. Pan-Organ Large (2048 genes, 8L, d=384, 20M params — RTX 4060 8GB Flagship Stress Run!)
    ckpt_large = paths.checkpoints / "pretrain_panorgan_large.pt"
    if resume_mode and ckpt_large.exists():
        lg_meta = torch.load(ckpt_large, map_location="cpu", weights_only=False)
        coexpr_2048 = lg_meta["coexpr_bias"]
        summary["pretraining"]["pan_organ_large"] = lg_meta["summary"]
        print("  [RESUME-SKIP] Pan-Organ Large (2048) pretrain checkpoint already complete.", flush=True)
    else:
        print("  Pretraining Pan-Organ Large (2048 genes, 8L, d=384, 20.07M params, BF16 BioGraph-ISAB)...", flush=True)
        x_corp_2048, oid_2048, vmask_2048 = build_pan_organ_pretrain_corpus(all_organ_paths, vocab_pan_2048, max_cells_per_file=1400)
        coexpr_2048 = compute_coexpression_prior(x_corp_2048, top_k_neighbors=32, max_cells=7000)
        _, pre_large_sum = pretrain_foundation_model(
            cfg=cfg_large,
            x_corpus=x_corp_2048,
            coexpr_bias=coexpr_2048,
            device=device,
            organ_ids=oid_2048,
            organ_valid_masks=vmask_2048,
            epochs=4,
            batch_size=MODEL_TIERS["large"].batch_size,
            grad_accum=MODEL_TIERS["large"].grad_accum,
            lr=8e-4,
            use_contrastive=True,
            save_path=ckpt_large,
            gene_vocab=vocab_pan_2048,
            resume=resume_mode,
        )
        summary["pretraining"]["pan_organ_large"] = pre_large_sum
        del x_corp_2048, oid_2048, vmask_2048
        _save_summary(summary_path, summary)
        cleanup_gpu_memory()

    # Load pretrained state dicts for Stage-2
    sd_pan_base = torch.load(ckpt_pan_base, map_location="cpu", weights_only=False)["state_dict"]
    sd_mgm_only = torch.load(ckpt_mgm_only, map_location="cpu", weights_only=False)["state_dict"]
    sd_single = torch.load(ckpt_single, map_location="cpu", weights_only=False)["state_dict"]
    sd_light = torch.load(ckpt_light, map_location="cpu", weights_only=False)["state_dict"]
    sd_large = torch.load(ckpt_large, map_location="cpu", weights_only=False)["state_dict"]

    # =========================================================================
    # [3/6] Cross-Platform Benchmarks on 3 Real Human Organs (hPancreas, Myeloid, MS)
    # =========================================================================
    print("\n[3/6] Running Cross-Platform / Cross-Cohort Benchmarks (3 Real Human Organs)...", flush=True)

    # --- 3.1 Human Pancreas (Primary Benchmark) ---
    split_pan_1024 = build_benchmark_split(p_pan_tr, p_pan_te, "hpancreas", vocab_pan_1024)
    split_pan_1024.coexpr_bias = coexpr_1024

    mlp_ckpt = paths.checkpoints / "baseline_mlp_hpancreas.pt"
    if (
        resume_mode
        and "hpancreas" in summary["cross_platform_benchmarks"]
        and "Deep MLP" in summary["cross_platform_benchmarks"]["hpancreas"]
        and mlp_ckpt.exists()
    ):
        from scbridge_fm.baselines import BaselineMLP

        pan_baselines = {
            k: v
            for k, v in summary["cross_platform_benchmarks"]["hpancreas"].items()
            if k in {"PCA+kNN (Scanpy-style)", "Logistic Regression", "Linear SVM", "Deep MLP"}
        }
        pan_mlp = BaselineMLP(len(vocab_pan_1024), len(split_pan_1024.class_names), hidden=256).to(device)
        pan_mlp.load_state_dict(torch.load(mlp_ckpt, map_location=device, weights_only=True))
    else:
        pan_baselines, pan_mlp = run_all_baselines(split_pan_1024, device=device)
        torch.save(pan_mlp.state_dict(), mlp_ckpt)
        print("  [hPancreas] Baselines:", {k: v["macro_f1"] for k, v in pan_baselines.items()}, flush=True)

    model_pan_scratch, m_pan_scratch = finetune_cross_platform(
        cfg=cfg_base,
        split=split_pan_1024,
        device=device,
        pretrained_state_dict=None,
        finetune_mode="full",
        alignment_mode="coral",
        epochs=10,
        batch_size=64,
        lr=5e-4,
        save_path=paths.checkpoints / "scbridge_hpancreas_scratch.pt",
        resume=resume_mode,
    )
    model_pan_base, m_pan_base = finetune_cross_platform(
        cfg=cfg_base,
        split=split_pan_1024,
        device=device,
        pretrained_state_dict=sd_pan_base,
        finetune_mode="full",
        alignment_mode="coral",
        epochs=10,
        batch_size=64,
        lr=3.5e-4,
        save_path=paths.checkpoints / "scbridge_hpancreas_base.pt",
        resume=resume_mode,
    )
    summary["cross_platform_benchmarks"].setdefault("hpancreas", {}).update(
        {
            **pan_baselines,
            "scBridge-FM (Scratch)": m_pan_scratch,
            "scBridge-FM (Pan-Organ Base)": m_pan_base,
        }
    )
    _save_summary(summary_path, summary)

    # --- 3.2 Scaling Law on hPancreas (Light 512 / Base 1024 / Large 2048) ---
    print("  [Scaling Law] Fine-tuning Light (512) & Large (2048) on hPancreas...", flush=True)
    split_pan_512 = build_benchmark_split(p_pan_tr, p_pan_te, "hpancreas", vocab_pan_512)
    split_pan_512.coexpr_bias = coexpr_512
    _, m_pan_light = finetune_cross_platform(
        cfg=cfg_light,
        split=split_pan_512,
        device=device,
        pretrained_state_dict=sd_light,
        finetune_mode="full",
        alignment_mode="coral",
        epochs=12,
        batch_size=64,
        lr=4.5e-4,
        save_path=paths.checkpoints / "scbridge_hpancreas_light.pt",
        resume=resume_mode,
    )

    split_pan_2048 = build_benchmark_split(p_pan_tr, p_pan_te, "hpancreas", vocab_pan_2048)
    split_pan_2048.coexpr_bias = coexpr_2048
    _, m_pan_large = finetune_cross_platform(
        cfg=cfg_large,
        split=split_pan_2048,
        device=device,
        pretrained_state_dict=sd_large,
        finetune_mode="full",
        alignment_mode="coral",
        epochs=8,
        batch_size=32,
        grad_accum=2,
        lr=2.5e-4,
        save_path=paths.checkpoints / "scbridge_hpancreas_large.pt",
        resume=resume_mode,
    )
    summary["cross_platform_benchmarks"]["hpancreas"]["scBridge-FM (Pan-Organ Large)"] = m_pan_large
    summary["scaling_law_hpancreas"] = {
        "light_512": m_pan_light,
        "base_1024": m_pan_base,
        "large_2048": m_pan_large,
    }
    _save_summary(summary_path, summary)

    # --- 3.3 Pan-Cancer Myeloid Immune (Cross-Cancer Cohort Benchmark) ---
    print("\n  [Myeloid] Pretraining & Fine-tuning on Pan-Cancer Myeloid (77->24 batches)...", flush=True)
    ckpt_pre_mye = paths.checkpoints / "pretrain_myeloid_base.pt"
    if resume_mode and ckpt_pre_mye.exists():
        mye_meta = torch.load(ckpt_pre_mye, map_location="cpu", weights_only=False)
        coexpr_mye = mye_meta["coexpr_bias"]
        sd_mye_pre = mye_meta["state_dict"]
        pre_mye_sum = mye_meta["summary"]
        print("  [RESUME-SKIP] Myeloid pretrain checkpoint already complete.", flush=True)
    else:
        x_corp_mye, oid_mye, vmask_mye = build_pan_organ_pretrain_corpus([p_mye_tr, p_lung, p_pbmc, p_pan_tr], vocab_mye_1024, max_cells_per_file=5000)
        coexpr_mye = compute_coexpression_prior(x_corp_mye, top_k_neighbors=32, max_cells=20000)
        pre_mye_model, pre_mye_sum = pretrain_foundation_model(
            cfg=cfg_base,
            x_corpus=x_corp_mye,
            coexpr_bias=coexpr_mye,
            device=device,
            organ_ids=oid_mye,
            organ_valid_masks=vmask_mye,
            epochs=5,
            batch_size=64,
            grad_accum=1,
            lr=1e-3,
            use_contrastive=True,
            save_path=ckpt_pre_mye,
            gene_vocab=vocab_mye_1024,
            resume=resume_mode,
        )
        sd_mye_pre = {k: v.detach().cpu() for k, v in pre_mye_model.state_dict().items()}
        del pre_mye_model, x_corp_mye
        cleanup_gpu_memory()

    summary["pretraining"]["pan_organ_myeloid_base"] = pre_mye_sum
    if resume_mode and "myeloid" in summary["cross_platform_benchmarks"] and (paths.checkpoints / "scbridge_myeloid_base.pt").exists():
        print("  [RESUME-SKIP] Myeloid benchmark already complete.", flush=True)
    else:
        split_mye = build_benchmark_split(p_mye_tr, p_mye_te, "myeloid", vocab_mye_1024)
        split_mye.coexpr_bias = coexpr_mye
        mye_baselines, _ = run_all_baselines(split_mye, device=device)
        _, m_mye_scratch = finetune_cross_platform(
            cfg=cfg_base,
            split=split_mye,
            device=device,
            pretrained_state_dict=None,
            alignment_mode="coral",
            epochs=10,
            batch_size=64,
            lr=5e-4,
            save_path=paths.checkpoints / "scbridge_myeloid_scratch.pt",
            resume=resume_mode,
        )
        _, m_mye_base = finetune_cross_platform(
            cfg=cfg_base,
            split=split_mye,
            device=device,
            pretrained_state_dict=sd_mye_pre,
            alignment_mode="coral",
            epochs=10,
            batch_size=64,
            lr=3.5e-4,
            save_path=paths.checkpoints / "scbridge_myeloid_base.pt",
            resume=resume_mode,
        )
        summary["cross_platform_benchmarks"]["myeloid"] = {
            **mye_baselines,
            "scBridge-FM (Scratch)": m_mye_scratch,
            "scBridge-FM (Pan-Organ Base)": m_mye_base,
        }
    _save_summary(summary_path, summary)

    # --- 3.4 Multiple Sclerosis CNS (Healthy -> MS Disease Cross-Condition Benchmark) ---
    print("\n  [MS CNS] Pretraining & Fine-tuning on Healthy -> MS Brain Atlas...", flush=True)
    ckpt_pre_ms = paths.checkpoints / "pretrain_ms_base.pt"
    if resume_mode and ckpt_pre_ms.exists():
        ms_meta = torch.load(ckpt_pre_ms, map_location="cpu", weights_only=False)
        coexpr_ms = ms_meta["coexpr_bias"]
        sd_ms_pre = ms_meta["state_dict"]
        pre_ms_sum = ms_meta["summary"]
        print("  [RESUME-SKIP] MS CNS pretrain checkpoint already complete.", flush=True)
    else:
        x_corp_ms, oid_ms, vmask_ms = build_pan_organ_pretrain_corpus([p_ms_tr, p_lung, p_mye_tr], vocab_ms_1024, max_cells_per_file=5000)
        coexpr_ms = compute_coexpression_prior(x_corp_ms, top_k_neighbors=32, max_cells=20000)
        pre_ms_model, pre_ms_sum = pretrain_foundation_model(
            cfg=cfg_base,
            x_corpus=x_corp_ms,
            coexpr_bias=coexpr_ms,
            device=device,
            organ_ids=oid_ms,
            organ_valid_masks=vmask_ms,
            epochs=5,
            batch_size=64,
            grad_accum=1,
            lr=1e-3,
            use_contrastive=True,
            save_path=ckpt_pre_ms,
            gene_vocab=vocab_ms_1024,
            resume=resume_mode,
        )
        sd_ms_pre = {k: v.detach().cpu() for k, v in pre_ms_model.state_dict().items()}
        del pre_ms_model, x_corp_ms
        cleanup_gpu_memory()

    summary["pretraining"]["pan_organ_ms_base"] = pre_ms_sum
    if resume_mode and "ms" in summary["cross_platform_benchmarks"] and (paths.checkpoints / "scbridge_ms_base.pt").exists():
        print("  [RESUME-SKIP] MS CNS benchmark already complete.", flush=True)
    else:
        split_ms = build_benchmark_split(p_ms_tr, p_ms_te, "ms", vocab_ms_1024)
        split_ms.coexpr_bias = coexpr_ms
        ms_baselines, _ = run_all_baselines(split_ms, device=device)
        _, m_ms_scratch = finetune_cross_platform(
            cfg=cfg_base,
            split=split_ms,
            device=device,
            pretrained_state_dict=None,
            alignment_mode="coral",
            epochs=10,
            batch_size=64,
            lr=5e-4,
            save_path=paths.checkpoints / "scbridge_ms_scratch.pt",
            resume=resume_mode,
        )
        _, m_ms_base = finetune_cross_platform(
            cfg=cfg_base,
            split=split_ms,
            device=device,
            pretrained_state_dict=sd_ms_pre,
            alignment_mode="coral",
            epochs=10,
            batch_size=64,
            lr=3.5e-4,
            save_path=paths.checkpoints / "scbridge_ms_base.pt",
            resume=resume_mode,
        )
        summary["cross_platform_benchmarks"]["ms"] = {
            **ms_baselines,
            "scBridge-FM (Scratch)": m_ms_scratch,
            "scBridge-FM (Pan-Organ Base)": m_ms_base,
        }
    _save_summary(summary_path, summary)

    # =========================================================================
    # [4/6] Systematic Ablations & Few-Shot Curve on hPancreas (Every Run Resumable)
    # =========================================================================
    print("\n[4/6] Running Systematic Ablations & Few-Shot Label Efficiency Curve on hPancreas...", flush=True)
    ab = summary["ablations_hpancreas"]
    ab["Full (Pan-Organ + GraphBias + Rank + CORAL + Proto)"] = m_pan_base
    ab["Scratch (No Pretraining)"] = m_pan_scratch

    def _run_ablation(label: str, **kwargs: Any) -> None:
        slug = "".join(ch.lower() if ch.isalnum() else "_" for ch in label).strip("_")
        ab_ckpt = paths.outputs_runs / f"ablation_{slug}.pt"
        if resume_mode and label in ab and ab_ckpt.exists():
            print(f"  [RESUME-SKIP] Ablation '{label}' already recorded (F1={ab[label]['macro_f1']:.4f}).", flush=True)
            return
        print(f"  [Ablation] Running: {label} ...", flush=True)
        _, res = finetune_cross_platform(
            split=split_pan_1024, device=device, epochs=8, batch_size=64, save_path=ab_ckpt, resume=resume_mode, **kwargs
        )
        ab[label] = res
        _save_summary(summary_path, summary)

    # Pretraining source ablations
    _run_ablation("Single-Organ Pretrain", cfg=cfg_base, pretrained_state_dict=sd_single, alignment_mode="coral", lr=3.5e-4)
    _run_ablation("Pan-Organ Pretrain (MGM Only, w/o Contrastive)", cfg=cfg_base, pretrained_state_dict=sd_mgm_only, alignment_mode="coral", lr=3.5e-4)

    # Alignment loss ablations
    for amode, label in [("none", "w/o Domain Alignment (CE Only)"), ("mmd", "Alignment: RBF-MMD"), ("dann", "Alignment: DANN (GRL)")]:
        _run_ablation(label, cfg=cfg_base, pretrained_state_dict=sd_pan_base, alignment_mode=amode, lr=3.5e-4)

    # Architecture & loss component ablations
    cfg_no_graph = _make_cfg("base", use_rank=True, use_graph=False)
    _run_ablation("w/o Co-Expression Graph Bias", cfg=cfg_no_graph, pretrained_state_dict=sd_pan_base, alignment_mode="coral", lr=3.5e-4)
    cfg_no_rank = _make_cfg("base", use_rank=False, use_graph=True)
    _run_ablation("w/o Dual-Channel Rank Encoding", cfg=cfg_no_rank, pretrained_state_dict=sd_pan_base, alignment_mode="coral", lr=3.5e-4)
    _run_ablation("w/o Cosine Prototypical Head (Linear)", cfg=cfg_base, pretrained_state_dict=sd_pan_base, alignment_mode="coral", use_prototypical=False, lr=3.5e-4)
    _run_ablation("w/o Class-Balanced Weights", cfg=cfg_base, pretrained_state_dict=sd_pan_base, alignment_mode="coral", use_class_balanced=False, lr=3.5e-4)

    # Fine-tuning parameter efficiency ablations (Linear Probe vs LoRA r=8/16 vs Full)
    _run_ablation("Finetune: Linear Probe", cfg=cfg_base, pretrained_state_dict=sd_pan_base, finetune_mode="linear", alignment_mode="coral", lr=4e-4)
    _run_ablation("Finetune: LoRA (r=8)", cfg=cfg_base, pretrained_state_dict=sd_pan_base, finetune_mode="lora", lora_rank=8, alignment_mode="coral", lr=4e-4)
    _run_ablation("Finetune: LoRA (r=16)", cfg=cfg_base, pretrained_state_dict=sd_pan_base, finetune_mode="lora", lora_rank=16, alignment_mode="coral", lr=4e-4)
    _save_summary(summary_path, summary)

    # Few-Shot Label Efficiency Curve (1%, 5%, 10%, 25%, 100%)
    print("  [Few-Shot] Evaluating 1% / 5% / 10% / 25% / 100% label efficiency (Scratch vs Pretrained)...", flush=True)
    for frac in (0.01, 0.05, 0.10, 0.25):
        key = f"{int(frac * 100)}pct"
        fs_scr_ckpt = paths.outputs_runs / f"fewshot_{key}_scratch.pt"
        fs_pre_ckpt = paths.outputs_runs / f"fewshot_{key}_pretrained.pt"
        if resume_mode and key in summary["few_shot_hpancreas"] and fs_scr_ckpt.exists() and fs_pre_ckpt.exists():
            print(f"    [RESUME-SKIP] Few-shot {key} already recorded.", flush=True)
            continue
        _, m_fs_scr = finetune_cross_platform(
            cfg=cfg_base, split=split_pan_1024, device=device, pretrained_state_dict=None, alignment_mode="coral", label_fraction=frac, epochs=12, batch_size=48, lr=5e-4, save_path=fs_scr_ckpt, resume=resume_mode, verbose=False
        )
        _, m_fs_pre = finetune_cross_platform(
            cfg=cfg_base, split=split_pan_1024, device=device, pretrained_state_dict=sd_pan_base, alignment_mode="coral", label_fraction=frac, epochs=12, batch_size=48, lr=3.5e-4, save_path=fs_pre_ckpt, resume=resume_mode, verbose=False
        )
        summary["few_shot_hpancreas"][key] = {
            "fraction": frac,
            "scratch": {"accuracy": m_fs_scr["accuracy"], "macro_f1": m_fs_scr["macro_f1"], "rare_recall": m_fs_scr["rare_recall"]},
            "pretrained": {"accuracy": m_fs_pre["accuracy"], "macro_f1": m_fs_pre["macro_f1"], "rare_recall": m_fs_pre["rare_recall"]},
        }
        _save_summary(summary_path, summary)
        print(f"    Few-shot {key}: Scratch F1={m_fs_scr['macro_f1']:.4f} -> Pretrained F1={m_fs_pre['macro_f1']:.4f}", flush=True)

    summary["few_shot_hpancreas"]["100pct"] = {
        "fraction": 1.0,
        "scratch": {"accuracy": m_pan_scratch["accuracy"], "macro_f1": m_pan_scratch["macro_f1"], "rare_recall": m_pan_scratch["rare_recall"]},
        "pretrained": {"accuracy": m_pan_base["accuracy"], "macro_f1": m_pan_base["macro_f1"], "rare_recall": m_pan_base["rare_recall"]},
    }
    _save_summary(summary_path, summary)

    # =========================================================================
    # [5/6] Biological Validation: Marker Hit Rate, In-Silico Knockout & Open-Set Discovery
    # =========================================================================
    print("\n[5/6] Running Biological Interpretability, In-Silico Knockout & Open-Set Unseen Discovery...", flush=True)

    # 5A. Marker Hit Rate@10 comparison (Deep MLP vs Scratch vs Full scBridge-FM)
    stage5a_marker = paths.outputs_runs / "stage5a_marker_attribution.done"
    if resume_mode and "scbridge_full" in summary["marker_attribution"] and stage5a_marker.exists():
        print("  [RESUME-SKIP] Marker attribution already complete.", flush=True)
    else:
        attr_full = evaluate_marker_attribution_suite(
            model_pan_base, split_pan_1024.x_test, split_pan_1024.y_test, vocab_pan_1024, split_pan_1024.class_names, device=device
        )
        attr_scratch = evaluate_marker_attribution_suite(
            model_pan_scratch, split_pan_1024.x_test, split_pan_1024.y_test, vocab_pan_1024, split_pan_1024.class_names, device=device
        )

        mlp_hits = []
        mlp_per_class = {}
        for cid, cname in enumerate(split_pan_1024.class_names):
            idx = np.where(split_pan_1024.y_test == cid)[0]
            if len(idx) == 0:
                continue
            ig_mlp = compute_input_grad_mlp(pan_mlp, split_pan_1024.x_test[idx[:48]], cid, device=device)
            order = np.argsort(ig_mlp)[::-1][:15]
            top_g = [vocab_pan_1024[i] for i in order]
            hit = compute_marker_hit_rate(top_g, cname, top_k=10)
            mlp_per_class[cname] = {"top_genes": top_g, "marker_validation": hit}
            if hit["canonical_count"] > 0:
                mlp_hits.append(float(hit["hit_rate"]))

        summary["marker_attribution"] = {
            "deep_mlp": {
                "mean_marker_hit_rate": round(float(np.mean(mlp_hits)), 4) if mlp_hits else 0.0,
                "per_class": mlp_per_class,
            },
            "scbridge_scratch": attr_scratch,
            "scbridge_full": attr_full,
        }
        _save_summary(summary_path, summary)
        stage5a_marker.write_text("ok\n", encoding="utf-8")
        print(
            f"  Marker Hit Rate@10 | Deep MLP: {summary['marker_attribution']['deep_mlp']['mean_marker_hit_rate']:.4f} "
            f"| Scratch: {attr_scratch['mean_marker_hit_rate']:.4f} | scBridge-FM: {attr_full['mean_marker_hit_rate']:.4f}",
            flush=True,
        )

    # 5B. Systematic In-Silico Gene Knockout Screen + Double-Gene Synergy
    for ct_name in ("beta", "alpha", "acinar"):
        if ct_name not in split_pan_1024.class_names:
            continue
        stage5b_marker = paths.outputs_runs / f"stage5b_ko_{ct_name}.done"
        if resume_mode and ct_name in summary["in_silico_knockout"] and stage5b_marker.exists():
            print(f"  [RESUME-SKIP] KO screen for '{ct_name}' already complete.", flush=True)
            continue
        cid = split_pan_1024.class_names.index(ct_name)
        idx = np.where(split_pan_1024.y_test == cid)[0][:120]
        ko_res = run_systematic_knockout_screen(
            model_pan_base, split_pan_1024.x_test[idx], vocab_pan_1024, ct_name, cid, device=device, n_random_controls=25
        )
        summary["in_silico_knockout"][ct_name] = ko_res
        _save_summary(summary_path, summary)
        stage5b_marker.write_text("ok\n", encoding="utf-8")
        print(
            f"  [KO Screen: {ct_name}] Marker shift={ko_res['mean_marker_shift']:.4f} vs Control={ko_res['mean_control_shift']:.4f} "
            f"({ko_res['fold_enrichment']}x, p={ko_res['p_value']:.2e})",
            flush=True,
        )

    # 5C. Open-Set Unseen Cell-Type Discovery (Hold out pancreatic 'delta' completely from training!)
    unseen_target = "delta"
    openset_ckpt = paths.checkpoints / "scbridge_hpancreas_openset_delta.pt"
    if resume_mode and "hpancreas_holdout_delta" in summary["open_set_discovery"] and openset_ckpt.exists():
        print("  [RESUME-SKIP] Open-set 'delta' discovery already complete.", flush=True)
    elif unseen_target in split_pan_1024.class_names:
        print("  [Open-Set] Holding out 'delta' cells from training to evaluate unseen subtype discovery + DEG...", flush=True)
        unseen_cid = split_pan_1024.class_names.index(unseen_target)
        keep_tr = split_pan_1024.y_train != unseen_cid
        keep_val = split_pan_1024.y_val != unseen_cid
        known_names = [c for i, c in enumerate(split_pan_1024.class_names) if i != unseen_cid]
        old_to_new = {i: known_names.index(c) for i, c in enumerate(split_pan_1024.class_names) if i != unseen_cid}

        y_tr_open = np.array([old_to_new[int(y)] for y in split_pan_1024.y_train[keep_tr]], dtype=np.int64)
        y_val_open = np.array([old_to_new[int(y)] for y in split_pan_1024.y_val[keep_val]], dtype=np.int64)
        is_unseen_test = (split_pan_1024.y_test == unseen_cid).astype(np.int64)
        y_te_dummy = np.zeros(len(split_pan_1024.y_test), dtype=np.int64)

        open_split = BenchmarkSplit(
            dataset_name="hpancreas_openset_delta",
            gene_vocab=vocab_pan_1024,
            class_names=known_names,
            batch_names=split_pan_1024.batch_names,
            x_train=split_pan_1024.x_train[keep_tr],
            y_train=y_tr_open,
            b_train=split_pan_1024.b_train[keep_tr],
            x_val=split_pan_1024.x_val[keep_val],
            y_val=y_val_open,
            b_val=split_pan_1024.b_val[keep_val],
            x_test=split_pan_1024.x_test,
            y_test=y_te_dummy,
            b_test=split_pan_1024.b_test,
            coexpr_bias=split_pan_1024.coexpr_bias,
        )
        open_model, _ = finetune_cross_platform(
            cfg=cfg_base,
            split=open_split,
            device=device,
            pretrained_state_dict=sd_pan_base,
            alignment_mode="coral",
            epochs=10,
            batch_size=64,
            lr=3.5e-4,
            save_path=openset_ckpt,
            verbose=False,
            resume=resume_mode,
        )
        z_tr_o, _, _ = predict_embeddings_and_logits(open_model, open_split.x_train, device=device)
        z_q_o, _, _ = predict_embeddings_and_logits(open_model, open_split.x_test, device=device)
        open_res = evaluate_open_set_novelty_and_deg(
            z_tr_o, y_tr_open, z_q_o, open_split.x_test, is_unseen_test, vocab_pan_1024, n_known_classes=len(known_names)
        )
        open_res["held_out_cell_type"] = unseen_target
        summary["open_set_discovery"]["hpancreas_holdout_delta"] = open_res
        _save_summary(summary_path, summary)
        print(
            f"  [Open-Set Holdout '{unseen_target}'] AUROC={open_res['auroc_combined']:.4f} | AUPRC={open_res['auprc_combined']:.4f} "
            f"| Top DEGs={[d['gene'] for d in open_res['top_degs'][:8]]}",
            flush=True,
        )

    summary["total_wall_sec"] = round(summary.get("total_wall_sec", 0.0) + (time.time() - t_global), 1)
    _save_summary(summary_path, summary)
    cleanup_gpu_memory()
    print(f"\n[6/6] Master RTX 4060 Experiment Suite COMPLETE -> {summary_path}", flush=True)


if __name__ == "__main__":
    main()
