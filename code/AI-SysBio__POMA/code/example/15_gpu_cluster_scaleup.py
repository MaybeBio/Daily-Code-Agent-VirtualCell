#!/usr/bin/env python3
"""Step 15: End-to-End Multi-GPU LoRA Foundation Backbone Scale-Up for POMA & LogiCA-POMA.

Designed for execution on a single-node or multi-GPU cluster (e.g., 1x-8x A100/H100 GPUs)
via `torchrun` (`DistributedDataParallel` + `bfloat16` mixed precision).

Why this script is separated for GPU cluster execution:
  Local CPU execution (Steps 14a-14d) scales POMA using frozen foundation model embeddings
  (`SELFormer`, `ChemBERTa-77M-MTR`, `ESM-2-150M`, `AbLang2-Paired`) with multi-token
  substructure/regional cross-attention and 56/102-property distillation.
  On a GPU cluster, this script unlocks two additional scaling axes that are infeasible on CPU:
    1. End-to-End Low-Rank Adaptation (`LoRA`, rank r=16, alpha=32) of the biological foundation
       backbones (`SELFormer`, `ChemBERTa-77M-MTR`, `ESM-2-650M`, `AbLang2-Paired`) and the
       language encoder (`Qwen3-0.6B` / `Qwen3-1.7B`) directly from raw token sequences.
    2. Full-corpus token-level Perceiver resampling (`L` residue/atom tokens -> `M=8` latent
       substructure tokens) across all `249,455` ZINC + `32,382` zero-test ADMET molecules
       (`15.8M` molecule-property pairs) and all `141,916` decontaminated antibody chains +
       `287,687` AIntibody Dataset-2 phage-display clones.

Usage on GPU cluster:
  # 1. Verify environment & end-to-end LoRA gradient flow (runs in <10s on CPU or GPU):
  python scripts/15_gpu_cluster_scaleup.py --smoke-test

  # 2. Full multi-GPU scale-up (e.g., 4x or 8x A100/H100 GPUs):
  bash scripts/run_gpu_cluster.sh
"""

from __future__ import annotations

import argparse
import json
import math
import os
import sys
import time
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import torch
import torch.distributed as dist
import torch.nn as nn
import torch.nn.functional as F
from torch.nn.parallel import DistributedDataParallel as DDP
from torch.utils.data import DataLoader, Dataset, DistributedSampler

REPO_ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO_ROOT / "src"))

from poma.config import (
    EMBEDDINGS_DIR,
    PROCESSED_DATA_DIR,
    RAW_DATA_DIR,
    RESULTS_DIR,
)
from poma.models.architecture import POMAModel
from poma.models.logica_poma import LogiCAPOMAModel
from poma.models.losses import (
    analytical_gaussian_crps_loss,
    anchored_output_ranking_loss,
    generalized_masked_coordinate_loss,
)


class LoRALinear(nn.Module):
    """Parameter-efficient Low-Rank Adaptation (`LoRA`) wrapper around any `nn.Linear` layer.
    Freezes the pretrained weight `W_0` and learns `Delta W = (alpha / r) * B @ A`."""

    def __init__(self, base_linear: nn.Linear, rank: int = 16, alpha: float = 32.0, dropout: float = 0.05) -> None:
        super().__init__()
        self.base = base_linear
        for p in self.base.parameters():
            p.requires_grad = False

        in_features = base_linear.in_features
        out_features = base_linear.out_features
        self.rank = rank
        self.scaling = alpha / float(max(rank, 1))
        self.lora_drop = nn.Dropout(dropout)
        self.lora_A = nn.Parameter(torch.empty(rank, in_features))
        self.lora_B = nn.Parameter(torch.zeros(out_features, rank))
        nn.init.kaiming_uniform_(self.lora_A, a=math.sqrt(5))

    def forward(self, x: torch.Tensor) -> torch.Tensor:
        base_out = self.base(x)
        lora_out = (self.lora_drop(x) @ self.lora_A.T @ self.lora_B.T) * self.scaling
        return base_out + lora_out


def inject_lora_into_transformer(
    module: nn.Module,
    target_substrings: tuple[str, ...] = ("query", "key", "value", "q_proj", "k_proj", "v_proj", "dense"),
    rank: int = 16,
    alpha: float = 32.0,
    last_n_layers_only: int = 6,
) -> int:
    """Freeze a HuggingFace / PyTorch Transformer and inject `LoRALinear` into its top layers.
    Returns the number of injected LoRA linear adapters."""
    for p in module.parameters():
        p.requires_grad = False

    all_named = list(module.named_modules())
    # Identify layer indices if present (`layer.0`, `layers.12`, etc.)
    layer_ids: set[int] = set()
    for name, _ in all_named:
        parts = name.split(".")
        for i, pt in enumerate(parts[:-1]):
            if pt in ("layer", "layers", "blocks") and parts[i + 1].isdigit():
                layer_ids.add(int(parts[i + 1]))
    min_layer = max(layer_ids) - last_n_layers_only + 1 if layer_ids else 0

    replaced = 0
    for name, child in all_named:
        if not isinstance(child, nn.Linear):
            continue
        if "pooler" in name:
            continue
        if not any(t in name for t in target_substrings):
            continue
        # Check if inside top N layers
        parts = name.split(".")
        layer_num = None
        for i, pt in enumerate(parts[:-1]):
            if pt in ("layer", "layers", "blocks") and parts[i + 1].isdigit():
                layer_num = int(parts[i + 1])
                break
        if layer_num is not None and layer_num < min_layer:
            continue

        parent_name = ".".join(parts[:-1])
        attr_name = parts[-1]
        parent_mod = module.get_submodule(parent_name) if parent_name else module
        setattr(parent_mod, attr_name, LoRALinear(child, rank=rank, alpha=alpha))
        replaced += 1

    return replaced


class PerceiverTokenResampler(nn.Module):
    """Learnable Perceiver resampler compressing variable-length residue/atom token sequences
    `(B, L, D_in)` with attention mask `(B, L)` into `M` multi-token latent states `(B, M, D_out)`."""

    def __init__(self, in_dim: int, out_dim: int = 384, num_latents: int = 8, num_heads: int = 8, dropout: float = 0.10) -> None:
        super().__init__()
        self.num_latents = num_latents
        self.latents = nn.Parameter(torch.randn(1, num_latents, out_dim) * 0.02)
        self.kv_proj = nn.Sequential(
            nn.LayerNorm(in_dim),
            nn.Linear(in_dim, out_dim),
        )
        self.cross_attn = nn.MultiheadAttention(embed_dim=out_dim, num_heads=num_heads, dropout=dropout, batch_first=True)
        self.norm1 = nn.LayerNorm(out_dim)
        self.ffn = nn.Sequential(
            nn.Linear(out_dim, out_dim * 2),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(out_dim * 2, out_dim),
        )
        self.norm2 = nn.LayerNorm(out_dim)

    def forward(self, seq_hidden: torch.Tensor, attention_mask: torch.Tensor | None = None) -> torch.Tensor:
        b_sz = seq_hidden.shape[0]
        kv = self.kv_proj(seq_hidden)
        q = self.latents.expand(b_sz, -1, -1)
        key_padding_mask = (~attention_mask.bool()) if attention_mask is not None else None
        attn_out, _ = self.cross_attn(query=q, key=kv, value=kv, key_padding_mask=key_padding_mask, need_weights=False)
        h = self.norm1(q + attn_out)
        return self.norm2(h + self.ffn(h))


class EndToEndLoRAPOMAModel(nn.Module):
    """End-to-end LoRA-adapted Backbone + Perceiver Multi-Token Resampler (`M=8`) + `POMAModel`."""

    def __init__(
        self,
        backbone: nn.Module,
        backbone_hidden_dim: int,
        prompt_dim: int = 1024,
        num_latents: int = 8,
        latent_dim: int = 384,
        hidden_dim: int = 256,
        continuous_family: str = "low_rank_mvn",
        covariance_rank: int = 8,
        num_endpoints: int = 128,
    ) -> None:
        super().__init__()
        self.backbone = backbone
        self.resampler = PerceiverTokenResampler(in_dim=backbone_hidden_dim, out_dim=latent_dim, num_latents=num_latents)
        self.poma = POMAModel(
            bio_dim=latent_dim,
            prompt_dim=prompt_dim,
            hidden_dim=hidden_dim,
            continuous_family=continuous_family,
            covariance_rank=covariance_rank,
            num_endpoints_for_id_ablation=num_endpoints,
            use_language=True,
            use_cross_assay_attn=(continuous_family == "low_rank_mvn"),
            dropout=0.10,
        )

    def encode_tokens_from_ids(self, input_ids: torch.Tensor, attention_mask: torch.Tensor) -> torch.Tensor:
        out = self.backbone(input_ids=input_ids, attention_mask=attention_mask, output_hidden_states=True)
        last_h = out.hidden_states[-1] if hasattr(out, "hidden_states") and out.hidden_states is not None else out.last_hidden_state
        return self.resampler(last_h, attention_mask=attention_mask)

    def forward_multiproperty(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        prompt_bank: torch.Tensor,
        aux_tokens: torch.Tensor | None = None,
    ) -> torch.Tensor:
        bio_toks = self.encode_tokens_from_ids(input_ids, attention_mask)
        if aux_tokens is not None:
            bio_toks = torch.cat([bio_toks, aux_tokens], dim=1)
        return self.poma.encode_multiproperty_readout(bio_toks, prompt_bank)

    def forward(
        self,
        input_ids: torch.Tensor,
        attention_mask: torch.Tensor,
        prompt_bank: torch.Tensor,
        y: torch.Tensor | None = None,
        obs_mask: torch.Tensor | None = None,
        aux_tokens: torch.Tensor | None = None,
    ) -> torch.Tensor:
        h_g = self.forward_multiproperty(input_ids, attention_mask, prompt_bank, aux_tokens=aux_tokens)
        if y is None:
            return h_g
        lp = self.poma.cont_head.log_prob_masked(h_g, y, obs_mask=obs_mask, normalize_by_count=True)
        return generalized_masked_coordinate_loss(lp)


class PrecomputedMultiTokenDataset(Dataset):
    """High-throughput dataset over precomputed or live-tokenized `(N, M, D)` representations and `(N, P)` targets."""

    def __init__(self, bio_toks: np.ndarray, targets: np.ndarray, obs_mask: np.ndarray | None = None) -> None:
        self.bio_toks = bio_toks
        self.targets = targets
        self.obs_mask = obs_mask if obs_mask is not None else np.isfinite(targets)

    def __len__(self) -> int:
        return len(self.bio_toks)

    def __getitem__(self, idx: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor]:
        return (
            torch.tensor(self.bio_toks[idx], dtype=torch.float32),
            torch.tensor(self.targets[idx], dtype=torch.float32),
            torch.tensor(self.obs_mask[idx], dtype=torch.bool),
        )


def run_smoke_test() -> None:
    """Verify LoRA injection, Perceiver multi-token resampling, Paratope-Epitope cross-attention,
    and end-to-end gradient flow into LoRA `A, B` matrices in <5 seconds on CPU or GPU."""
    t0 = time.time()
    device = "cuda" if torch.cuda.is_available() else "cpu"
    print(f"[Smoke Test] Verifying End-to-End LoRA + Perceiver Resampler + POMA/LogiCA-POMA on device={device}...")

    class DummyTransformerBackbone(nn.Module):
        def __init__(self, vocab_size: int = 64, d_model: int = 128) -> None:
            super().__init__()
            self.emb = nn.Embedding(vocab_size, d_model)
            self.layers = nn.ModuleList(
                [
                    nn.ModuleDict(
                        {
                            "q_proj": nn.Linear(d_model, d_model),
                            "k_proj": nn.Linear(d_model, d_model),
                            "v_proj": nn.Linear(d_model, d_model),
                            "dense": nn.Linear(d_model, d_model),
                        }
                    )
                    for _ in range(4)
                ]
            )

        def forward(self, input_ids: torch.Tensor, attention_mask: torch.Tensor | None = None, output_hidden_states: bool = True) -> Any:
            h = self.emb(input_ids)
            for lyr in self.layers:
                h = h + F.gelu(lyr["dense"](lyr["q_proj"](h) + lyr["k_proj"](h) + lyr["v_proj"](h)))

            class _Out:
                hidden_states = (h,)
                last_hidden_state = h

            return _Out()

    backbone = DummyTransformerBackbone(vocab_size=64, d_model=128)
    n_lora = inject_lora_into_transformer(backbone, rank=8, alpha=16.0, last_n_layers_only=2)
    assert n_lora == 8, f"Expected 8 LoRA adapters in top 2 layers, got {n_lora}"

    e2e = EndToEndLoRAPOMAModel(
        backbone=backbone,
        backbone_hidden_dim=128,
        prompt_dim=64,
        num_latents=6,
        latent_dim=96,
        hidden_dim=128,
        continuous_family="low_rank_mvn",
        covariance_rank=4,
    ).to(device)

    ids = torch.randint(0, 64, (8, 24), device=device)
    msk = torch.ones((8, 24), dtype=torch.bool, device=device)
    prms = torch.randn(5, 64, device=device)
    y = torch.randn(8, 5, device=device)
    obs = torch.ones((8, 5), dtype=torch.bool, device=device)

    opt_smoke = torch.optim.AdamW(e2e.parameters(), lr=1e-3)
    for _ in range(2):
        opt_smoke.zero_grad()
        loss = e2e(ids, msk, prms, y=y, obs_mask=obs)
        loss.backward()
        opt_smoke.step()

    lora_a_grads = [
        p.grad.abs().sum().item()
        for n, p in e2e.named_parameters()
        if "lora_A" in n and p.grad is not None
    ]
    lora_b_grads = [
        p.grad.abs().sum().item()
        for n, p in e2e.named_parameters()
        if "lora_B" in n and p.grad is not None
    ]
    assert len(lora_a_grads) == 8 and all(g > 0.0 for g in lora_a_grads), "LoRA A adapters did not receive gradients!"
    assert len(lora_b_grads) == 8 and all(g > 0.0 for g in lora_b_grads), "LoRA B adapters did not receive gradients!"

    # Also test multi-token LogiCAPOMAModel Paratope-Epitope cross-attention
    lp_mod = LogiCAPOMAModel(ab_dim=96, ag_dim=96, prompt_dim=64, hidden_dim=128, covariance_rank=3).to(device)
    ab_tok = torch.randn(8, 6, 96, device=device)
    ag_tok = torch.randn(8, 3, 96, device=device)
    h_lp = lp_mod.encode_assay_readouts(ab_tok, ag_tok, prms)
    mu_lp, dv_lp, _ = lp_mod.cont_head(h_lp)
    loss_lp = (mu_lp - y).pow(2).mean() + dv_lp.mean()
    loss_lp.backward()

    print(
        f"[Smoke Test PASSED in {time.time() - t0:.2f}s] "
        f"Injected {n_lora} LoRA adapters, verified Perceiver M=6 token resampling, "
        f"LowRankMVN loss={float(loss.item()):.4f}, LogiCA-POMA Paratope-Epitope loss={float(loss_lp.item()):.4f}."
    )


def run_gpu_cluster_training(args: argparse.Namespace) -> None:
    """Execute full multi-GPU DDP + bf16 LoRA backbone fine-tuning and large-scale pretraining."""
    is_ddp = "RANK" in os.environ and "WORLD_SIZE" in os.environ
    if is_ddp:
        dist.init_process_group(backend="nccl" if torch.cuda.is_available() else "gloo")
        local_rank = int(os.environ.get("LOCAL_RANK", 0))
        rank = dist.get_rank()
        world_size = dist.get_world_size()
        if torch.cuda.is_available():
            torch.cuda.set_device(local_rank)
            device = f"cuda:{local_rank}"
        else:
            device = "cpu"
    else:
        rank = 0
        world_size = 1
        device = args.device if torch.cuda.is_available() or args.device == "cpu" else "cuda:0"

    use_amp = "cuda" in str(device) and torch.cuda.is_bf16_supported()
    amp_dtype = torch.bfloat16 if use_amp else torch.float32

    if rank == 0:
        print(
            f"=== Starting POMA GPU Cluster Scale-Up | world_size={world_size} | device={device} | bf16={use_amp} ==="
        )

    # 1. Stage A: True End-to-End Small-Molecule LoRA Backbone (`ChemBERTa-77M-MTR`) + Perceiver + POMA Pretraining
    if args.stage in ("all", "small-molecules"):
        if rank == 0:
            print("\n[Stage A] True End-to-End Small-Molecule LoRA (`ChemBERTa-77M-MTR`) + 56-Descriptor Pretraining...")
        from transformers import AutoModel, AutoTokenizer
        import importlib.util

        spec14a = importlib.util.spec_from_file_location("m14a", str(REPO_ROOT / "scripts" / "14a_scaleup_admet_pretraining.py"))
        assert spec14a is not None and spec14a.loader is not None
        m14a = importlib.util.module_from_spec(spec14a)
        spec14a.loader.exec_module(m14a)

        # Load ChemBERTa-77M-MTR with LoRA on top 4 transformer layers (skipping unused pooler.dense)
        cb_tok = AutoTokenizer.from_pretrained("DeepChem/ChemBERTa-77M-MTR")
        cb_base = AutoModel.from_pretrained("DeepChem/ChemBERTa-77M-MTR")
        n_lora_cb = inject_lora_into_transformer(cb_base, rank=args.lora_rank, alpha=args.lora_alpha, last_n_layers_only=4)
        if rank == 0:
            print(f"  Injected {n_lora_cb} LoRA adapters into ChemBERTa-77M-MTR.")

        cache = m14a.prepare_or_load_small_molecule_pretrain_cache(device="cpu")
        cb_npz = np.load(EMBEDDINGS_DIR / "admet_chemberta_embeddings.npz", allow_pickle=True)
        smiles_list = [str(s) for s in cb_npz["canonical_smiles"]]
        y_d56 = np.asarray(cache["admet_d56_norm"], dtype=np.float32)
        assert len(smiles_list) == len(y_d56), f"SMILES ({len(smiles_list)}) vs descriptor ({len(y_d56)}) mismatch!"

        prm_npz = np.load(EMBEDDINGS_DIR / "admet_prompt_embeddings_full.npz", allow_pickle=True)
        all_prms = m14a.whiten_prompt_subspace(np.concatenate([cache["pt_prompts_raw"], prm_npz["standard"]], axis=0))
        pt_prm_w = torch.tensor(all_prms[:56], dtype=torch.float32, device=device)

        enc_all = cb_tok(smiles_list, padding=True, truncation=True, max_length=128, return_tensors="pt")
        ids_all = enc_all["input_ids"]
        am_all = enc_all["attention_mask"]
        y_all_t = torch.tensor(np.nan_to_num(y_d56, nan=0.0), dtype=torch.float32)
        m_all_t = torch.tensor(np.isfinite(y_d56), dtype=torch.bool)

        class _TokenizedMolDataset(Dataset):
            def __len__(self) -> int:
                return len(ids_all)

            def __getitem__(self, idx: int) -> tuple[torch.Tensor, torch.Tensor, torch.Tensor, torch.Tensor]:
                return ids_all[idx], am_all[idx], y_all_t[idx], m_all_t[idx]

        ds = _TokenizedMolDataset()
        sampler = DistributedSampler(ds, num_replicas=world_size, rank=rank, shuffle=True) if is_ddp else None
        loader = DataLoader(ds, batch_size=args.batch_size, shuffle=(sampler is None), sampler=sampler, num_workers=2, pin_memory=("cuda" in str(device)))

        raw_model = EndToEndLoRAPOMAModel(
            backbone=cb_base,
            backbone_hidden_dim=int(cb_base.config.hidden_size),
            prompt_dim=pt_prm_w.shape[-1],
            num_latents=6,
            latent_dim=256,
            hidden_dim=384,
            continuous_family="low_rank_mvn",
            covariance_rank=8,
            num_endpoints=100,
        ).to(device)

        # Fit prompt & initial resampler bio standardizer on a reference minibatch
        raw_model.eval()
        with torch.no_grad():
            ref_toks = raw_model.encode_tokens_from_ids(ids_all[:256].to(device), am_all[:256].to(device))
            raw_model.poma.contextualizer.bio_std.fit_tensor(ref_toks, freeze=True)
            raw_model.poma.contextualizer.prompt_std.fit_tensor(pt_prm_w, freeze=True)

        model: nn.Module = raw_model
        if is_ddp:
            model = DDP(raw_model, device_ids=[int(str(device).split(":")[-1])] if "cuda" in str(device) else None, find_unused_parameters=False)

        lora_params = [p for n, p in raw_model.backbone.named_parameters() if p.requires_grad]
        head_params = list(raw_model.resampler.parameters()) + list(raw_model.poma.parameters())
        assert len(lora_params) == 2 * n_lora_cb, f"Expected {2 * n_lora_cb} LoRA params, got {len(lora_params)}"
        opt = torch.optim.AdamW(
            [
                {"params": lora_params, "lr": args.lr * 0.2, "weight_decay": 0.0},
                {"params": [p for n, p in raw_model.named_parameters() if p.requires_grad and "backbone." not in n and "gate" not in n], "lr": args.lr, "weight_decay": 2e-4},
                {"params": [p for n, p in raw_model.named_parameters() if p.requires_grad and "backbone." not in n and "gate" in n], "lr": args.lr * 2.0, "weight_decay": 0.0},
            ]
        )

        for ep in range(1, args.epochs + 1):
            if sampler is not None:
                sampler.set_epoch(ep)
            model.train()
            ep_loss = 0.0
            n_b = 0
            for b_ids, b_am, y_b, m_b in loader:
                b_ids = b_ids.to(device, non_blocking=True)
                b_am = b_am.to(device, non_blocking=True)
                y_b = y_b.to(device, non_blocking=True)
                m_b = m_b.to(device, non_blocking=True)
                p_sub = torch.randperm(56, device=device)[:16]
                opt.zero_grad()
                with torch.autocast(device_type="cuda" if "cuda" in str(device) else "cpu", dtype=amp_dtype, enabled=use_amp):
                    loss = model(b_ids, b_am, pt_prm_w[p_sub], y=y_b[:, p_sub], obs_mask=m_b[:, p_sub])
                loss.backward()
                torch.nn.utils.clip_grad_norm_(lora_params + head_params, 2.0)
                opt.step()
                ep_loss += float(loss.item())
                n_b += 1
            if rank == 0:
                lora_b_norm = float(sum(p.detach().float().norm().item() for n, p in raw_model.backbone.named_parameters() if "lora_B" in n))
                print(f"  [Small-Mol E2E LoRA Epoch {ep:2d}/{args.epochs}] loss={ep_loss / max(n_b, 1):.4f} | sum||lora_B||={lora_b_norm:.4f}")

        if rank == 0:
            lora_sd = {k: v.detach().cpu() for k, v in raw_model.backbone.state_dict().items() if "lora_" in k}
            torch.save(
                {"lora_backbone_state": lora_sd, "resampler_state": raw_model.resampler.state_dict(), "poma_state": raw_model.poma.state_dict()},
                EMBEDDINGS_DIR / "gpu_cluster_small_mol_poma_lora.pt",
            )
            print("  Saved genuine E2E LoRA + Perceiver + POMA checkpoint to data/embeddings/gpu_cluster_small_mol_poma_lora.pt")

    # 2. Stage B: True End-to-End Antibody LoRA (`scripts/24`) + Full Multi-Token Antibody / AbRank / AIntibody
    if args.stage in ("all", "antibodies") and rank == 0:
        print("\n[Stage B] Running E2E Antibody LoRA (`scripts/24`) + multi-token Antibody/AbRank/AIntibody evaluation...")
        import subprocess

        e2e_cmd = [sys.executable, str(REPO_ROOT / "scripts" / "24_gpu_e2e_lora_laplace_and_llm_scaling.py"), "--device", str(device), "--tasks", "lora"]
        if use_amp:
            e2e_cmd.append("--bf16")
        print(f"  Executing: {' '.join(e2e_cmd)}")
        subprocess.run(e2e_cmd, check=True)

        for script_name in [
            "14a_scaleup_admet_pretraining.py",
            "14b_scaleup_pmo_optimization.py",
            "14c_scaleup_antibodies_clinical_and_flab.py",
            "14d_scaleup_abrank_and_aintibody.py",
        ]:
            cmd = [sys.executable, str(REPO_ROOT / "scripts" / script_name), "--device", str(device)]
            if script_name == "14c_scaleup_antibodies_clinical_and_flab.py":
                cmd = cmd[:-2]
            print(f"  Executing: {' '.join(cmd)}")
            subprocess.run(cmd, check=True)

    if is_ddp:
        dist.destroy_process_group()


def main() -> None:
    parser = argparse.ArgumentParser(description="Multi-GPU LoRA Backbone & Multi-Token POMA Cluster Scale-Up.")
    parser.add_argument("--smoke-test", action="store_true", help="Run fast <10s verification of LoRA + Perceiver + POMA.")
    parser.add_argument("--stage", choices=["all", "small-molecules", "antibodies"], default="all")
    parser.add_argument("--epochs", type=int, default=15)
    parser.add_argument("--batch-size", type=int, default=256)
    parser.add_argument("--lr", type=float, default=1.5e-3)
    parser.add_argument("--lora-rank", type=int, default=16)
    parser.add_argument("--lora-alpha", type=float, default=32.0)
    parser.add_argument("--device", default="cuda" if torch.cuda.is_available() else "cpu")
    args = parser.parse_args()

    if args.smoke_test:
        run_smoke_test()
        return

    run_gpu_cluster_training(args)


if __name__ == "__main__":
    main()
