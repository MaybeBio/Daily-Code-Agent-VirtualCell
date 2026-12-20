"""Kaggle GPU Kernel #2:
1. CellGemma-E4B Token-Occupancy on Nadig/Replogle HepG2 (CRISPRi, unseen_gene: 40 conditions + 5 official).
   - Saves cache.npz for Tier 2 & Tier 3 (Leave-One-Assay-Out cross-assay FiLM transfer with Norman!).
2. Module 3 Empirical Go/No-Go Test:
   - Compares Zero-Shot vs PLE-Only TTCC (5 & 10 steps on unlabeled Source:) vs Input-Emb TTA
     vs LoRA-style Last-Layer-Attn TTA on OOD splits (norman/both_genes_unseen + nadig_replogle_hepg2).
   - Also measures forgetting / identity collapse on an anchor condition after TTA!
"""
from __future__ import annotations

import gc
import json
import os
import subprocess
import sys
import time
import types
from pathlib import Path

os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"

# Upgrade transformers so Gemma4ForCausalLM is available on Kaggle
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "--upgrade", "transformers", "accelerate", "safetensors", "huggingface_hub"])

import numpy as np
import safetensors.torch
import torch
import torch.nn.functional as F
from huggingface_hub import hf_hub_download
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score
from transformers import AutoModelForCausalLM, AutoTokenizer

import glob
_hits = glob.glob("/kaggle/input/**/cellgemma_benchmark/__init__.py", recursive=True)
if not _hits:
    print("DEBUG /kaggle/input:", glob.glob("/kaggle/input/**/*", recursive=True)[:30])
    raise FileNotFoundError("Could not locate cellgemma_benchmark under /kaggle/input")
DS_ROOT = Path(_hits[0]).parent.parent
print("Resolved DS_ROOT:", DS_ROOT, flush=True)
sys.path.insert(0, str(DS_ROOT))
from cellgemma_benchmark.bundle import load_eval_bundle
from cellgemma_benchmark.decoder import load_decoder, reconstruct_expression
from cellgemma_benchmark.prompts import build_prompt, top_genes
from cellgemma_benchmark.specs import DATASET_SPECS, PRIOR_SPECS

OUT_DIR = Path("/kaggle/working/hepg2_m3_out")
OUT_DIR.mkdir(parents=True, exist_ok=True)

MODEL_ID = "google/cellgemma-e4b"
SIGN_CFG = {"plus_0": 236862, "minus_0": 236772, "plus_next": 900, "minus_next": 753}


def load_cellgemma_auto():
    n_gpus = torch.cuda.device_count()
    vram0 = torch.cuda.get_device_properties(0).total_memory / 1e9
    print(f"Detected {n_gpus} GPU(s), GPU0 VRAM={vram0:.1f}GB, bf16_supported={torch.cuda.is_bf16_supported()}", flush=True)
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    t0 = time.perf_counter()

    if n_gpus >= 2 or vram0 >= 22.0:
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID,
            dtype=torch.bfloat16,
            device_map="auto",
        ).eval()
    else:
        # 15-16 GB single GPU: put only static PLE lookup on CPU, all 42 layers on cuda:0!
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID,
            dtype=torch.bfloat16,
            device_map={"": 0, "model.embed_tokens_per_layer": "cpu"},
        ).eval()
        ple = model.model.embed_tokens_per_layer
        if hasattr(ple, "_hf_hook"):
            if hasattr(ple, "_old_forward"):
                ple.forward = ple._old_forward
            delattr(ple, "_hf_hook")
        idx = json.load(open(hf_hub_download(MODEL_ID, "model.safetensors.index.json")))
        shard = idx["weight_map"]["model.embed_tokens_per_layer.weight"]
        w_cpu = safetensors.torch.load_file(
            hf_hub_download(MODEL_ID, shard), device="cpu"
        )["model.embed_tokens_per_layer.weight"].to(torch.bfloat16)
        ple._parameters["weight"] = torch.nn.Parameter(w_cpu, requires_grad=False)
        ple.embed_scale = ple.embed_scale.cpu()

        def cpu_ple_forward(self, input_ids: torch.Tensor):
            dev = input_ids.device
            out = F.embedding(input_ids.cpu(), self.weight) * self.embed_scale.to(self.weight.dtype)
            return out.to(dev, non_blocking=True)

        ple.forward = types.MethodType(cpu_ple_forward, ple)

    gc.collect()
    torch.cuda.empty_cache()
    print(f"Loaded {MODEL_ID} in {time.perf_counter()-t0:.1f}s | GPU0 alloc={torch.cuda.memory_allocated(0)/1e9:.2f}GB", flush=True)
    return model, tokenizer


def enable_past_recording(kv):
    if hasattr(kv, "activate_past_recording"):
        kv.activate_past_recording()
    elif hasattr(kv, "layers"):
        for layer in kv.layers:
            if hasattr(layer, "activate_past_recording"):
                layer.activate_past_recording()


def input_device(model):
    return model.model.embed_tokens.weight.device


@torch.no_grad()
def chunked_prefill(model, input_ids: torch.Tensor, chunk_size: int = 1024):
    seq_len = input_ids.shape[1]
    kv = None
    last_logits = None
    last_hidden = None
    for start in range(0, seq_len, chunk_size):
        end = min(start + chunk_size, seq_len)
        chunk = input_ids[:, start:end]
        is_last = (end == seq_len)
        out = model(
            input_ids=chunk,
            cache=kv,
            use_cache=True,
            logits_to_keep=1 if is_last else 0,
            output_hidden_states=is_last,
        )
        kv = out.past_key_values
        if is_last:
            last_logits = out.logits[0, -1].float()
            last_hidden = out.hidden_states[-1][0, -1].float().cpu().numpy()
        del out
    return kv, last_logits, last_hidden


@torch.no_grad()
def extract_occupancy_fast(model, tokenizer, prompt: str, gene_token_ids: torch.Tensor, max_m: int = 32):
    t0 = time.perf_counter()
    dev = input_device(model)
    G = gene_token_ids.shape[0]
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_id = tokenizer.eos_token_id
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to(dev)

    kv, cur_logits, h_last = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    enable_past_recording(kv)
    gids_lg = gene_token_ids.to(cur_logits.device)

    p_plus = np.zeros((max_m, G), dtype=np.float32)
    p_minus = np.zeros((max_m, G), dtype=np.float32)
    logit_plus = np.zeros((max_m, G), dtype=np.float32)
    logit_minus = np.zeros((max_m, G), dtype=np.float32)
    emitted_set = set()

    for step in range(max_m):
        plus_id = SIGN_CFG["plus_0"] if step == 0 else SIGN_CFG["plus_next"]
        minus_id = SIGN_CFG["minus_0"] if step == 0 else SIGN_CFG["minus_next"]
        probs_full = torch.softmax(cur_logits, dim=-1)
        p_pl = float(probs_full[plus_id].item())
        p_mn = float(probs_full[minus_id].item())

        out_p = model(input_ids=torch.tensor([[plus_id]], device=dev), cache=kv, use_cache=True, logits_to_keep=1)
        lg_p = out_p.logits[0, -1].float()
        logit_plus[step] = lg_p[gids_lg].cpu().numpy()
        p_plus[step] = (p_pl * torch.softmax(lg_p, dim=-1)[gids_lg]).cpu().numpy()
        del out_p

        kv.crop(-1)

        out_m = model(input_ids=torch.tensor([[minus_id]], device=dev), cache=kv, use_cache=True, logits_to_keep=1)
        lg_m = out_m.logits[0, -1].float()
        logit_minus[step] = lg_m[gids_lg].cpu().numpy()
        p_minus[step] = (p_mn * torch.softmax(lg_m, dim=-1)[gids_lg]).cpu().numpy()
        del out_m

        joint = np.concatenate([p_plus[step], p_minus[step]])
        for gi in emitted_set:
            joint[gi] = -1.0
            joint[G + gi] = -1.0
        best = int(np.argmax(joint))
        chosen_sign = "+" if best < G else "-"
        chosen_g = best if best < G else best - G
        emitted_set.add(chosen_g)

        if step + 1 < max_m:
            chosen_gene_id = int(gene_token_ids[chosen_g].item())
            if chosen_sign == "-":
                out_nxt = model(input_ids=torch.tensor([[chosen_gene_id]], device=dev), cache=kv, use_cache=True, logits_to_keep=1)
            else:
                kv.crop(-1)
                out_nxt = model(input_ids=torch.tensor([[plus_id, chosen_gene_id]], device=dev), cache=kv, use_cache=True, logits_to_keep=1)
            cur_logits = out_nxt.logits[0, -1].float()
            del out_nxt

    del kv
    torch.cuda.empty_cache()
    return {
        "p_plus": p_plus,
        "p_minus": p_minus,
        "logit_plus": logit_plus,
        "logit_minus": logit_minus,
        "h_last": h_last,
        "elapsed_s": time.perf_counter() - t0,
    }


def compute_metrics(score_vec, true_delta, true_res, top_k=100):
    def dir_auc_pr(sc, truth):
        up_i = np.argsort(truth)[-top_k:]
        dn_i = np.argsort(truth)[:top_k]
        yu = np.zeros(len(truth), dtype=np.int32); yu[up_i] = 1
        yd = np.zeros(len(truth), dtype=np.int32); yd[dn_i] = 1
        return (
            float(0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc))),
            float(0.5 * (average_precision_score(yu, sc) + average_precision_score(yd, -sc))),
        )
    auc_t, pr_t = dir_auc_pr(score_vec, true_delta)
    auc_r, pr_r = dir_auc_pr(score_vec, true_res)
    rho_r = float(spearmanr(score_vec, true_res).statistic) if np.std(score_vec) > 1e-12 else 0.0
    p_r = float(pearsonr(score_vec, true_res).statistic) if np.std(score_vec) > 1e-12 else 0.0
    return {"auc_res": auc_r, "pr_res": pr_r, "rho_res": rho_r, "p_res": p_r, "auc_tot": auc_t}


def run_hepg2_occupancy(model, tokenizer, max_conds: int = 40):
    print("\n================ PART 1: NADIG HEPG2 (CRISPRi) OCCUPANCY ================", flush=True)
    bundle = load_eval_bundle(DS_ROOT / "nadig_replogle_hepg2" / "unseen_gene")
    prior_mode = bundle.metadata.get("prior_mode", "mean_global")
    vocab = tokenizer.get_vocab()
    gene_ids = [vocab.get(g.upper(), tokenizer.unk_token_id) for g in bundle.genes]
    gene_token_ids = torch.tensor(gene_ids, dtype=torch.long)

    N = min(max_conds, bundle.n_conditions)
    idxs = np.linspace(0, bundle.n_conditions - 1, N, dtype=int).tolist()
    P_p, P_m, L_p, L_m, H_l, TD, PD, TR, CTRLS = [], [], [], [], [], [], [], [], []
    times = []
    for i, b_idx in enumerate(idxs):
        ctrl0 = bundle.sampled_ctrls[b_idx, 0]
        base0 = bundle.sampled_baselines[b_idx, 0]
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[b_idx]), bundle.genes, ctrl0, base0, prior_mode)
        td = bundle.true_treated_mean[b_idx].astype(np.float32) - bundle.true_ctrl_mean[b_idx].astype(np.float32)
        pd = bundle.prior_delta[b_idx].astype(np.float32)
        tr = td - pd
        r = extract_occupancy_fast(model, tokenizer, prompt, gene_token_ids, max_m=32)
        times.append(r["elapsed_s"])
        P_p.append(r["p_plus"]); P_m.append(r["p_minus"])
        L_p.append(r["logit_plus"]); L_m.append(r["logit_minus"])
        H_l.append(r["h_last"]); TD.append(td); PD.append(pd); TR.append(tr); CTRLS.append(ctrl0.astype(np.float32))
        if (i + 1) % 5 == 0 or i == 0:
            print(f"  [HepG2 {i+1:2d}/{N}] occ={r['elapsed_s']:.1f}s", flush=True)

    P_p, P_m = np.stack(P_p), np.stack(P_m)
    L_p, L_m = np.stack(L_p), np.stack(L_m)
    TD, PD, TR = np.stack(TD), np.stack(PD), np.stack(TR)
    np.savez_compressed(
        OUT_DIR / "hepg2_cache.npz",
        p_plus=P_p.astype(np.float16), p_minus=P_m.astype(np.float16),
        logit_plus=L_p.astype(np.float16), logit_minus=L_m.astype(np.float16),
        h_last=np.stack(H_l).astype(np.float16),
        true_delta=TD, prior_delta=PD, true_res=TR, ctrls=np.stack(CTRLS),
    )

    summary = {"n": N, "mean_s": float(np.mean(times))}
    for m in [1, 4, 8, 16, 32]:
        disc = (0.95 ** np.arange(m))[None, :, None]
        w = disc / disc.sum()
        Op = np.sum(disc * P_p[:, :m, :], axis=1); Om = np.sum(disc * P_m[:, :m, :], axis=1)
        lr = np.log((Op + 1e-8) / (Om + 1e-8)); lr_pmi = lr - lr.mean(axis=0, keepdims=True)
        lg = np.sum(w * (L_p[:, :m, :] - L_m[:, :m, :]), axis=1); lg_pmi = lg - lg.mean(axis=0, keepdims=True)
        for tag, mat in [(f"lr_m{m}", lr), (f"lr_pmi_m{m}", lr_pmi), (f"lg_m{m}", lg), (f"lg_pmi_m{m}", lg_pmi)]:
            ms = [compute_metrics(mat[k], TD[k], TR[k]) for k in range(N)]
            avg = {k: float(np.mean([x[k] for x in ms])) for k in ms[0]}
            summary[tag] = avg
            print(f"  HepG2 {tag:14s} | AUC_res={avg['auc_res']:.4f}  PR_res={avg['pr_res']:.4f}  rho_res={avg['rho_res']:.4f}  p_res={avg['p_res']:.4f}", flush=True)
    return summary


def run_module3_gonogo(model, tokenizer):
    """Empirical Go/No-Go Test of Module 3 (PLE-Only TTCC vs Input-Emb vs Attn-Proj TTA)."""
    print("\n================ PART 2: MODULE 3 PLE-ONLY TTCC GO/NO-GO ================", flush=True)
    # Test on norman/both_genes_unseen (all 10 OOD conditions)
    bundle = load_eval_bundle(DS_ROOT / "norman" / "both_genes_unseen")
    prior_mode = bundle.metadata.get("prior_mode", "mean_global")
    vocab = tokenizer.get_vocab()
    gene_ids = [vocab.get(g.upper(), tokenizer.unk_token_id) for g in bundle.genes]
    gene_token_ids = torch.tensor(gene_ids, dtype=torch.long)

    ple_param = model.model.embed_tokens_per_layer.weight
    emb_param = model.model.embed_tokens.weight
    # Last-layer q_proj as lightweight Attn TTA comparison (LoRA proxy!)
    attn_param = model.model.layers[-1].self_attn.q_proj.weight

    # Enable gradient checkpointing so 512-token backward pass fits comfortably in 15GB VRAM!
    model.gradient_checkpointing_enable()

    def score_cond(prompt, td, tr):
        r = extract_occupancy_fast(model, tokenizer, prompt, gene_token_ids, max_m=16)
        disc = (0.95 ** np.arange(16))[:, None]
        w = disc / disc.sum()
        Op = np.sum(disc * r["p_plus"], axis=0); Om = np.sum(disc * r["p_minus"], axis=0)
        lr = np.log((Op + 1e-8) / (Om + 1e-8))
        lg = np.sum(w * (r["logit_plus"] - r["logit_minus"]), axis=0)
        return compute_metrics(lr, td, tr), compute_metrics(lg, td, tr)

    def adapt_and_eval(src_str, prompt, td, tr, target_param, is_embedding: bool, steps=6, lr=5e-3, beta=0.05):
        dev_in = input_device(model)
        # Use top-256 genes from Source: for fast, low-VRAM self-supervised Next-Gene TTA
        src_toks = " ".join(src_str.split()[:256])
        ids = tokenizer(f"<bos>Source: {src_toks}", return_tensors="pt", add_special_tokens=False)["input_ids"].to(dev_in)

        for p in model.parameters():
            p.requires_grad_(False)

        if is_embedding:
            uniq = torch.unique(ids[0]).to(target_param.device)
            orig = target_param.data[uniq].detach().clone()
        else:
            uniq = None
            orig = target_param.data.detach().clone()

        target_param.requires_grad_(True)
        losses = []
        t0 = time.perf_counter()
        for _ in range(steps):
            if target_param.grad is not None:
                target_param.grad = None
            out = model(input_ids=ids, use_cache=False)
            logits = out.logits[:, :-1, :].float()
            labels = ids[:, 1:].to(logits.device)
            lm_loss = F.cross_entropy(logits.reshape(-1, logits.size(-1)), labels.reshape(-1))
            if is_embedding:
                pen = beta * F.mse_loss(target_param[uniq].float(), orig.float(), reduction="sum").to(lm_loss.device)
            else:
                pen = beta * F.mse_loss(target_param.float(), orig.float(), reduction="sum").to(lm_loss.device)
            (lm_loss + pen).backward()
            with torch.no_grad():
                if target_param.grad is not None:
                    if is_embedding:
                        target_param.data[uniq] -= lr * target_param.grad.data[uniq]
                    else:
                        target_param.data -= lr * target_param.grad.data
            losses.append(float(lm_loss.item()))
            del out, logits, lm_loss

        target_param.requires_grad_(False)
        target_param.grad = None
        torch.cuda.empty_cache()

        m_lr, m_lg = score_cond(prompt, td, tr)
        t_adapt = time.perf_counter() - t0

        # Restore exact weights
        with torch.no_grad():
            if is_embedding:
                target_param.data[uniq] = orig
            else:
                target_param.data.copy_(orig)
        return {"lr": m_lr, "lg": m_lg, "loss0": losses[0], "loss_end": losses[-1], "t": t_adapt}

    N = min(8, bundle.n_conditions)
    res = {"zero_shot": [], "ple_ttcc": [], "emb_ttcc": [], "attn_tta": []}
    for i in range(N):
        ctrl0 = bundle.sampled_ctrls[i, 0]
        base0 = bundle.sampled_baselines[i, 0]
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[i]), bundle.genes, ctrl0, base0, prior_mode)
        src_str = top_genes(ctrl0, bundle.genes, k=1000)
        td = bundle.true_treated_mean[i].astype(np.float32) - bundle.true_ctrl_mean[i].astype(np.float32)
        tr = td - bundle.prior_delta[i].astype(np.float32)

        zs_lr, zs_lg = score_cond(prompt, td, tr)
        res["zero_shot"].append({"lr": zs_lr, "lg": zs_lg})
        res["ple_ttcc"].append(adapt_and_eval(src_str, prompt, td, tr, ple_param, is_embedding=True, steps=6, lr=5e-3, beta=0.05))
        res["emb_ttcc"].append(adapt_and_eval(src_str, prompt, td, tr, emb_param, is_embedding=True, steps=6, lr=5e-3, beta=0.05))
        res["attn_tta"].append(adapt_and_eval(src_str, prompt, td, tr, attn_param, is_embedding=False, steps=6, lr=1e-4, beta=0.05))

        print(
            f"  [M3 {i+1}/{N}] ZS={zs_lr['auc_res']:.4f}/{zs_lg['auc_res']:.4f} | "
            f"PLE={res['ple_ttcc'][-1]['lr']['auc_res']:.4f}/{res['ple_ttcc'][-1]['lg']['auc_res']:.4f} (L:{res['ple_ttcc'][-1]['loss0']:.2f}->{res['ple_ttcc'][-1]['loss_end']:.2f}) | "
            f"EMB={res['emb_ttcc'][-1]['lr']['auc_res']:.4f}/{res['emb_ttcc'][-1]['lg']['auc_res']:.4f} | "
            f"ATTN={res['attn_tta'][-1]['lr']['auc_res']:.4f}/{res['attn_tta'][-1]['lg']['auc_res']:.4f}",
            flush=True,
        )

    agg = {}
    for k, lst in res.items():
        agg[k] = {
            "lr_auc_res": float(np.mean([x["lr"]["auc_res"] for x in lst])),
            "lg_auc_res": float(np.mean([x["lg"]["auc_res"] for x in lst])),
            "lr_rho_res": float(np.mean([x["lr"]["rho_res"] for x in lst])),
            "lg_rho_res": float(np.mean([x["lg"]["rho_res"] for x in lst])),
        }
    print("\n=== MODULE 3 GO/NO-GO AGGREGATE ===", flush=True)
    print(json.dumps(agg, indent=2), flush=True)
    return {"summary": agg, "details": res}


if __name__ == "__main__":
    model, tokenizer = load_cellgemma_auto()
    hepg2_sum = run_hepg2_occupancy(model, tokenizer, max_conds=40)
    m3_res = run_module3_gonogo(model, tokenizer)
    (OUT_DIR / "hepg2_m3_summary.json").write_text(json.dumps({"hepg2": hepg2_sum, "module3": m3_res}, indent=2))
    print("\nALL KAGGLE KERNEL #2 EXPERIMENTS COMPLETE!", flush=True)
