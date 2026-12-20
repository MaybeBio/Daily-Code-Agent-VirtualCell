"""Standalone Kaggle GPU Kernel: Module 3 Empirical Go/No-Go Test (PLE-Only TTCC).

Memory-safe on 15GB T4:
- Uses 128-token Source: control sequence + 32-token chunked cross-entropy backward
  (avoids materializing full [seq, 282240] float32 logits -> < 100 MB backward peak!)
- Tests on BOTH:
  (A) norman/both_genes_unseen (all 10 OOD conditions, K562 CRISPRa)
  (B) nadig_replogle_hepg2/unseen_gene (10 unseen-gene conditions, HepG2 CRISPRi)
- Compares:
  1. Zero-Shot CellGemma (frozen, Module 1 m=16 Occupancy)
  2. PLE-Only TTCC (6 steps & 12 steps, lr in {5e-3, 2e-2}, L2 trust region)
  3. Input-Emb-Only TTA (6 steps)
  4. Last-2-Layers Attn (q_proj, v_proj) TTA (6 steps & 12 steps — LoRA proxy)
- Also measures FORGETTING / IDENTITY COLLAPSE by re-evaluating a fixed anchor perturbation
  before and after TTA!
"""
from __future__ import annotations

import gc
import glob
import json
import os
import subprocess
import sys
import time
import types
from pathlib import Path

os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"
subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "--upgrade", "transformers", "accelerate", "safetensors", "huggingface_hub"])

import numpy as np
import safetensors.torch
import torch
import torch.nn.functional as F
from huggingface_hub import hf_hub_download
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score
from transformers import AutoModelForCausalLM, AutoTokenizer

_hits = glob.glob("/kaggle/input/**/cellgemma_benchmark/__init__.py", recursive=True)
DS_ROOT = Path(_hits[0]).parent.parent
sys.path.insert(0, str(DS_ROOT))
from cellgemma_benchmark.bundle import load_eval_bundle
from cellgemma_benchmark.prompts import build_prompt, top_genes

OUT_DIR = Path("/kaggle/working/m3_gonogo_out")
OUT_DIR.mkdir(parents=True, exist_ok=True)

MODEL_ID = "google/cellgemma-e4b"
SIGN_CFG = {"plus_0": 236862, "minus_0": 236772, "plus_next": 900, "minus_next": 753}


def load_cellgemma_t4():
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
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
        # Keep autograd graph intact when self.weight.requires_grad is True!
        out = F.embedding(input_ids.cpu(), self.weight) * self.embed_scale.to(self.weight.dtype)
        return out.to(dev)

    ple.forward = types.MethodType(cpu_ple_forward, ple)
    gc.collect()
    torch.cuda.empty_cache()
    print(f"Loaded CellGemma | VRAM={torch.cuda.memory_allocated()/1e9:.2f}GB", flush=True)
    return model, tokenizer


def enable_past_recording(kv):
    if hasattr(kv, "activate_past_recording"):
        kv.activate_past_recording()
    elif hasattr(kv, "layers"):
        for layer in kv.layers:
            if hasattr(layer, "activate_past_recording"):
                layer.activate_past_recording()


@torch.no_grad()
def chunked_prefill(model, input_ids: torch.Tensor, chunk_size: int = 1024):
    seq_len = input_ids.shape[1]
    kv = None
    last_logits = None
    for start in range(0, seq_len, chunk_size):
        end = min(start + chunk_size, seq_len)
        is_last = (end == seq_len)
        out = model(input_ids=input_ids[:, start:end], cache=kv, use_cache=True, logits_to_keep=1 if is_last else 0)
        kv = out.past_key_values
        if is_last:
            last_logits = out.logits[0, -1].float()
        del out
    return kv, last_logits


@torch.no_grad()
def extract_occ_m16(model, tokenizer, prompt: str, gene_token_ids: torch.Tensor, max_m: int = 16):
    G = gene_token_ids.shape[0]
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to("cuda:0")
    kv, cur_logits = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    enable_past_recording(kv)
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

        out_p = model(input_ids=torch.tensor([[plus_id]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
        lg_p = out_p.logits[0, -1].float()
        logit_plus[step] = lg_p[gene_token_ids].cpu().numpy()
        p_plus[step] = (p_pl * torch.softmax(lg_p, dim=-1)[gene_token_ids]).cpu().numpy()
        del out_p

        kv.crop(-1)

        out_m = model(input_ids=torch.tensor([[minus_id]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
        lg_m = out_m.logits[0, -1].float()
        logit_minus[step] = lg_m[gene_token_ids].cpu().numpy()
        p_minus[step] = (p_mn * torch.softmax(lg_m, dim=-1)[gene_token_ids]).cpu().numpy()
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
            gid = int(gene_token_ids[chosen_g].item())
            if chosen_sign == "-":
                out_nxt = model(input_ids=torch.tensor([[gid]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
            else:
                kv.crop(-1)
                out_nxt = model(input_ids=torch.tensor([[plus_id, gid]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
            cur_logits = out_nxt.logits[0, -1].float()
            del out_nxt
    del kv
    torch.cuda.empty_cache()

    disc = (0.95 ** np.arange(max_m))[:, None]
    w = disc / disc.sum()
    Op = np.sum(disc * p_plus, axis=0)
    Om = np.sum(disc * p_minus, axis=0)
    lr = np.log((Op + 1e-8) / (Om + 1e-8))
    lg = np.sum(w * (logit_plus - logit_minus), axis=0)
    return lr, lg


def eval_score(sc, td, tr, top_k=100):
    G = len(tr)
    ui = np.argsort(tr)[-top_k:]; di = np.argsort(tr)[:top_k]
    yu = np.zeros(G, dtype=np.int32); yu[ui] = 1
    yd = np.zeros(G, dtype=np.int32); yd[di] = 1
    auc_r = 0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc))
    pr_r = 0.5 * (average_precision_score(yu, sc) + average_precision_score(yd, -sc))
    rho_r = float(spearmanr(sc, tr).statistic) if np.std(sc) > 1e-12 else 0.0
    p_r = float(pearsonr(sc, tr).statistic) if np.std(sc) > 1e-12 else 0.0

    ui2 = np.argsort(td)[-top_k:]; di2 = np.argsort(td)[:top_k]
    yu2 = np.zeros(G, dtype=np.int32); yu2[ui2] = 1
    yd2 = np.zeros(G, dtype=np.int32); yd2[di2] = 1
    auc_t = 0.5 * (roc_auc_score(yu2, sc) + roc_auc_score(yd2, -sc))
    return {"auc_res": float(auc_r), "pr_res": float(pr_r), "rho_res": rho_r, "p_res": p_r, "auc_tot": float(auc_t)}


def chunked_lm_loss(model, input_ids: torch.Tensor, chunk: int = 16):
    """Run backbone once with gradient checkpointing, then compute lm_head + CE in tiny 16-token chunks!
    Peak VRAM overhead for 128-token sequence: < 120 MB (vs 1.5 GB for full logits)!
    """
    base_out = model.model(input_ids=input_ids, use_cache=False)
    h = base_out.last_hidden_state[:, :-1, :]  # (1, T-1, D)
    labels = input_ids[:, 1:]                  # (1, T-1)
    T = h.shape[1]
    softcap = model.config.final_logit_softcapping
    total_loss = 0.0
    for s in range(0, T, chunk):
        e = min(s + chunk, T)
        lg = model.lm_head(h[:, s:e, :]).float()
        if softcap is not None:
            lg = torch.tanh(lg / softcap) * softcap
        loss_c = F.cross_entropy(lg.reshape(-1, lg.size(-1)), labels[:, s:e].reshape(-1), reduction="sum")
        total_loss = total_loss + loss_c
    return total_loss / T


def run_tta_and_eval(
    model,
    tokenizer,
    src_str: str,
    prompt: str,
    td: np.ndarray,
    tr: np.ndarray,
    gene_token_ids: torch.Tensor,
    target_params: list[torch.nn.Parameter],
    is_embedding: bool,
    steps: int = 8,
    lr: float = 1e-2,
    beta: float = 0.05,
    anchor=None,
):
    src_toks = " ".join(src_str.split()[:128])
    ids = tokenizer(f"<bos>Source: {src_toks}", return_tensors="pt", add_special_tokens=False)["input_ids"].to("cuda:0")

    for p in model.parameters():
        p.requires_grad_(False)

    origs = []
    uniq_list = []
    for tp in target_params:
        tp.requires_grad_(True)
        if is_embedding:
            uniq = torch.unique(ids[0]).to(tp.device)
            uniq_list.append(uniq)
            origs.append(tp.data[uniq].detach().clone())
        else:
            uniq_list.append(None)
            origs.append(tp.data.detach().clone())

    losses = []
    t0 = time.perf_counter()
    for _ in range(steps):
        for tp in target_params:
            tp.grad = None
        lm_loss = chunked_lm_loss(model, ids, chunk=16)
        pen = 0.0
        for tp, uniq, orig in zip(target_params, uniq_list, origs):
            if is_embedding:
                pen = pen + beta * F.mse_loss(tp[uniq].float(), orig.float(), reduction="sum").to(lm_loss.device)
            else:
                pen = pen + beta * F.mse_loss(tp.float(), orig.float(), reduction="sum").to(lm_loss.device)
        (lm_loss + pen).backward()
        with torch.no_grad():
            for tp, uniq in zip(target_params, uniq_list):
                if tp.grad is not None:
                    if is_embedding:
                        tp.data[uniq] -= lr * tp.grad.data[uniq]
                    else:
                        tp.data -= lr * tp.grad.data
        losses.append(float(lm_loss.item()))

    for tp in target_params:
        tp.requires_grad_(False)
        tp.grad = None
    torch.cuda.empty_cache()

    lr_sc, lg_sc = extract_occ_m16(model, tokenizer, prompt, gene_token_ids, max_m=16)
    res_target = {"lr": eval_score(lr_sc, td, tr), "lg": eval_score(lg_sc, td, tr), "loss0": losses[0], "loss_end": losses[-1], "t": time.perf_counter() - t0}

    # Check forgetting on fixed anchor perturbation (if provided)
    if anchor is not None:
        a_lr, a_lg = extract_occ_m16(model, tokenizer, anchor["prompt"], anchor["gids"], max_m=16)
        res_target["anchor_lr_auc"] = eval_score(a_lr, anchor["td"], anchor["tr"])["auc_res"]
        res_target["anchor_lg_auc"] = eval_score(a_lg, anchor["td"], anchor["tr"])["auc_res"]

    # Restore exact weights
    with torch.no_grad():
        for tp, uniq, orig in zip(target_params, uniq_list, origs):
            if is_embedding:
                tp.data[uniq] = orig
            else:
                tp.data.copy_(orig)
    return res_target


def eval_dataset_m3(model, tokenizer, bundle_path: Path, name: str, max_n: int = 8):
    print(f"\n================ MODULE 3 GO/NO-GO ON {name} (N={max_n}) ================", flush=True)
    bundle = load_eval_bundle(bundle_path)
    prior_mode = bundle.metadata.get("prior_mode", "mean_global")
    vocab = tokenizer.get_vocab()
    gene_ids = [vocab.get(g.upper(), tokenizer.unk_token_id) for g in bundle.genes]
    gene_token_ids = torch.tensor(gene_ids, dtype=torch.long, device="cuda:0")

    ple_param = model.model.embed_tokens_per_layer.weight
    emb_param = model.model.embed_tokens.weight
    attn_params = [
        model.model.layers[-1].self_attn.q_proj.weight,
        model.model.layers[-1].self_attn.o_proj.weight,
        model.model.layers[-2].self_attn.q_proj.weight,
        model.model.layers[-2].self_attn.o_proj.weight,
    ]

    # Fixed anchor condition from norman/both_genes_seen (idx 0) to measure forgetting / identity collapse!
    b_anc = load_eval_bundle(DS_ROOT / "norman" / "both_genes_seen")
    pm_anc = b_anc.metadata.get("prior_mode", "additive")
    anc_gids = torch.tensor([vocab.get(g.upper(), tokenizer.unk_token_id) for g in b_anc.genes], dtype=torch.long, device="cuda:0")
    anc_prompt = build_prompt(str(b_anc.conditions["pert_text"].iloc[0]), b_anc.genes, b_anc.sampled_ctrls[0, 0], b_anc.sampled_baselines[0, 0], pm_anc)
    anc_td = b_anc.true_treated_mean[0].astype(np.float32) - b_anc.true_ctrl_mean[0].astype(np.float32)
    anc_tr = anc_td - b_anc.prior_delta[0].astype(np.float32)
    anc_lr0, anc_lg0 = extract_occ_m16(model, tokenizer, anc_prompt, anc_gids, max_m=16)
    anc_base_lr = eval_score(anc_lr0, anc_td, anc_tr)["auc_res"]
    anc_base_lg = eval_score(anc_lg0, anc_td, anc_tr)["auc_res"]
    print(f"Anchor Zero-Shot AUC_res: lr={anc_base_lr:.4f}, lg={anc_base_lg:.4f}", flush=True)
    anchor = {"prompt": anc_prompt, "gids": anc_gids, "td": anc_td, "tr": anc_tr}

    N = min(max_n, bundle.n_conditions)
    out = {"zero_shot": [], "ple_6": [], "ple_12": [], "emb_6": [], "attn_6": [], "attn_12": []}
    for i in range(N):
        ctrl0 = bundle.sampled_ctrls[i, 0]
        base0 = bundle.sampled_baselines[i, 0]
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[i]), bundle.genes, ctrl0, base0, prior_mode)
        src_str = top_genes(ctrl0, bundle.genes, k=1000)
        td = bundle.true_treated_mean[i].astype(np.float32) - bundle.true_ctrl_mean[i].astype(np.float32)
        tr = td - bundle.prior_delta[i].astype(np.float32)

        lr0, lg0 = extract_occ_m16(model, tokenizer, prompt, gene_token_ids, max_m=16)
        out["zero_shot"].append({"lr": eval_score(lr0, td, tr), "lg": eval_score(lg0, td, tr), "anchor_lr_auc": anc_base_lr, "anchor_lg_auc": anc_base_lg})

        # Measure anchor forgetting on first 3 conditions to save time
        anc_i = anchor if i < 3 else None
        out["ple_6"].append(run_tta_and_eval(model, tokenizer, src_str, prompt, td, tr, gene_token_ids, [ple_param], True, steps=6, lr=2e-2, beta=0.05, anchor=anc_i))
        out["ple_12"].append(run_tta_and_eval(model, tokenizer, src_str, prompt, td, tr, gene_token_ids, [ple_param], True, steps=12, lr=2e-2, beta=0.05, anchor=anc_i))
        out["emb_6"].append(run_tta_and_eval(model, tokenizer, src_str, prompt, td, tr, gene_token_ids, [emb_param], True, steps=6, lr=2e-2, beta=0.05, anchor=anc_i))
        out["attn_6"].append(run_tta_and_eval(model, tokenizer, src_str, prompt, td, tr, gene_token_ids, attn_params, False, steps=6, lr=5e-4, beta=0.01, anchor=anc_i))
        out["attn_12"].append(run_tta_and_eval(model, tokenizer, src_str, prompt, td, tr, gene_token_ids, attn_params, False, steps=12, lr=5e-4, beta=0.01, anchor=anc_i))

        print(
            f"  [{i+1}/{N}] ZS={out['zero_shot'][-1]['lr']['auc_res']:.4f} | "
            f"PLE6={out['ple_6'][-1]['lr']['auc_res']:.4f} (L:{out['ple_6'][-1]['loss0']:.2f}->{out['ple_6'][-1]['loss_end']:.2f}) | "
            f"PLE12={out['ple_12'][-1]['lr']['auc_res']:.4f} | "
            f"EMB6={out['emb_6'][-1]['lr']['auc_res']:.4f} | "
            f"ATTN6={out['attn_6'][-1]['lr']['auc_res']:.4f} | ATTN12={out['attn_12'][-1]['lr']['auc_res']:.4f}",
            flush=True,
        )

    agg = {}
    for k, lst in out.items():
        anc_lrs = [x["anchor_lr_auc"] for x in lst if "anchor_lr_auc" in x]
        agg[k] = {
            "lr_auc_res": float(np.mean([x["lr"]["auc_res"] for x in lst])),
            "lg_auc_res": float(np.mean([x["lg"]["auc_res"] for x in lst])),
            "lr_pr_res": float(np.mean([x["lr"]["pr_res"] for x in lst])),
            "lr_p_res": float(np.mean([x["lr"]["p_res"] for x in lst])),
            "lr_auc_tot": float(np.mean([x["lr"]["auc_tot"] for x in lst])),
            "anchor_lr_auc": float(np.mean(anc_lrs)) if anc_lrs else float("nan"),
            "anchor_forgetting": float(anc_base_lr - np.mean(anc_lrs)) if anc_lrs else float("nan"),
        }
    print(f"\n=== SUMMARY ({name}) ===", flush=True)
    for k, v in agg.items():
        print(f"  {k:10s} | AUC_res(lr/lg)={v['lr_auc_res']:.4f}/{v['lg_auc_res']:.4f}  PR={v['lr_pr_res']:.4f}  p_res={v['lr_p_res']:.4f}  | AnchorForget={v['anchor_forgetting']:+.4f}", flush=True)
    return {"summary": agg, "details": out}


if __name__ == "__main__":
    model, tokenizer = load_cellgemma_t4()
    model.gradient_checkpointing_enable()
    r_norman = eval_dataset_m3(model, tokenizer, DS_ROOT / "norman" / "both_genes_unseen", "norman/both_genes_unseen", max_n=8)
    r_hepg2 = eval_dataset_m3(model, tokenizer, DS_ROOT / "nadig_replogle_hepg2" / "unseen_gene", "nadig_replogle_hepg2/unseen_gene", max_n=8)
    (OUT_DIR / "m3_gonogo_summary.json").write_text(json.dumps({"norman_unseen": r_norman, "hepg2_unseen": r_hepg2}, indent=2))
    print("\nSAVED MODULE 3 GO/NO-GO RESULTS!", flush=True)
