"""Kaggle GPU Kernel #3: Official CellGemma Sampling (max_new_tokens=2048) + ExpressionDecoder
on Nadig/Replogle HepG2 (N=10 conditions matching hepg2_cache.npz indices!)
Provides exact apples-to-apples Official vs Token-Occupancy comparison on HepG2 CRISPRi,
including true long-generation wall-clock latency, wrong-sign fraction, Pearson Δ, DEG r2@20,
and genome-wide ROC-AUC / PR-AUC!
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
from cellgemma_benchmark.decoder import load_decoder, reconstruct_expression
from cellgemma_benchmark.prompts import build_prompt
from cellgemma_benchmark.specs import DATASET_SPECS, PRIOR_SPECS

OUT_DIR = Path("/kaggle/working/hepg2_official_out")
OUT_DIR.mkdir(parents=True, exist_ok=True)
MODEL_ID = "google/cellgemma-e4b"


def load_cellgemma_t4():
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, dtype=torch.bfloat16, device_map={"": 0, "model.embed_tokens_per_layer": "cpu"}
    ).eval()
    ple = model.model.embed_tokens_per_layer
    if hasattr(ple, "_hf_hook"):
        if hasattr(ple, "_old_forward"):
            ple.forward = ple._old_forward
        delattr(ple, "_hf_hook")
    idx = json.load(open(hf_hub_download(MODEL_ID, "model.safetensors.index.json")))
    shard = idx["weight_map"]["model.embed_tokens_per_layer.weight"]
    w_cpu = safetensors.torch.load_file(hf_hub_download(MODEL_ID, shard), device="cpu")["model.embed_tokens_per_layer.weight"].to(torch.bfloat16)
    ple._parameters["weight"] = torch.nn.Parameter(w_cpu, requires_grad=False)
    ple.embed_scale = ple.embed_scale.cpu()

    def cpu_ple_forward(self, input_ids: torch.Tensor):
        dev = input_ids.device
        out = F.embedding(input_ids.cpu(), self.weight) * self.embed_scale.to(self.weight.dtype)
        return out.to(dev, non_blocking=True)

    ple.forward = types.MethodType(cpu_ple_forward, ple)
    gc.collect()
    torch.cuda.empty_cache()
    return model, tokenizer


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
def official_generate(model, tokenizer, prompt: str, max_new_tokens: int = 2048, temperature: float = 0.7, top_k: int = 64, top_p: float = 0.95):
    t0 = time.perf_counter()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_id = tokenizer.eos_token_id
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to("cuda:0")
    kv, logits = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    gen_ids = []
    for _ in range(max_new_tokens):
        l = logits / temperature
        if top_k > 0:
            v, _ = torch.topk(l, min(top_k, l.size(-1)))
            l = l.masked_fill(l < v[-1], float("-inf"))
        if top_p < 1.0:
            sl, si = torch.sort(l, descending=True)
            cp = torch.cumsum(torch.softmax(sl, dim=-1), dim=-1)
            m = cp > top_p
            m[1:] = m[:-1].clone()
            m[0] = False
            l[si[m]] = float("-inf")
        nxt = int(torch.multinomial(torch.softmax(l, dim=-1), num_samples=1).item())
        if nxt == eos_id or nxt == eot_id:
            break
        gen_ids.append(nxt)
        out = model(input_ids=torch.tensor([[nxt]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
        logits = out.logits[0, -1].float()
        del out
    del kv
    torch.cuda.empty_cache()
    return tokenizer.decode(gen_ids, skip_special_tokens=True).strip(), len(gen_ids), time.perf_counter() - t0


def eval_vec(pred_delta, pred_res, td, tr, top_k=100):
    G = len(td)
    p_d = float(pearsonr(pred_delta, td).statistic) if np.std(pred_delta) > 1e-12 else 0.0
    p_r = float(pearsonr(pred_res, tr).statistic) if np.std(pred_res) > 1e-12 else 0.0
    rho_r = float(spearmanr(pred_res, tr).statistic) if np.std(pred_res) > 1e-12 else 0.0
    idx20 = np.argsort(np.abs(td))[-20:]
    r2_20 = float((pearsonr(pred_delta[idx20], td[idx20]).statistic) ** 2) if np.std(pred_delta[idx20]) > 1e-12 else 0.0
    idx100 = np.argsort(np.abs(td))[-100:]
    r2_100 = float((pearsonr(pred_delta[idx100], td[idx100]).statistic) ** 2) if np.std(pred_delta[idx100]) > 1e-12 else 0.0

    def dir_ap(sc, truth):
        ui = np.argsort(truth)[-top_k:]; di = np.argsort(truth)[:top_k]
        yu = np.zeros(G, dtype=np.int32); yu[ui] = 1
        yd = np.zeros(G, dtype=np.int32); yd[di] = 1
        return float(0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc))), float(0.5 * (average_precision_score(yu, sc) + average_precision_score(yd, -sc)))

    auc_t, _ = dir_ap(pred_delta, td)
    auc_r, pr_r = dir_ap(pred_res, tr)
    return {"pearson_delta": p_d, "r2_20": r2_20, "r2_100": r2_100, "auc_tot": auc_t, "auc_res": auc_r, "pr_res": pr_r, "rho_res": rho_r, "p_res": p_r}


def main():
    model, tokenizer = load_cellgemma_t4()
    bundle = load_eval_bundle(DS_ROOT / "nadig_replogle_hepg2" / "unseen_gene")
    prior_mode = bundle.metadata.get("prior_mode", "mean_global")
    ds_spec = DATASET_SPECS[bundle.dataset]
    decoder, _, _ = load_decoder(MODEL_ID, ds_spec.decoder_name)
    task_slot = PRIOR_SPECS[prior_mode].task_slot
    gene_to_idx = {g.upper(): i for i, g in enumerate(bundle.genes)}

    # Use first 10 indices of the exact 40-condition linspace used in hepg2_cache.npz!
    idxs40 = np.linspace(0, bundle.n_conditions - 1, 40, dtype=int).tolist()
    idxs10 = idxs40[:10]

    modes = {"prior": [], "official": [], "dedup": [], "signclamp": []}
    times, toks, ws_list, n_up_dn = [], [], [], []
    for pos, b_idx in enumerate(idxs10):
        ctrl0 = bundle.sampled_ctrls[b_idx, 0]
        base0 = bundle.sampled_baselines[b_idx, 0]
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[b_idx]), bundle.genes, ctrl0, base0, prior_mode)
        td = bundle.true_treated_mean[b_idx].astype(np.float32) - bundle.true_ctrl_mean[b_idx].astype(np.float32)
        pd = bundle.prior_delta[b_idx].astype(np.float32)
        tr = td - pd

        txt, nt, dt = official_generate(model, tokenizer, prompt, max_new_tokens=2048)
        times.append(dt); toks.append(nt)
        modes["prior"].append(eval_vec(pd, np.zeros_like(pd), td, tr))
        for mname in ("official", "dedup", "signclamp"):
            rec = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode=mname)
            modes[mname].append(eval_vec(rec.pred_delta, rec.pred_expr - base0, td, tr))
            if mname == "official":
                ws_list.append(rec.wrong_sign_frac)
                n_up_dn.append(rec.n_up + rec.n_dn)
        print(f"  [HepG2 Official {pos+1}/10] toks={nt} time={dt:.1f}s genes={n_up_dn[-1]} WS={ws_list[-1]*100:.1f}% AUC_res={modes['official'][-1]['auc_res']:.4f} P_d={modes['official'][-1]['pearson_delta']:.4f}", flush=True)

    summary = {"idxs": idxs10, "mean_tokens": float(np.mean(toks)), "mean_time_s": float(np.mean(times)), "mean_genes": float(np.mean(n_up_dn)), "mean_ws": float(np.mean(ws_list))}
    print("\n=== HEPG2 OFFICIAL BASELINE (N=10, max_new_tokens=2048) ===", flush=True)
    for mname, lst in modes.items():
        avg = {k: float(np.mean([x[k] for x in lst])) for k in lst[0]}
        summary[mname] = avg
        print(f"  {mname:12s} | Pearson_Δ={avg['pearson_delta']:.4f}  r2@20={avg['r2_20']:.4f}  r2@100={avg['r2_100']:.4f}  AUC_tot={avg['auc_tot']:.4f}  AUC_res={avg['auc_res']:.4f}  PR_res={avg['pr_res']:.4f}", flush=True)
    (OUT_DIR / "hepg2_official_summary.json").write_text(json.dumps(summary, indent=2))
    print("Saved to", OUT_DIR / "hepg2_official_summary.json", flush=True)


if __name__ == "__main__":
    main()
