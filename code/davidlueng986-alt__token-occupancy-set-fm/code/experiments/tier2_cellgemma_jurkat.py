"""Kaggle GPU Kernel #4: Nadig Jurkat T-Cell CRISPRi (unseen_gene, N=40 conditions + 5 Official 2048t).
Completes 3-cell-line / 3-assay suite (K562 CRISPRa + HepG2 CRISPRi + Jurkat T-Cell CRISPRi)
for true multi-source Leave-One-Assay-Out (LOAO) Control-Set FiLM cross-platform evaluation!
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

OUT_DIR = Path("/kaggle/working/jurkat_out")
OUT_DIR.mkdir(parents=True, exist_ok=True)
MODEL_ID = "google/cellgemma-e4b"
SIGN_CFG = {"plus_0": 236862, "minus_0": 236772, "plus_next": 900, "minus_next": 753}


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
    last_logits, last_hidden = None, None
    for start in range(0, seq_len, chunk_size):
        end = min(start + chunk_size, seq_len)
        is_last = (end == seq_len)
        out = model(
            input_ids=input_ids[:, start:end],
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
def extract_occ(model, tokenizer, prompt: str, gene_token_ids: torch.Tensor, max_m: int = 32):
    t0 = time.perf_counter()
    G = gene_token_ids.shape[0]
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to("cuda:0")
    kv, cur_logits, h_last = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    enable_past_recording(kv)

    p_plus = np.zeros((max_m, G), dtype=np.float32)
    p_minus = np.zeros((max_m, G), dtype=np.float32)
    logit_plus = np.zeros((max_m, G), dtype=np.float32)
    logit_minus = np.zeros((max_m, G), dtype=np.float32)
    emitted_set = set()

    for step in range(max_m):
        plus_id = SIGN_CFG["plus_0"] if step == 0 else SIGN_CFG["plus_next"]
        minus_id = SIGN_CFG["minus_0"] if step == 0 else SIGN_CFG["minus_next"]
        pf = torch.softmax(cur_logits, dim=-1)
        p_pl, p_mn = float(pf[plus_id].item()), float(pf[minus_id].item())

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
        cs = "+" if best < G else "-"
        cg = best if best < G else best - G
        emitted_set.add(cg)

        if step + 1 < max_m:
            gid = int(gene_token_ids[cg].item())
            if cs == "-":
                out_nxt = model(input_ids=torch.tensor([[gid]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
            else:
                kv.crop(-1)
                out_nxt = model(input_ids=torch.tensor([[plus_id, gid]], device="cuda:0"), cache=kv, use_cache=True, logits_to_keep=1)
            cur_logits = out_nxt.logits[0, -1].float()
            del out_nxt

    del kv
    torch.cuda.empty_cache()
    return {"p_plus": p_plus, "p_minus": p_minus, "logit_plus": logit_plus, "logit_minus": logit_minus, "h_last": h_last, "elapsed_s": time.perf_counter() - t0}


@torch.no_grad()
def official_generate(model, tokenizer, prompt: str, max_new_tokens: int = 2048):
    t0 = time.perf_counter()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_id = tokenizer.eos_token_id
    inp = tokenizer(f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n", return_tensors="pt", add_special_tokens=False).to("cuda:0")
    kv, logits, _ = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    gen_ids = []
    for _ in range(max_new_tokens):
        l = logits / 0.7
        v, _ = torch.topk(l, 64)
        l = l.masked_fill(l < v[-1], float("-inf"))
        sl, si = torch.sort(l, descending=True)
        cp = torch.cumsum(torch.softmax(sl, dim=-1), dim=-1)
        m = cp > 0.95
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
    def dir_ap(sc, truth):
        ui = np.argsort(truth)[-top_k:]; di = np.argsort(truth)[:top_k]
        yu = np.zeros(G, dtype=np.int32); yu[ui] = 1
        yd = np.zeros(G, dtype=np.int32); yd[di] = 1
        return float(0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc))), float(0.5 * (average_precision_score(yu, sc) + average_precision_score(yd, -sc)))
    auc_t, _ = dir_ap(pred_delta, td)
    auc_r, pr_r = dir_ap(pred_res, tr)
    return {"pearson_delta": p_d, "r2_20": r2_20, "auc_tot": auc_t, "auc_res": auc_r, "pr_res": pr_r, "rho_res": rho_r, "p_res": p_r}


def main():
    model, tokenizer = load_cellgemma_t4()
    bundle = load_eval_bundle(DS_ROOT / "nadig_replogle_jurkat" / "unseen_gene")
    prior_mode = bundle.metadata.get("prior_mode", "cell")
    ds_spec = DATASET_SPECS[bundle.dataset]
    decoder, _, _ = load_decoder(MODEL_ID, ds_spec.decoder_name)
    task_slot = PRIOR_SPECS[prior_mode].task_slot
    gene_to_idx = {g.upper(): i for i, g in enumerate(bundle.genes)}
    vocab = tokenizer.get_vocab()
    gene_token_ids = torch.tensor([vocab.get(g.upper(), tokenizer.unk_token_id) for g in bundle.genes], dtype=torch.long, device="cuda:0")

    N = min(40, bundle.n_conditions)
    idxs = np.linspace(0, bundle.n_conditions - 1, N, dtype=int).tolist()
    P_p, P_m, L_p, L_m, H_l, TD, PD, TR, CTRLS = [], [], [], [], [], [], [], [], []
    off_rows = {"official": [], "signclamp": []}
    occ_t, off_t, off_toks, off_ws = [], [], [], []

    for i, b_idx in enumerate(idxs):
        ctrl0 = bundle.sampled_ctrls[b_idx, 0]
        base0 = bundle.sampled_baselines[b_idx, 0]
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[b_idx]), bundle.genes, ctrl0, base0, prior_mode)
        td = bundle.true_treated_mean[b_idx].astype(np.float32) - bundle.true_ctrl_mean[b_idx].astype(np.float32)
        pd = bundle.prior_delta[b_idx].astype(np.float32)
        tr = td - pd

        r = extract_occ(model, tokenizer, prompt, gene_token_ids, max_m=32)
        occ_t.append(r["elapsed_s"])
        P_p.append(r["p_plus"]); P_m.append(r["p_minus"])
        L_p.append(r["logit_plus"]); L_m.append(r["logit_minus"])
        H_l.append(r["h_last"]); TD.append(td); PD.append(pd); TR.append(tr); CTRLS.append(ctrl0.astype(np.float32))

        if i < 5:
            txt, nt, dt = official_generate(model, tokenizer, prompt, max_new_tokens=2048)
            off_t.append(dt); off_toks.append(nt)
            ro = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode="official")
            rs = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode="signclamp")
            off_rows["official"].append(eval_vec(ro.pred_delta, ro.pred_expr - base0, td, tr))
            off_rows["signclamp"].append(eval_vec(rs.pred_delta, rs.pred_expr - base0, td, tr))
            off_ws.append(ro.wrong_sign_frac)

        if (i + 1) % 5 == 0 or i == 0:
            print(f"  [Jurkat {i+1:2d}/{N}] occ={r['elapsed_s']:.1f}s", flush=True)

    P_p, P_m = np.stack(P_p), np.stack(P_m)
    L_p, L_m = np.stack(L_p), np.stack(L_m)
    TD, PD, TR = np.stack(TD), np.stack(PD), np.stack(TR)
    occ_dict = {}
    for g_val in (0.5, 0.9, 0.95, 1.0):
        dg = (g_val ** np.arange(32, dtype=np.float32))[None, :, None]
        occ_dict[f"Op_g{int(g_val*100)}"] = np.sum(dg * P_p, axis=1).astype(np.float32)
        occ_dict[f"Om_g{int(g_val*100)}"] = np.sum(dg * P_m, axis=1).astype(np.float32)
    np.savez_compressed(
        OUT_DIR / "jurkat_cache.npz",
        p_plus=P_p.astype(np.float16), p_minus=P_m.astype(np.float16),
        logit_plus=L_p.astype(np.float16), logit_minus=L_m.astype(np.float16),
        h_last=np.stack(H_l).astype(np.float16),
        true_delta=TD, prior_delta=PD, true_res=TR, ctrls=np.stack(CTRLS),
        **occ_dict,
    )

    summary = {"n": N, "occ_s": float(np.mean(occ_t)), "off_s": float(np.mean(off_t)), "off_toks": float(np.mean(off_toks)), "off_ws": float(np.mean(off_ws))}
    for m in [1, 4, 8, 16, 32]:
        disc = (0.95 ** np.arange(m))[None, :, None]
        Op = np.sum(disc * P_p[:, :m, :], axis=1); Om = np.sum(disc * P_m[:, :m, :], axis=1)
        lr = np.log((Op + 1e-8) / (Om + 1e-8)); lr_pmi = lr - lr.mean(axis=0, keepdims=True)
        for tag, mat in [(f"lr_m{m}", lr), (f"lr_pmi_m{m}", lr_pmi)]:
            evs = [eval_vec(PD[k] + 0.35 * np.std(PD[k]) * mat[k] / (np.std(mat[k]) + 1e-8), mat[k], TD[k], TR[k]) for k in range(N)]
            avg = {k: float(np.mean([x[k] for x in evs])) for k in evs[0]}
            summary[tag] = avg
            print(f"  Jurkat {tag:12s} | AUC_res={avg['auc_res']:.4f} PR_res={avg['pr_res']:.4f} AUC_tot={avg['auc_tot']:.4f} P_d={avg['pearson_delta']:.4f}", flush=True)
    for k in ("official", "signclamp"):
        summary[f"sub5_{k}"] = {m: float(np.mean([x[m] for x in off_rows[k]])) for m in off_rows[k][0]}
        print(f"  Jurkat sub5_{k:9s} | AUC_res={summary[f'sub5_{k}']['auc_res']:.4f} PR_res={summary[f'sub5_{k}']['pr_res']:.4f} P_d={summary[f'sub5_{k}']['pearson_delta']:.4f}", flush=True)
    (OUT_DIR / "jurkat_summary.json").write_text(json.dumps(summary, indent=2))
    print("DONE JURKAT!", flush=True)


if __name__ == "__main__":
    main()
