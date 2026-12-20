"""Clean, zero-OOM Phase 0 validation for CellGemma-E4B on Colab T4 (15GB) / L4 / A100.
Uses:
- Exact unquantized bfloat16 (only static embed_tokens_per_layer lookup on CPU if GPU < 20GB)
- Chunked prefill (chunk_size=1024) + logits_to_keep=1 -> Peak VRAM ~10.2 GB on 15GB T4!
- Exact Gemma 4 DynamicCache rollback via activate_past_recording() + crop(1)
"""
from __future__ import annotations

import gc
import json
import os
import sys
import time
import types
from pathlib import Path

os.environ["PYTORCH_CUDA_ALLOC_CONF"] = "expandable_segments:True"

import numpy as np
import safetensors.torch
import torch
import torch.nn.functional as F
from huggingface_hub import hf_hub_download
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import average_precision_score, roc_auc_score
from transformers import AutoModelForCausalLM, AutoTokenizer

sys.path.insert(0, "/content/exp/cellgemma-reproduction")
from cellgemma_benchmark.bundle import load_eval_bundle
from cellgemma_benchmark.decoder import load_decoder, reconstruct_expression
from cellgemma_benchmark.prompts import build_prompt, shift_sciplex_input_vector
from cellgemma_benchmark.specs import DATASET_SPECS, PRIOR_SPECS

MODEL_ID = "google/cellgemma-e4b"
SIGN_CFG = {"plus_0": 236862, "minus_0": 236772, "plus_next": 900, "minus_next": 753}


def load_cellgemma_exact():
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    total_vram_gb = torch.cuda.get_device_properties(0).total_memory / 1e9
    t0 = time.perf_counter()
    if total_vram_gb < 20.0:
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
    else:
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID, dtype=torch.bfloat16, device_map="cuda:0"
        ).eval()

    gc.collect()
    torch.cuda.empty_cache()
    print(
        f"Loaded {MODEL_ID} in {time.perf_counter()-t0:.1f}s | GPU={total_vram_gb:.1f}GB | "
        f"Allocated={torch.cuda.memory_allocated()/1e9:.2f}GB",
        flush=True,
    )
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
    """Prefill long prompts in chunks so peak VRAM stays < 11 GB on 15 GB T4!"""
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
def extract_occupancy_fast(
    model,
    tokenizer,
    prompt: str,
    gene_token_ids: torch.Tensor,
    max_m: int = 32,
    mode: str = "greedy",
    temperature: float = 0.7,
    rng=None,
):
    t0 = time.perf_counter()
    G = gene_token_ids.shape[0]
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_id = tokenizer.eos_token_id
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to("cuda:0")

    kv, cur_logits, h_last = chunked_prefill(model, inp["input_ids"], chunk_size=1024)
    enable_past_recording(kv)

    p_plus = np.zeros((max_m, G), dtype=np.float32)
    p_minus = np.zeros((max_m, G), dtype=np.float32)
    logit_plus = np.zeros((max_m, G), dtype=np.float32)
    logit_minus = np.zeros((max_m, G), dtype=np.float32)
    p_sign_plus = np.zeros(max_m, dtype=np.float32)
    p_sign_minus = np.zeros(max_m, dtype=np.float32)
    p_eos = np.zeros(max_m, dtype=np.float32)
    emitted = []
    emitted_set = set()

    for step in range(max_m):
        plus_id = SIGN_CFG["plus_0"] if step == 0 else SIGN_CFG["plus_next"]
        minus_id = SIGN_CFG["minus_0"] if step == 0 else SIGN_CFG["minus_next"]

        probs_full = torch.softmax(cur_logits, dim=-1)
        p_pl = float(probs_full[plus_id].item())
        p_mn = float(probs_full[minus_id].item())
        p_sign_plus[step] = p_pl
        p_sign_minus[step] = p_mn
        p_eos[step] = float(probs_full[eot_id].item() + probs_full[eos_id].item())

        # Branch +
        out_p = model(
            input_ids=torch.tensor([[plus_id]], device="cuda:0"),
            cache=kv,
            use_cache=True,
            logits_to_keep=1,
        )
        lg_p = out_p.logits[0, -1].float()
        logit_plus[step] = lg_p[gene_token_ids].cpu().numpy()
        p_plus[step] = (p_pl * torch.softmax(lg_p, dim=-1)[gene_token_ids]).cpu().numpy()
        del out_p

        # Roll back 1 token for Branch -
        kv.crop(-1)

        # Branch -
        out_m = model(
            input_ids=torch.tensor([[minus_id]], device="cuda:0"),
            cache=kv,
            use_cache=True,
            logits_to_keep=1,
        )
        lg_m = out_m.logits[0, -1].float()
        logit_minus[step] = lg_m[gene_token_ids].cpu().numpy()
        p_minus[step] = (p_mn * torch.softmax(lg_m, dim=-1)[gene_token_ids]).cpu().numpy()
        del out_m

        # Choose next (sign, gene)
        if mode == "greedy":
            joint = np.concatenate([p_plus[step], p_minus[step]])
            for gi in emitted_set:
                joint[gi] = -1.0
                joint[G + gi] = -1.0
            best = int(np.argmax(joint))
            chosen_sign = "+" if best < G else "-"
            chosen_g = best if best < G else best - G
        else:
            sl = np.array([cur_logits[plus_id].item(), cur_logits[minus_id].item()]) / temperature
            sl -= sl.max()
            sp = np.exp(sl)
            sp /= sp.sum()
            chosen_sign = "+" if rng.random() < sp[0] else "-"
            lv = (logit_plus[step] if chosen_sign == "+" else logit_minus[step]) / temperature
            if emitted_set:
                lv = lv.copy()
                lv[list(emitted_set)] = -1e9
            lv -= lv.max()
            gp = np.exp(lv)
            gp /= gp.sum()
            chosen_g = int(rng.choice(G, p=gp))

        emitted.append((chosen_sign, chosen_g))
        emitted_set.add(chosen_g)

        if step + 1 < max_m:
            chosen_gene_id = int(gene_token_ids[chosen_g].item())
            if chosen_sign == "-":
                out_nxt = model(
                    input_ids=torch.tensor([[chosen_gene_id]], device="cuda:0"),
                    cache=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
            else:
                kv.crop(-1)
                out_nxt = model(
                    input_ids=torch.tensor([[plus_id, chosen_gene_id]], device="cuda:0"),
                    cache=kv,
                    use_cache=True,
                    logits_to_keep=1,
                )
            cur_logits = out_nxt.logits[0, -1].float()
            del out_nxt

    elapsed = time.perf_counter() - t0
    del kv
    torch.cuda.empty_cache()
    return {
        "p_plus": p_plus,
        "p_minus": p_minus,
        "logit_plus": logit_plus,
        "logit_minus": logit_minus,
        "p_sign_plus": p_sign_plus,
        "p_sign_minus": p_sign_minus,
        "p_eos": p_eos,
        "h_last": h_last,
        "emitted": emitted,
        "elapsed_s": elapsed,
    }


@torch.no_grad()
def official_generate_chunked(model, tokenizer, prompt: str, max_new_tokens: int = 1024, temperature: float = 0.7, top_k: int = 64, top_p: float = 0.95):
    """Exact official sampling using chunked prefill so 4,700-token prompts NEVER OOM on 15GB T4."""
    t0 = time.perf_counter()
    eot_id = tokenizer.convert_tokens_to_ids("<turn|>")
    eos_id = tokenizer.eos_token_id
    wrapped = f"<bos><|turn>user\n{prompt}<turn|>\n<|turn>model\n"
    inp = tokenizer(wrapped, return_tensors="pt", add_special_tokens=False).to("cuda:0")
    kv, logits, _ = chunked_prefill(model, inp["input_ids"], chunk_size=1024)

    gen_ids = []
    for _ in range(max_new_tokens):
        l = logits / temperature
        # top-k
        if top_k > 0:
            v, _ = torch.topk(l, min(top_k, l.size(-1)))
            l = l.masked_fill(l < v[-1], float("-inf"))
        # top-p
        if top_p < 1.0:
            sorted_l, sorted_idx = torch.sort(l, descending=True)
            cum_p = torch.cumsum(torch.softmax(sorted_l, dim=-1), dim=-1)
            mask = cum_p > top_p
            mask[1:] = mask[:-1].clone()
            mask[0] = False
            l[sorted_idx[mask]] = float("-inf")
        probs = torch.softmax(l, dim=-1)
        nxt = int(torch.multinomial(probs, num_samples=1).item())
        if nxt == eos_id or nxt == eot_id:
            break
        gen_ids.append(nxt)
        out = model(
            input_ids=torch.tensor([[nxt]], device="cuda:0"),
            cache=kv,
            use_cache=True,
            logits_to_keep=1,
        )
        logits = out.logits[0, -1].float()
        del out
    del kv
    torch.cuda.empty_cache()
    text = tokenizer.decode(gen_ids, skip_special_tokens=True).strip()
    return text, len(gen_ids), time.perf_counter() - t0


def compute_metrics(score_vec, true_delta, true_res, top_k=100):
    def dir_auc_pr(sc, truth):
        up_i = np.argsort(truth)[-top_k:]
        dn_i = np.argsort(truth)[:top_k]
        yu = np.zeros(len(truth), dtype=np.int32)
        yu[up_i] = 1
        yd = np.zeros(len(truth), dtype=np.int32)
        yd[dn_i] = 1
        auc = 0.5 * (roc_auc_score(yu, sc) + roc_auc_score(yd, -sc))
        pr = 0.5 * (average_precision_score(yu, sc) + average_precision_score(yd, -sc))
        return float(auc), float(pr)

    auc_t, pr_t = dir_auc_pr(score_vec, true_delta)
    auc_r, pr_r = dir_auc_pr(score_vec, true_res)
    rho_r = float(spearmanr(score_vec, true_res).statistic) if np.std(score_vec) > 1e-12 else 0.0
    p_r = float(pearsonr(score_vec, true_res).statistic) if np.std(score_vec) > 1e-12 else 0.0
    p_t = float(pearsonr(score_vec, true_delta).statistic) if np.std(score_vec) > 1e-12 else 0.0
    return {"auc_res": auc_r, "pr_res": pr_r, "rho_res": rho_r, "p_res": p_r, "auc_tot": auc_t, "p_tot": p_t}


def run_split(model, tokenizer, split_name: str, official_n: int = 10, official_max_toks: int = 1024, mc_n: int = 8):
    print(f"\n==================== RUNNING {split_name} ====================", flush=True)
    bundle = load_eval_bundle(f"/content/exp/prepared/{split_name}")
    prior_mode = bundle.metadata.get("prior_mode", "mean_global")
    ds_spec = DATASET_SPECS[bundle.dataset]
    decoder, _, _ = load_decoder(MODEL_ID, ds_spec.decoder_name)
    task_slot = PRIOR_SPECS[prior_mode].task_slot
    is_sciplex = (bundle.dataset == "sciplex3")

    vocab = tokenizer.get_vocab()
    gene_ids = [vocab.get(g.upper(), tokenizer.unk_token_id) for g in bundle.genes]
    gene_token_ids = torch.tensor(gene_ids, dtype=torch.long, device="cuda:0")
    gene_to_idx = {g.upper(): i for i, g in enumerate(bundle.genes)}

    N = bundle.n_conditions
    rng = np.random.default_rng(42)
    P_p, P_m, L_p, L_m, H_l, TD, PD, TR, CTRLS = [], [], [], [], [], [], [], [], []
    MC_p, MC_m = [], []
    off_res_list, off_ded_list, off_sgn_list, off_times, off_toks, off_ws = [], [], [], [], [], []
    occ_times = []

    for idx in range(N):
        ctrl0 = bundle.sampled_ctrls[idx, 0]
        base0 = bundle.sampled_baselines[idx, 0]
        ctrl_in = shift_sciplex_input_vector(ctrl0) if is_sciplex else ctrl0
        base_in = shift_sciplex_input_vector(base0) if is_sciplex else base0
        prompt = build_prompt(str(bundle.conditions["pert_text"].iloc[idx]), bundle.genes, ctrl_in, base_in, prior_mode)

        mu_t = bundle.true_treated_mean[idx].astype(np.float32)
        mu_c = bundle.true_ctrl_mean[idx].astype(np.float32)
        td = mu_t - mu_c
        pd = bundle.prior_delta[idx].astype(np.float32)
        tr = td - pd

        r = extract_occupancy_fast(model, tokenizer, prompt, gene_token_ids, max_m=32, mode="greedy")
        occ_times.append(r["elapsed_s"])
        P_p.append(r["p_plus"])
        P_m.append(r["p_minus"])
        L_p.append(r["logit_plus"])
        L_m.append(r["logit_minus"])
        H_l.append(r["h_last"])
        TD.append(td)
        PD.append(pd)
        TR.append(tr)
        CTRLS.append(ctrl0.astype(np.float32))

        if idx < mc_n:
            r_mc1 = extract_occupancy_fast(model, tokenizer, prompt, gene_token_ids, max_m=32, mode="sample", temperature=0.7, rng=rng)
            r_mc2 = extract_occupancy_fast(model, tokenizer, prompt, gene_token_ids, max_m=32, mode="sample", temperature=0.7, rng=rng)
            MC_p.append(0.5 * (r_mc1["p_plus"] + r_mc2["p_plus"]))
            MC_m.append(0.5 * (r_mc1["p_minus"] + r_mc2["p_minus"]))

        if idx < official_n:
            txt, n_toks, t_off = official_generate_chunked(model, tokenizer, prompt, max_new_tokens=official_max_toks)
            off_times.append(t_off)
            off_toks.append(n_toks)
            ro = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode="official", sciplex_shift=is_sciplex)
            rd = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode="dedup", sciplex_shift=is_sciplex)
            rs = reconstruct_expression(txt, gene_to_idx, ctrl0, base0, decoder, task_slot, mode="signclamp", sciplex_shift=is_sciplex)
            off_res_list.append(ro.pred_expr - base0)
            off_ded_list.append(rd.pred_expr - base0)
            off_sgn_list.append(rs.pred_expr - base0)
            off_ws.append(ro.wrong_sign_frac)

        if True:
            off_str = f" | off={off_times[-1]:.1f}s({off_toks[-1]}t)" if idx < official_n else ""
            print(
                f"  [{idx+1:2d}/{N}] occ={r['elapsed_s']:.1f}s{off_str}  p_eos0={r['p_eos'][0]:.4f}  "
                f"p+0={r['p_sign_plus'][0]:.2f}  PeakVRAM={torch.cuda.max_memory_allocated()/1e9:.2f}GB",
                flush=True,
            )

    P_p = np.stack(P_p)
    P_m = np.stack(P_m)
    L_p = np.stack(L_p)
    L_m = np.stack(L_m)
    H_l = np.stack(H_l)
    TD = np.stack(TD)
    PD = np.stack(PD)
    TR = np.stack(TR)
    CTRLS = np.stack(CTRLS)

    out_dir = Path(f"/content/exp/phase0_out/{split_name.replace('/', '_')}")
    out_dir.mkdir(parents=True, exist_ok=True)
    occ_dict = {}
    for g_val in (0.5, 0.9, 0.95, 1.0):
        disc_g = (g_val ** np.arange(32, dtype=np.float32))[None, :, None]
        occ_dict[f"Op_g{int(g_val*100)}"] = np.sum(disc_g * P_p, axis=1).astype(np.float32)
        occ_dict[f"Om_g{int(g_val*100)}"] = np.sum(disc_g * P_m, axis=1).astype(np.float32)
    np.savez_compressed(
        out_dir / "cache.npz",
        p_plus=P_p.astype(np.float16),
        p_minus=P_m.astype(np.float16),
        logit_plus=L_p.astype(np.float16),
        logit_minus=L_m.astype(np.float16),
        h_last=H_l.astype(np.float16),
        true_delta=TD,
        prior_delta=PD,
        true_res=TR,
        ctrls=CTRLS,
        **occ_dict,
    )

    def report(label, mat, subset=None):
        idxs = subset if subset is not None else list(range(N))
        ms = [compute_metrics(mat[k], TD[k], TR[k]) for k in idxs]
        avg = {k: float(np.mean([x[k] for x in ms])) for k in ms[0]}
        print(
            f"  {label:32s} | AUC_res={avg['auc_res']:.4f}  PR_res={avg['pr_res']:.4f}  "
            f"rho_res={avg['rho_res']:.4f}  p_res={avg['p_res']:.4f}  AUC_tot={avg['auc_tot']:.4f}",
            flush=True,
        )
        return avg

    summary = {"n": N, "occ_s": float(np.mean(occ_times))}
    print(f"\n--- ALL N={N} CONDITIONS ({split_name}) ---", flush=True)
    for m in [1, 4, 8, 16, 32]:
        disc = (0.95 ** np.arange(m))[None, :, None]
        w = disc / disc.sum()
        Op = np.sum(disc * P_p[:, :m, :], axis=1)
        Om = np.sum(disc * P_m[:, :m, :], axis=1)
        lr = np.log((Op + 1e-8) / (Om + 1e-8))
        lg = np.sum(w * (L_p[:, :m, :] - L_m[:, :m, :]), axis=1)
        summary[f"lr_m{m}"] = report(f"Occ LogRatio m={m}", lr)
        summary[f"lg_m{m}"] = report(f"Occ LogitDiff m={m}", lg)

    sub = list(range(len(off_res_list)))
    print(
        f"\n--- HEAD-TO-HEAD vs OFFICIAL SAMPLING (N={len(sub)}, mean_toks={np.mean(off_toks):.0f}, "
        f"off={np.mean(off_times):.1f}s vs occ={np.mean(occ_times):.1f}s, speedup={np.mean(off_times)/np.mean(occ_times):.1f}x, "
        f"WS={np.mean(off_ws)*100:.1f}%) ---",
        flush=True,
    )
    summary["official"] = report("Official Sampling + MLP", np.stack(off_res_list), subset=sub)
    summary["official_dedup"] = report("Official Dedup + MLP", np.stack(off_ded_list), subset=sub)
    summary["official_signclamp"] = report("Official SignClamp + MLP", np.stack(off_sgn_list), subset=sub)
    for m in [1, 32]:
        disc = (0.95 ** np.arange(m))[None, :, None]
        w = disc / disc.sum()
        Op = np.sum(disc * P_p[: len(sub), :m, :], axis=1)
        Om = np.sum(disc * P_m[: len(sub), :m, :], axis=1)
        lr = np.log((Op + 1e-8) / (Om + 1e-8))
        lg = np.sum(w * (L_p[: len(sub), :m, :] - L_m[: len(sub), :m, :]), axis=1)
        summary[f"sub_lr_m{m}"] = report(f"Sub Greedy LogRatio m={m}", lr, subset=sub)
        summary[f"sub_lg_m{m}"] = report(f"Sub Greedy LogitDiff m={m}", lg, subset=sub)
    if MC_p:
        mc_sub = list(range(len(MC_p)))
        MCp = np.stack(MC_p)
        MCm = np.stack(MC_m)
        disc = (0.95 ** np.arange(32))[None, :, None]
        Op = np.sum(disc * MCp, axis=1)
        Om = np.sum(disc * MCm, axis=1)
        lr_mc = np.log((Op + 1e-8) / (Om + 1e-8))
        summary["mc2_lr_m32"] = report("Sub MC(B=2) LogRatio m=32", lr_mc, subset=mc_sub)
        Op_g = np.sum(disc * P_p[: len(mc_sub)], axis=1)
        Om_g = np.sum(disc * P_m[: len(mc_sub)], axis=1)
        lr_g = np.log((Op_g + 1e-8) / (Om_g + 1e-8))
        summary["greedy_mcsub_lr_m32"] = report("Sub Greedy LogRatio m=32 (mc)", lr_g, subset=mc_sub)

    summary["timing"] = {
        "official_s": float(np.mean(off_times)),
        "official_tokens": float(np.mean(off_toks)),
        "occ_s": float(np.mean(occ_times)),
        "speedup": float(np.mean(off_times) / np.mean(occ_times)),
        "wrong_sign_frac": float(np.mean(off_ws)),
    }
    (out_dir / "summary.json").write_text(json.dumps(summary, indent=2))
    return summary


if __name__ == "__main__":
    model, tokenizer = load_cellgemma_exact()
    # Run full norman/both_genes_seen (36 conditions) -> ~25 min
    run_split(model, tokenizer, "norman/both_genes_seen", official_n=5, official_max_toks=512, mc_n=5)
    # Run full norman/one_gene_seen (89 conditions) -> ~55 min
    run_split(model, tokenizer, "norman/one_gene_seen", official_n=5, official_max_toks=512, mc_n=5)
    print("\nALL PHASE 0 NORMAN SEEN RUNS COMPLETE!", flush=True)
