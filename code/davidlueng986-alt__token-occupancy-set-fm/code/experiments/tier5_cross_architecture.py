"""Tier 5 v2: Cross-Model & Cross-Domain Validation of Survival-Weighted Token-Occupancy.

Part A: C2S-Scale-Gemma-2-2B (vandijklab/C2S-Scale-Gemma-2-2B)
  - Gene-boundary-aligned m-step Token-Occupancy on real K562 & HepG2 cells!
  - Fixes subword tokenization: only reads full-vocab gene probabilities at word/gene boundaries
    (after a space-prefixed token completes), comparing Step-1 (FIRST), Truncated Sampling (K=256t),
    and m-step Occupancy (m=1, 4, 8, 16, 32).

Part B: Standard NLP Multi-Label Set Generation (Qwen/Qwen2.5-1.5B-Instruct)
  - Benchmarks: (1) GoEmotions (28 labels, multi-label subset N=150)
                (2) LexGLUE EUR-LEX (100 legal topic labels, multi-label subset N=120)
  - Tests Survival-Weighted Token-Occupancy:
      O_surv(g|x) = sum_{t=1}^m gamma^{t-1} * S_t * p(y_t = g | x, y_<t),
      where S_t = prod_{j<=t} (1 - p(EOS | x, y_<j))
    vs raw Occupancy, Step-1 Logit (FIRST), and Truncated Greedy/Sampled Lists.
"""
from __future__ import annotations

import glob
import json
import subprocess
import sys
import time
from pathlib import Path

import numpy as np
import torch
from scipy.stats import spearmanr
from sklearn.metrics import average_precision_score, ndcg_score, roc_auc_score

subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", "datasets", "accelerate", "sentencepiece"])
from transformers import AutoModelForCausalLM, AutoTokenizer

OUT_DIR = Path("/kaggle/working/tier5_results")
OUT_DIR.mkdir(parents=True, exist_ok=True)


def run_part_a_c2s_scale():
    print("\n================ TIER 5A (v2): C2S-Scale-Gemma-2-2B (Gene-Boundary Aligned) ================", flush=True)
    model_id = "vandijklab/C2S-Scale-Gemma-2-2B"
    t0 = time.perf_counter()
    tokenizer = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForCausalLM.from_pretrained(
        model_id,
        dtype=torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16,
        device_map="auto",
    ).eval()
    print(f"Loaded {model_id} in {time.perf_counter()-t0:.1f}s", flush=True)

    hits = glob.glob("/kaggle/input/**/cellgemma_benchmark/__init__.py", recursive=True)
    ds_root = Path(hits[0]).parent.parent
    sys.path.insert(0, str(ds_root))
    from cellgemma_benchmark.bundle import load_eval_bundle

    bundles = [
        ("K562", load_eval_bundle(ds_root / "norman" / "both_genes_seen")),
        ("HepG2", load_eval_bundle(ds_root / "nadig_replogle_hepg2" / "unseen_gene")),
    ]

    # Collect all genes with a UNIQUE space-prefixed first token (gives ~1,500-3,000 tracked genes!)
    all_genes = sorted(set(bundles[0][1].genes) & set(bundles[1][1].genes))
    first_tok_map: dict[int, list[str]] = {}
    gene_full_ids: dict[str, list[int]] = {}
    for g in all_genes:
        ids = tokenizer.encode(" " + g, add_special_tokens=False)
        if ids:
            gene_full_ids[g] = ids
            first_tok_map.setdefault(ids[0], []).append(g)

    # Prefer exact 1-token genes + unique-prefix genes
    tracked_genes, tracked_first_ids = [], []
    for g in all_genes:
        ids = gene_full_ids.get(g)
        if not ids:
            continue
        if len(ids) == 1 or len(first_tok_map[ids[0]]) == 1:
            tracked_genes.append(g)
            tracked_first_ids.append(ids[0])
    print(f"Gene-boundary tracked genes in C2S-Scale: {len(tracked_genes)} (out of {len(all_genes)})", flush=True)

    gene_token_ids = torch.tensor(tracked_first_ids, dtype=torch.long, device=model.device)
    G = len(tracked_genes)
    ms = [1, 4, 8, 16, 32]
    max_m = max(ms)
    results = []

    for cell_type, b in bundles:
        g_to_bidx = {g: i for i, g in enumerate(b.genes)}
        sub_bidxs = np.array([g_to_bidx[g] for g in tracked_genes])
        for c_i in range(min(15, b.n_conditions)):
            expr_full = b.true_treated_mean[c_i].astype(np.float32)
            top_order = np.argsort(expr_full)[::-1]
            seed_genes = [b.genes[j] for j in top_order[:25] if expr_full[j] > 0]
            seed_set = set(seed_genes)

            prompt = (
                f"Generate a list of 1000 genes in order of descending expression which represent a Homo sapiens {cell_type} cell.\n"
                f"Cell sentence: {' '.join(seed_genes)}"
            )
            inp = tokenizer(prompt, return_tensors="pt").to(model.device)

            expr_sub = expr_full[sub_bidxs].copy()
            keep_mask = np.array([g not in seed_set for g in tracked_genes], dtype=bool)
            y_expr = expr_sub[keep_mask]
            top_k = min(150, int(np.sum(y_expr > 0)))
            thresh = np.partition(y_expr, -top_k)[-top_k]
            y_bin = (y_expr >= thresh).astype(np.int32)

            # Gene-boundary aligned greedy occupancy!
            t_occ = time.perf_counter()
            probs_steps = np.zeros((max_m, G), dtype=np.float32)
            logits_steps = np.zeros((max_m, G), dtype=np.float32)
            emitted_genes = set(seed_set)

            with torch.no_grad():
                out = model(input_ids=inp["input_ids"], use_cache=True)
                kv = out.past_key_values
                cur_lg = out.logits[0, -1].float()
                for step in range(max_m):
                    # We are GUARANTEED to be at a gene boundary!
                    pr = torch.softmax(cur_lg, dim=-1)[gene_token_ids].cpu().numpy()
                    lg = cur_lg[gene_token_ids].cpu().numpy()
                    probs_steps[step] = pr
                    logits_steps[step] = lg

                    # Advance by generating ONE complete gene (up to 6 subword tokens until next space-prefixed token!)
                    if step + 1 < max_m:
                        # Pick best unemitted gene or let model advance 1 full word
                        cand = pr.copy()
                        for gi, gn in enumerate(tracked_genes):
                            if gn in emitted_genes:
                                cand[gi] = -1.0
                        best_gi = int(np.argmax(cand))
                        chosen_gene = tracked_genes[best_gi]
                        emitted_genes.add(chosen_gene)
                        tok_seq = gene_full_ids[chosen_gene]
                        toks_t = torch.tensor([tok_seq], dtype=torch.long, device=model.device)
                        out = model(input_ids=toks_t, past_key_values=kv, use_cache=True)
                        kv = out.past_key_values
                        cur_lg = out.logits[0, -1].float()
            occ_s = time.perf_counter() - t_occ

            # Truncated sampling (256 tokens)
            t_samp = time.perf_counter()
            with torch.no_grad():
                gen_out = model.generate(
                    **inp, max_new_tokens=256, do_sample=True, temperature=0.7, top_p=0.95,
                    pad_token_id=tokenizer.eos_token_id,
                )
            samp_s = time.perf_counter() - t_samp
            gen_txt = tokenizer.decode(gen_out[0, inp["input_ids"].shape[1]:], skip_special_tokens=True)
            gen_genes = [tok.strip().upper() for tok in gen_txt.split()]
            samp_score = np.zeros(G, dtype=np.float32)
            g_to_sidx = {g: i for i, g in enumerate(tracked_genes)}
            for rank, gg in enumerate(gen_genes):
                if gg in g_to_sidx and samp_score[g_to_sidx[gg]] == 0:
                    samp_score[g_to_sidx[gg]] = 1.0 / (rank + 1.0)

            sc_s = samp_score[keep_mask]
            row = {
                "occ_s": occ_s, "samp_s": samp_s,
                "samp_auc": float(roc_auc_score(y_bin, sc_s)),
                "samp_pr": float(average_precision_score(y_bin, sc_s)),
                "samp_rho": float(spearmanr(sc_s, y_expr).statistic) if np.std(sc_s) > 1e-12 else 0.0,
            }
            for m in ms:
                disc = (0.95 ** np.arange(m))[:, None]
                occ_p = np.sum(disc * probs_steps[:m], axis=0)[keep_mask]
                occ_l = np.sum((disc / disc.sum()) * logits_steps[:m], axis=0)[keep_mask]
                row[f"occ_p_m{m}_auc"] = float(roc_auc_score(y_bin, occ_p))
                row[f"occ_p_m{m}_pr"] = float(average_precision_score(y_bin, occ_p))
                row[f"occ_p_m{m}_rho"] = float(spearmanr(occ_p, y_expr).statistic)
                row[f"occ_l_m{m}_auc"] = float(roc_auc_score(y_bin, occ_l))
                row[f"occ_l_m{m}_rho"] = float(spearmanr(occ_l, y_expr).statistic)
            results.append(row)

    agg = {k: float(np.mean([r[k] for r in results])) for k in results[0]}
    print(f"C2S-Scale v2 Summary (N={len(results)}, G={G} gene-boundary tracked genes):", flush=True)
    print(f"  Truncated Sampling (256t): AUC={agg['samp_auc']:.4f}  PR={agg['samp_pr']:.4f}  rho={agg['samp_rho']:.4f}  time={agg['samp_s']:.2f}s", flush=True)
    for m in ms:
        print(f"  Occ Prob m={m:2d}:             AUC={agg[f'occ_p_m{m}_auc']:.4f}  PR={agg[f'occ_p_m{m}_pr']:.4f}  rho={agg[f'occ_p_m{m}_rho']:.4f}  | Logit AUC={agg[f'occ_l_m{m}_auc']:.4f}", flush=True)
    print(f"  Occ m=32 time={agg['occ_s']:.2f}s  Speedup vs 256t={agg['samp_s']/agg['occ_s']:.1f}x", flush=True)
    del model
    torch.cuda.empty_cache()
    return {"n_cells": len(results), "n_genes": G, "summary": agg}


def run_nlp_dataset(model, tokenizer, name: str, examples: list[tuple[str, list[int]]], label_names: list[str], ms=(1, 2, 4, 8)):
    print(f"\n--- NLP Multi-Label Benchmark: {name} (N={len(examples)}, L={len(label_names)}) ---", flush=True)
    # Use clean 2-char single/unique label tokens or A..Z / numeric codes
    # For L <= 28: single letters A..Z, 1, 2; for L <= 100: integer codes 0..99 (check single token in Qwen2.5!)
    if len(label_names) <= 28:
        codes = [chr(ord("A") + i) for i in range(26)] + ["1", "2"]
        codes = codes[:len(label_names)]
    else:
        # In Qwen2.5, single digits/letters + common short words; use 100 distinct single-token ASCII strings
        # Filter vocab for clean single-token identifiers
        codes = [f"{i}" for i in range(len(label_names))]
    code_ids = []
    valid_labels = []
    for i, c in enumerate(codes):
        enc = tokenizer.encode(c, add_special_tokens=False)
        if len(enc) == 1:
            code_ids.append(enc[0])
            valid_labels.append(i)
    # Keep only labels with single-token code
    if len(valid_labels) < len(label_names):
        print(f"  Single-token codes: {len(valid_labels)}/{len(label_names)}")
    L = len(valid_labels)
    idx_map = {orig: new for new, orig in enumerate(valid_labels)}
    code_strs = [codes[orig] for orig in valid_labels]
    code_ids_t = torch.tensor(code_ids, dtype=torch.long, device=model.device)
    comma_id = tokenizer.encode(",", add_special_tokens=False)[-1]
    nl_id = tokenizer.encode("\n", add_special_tokens=False)[-1]
    eos_ids = {tokenizer.eos_token_id, nl_id}
    legend = ", ".join(f"{code_strs[i]}={label_names[valid_labels[i]][:28]}" for i in range(L))

    max_m = max(ms)
    rows = []
    for text, lbls in examples:
        y_true = np.zeros(L, dtype=np.int32)
        for l in lbls:
            if l in idx_map:
                y_true[idx_map[l]] = 1
        if y_true.sum() < 2 or y_true.sum() == L:
            continue

        prompt = (
            f"List ALL matching label codes for the text below, separated by commas, from most relevant to least relevant, then stop with a newline.\n"
            f"Labels: {legend}\n"
            f"Text: \"{text[:500]}\"\n"
            f"Codes:"
        )
        inp = tokenizer(prompt, return_tensors="pt").to(model.device)

        probs_m = np.zeros((max_m, L), dtype=np.float32)
        p_stop = np.zeros(max_m, dtype=np.float32)
        emitted = []
        emitted_set = set()

        with torch.no_grad():
            out = model(input_ids=inp["input_ids"], use_cache=True)
            kv = out.past_key_values
            cur_lg = out.logits[0, -1].float()
            for step in range(max_m):
                p_all = torch.softmax(cur_lg, dim=-1)
                pr = p_all[code_ids_t].cpu().numpy()
                probs_m[step] = pr
                # Stop prob = EOS or newline probability before emitting next code
                p_stop[step] = float(sum(p_all[eid].item() for eid in eos_ids))
                cand = pr.copy()
                for e in emitted_set:
                    cand[e] = -1.0
                best_i = int(np.argmax(cand))
                emitted.append(best_i)
                emitted_set.add(best_i)
                if step + 1 < max_m:
                    # First advance by chosen code, check p(newline/eos) AFTER code!
                    out1 = model(input_ids=torch.tensor([[code_ids[best_i]]], device=model.device), past_key_values=kv, use_cache=True)
                    kv = out1.past_key_values
                    p_after = torch.softmax(out1.logits[0, -1].float(), dim=-1)
                    # Probability of stopping instead of continuing with comma
                    p_cont = float(p_after[comma_id].item())
                    p_end = float(sum(p_after[eid].item() for eid in eos_ids))
                    p_stop[step] = p_end / max(p_cont + p_end, 1e-8)
                    out2 = model(input_ids=torch.tensor([[comma_id]], device=model.device), past_key_values=kv, use_cache=True)
                    kv = out2.past_key_values
                    cur_lg = out2.logits[0, -1].float()

        # Survival probability S_t: S_0 = 1, S_t = prod_{j < t} (1 - p_stop[j])
        surv = np.ones(max_m, dtype=np.float32)
        for t in range(1, max_m):
            surv[t] = surv[t - 1] * max(0.0, 1.0 - p_stop[t - 1])

        trunc_sc = np.zeros(L, dtype=np.float32)
        for rk, ci in enumerate(emitted[:2]):
            trunc_sc[ci] = 1.0 / (rk + 1.0)
        r = {
            "trunc2_auc": float(roc_auc_score(y_true, trunc_sc)),
            "trunc2_pr": float(average_precision_score(y_true, trunc_sc)),
        }
        for m in ms:
            disc = (0.95 ** np.arange(m))[:, None]
            occ_raw = np.sum(disc * probs_m[:m], axis=0)
            occ_surv = np.sum((disc * surv[:m, None]) * probs_m[:m], axis=0)
            r[f"raw_m{m}_auc"] = float(roc_auc_score(y_true, occ_raw))
            r[f"raw_m{m}_pr"] = float(average_precision_score(y_true, occ_raw))
            r[f"raw_m{m}_ndcg5"] = float(ndcg_score([y_true], [occ_raw], k=5))
            r[f"surv_m{m}_auc"] = float(roc_auc_score(y_true, occ_surv))
            r[f"surv_m{m}_pr"] = float(average_precision_score(y_true, occ_surv))
            r[f"surv_m{m}_ndcg5"] = float(ndcg_score([y_true], [occ_surv], k=5))
        rows.append(r)

    agg = {k: float(np.mean([r[k] for r in rows])) for k in rows[0]}
    print(f"  N={len(rows)} | Trunc2: AUC={agg['trunc2_auc']:.4f} PR={agg['trunc2_pr']:.4f}", flush=True)
    for m in ms:
        print(f"  m={m:2d} | Raw: AUC={agg[f'raw_m{m}_auc']:.4f} PR={agg[f'raw_m{m}_pr']:.4f} NDCG5={agg[f'raw_m{m}_ndcg5']:.4f} | "
              f"Surv: AUC={agg[f'surv_m{m}_auc']:.4f} PR={agg[f'surv_m{m}_pr']:.4f} NDCG5={agg[f'surv_m{m}_ndcg5']:.4f}", flush=True)
    return {"n": len(rows), "summary": agg}


def run_part_b_nlp():
    from datasets import load_dataset
    model_id = "Qwen/Qwen2.5-1.5B-Instruct"
    tokenizer = AutoTokenizer.from_pretrained(model_id)
    model = AutoModelForCausalLM.from_pretrained(
        model_id,
        dtype=torch.bfloat16 if torch.cuda.is_bf16_supported() else torch.float16,
        device_map="auto",
    ).eval()

    ds_go = load_dataset("google-research-datasets/go_emotions", "simplified", split="test")
    go_names = ds_go.features["labels"].feature.names
    go_ex = [(ex["text"], ex["labels"]) for ex in ds_go if len(ex["labels"]) >= 2][:150]
    res_go = run_nlp_dataset(model, tokenizer, "GoEmotions-28", go_ex, go_names, ms=(1, 2, 4, 8))

    # Also test EUR-LEX (100 labels, avg ~5 labels/doc -> classic XMLC benchmark!)
    try:
        ds_eu = load_dataset("coastalcph/lex_glue", "eurlex", split="test")
        eu_names = ds_eu.features["labels"].feature.names
        eu_ex = [(ex["text"], ex["labels"]) for ex in ds_eu if len(ex["labels"]) >= 3][:100]
        res_eu = run_nlp_dataset(model, tokenizer, "EURLEX-100", eu_ex, eu_names, ms=(1, 2, 4, 8))
    except Exception as e:
        print("EURLEX load note:", e)
        res_eu = {"error": str(e)}

    return {"go_emotions": res_go, "eurlex": res_eu}


if __name__ == "__main__":
    res_a = run_part_a_c2s_scale()
    res_b = run_part_b_nlp()
    out = {"c2s_scale_v2": res_a, "nlp_v2": res_b}
    (OUT_DIR / "tier5_v2_summary.json").write_text(json.dumps(out, indent=2))
    print("\nSAVED TIER 5 v2 SUMMARY!", flush=True)
