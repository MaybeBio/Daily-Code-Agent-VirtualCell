"""Balanced Dual-Modality Stage-2 Mechanistic CoT Synthesis via Pure Forward STaR/RFT (Phase B2).

Cost-optimized same-(modality, cell_line) batching (default batch_size=5):
  - Shares the cell-line context & Top-200 detectability list once per batch and amortizes
    fixed per-request gateway overhead 5x (~75% token savings, identical individual student format).
  - Strictly samples from `data/rl/train_unified_gene_drug.parquet` (verified 0 overlap
    with all 3,045 full-census evaluation screens).
"""

from __future__ import annotations

import argparse
from collections import Counter, defaultdict
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
import math
from pathlib import Path
import random
import re
import sys
import threading
import time
from typing import Any

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from anchors import ROOT, call_astra, load_hgnc_metadata, parse_json_array

OUT_DIR = ROOT / "data/bio_knowledge_v5/stage2_cot"

BATCH_THINK_DIRECTIVE = """
Output format override for this batched synthesis run:
You will receive a batch of perturbations tested in the SAME human cell line (sharing the cell-line driver genotype and Top-200 control expression context).
Analyze EACH perturbation INDEPENDENTLY and return ONLY ONE valid JSON array (no markdown fences, no extra text outside the JSON array) with ONE object per input perturbation in exact input order:
[
  {
    "target": "<exact perturbation target gene or drug name from input>",
    "mechanistic_reasoning": "200-320 words of dense, step-by-step mechanistic deduction in continuous academic prose (no markdown lists). Walk through: (1) target gene/complex or drug MoA/scaffold and immediate biochemical lesion; (2) exact cellular sensor -> master TF / transcriptional regulon engaged (e.g., ATF4/ISR, UPR XBP1/ATF6, NRF2, NFE2L1 proteasome, HSF1, TFEB lysosome, SREBF1/2 lipid, RTK-ERK, PI3K-mTOR/FOXO, nuclear receptors, p53, E2F/FOXM1) while explicitly noting which axes are INACTIVE so generic p53 or mitotic hubs are not emitted inappropriately; (3) cell-line lineage and driver-mutation gating (TP53 WT vs LOF, RB1, KRAS/BRAF, PIK3CA/PTEN, epithelial vs hematopoietic expression); and (4) explicit mechanistic justification naming EVERY HGNC gene symbol included in upregulated and downregulated.",
    "upregulated": ["GENE1", "..."],
    "downregulated": ["GENE2", "..."]
  }
]
Strict constraints per object:
- Include 18-30 total official uppercase human protein-coding HGNC symbols, zero duplicates, disjoint up/down lists, ordered strongest to weakest expected |log2FC|.
- For CRISPRi knockdowns, NEVER include the knocked-down target gene itself.
- EVERY gene symbol listed in `upregulated` and `downregulated` MUST be explicitly mentioned and justified by symbol inside `mechanistic_reasoning`.
"""

REGULON_SIGNAL_GENES = {
    "HSPA5", "HSP90B1", "CALR", "CANX", "HERPUD1", "CRELD2", "DNAJB9", "DNAJC3", "PDIA4", "XBP1",
    "ASNS", "CHAC1", "DDIT3", "DDIT4", "PHGDH", "PSAT1", "PCK2", "MTHFD2", "SLC7A11", "SLC7A5", "TRIB3", "PPP1R15A",
    "NQO1", "TXNRD1", "GCLM", "GSR", "HMOX1", "FTH1", "PRDX1", "SQSTM1",
    "HMGCR", "HMGCS1", "LDLR", "INSIG1", "IDI1", "FDFT1", "FDPS", "DHCR7", "SQLE", "FASN", "ACLY", "SCD",
    "PSMA1", "PSMB5", "PSMC1", "HSPA1A", "DNAJB1", "BAG3", "LAMP1", "CTSA", "HEXA", "MCOLN1",
    "DUSP6", "EGR1", "FOSL1", "ETV4", "ETV5", "SPRY2", "TXNIP", "IRS2", "ABCA1", "ANGPTL4", "FKBP5", "TSC22D3",
}


def load_eval_keys() -> set[tuple[str, str]]:
    keys: set[tuple[str, str]] = set()
    for p in (ROOT / "data/benchmark").glob("*.jsonl"):
        for ln in p.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                d = json.loads(ln)
                keys.add((str(d["cell_line"]).strip(), str(d["gene_target"]).strip()))
    return keys


def load_v3_sft_keys() -> set[tuple[str, str]]:
    p = ROOT / "data/verl_v3/sft_coldstart_gpt62_v3.parquet"
    if not p.exists():
        return set()
    df = pd.read_parquet(p)
    return {(str(r["cell_line"]).strip(), str(r["gene_target"]).strip()) for _, r in df.iterrows()}


def compute_cot_grounding(think: str, genes: list[str]) -> float:
    if not genes:
        return 0.0
    tu = think.upper()
    hits = sum(1 for g in genes if re.search(rf"(?<![A-Z0-9]){re.escape(g)}(?![A-Z0-9])", tu))
    return hits / len(genes)


def score_against_gt(
    up: list[str],
    dn: list[str],
    gt_up: list[str],
    gt_dn: list[str],
    freq_map: dict[str, float],
) -> dict[str, float]:
    pu, pd_s = set(up), set(dn)
    gu, gd = set(gt_up), set(gt_dn)
    hits_u, hits_d = pu & gu, pd_s & gd
    dir_f1 = 2.0 * (len(hits_u) + len(hits_d)) / max(len(pu) + len(pd_s) + len(gu) + len(gd), 1)

    def w(g: str) -> float:
        return 1.0 / math.log2(2.0 + 50.0 * float(freq_map.get(g, 0.0)))

    num_idf = sum(w(g) for g in (hits_u | hits_d))
    den_idf = sum(w(g) for g in (pu | pd_s)) + sum(w(g) for g in (gu | gd))
    idf_f1 = 2.0 * num_idf / max(den_idf, 1e-9)

    sp_pu = {g for g in pu if freq_map.get(g, 0.0) < 0.10}
    sp_pd = {g for g in pd_s if freq_map.get(g, 0.0) < 0.10}
    sp_gu = {g for g in gu if freq_map.get(g, 0.0) < 0.10}
    sp_gd = {g for g in gd if freq_map.get(g, 0.0) < 0.10}
    spec_hits = len(sp_pu & sp_gu) + len(sp_pd & sp_gd)
    spec_f1 = 2.0 * spec_hits / max(len(sp_pu) + len(sp_pd) + len(sp_gu) + len(sp_gd), 1)

    inter: list[tuple[str, str]] = []
    for i in range(max(len(up), len(dn))):
        if i < len(up):
            inter.append(("up", up[i]))
        if i < len(dn):
            inter.append(("dn", dn[i]))
        if len(inter) >= 20:
            break
    top20 = inter[:20]
    p20_hits = sum(1 for d, g in top20 if (d == "up" and g in gu) or (d == "dn" and g in gd))
    return {
        "dir_f1": round(dir_f1, 5),
        "idf_f1": round(idf_f1, 5),
        "spec_f1": round(spec_f1, 5),
        "p20": round(p20_hits / max(len(top20), 1), 4),
        "up_hits": len(hits_u),
        "dn_hits": len(hits_d),
        "spec_hits": spec_hits,
    }


def select_balanced_train_pool(
    df: pd.DataFrame,
    eval_keys: set[tuple[str, str]],
    v3_sft_keys: set[tuple[str, str]],
    n_drugs: int = 720,
    n_genes: int = 500,
    seed: int = 42,
) -> list[dict[str, Any]]:
    rng = random.Random(seed)
    drug_rows = []
    gene_rows = []

    for idx, r in df.iterrows():
        ei = r["extra_info"]
        cl = str(ei["cell_line"]).strip()
        tgt = str(ei["gene_target"]).strip()
        assert (cl, tgt) not in eval_keys, f"LEAKAGE DETECTED: {(cl, tgt)}"
        gt_obj = json.loads(r["reward_model"]["ground_truth"])
        gu = list(gt_obj.get("upregulated", []))
        gd = list(gt_obj.get("downregulated", []))
        reg_hits = len((set(gu) | set(gd)) & REGULON_SIGNAL_GENES)
        rec = {
            "train_idx": int(idx),
            "data_source": str(r["data_source"]),
            "modality": str(ei["modality"]),
            "cell_line": cl,
            "gene_target": tgt,
            "gt_size": int(ei.get("gt_size", len(gu) + len(gd))),
            "size_bucket": str(ei.get("size_bucket", "")),
            "regulon_richness": reg_hits,
            "prompt": list(r["prompt"]),
            "gt_up": gu,
            "gt_down": gd,
        }
        if rec["modality"] == "drug_small_molecule":
            drug_rows.append(rec)
        else:
            if (cl, tgt) not in v3_sft_keys:
                gene_rows.append(rec)

    by_drug: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in drug_rows:
        by_drug[r["gene_target"]].append(r)

    chosen_drugs: list[dict[str, Any]] = []
    cl_counts: Counter[str] = Counter()
    all_drugs_sorted = sorted(by_drug.keys())
    rng.shuffle(all_drugs_sorted)

    for _ in range(4):
        for dname in all_drugs_sorted:
            if len(chosen_drugs) >= n_drugs:
                break
            cands = [x for x in by_drug[dname] if x not in chosen_drugs]
            if not cands:
                continue
            cands.sort(key=lambda x: (cl_counts[x["cell_line"]], -x["regulon_richness"], rng.random()))
            pick = cands[0]
            chosen_drugs.append(pick)
            cl_counts[pick["cell_line"]] += 1

    by_cl_g: dict[str, list[dict[str, Any]]] = defaultdict(list)
    for r in gene_rows:
        by_cl_g[r["cell_line"]].append(r)
    for cl in by_cl_g:
        by_cl_g[cl].sort(key=lambda x: (-x["regulon_richness"], -min(x["gt_size"], 250), rng.random()))

    base_q = {"K562": 0.36, "HepG2": 0.24, "HCT116": 0.22, "HEK293T": 0.18}
    chosen_genes: list[dict[str, Any]] = []
    for cl, frac in base_q.items():
        q = int(round(n_genes * frac))
        chosen_genes.extend(by_cl_g.get(cl, [])[:q])
    if len(chosen_genes) < n_genes:
        used = {(x["cell_line"], x["gene_target"]) for x in chosen_genes}
        rem = [x for x in gene_rows if (x["cell_line"], x["gene_target"]) not in used]
        rng.shuffle(rem)
        chosen_genes.extend(rem[: n_genes - len(chosen_genes)])
    chosen_genes = chosen_genes[:n_genes]

    print(
        f"[Stage2Pool] Selected {len(chosen_drugs)} train drugs (CL dist: {dict(cl_counts)}) + "
        f"{len(chosen_genes)} new train genes (CL dist: {dict(Counter(x['cell_line'] for x in chosen_genes))})",
        flush=True,
    )
    return chosen_drugs + chosen_genes


def _extract_shared_context_and_pert_line(rec: dict[str, Any]) -> tuple[str, str]:
    """Split an individual student user prompt into (shared_cell_line_block, unique_perturbation_line)."""
    usr = rec["prompt"][1]["content"].split("Instructions:")[0].strip()
    lines = [ln.strip() for ln in usr.splitlines() if ln.strip()]
    pert_lines = []
    shared_lines = []
    for ln in lines:
        low = ln.lower()
        if low.startswith("task:") or low.startswith("small-molecule drug perturbation:") or low.startswith("crispri ") or low.startswith("target gene:"):
            pert_lines.append(ln)
        else:
            shared_lines.append(ln)
    pert_summary = " | ".join(pert_lines) if pert_lines else f"Target: {rec['gene_target']}"
    shared_ctx = "\n".join(shared_lines)
    return shared_ctx, pert_summary


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--dry_run", action="store_true")
    ap.add_argument("--n_drugs", type=int, default=720)
    ap.add_argument("--n_genes", type=int, default=500)
    ap.add_argument("--batch_size", type=int, default=5)
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--effort", type=str, default="low")
    args = ap.parse_args()

    hgnc_upper = set(load_hgnc_metadata().keys())
    freq_gene = json.loads((ROOT / "data/metadata/v3_gene_freq_clean.json").read_text())["gene_freq"]
    freq_drug = json.loads((ROOT / "data/metadata/v3_drug_gene_freq_clean.json").read_text())["gene_freq"]
    eval_keys = load_eval_keys()
    v3_sft_keys = load_v3_sft_keys()

    df_train = pd.read_parquet(ROOT / "data/rl/train_unified_gene_drug.parquet")
    if args.dry_run:
        # 5 drugs from same cell line + 5 genes from same cell line = 2 batches
        pool_full = select_balanced_train_pool(df_train, eval_keys, v3_sft_keys, n_drugs=120, n_genes=120)
        d_by_cl = defaultdict(list)
        g_by_cl = defaultdict(list)
        for r in pool_full:
            (d_by_cl if r["modality"] == "drug_small_molecule" else g_by_cl)[r["cell_line"]].append(r)
        pool = next(iter(d_by_cl.values()))[:5] + next(iter(g_by_cl.values()))[:5]
    else:
        pool = select_balanced_train_pool(df_train, eval_keys, v3_sft_keys, n_drugs=args.n_drugs, n_genes=args.n_genes)

    out_jsonl = (ROOT / "data/bio_knowledge_v5/dryrun/stage2_cot_batched_v5.jsonl") if args.dry_run else (OUT_DIR / "stage2_cot_v5.jsonl")
    out_jsonl.parent.mkdir(parents=True, exist_ok=True)

    done_keys: set[tuple[str, str]] = set()
    if out_jsonl.exists():
        for ln in out_jsonl.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                o = json.loads(ln)
                done_keys.add((o["cell_line"], o["gene_target"]))

    todo = [r for r in pool if (r["cell_line"], r["gene_target"]) not in done_keys]

    # Group todo by (modality, cell_line) so every batch shares identical cell-line context & Top-200 list!
    groups: dict[tuple[str, str], list[dict[str, Any]]] = defaultdict(list)
    for r in todo:
        groups[(r["modality"], r["cell_line"])].append(r)

    batches: list[list[dict[str, Any]]] = []
    # Interleave drug and gene batches across cell lines
    g_keys = sorted(groups.keys())
    for gk in g_keys:
        lst = groups[gk]
        for i in range(0, len(lst), args.batch_size):
            batches.append(lst[i : i + args.batch_size])
    rng = random.Random(42)
    rng.shuffle(batches)

    print(
        f"[Stage2CoT-Batched] total={len(pool)} done={len(done_keys)} todo={len(todo)} "
        f"batches={len(batches)} bs={args.batch_size} workers={args.workers} effort={args.effort}",
        flush=True,
    )
    if not batches:
        return

    lock = threading.Lock()
    stats = {"ok": 0, "reject": 0, "err": 0, "tokens": 0, "done_batches": 0}
    stop_event = threading.Event()
    t0 = time.time()

    def process_batch(bi: int, batch: list[dict[str, Any]]) -> None:
        if stop_event.is_set():
            return
        orig_sys = batch[0]["prompt"][0]["content"]
        base_role = orig_sys.split("Strict output constraints:")[0].strip()
        synth_sys = base_role + "\n\n" + BATCH_THINK_DIRECTIVE

        shared_ctx, _ = _extract_shared_context_and_pert_line(batch[0])
        cl = batch[0]["cell_line"]
        mod = batch[0]["modality"]
        lines = [
            f"Shared cell-line context for ALL {len(batch)} perturbations below (Cell line: {cl}, Modality: {mod}):",
            shared_ctx,
            "",
            f"Independently analyze and predict transcriptional responses for each of the following {len(batch)} perturbations:",
        ]
        for k_i, rec in enumerate(batch, 1):
            _, pert_line = _extract_shared_context_and_pert_line(rec)
            lines.append(f"{k_i}. Target: `{rec['gene_target']}` — {pert_line}")
        lines.append("\nReturn ONLY the JSON array of objects matching exact input target names and order.")
        usr_p = "\n".join(lines)

        try:
            raw, usage = call_astra(
                system_prompt=synth_sys,
                user_prompt=usr_p,
                reasoning_effort=args.effort,
                max_tokens=14000,
            )
            arr = parse_json_array(raw)
        except Exception as exc:
            err_s = str(exc)
            if "Fatal HTTP 403" in err_s or "INSUFFICIENT_BALANCE" in err_s:
                stop_event.set()
            with lock:
                stats["err"] += len(batch)
                stats["done_batches"] += 1
            print(f"  [Stage2CoT] batch {bi+1}/{len(batches)} ({cl}) ERR: {err_s[:200]}", flush=True)
            return

        by_tgt = {str(o.get("target", "")).strip().lower(): o for o in arr if isinstance(o, dict)}
        out_objs: list[dict[str, Any]] = []
        n_ok = n_rej = 0

        for pos, rec in enumerate(batch):
            obj = by_tgt.get(rec["gene_target"].strip().lower())
            if obj is None and pos < len(arr) and isinstance(arr[pos], dict):
                # fallback by position only if exact count matches
                if len(arr) == len(batch):
                    obj = arr[pos]
            if not obj:
                n_rej += 1
                continue

            think = str(obj.get("mechanistic_reasoning", "")).strip()
            up_raw = [str(g).strip().upper() for g in (obj.get("upregulated") or []) if str(g).strip()]
            dn_raw = [str(g).strip().upper() for g in (obj.get("downregulated") or []) if str(g).strip()]
            seen: set[str] = set()
            up = [g for g in up_raw if not (g in seen or seen.add(g))]
            dn = [g for g in dn_raw if not (g in seen or seen.add(g))]

            tgt_u = rec["gene_target"].upper()
            if rec["modality"] == "gene_crispri":
                up = [g for g in up if g != tgt_u]
                dn = [g for g in dn if g != tgt_u]

            all_pred = up + dn
            hgnc_rate = sum(1 for g in all_pred if g in hgnc_upper) / max(len(all_pred), 1)
            up_clean = [g for g in up if g in hgnc_upper]
            dn_clean = [g for g in dn if g in hgnc_upper]
            all_clean = up_clean + dn_clean
            cot_g = compute_cot_grounding(think, all_clean)
            think_words = len(think.split())

            freq_map = freq_drug if rec["modality"] == "drug_small_molecule" else freq_gene
            scores = score_against_gt(up_clean, dn_clean, rec["gt_up"], rec["gt_down"], freq_map)

            clean_json = json.dumps({"upregulated": up_clean, "downregulated": dn_clean}, ensure_ascii=False)
            assistant_content = f"<think>\n{think}\n</think>\n```json\n{clean_json}\n```"

            qc_pass = (
                bool(think)
                and 10 <= len(all_clean) <= 44
                and hgnc_rate >= 0.92
                and cot_g >= 0.85
                and think_words >= 100
            )
            if qc_pass:
                n_ok += 1
            else:
                n_rej += 1

            out_objs.append({
                "cell_line": rec["cell_line"],
                "gene_target": rec["gene_target"],
                "modality": rec["modality"],
                "data_source": rec["data_source"],
                "size_bucket": rec["size_bucket"],
                "gt_size": rec["gt_size"],
                "messages": [
                    {"role": "system", "content": rec["prompt"][0]["content"]},
                    {"role": "user", "content": rec["prompt"][1]["content"]},
                    {"role": "assistant", "content": assistant_content},
                ],
                "qc_pass": qc_pass,
                "pred_size": len(all_clean),
                "think_words": think_words,
                "hgnc_rate": round(hgnc_rate, 4),
                "cot_grounding": round(cot_g, 4),
                "train_scores": scores,
            })

        with lock:
            with out_jsonl.open("a", encoding="utf-8") as f:
                for o in out_objs:
                    f.write(json.dumps(o, ensure_ascii=False) + "\n")
            stats["ok"] += n_ok
            stats["reject"] += n_rej
            stats["tokens"] += int(usage.get("total_tokens", 0))
            stats["done_batches"] += 1
            if stats["done_batches"] % 5 == 0 or stats["done_batches"] == len(batches):
                print(
                    f"  [Stage2CoT] batch {stats['done_batches']}/{len(batches)} | qc_pass={stats['ok']} "
                    f"reject={stats['reject']} err={stats['err']} | tok={stats['tokens']:,} dt={time.time()-t0:.1f}s",
                    flush=True,
                )

    with ThreadPoolExecutor(max_workers=args.workers) as ex:
        for fut in as_completed([ex.submit(process_batch, i, b) for i, b in enumerate(batches)]):
            fut.result()

    print(f"[Stage2CoT-Batched] COMPLETE -> {out_jsonl} | stats={stats}", flush=True)


if __name__ == "__main__":
    main()
