"""Upgraded high-density Gene & Drug Entity Card distillation for MechCell v5 (Phase B3).

Upgrades v4 flat encyclopedic cards into causal, reasoning-ready knowledge cards anchored in
FOUR authoritative public databases (HGNC + GOA + CORUM + MSigDB Hallmark / CollecTRI)
for genes, and (Canonical SMILES + curated targets + MoA) for drugs.

STRICT EXPERIMENTAL HYGIENE:
  - Strictly excludes ALL held-out No-KD control genes & drugs across `data/benchmark/`
    so the exact KD-covered vs Held-Out No-KD causal split remains 100% intact.
  - Zero benchmark dataset names or specific cell-line DEG lists in any card.
"""

from __future__ import annotations

import argparse
from collections import Counter
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import sys
import threading
import time
from typing import Any

import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
from anchors import (
    FORBIDDEN_CL_RE,
    FORBIDDEN_DATASET_RE,
    ROOT,
    TAHOE_DRUG_META,
    call_astra,
    load_collectri,
    load_corum_gene_index,
    load_gene_go_anchors,
    load_hgnc_metadata,
    load_no_kd_holdouts,
    load_pathway_indexes,
    parse_json_array,
    sanitize_hgnc_list,
)

OUT_DIR = ROOT / "data/bio_knowledge_v5/entities"

SYS_GENE_V5 = """You are a senior molecular and systems biologist upgrading a human gene knowledge encyclopedia into high-density, causal-reasoning cards for a biological reasoning model.

STRICT RULES:
1. You will receive human protein-coding genes with verified HGNC metadata, high-specificity GO terms, CORUM macromolecular complex memberships, and MSigDB Hallmark/CollecTRI annotations. Never contradict these anchors.
2. Unlike a flat encyclopedia, EVERY card must complete the full mechanistic bridge:
   protein/complex identity -> biochemical function -> loss-of-function lesion -> subcellular sensor & master TF bridge -> canonical textbook transcriptional regulon(s) (clearly stating whether the dominant axis is selective metabolic/ER/ISR/NRF2/TFEB/SREBP/proteasome/splicing/chromatin OR canonical p53/cell-cycle arrest).
3. NEVER mention any specific cell line (e.g., HCT116, K562, RPE1, HepG2, Jurkat, A549, HT-29, SW480) or benchmark dataset (Perturb-seq, Tahoe-100M, X-Atlas, Replogle).
4. Output a single valid JSON array with one object per input gene in exact input order, NO markdown fences.

Exact keys per object:
- "symbol": string (exact uppercase HGNC symbol)
- "protein_identity": string (1-2 dense sentences: protein class, exact complex/subunit membership, subcellular compartment)
- "molecular_function": string (1-2 dense sentences: biochemical/catalytic/structural mechanism)
- "complex_partners": list of 0-6 uppercase HGNC direct physical complex partners
- "pathways": list of 2-4 concise canonical biological pathway names
- "lof_and_sensor_bridge": string (2 dense sentences: immediate biochemical defect upon depletion AND exact cellular sensor / checkpoint / transcription factor engaged, e.g., GCN2/DELE1->ATF4, IRE1/ATF6->UPR, KEAP1->NRF2, LDLR block->SREBF2, NFE2L1 bounce-back, TFEB CLEAR, RPL5/11-MDM2->TP53, ATR->CHK1, SAC->mitotic delay, or selective non-stress signaling)
- "canonical_regulon_readout": string (1-2 dense sentences: canonical textbook transcriptional program(s) upregulated and/or downregulated upon loss-of-function, naming 3-6 representative textbook marker genes where established and explicitly noting if generic mitotic/p53 arrest is NOT the primary response)
"""

SYS_DRUG_V5 = """You are a senior medicinal chemist and cancer pharmacologist upgrading a small-molecule pharmacology encyclopedia into high-density, causal-reasoning cards for a biological reasoning model.

STRICT RULES:
1. You will receive small-molecule compounds with verified names, canonical SMILES, curated molecular targets, and broad/fine MoA labels. Never contradict these anchors; if a compound's mechanism is weak or non-specific, state that clearly.
2. Complete the full causal bridge for every drug:
   chemical scaffold/pharmacophore -> target binding mode -> primary signaling/stress sensor & TF bridge -> canonical directional transcriptional readout -> cytotoxic vs selective signaling profile -> key cancer genotype modifiers (general mutations like TP53 WT vs LOF, RB1 loss, KRAS/BRAF, PIK3CA/PTEN, receptor expression — NEVER naming specific cell lines!).
3. NEVER mention any specific cancer cell line (e.g., A549, HT-29, SW480, HCT15, BT-474, HepG2, PANC-1, A498, HCT116, RPE1, LOX-IMVI, A-172) or dataset names (Tahoe, Perturb-seq).
4. Output a single valid JSON array with one object per input compound in exact input order, NO markdown fences.

Exact keys per object:
- "drug": string (exact input drug name)
- "chemical_class_and_scaffold": string (1-2 dense sentences: chemical family, key scaffold/warhead/pharmacophore visible in SMILES)
- "molecular_targets_and_binding": string (1-2 dense sentences: direct molecular targets, binding mechanism, selectivity)
- "target_genes": list of 0-6 uppercase HGNC direct physical target symbols (empty if non-protein target)
- "pathways": list of 2-4 concise canonical pathway names
- "signaling_and_tf_bridge": string (2 dense sentences: exact signaling cascade, stress sensor, or nuclear receptor / master TF activated or inhibited upon compound exposure)
- "canonical_regulon_readout": string (2 dense sentences: canonical upregulated and downregulated transcriptional programs with 4-8 established textbook HGNC marker genes, explicitly distinguishing selective signaling/metabolic/nuclear-receptor responses from cytotoxic DNA-damage/mitotic arrest)
- "genotype_modifiers": string (1-2 sentences: how general oncogenic genotypes such as TP53 WT vs LOF, RB1 loss, KRAS/BRAF, PIK3CA/PTEN, or target/receptor expression gate the transcriptional response)
"""


def load_all_full_census_no_kd() -> tuple[set[str], set[str]]:
    """Collect EVERY held-out No-KD target across both v4 pool_meta and full_census_v4 manifests."""
    no_kd_g, no_kd_d = load_no_kd_holdouts()
    fc_dir = ROOT / "data/benchmark"
    for p in fc_dir.glob("*.jsonl"):
        for ln in p.read_text(encoding="utf-8").splitlines():
            if not ln.strip():
                continue
            d = json.loads(ln)
            if d.get("in_kd") is False:
                if d.get("modality") == "drug_small_molecule":
                    no_kd_d.add(str(d["gene_target"]).strip().lower())
                else:
                    no_kd_g.add(str(d["gene_target"]).strip().upper())
    return no_kd_g, no_kd_d


def build_v5_gene_pool(
    hgnc_meta: dict[str, dict[str, str]],
    collectri: dict[str, Any],
    corum_g2c: dict[str, list[str]],
    g2h: dict[str, list[str]],
    no_kd_g: set[str],
    max_genes: int = 3400,
) -> list[str]:
    """Preserve all v4 KD-covered genes + expand with high-value public CollecTRI/CORUM/Hallmark genes,
    strictly excluding all No-KD holdout genes."""
    # 1. Start from all v4 covered genes (strictly excluding no_kd_g)
    v4_genes: list[str] = []
    v4_path = ROOT / "data/bio_knowledge_v4/genes_broad_2500.jsonl"
    if v4_path.exists():
        for ln in v4_path.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                s = json.loads(ln)["symbol"].strip().upper()
                if s in hgnc_meta and s not in no_kd_g:
                    v4_genes.append(s)

    # Also include all training-set gene targets (disjoint from test No-KD)
    train_p = ROOT / "data/train_denoised/v3_gene_train_denoised.jsonl.gz"
    if train_p.exists():
        for ln in train_p.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                s = json.loads(ln)["gene_target"].strip().upper()
                if s in hgnc_meta and s not in no_kd_g:
                    v4_genes.append(s)

    pool_set = set(v4_genes)

    # 2. Rank additional broadly important human genes strictly from public databases (TFs, CORUM, Hallmarks)
    score: Counter[str] = Counter()
    for tf, d in collectri.items():
        if tf in hgnc_meta and tf not in no_kd_g and tf not in pool_set:
            score[tf] += 50 + min(len(d["up"]) + len(d["down"]), 100)
        for _, tgt in d["up"][:25]:
            if tgt in hgnc_meta and tgt not in no_kd_g and tgt not in pool_set:
                score[tgt] += 3
        for _, tgt in d["down"][:15]:
            if tgt in hgnc_meta and tgt not in no_kd_g and tgt not in pool_set:
                score[tgt] += 2
    for g, hlist in g2h.items():
        if g in hgnc_meta and g not in no_kd_g and g not in pool_set:
            score[g] += 10 * len(hlist)
    for g, clist in corum_g2c.items():
        if g in hgnc_meta and g not in no_kd_g and g not in pool_set:
            score[g] += 6 * min(len(clist), 5)

    extra_needed = max(0, max_genes - len(pool_set))
    extra = [g for g, _ in score.most_common(extra_needed)]
    pool = sorted(pool_set) + extra
    return pool


def load_tahoe_drug_table() -> dict[str, dict[str, str]]:
    df = pd.read_parquet(TAHOE_DRUG_META)
    out: dict[str, dict[str, str]] = {}
    for _, r in df.iterrows():
        name = str(r["drug"]).strip()
        if not name:
            continue
        def _clean(v: Any) -> str:
            s = "" if v is None else str(v).strip()
            return "" if s.lower() in ("nan", "none", "nat") else s
        out[name] = {
            "drug": name,
            "targets": _clean(r.get("targets")),
            "moa_broad": _clean(r.get("moa-broad")),
            "moa_fine": _clean(r.get("moa-fine")),
            "smiles": _clean(r.get("canonical_smiles"))[:260],
            "approved": _clean(r.get("human-approved")),
        }
    return out


def run_genes(
    target_genes: list[str],
    hgnc_meta: dict[str, dict[str, str]],
    go_anchors: dict[str, dict[str, Any]],
    corum_g2c: dict[str, list[str]],
    corum_c2g: dict[str, list[str]],
    g2h: dict[str, list[str]],
    collectri: dict[str, Any],
    no_kd_g: set[str],
    out_jsonl: Path,
    batch_size: int = 15,
    workers: int = 6,
    effort: str = "low",
) -> None:
    hgnc_upper = set(hgnc_meta.keys())
    out_jsonl.parent.mkdir(parents=True, exist_ok=True)
    done: set[str] = set()
    if out_jsonl.exists():
        for ln in out_jsonl.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                done.add(json.loads(ln)["symbol"].upper())

    todo = [g for g in target_genes if g not in done]
    print(f"[GeneV5] total={len(target_genes)} done={len(done)} todo={len(todo)} bs={batch_size} workers={workers} effort={effort}", flush=True)
    if not todo:
        return

    batches = [todo[i : i + batch_size] for i in range(0, len(todo), batch_size)]
    lock = threading.Lock()
    stats = {"ok": 0, "fail": 0, "tokens": 0}
    t0 = time.time()

    def build_prompt(batch: list[str]) -> str:
        lines = ["Upgrade the following human protein-coding genes into dense causal-reasoning knowledge cards:\n"]
        for i, sym in enumerate(batch, 1):
            hm = hgnc_meta.get(sym, {})
            ga = go_anchors.get(sym, {})
            full_name = hm.get("name") or ga.get("uniprot_name") or "unknown"
            grp = hm.get("gene_group") or "unspecified"
            bp = "; ".join(ga.get("BP", [])) or "none"
            mf = "; ".join(ga.get("MF", [])) or "none"
            cc = "; ".join(ga.get("CC", [])) or "none"
            cxs = corum_g2c.get(sym, [])[:2]
            cx_str = "; ".join(
                f"{c[:45]}({','.join([p for p in corum_c2g[c] if p != sym and p not in no_kd_g][:4])})"
                for c in cxs
            ) or "none"
            hl_str = ", ".join(g2h.get(sym, [])[:3]) or "none"
            tf_str = ""
            if sym in collectri:
                ups = [g for _, g in collectri[sym]["up"] if g not in no_kd_g][:8]
                if ups:
                    tf_str = f" | TF-targets(CollecTRI): {','.join(ups)}"
            lines.append(
                f"{i}. {sym} | Name: {full_name} | Family: {grp} | GO-BP: {bp} | GO-MF: {mf} | GO-CC: {cc} | "
                f"CORUM: {cx_str} | Hallmarks: {hl_str}{tf_str}"
            )
        lines.append("\nReturn ONLY the JSON array matching exact input symbols and order.")
        return "\n".join(lines)

    def worker(bi: int, batch: list[str]) -> None:
        try:
            raw, usage = call_astra(
                system_prompt=SYS_GENE_V5,
                user_prompt=build_prompt(batch),
                reasoning_effort=effort,
                max_tokens=14000,
            )
            arr = parse_json_array(raw)
        except Exception as exc:
            print(f"  [GeneV5] batch {bi+1}/{len(batches)} ERROR: {exc}", flush=True)
            with lock:
                stats["fail"] += len(batch)
            return

        by_sym = {str(o.get("symbol", "")).strip().upper(): o for o in arr if isinstance(o, dict)}
        valid_objs: list[dict[str, Any]] = []
        for sym in batch:
            o = by_sym.get(sym)
            if not o:
                with lock:
                    stats["fail"] += 1
                continue
            ok = True
            for k in ("protein_identity", "molecular_function", "lof_and_sensor_bridge", "canonical_regulon_readout"):
                v = str(o.get(k, "")).strip()
                if len(v) < 20 or FORBIDDEN_CL_RE.search(v) or FORBIDDEN_DATASET_RE.search(v):
                    ok = False
                    break
            if not ok:
                with lock:
                    stats["fail"] += 1
                continue
            o["symbol"] = sym
            o["complex_partners"] = [p for p in sanitize_hgnc_list(o.get("complex_partners"), hgnc_upper, 6) if p != sym and p not in no_kd_g]
            pws = o.get("pathways", [])
            o["pathways"] = [str(x).strip() for x in pws if str(x).strip()][:5] if isinstance(pws, list) else []
            if not o["pathways"]:
                with lock:
                    stats["fail"] += 1
                continue
            valid_objs.append(o)

        with lock:
            with out_jsonl.open("a", encoding="utf-8") as f:
                for o in valid_objs:
                    f.write(json.dumps(o, ensure_ascii=False) + "\n")
                    done.add(o["symbol"])
            stats["ok"] += len(valid_objs)
            stats["tokens"] += int(usage.get("total_tokens", 0))
            if (bi + 1) % 10 == 0 or bi + 1 == len(batches):
                print(
                    f"  [GeneV5] batch {bi+1}/{len(batches)} | +{len(valid_objs)}/{len(batch)} "
                    f"| total_ok={stats['ok']} fail={stats['fail']} tok={stats['tokens']:,} dt={time.time()-t0:.1f}s",
                    flush=True,
                )

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(worker, i, b) for i, b in enumerate(batches)]):
            fut.result()

    # Retry pass for dropped genes
    missing = [g for g in target_genes if g not in done]
    if missing and len(missing) < len(todo):
        print(f"[GeneV5] retrying {len(missing)} dropped genes...", flush=True)
        rbatches = [missing[i : i + 8] for i in range(0, len(missing), 8)]
        with ThreadPoolExecutor(max_workers=min(workers, len(rbatches))) as ex:
            for fut in as_completed([ex.submit(worker, i, b) for i, b in enumerate(rbatches)]):
                fut.result()

    print(f"[GeneV5] COMPLETE: {len(done)}/{len(target_genes)} saved -> {out_jsonl}", flush=True)


def run_drugs(
    drug_names: list[str],
    meta: dict[str, dict[str, str]],
    hgnc_upper: set[str],
    out_jsonl: Path,
    batch_size: int = 12,
    workers: int = 6,
    effort: str = "low",
) -> None:
    out_jsonl.parent.mkdir(parents=True, exist_ok=True)
    done: set[str] = set()
    if out_jsonl.exists():
        for ln in out_jsonl.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                done.add(json.loads(ln)["drug"].strip().lower())

    todo = [d for d in drug_names if d.lower() not in done]
    print(f"[DrugV5] total={len(drug_names)} done={len(done)} todo={len(todo)} bs={batch_size} workers={workers} effort={effort}", flush=True)
    if not todo:
        return

    batches = [todo[i : i + batch_size] for i in range(0, len(todo), batch_size)]
    lock = threading.Lock()
    stats = {"ok": 0, "fail": 0, "tokens": 0}
    t0 = time.time()

    def build_prompt(batch: list[str]) -> str:
        lines = ["Upgrade the following small-molecule compounds into dense causal-reasoning pharmacology cards:\n"]
        for i, name in enumerate(batch, 1):
            m = meta.get(name, {})
            lines.append(
                f"{i}. {name} | Targets: {m.get('targets') or 'unspecified'} | "
                f"MoA-broad: {m.get('moa_broad') or 'unclear'} | MoA-fine: {m.get('moa_fine') or 'unclear'} | "
                f"Approved: {m.get('approved') or 'unknown'} | SMILES: {m.get('smiles') or 'none'}"
            )
        lines.append("\nReturn ONLY the JSON array matching exact input drug names and order.")
        return "\n".join(lines)

    def worker(bi: int, batch: list[str]) -> None:
        try:
            raw, usage = call_astra(
                system_prompt=SYS_DRUG_V5,
                user_prompt=build_prompt(batch),
                reasoning_effort=effort,
                max_tokens=14000,
            )
            arr = parse_json_array(raw)
        except Exception as exc:
            print(f"  [DrugV5] batch {bi+1}/{len(batches)} ERROR: {exc}", flush=True)
            with lock:
                stats["fail"] += len(batch)
            return

        by_name = {str(o.get("drug", "")).strip().lower(): o for o in arr if isinstance(o, dict)}
        valid_objs: list[dict[str, Any]] = []
        for name in batch:
            o = by_name.get(name.lower())
            if not o:
                with lock:
                    stats["fail"] += 1
                continue
            ok = True
            for k in ("chemical_class_and_scaffold", "molecular_targets_and_binding", "signaling_and_tf_bridge", "canonical_regulon_readout", "genotype_modifiers"):
                v = str(o.get(k, "")).strip()
                if len(v) < 20 or FORBIDDEN_CL_RE.search(v) or FORBIDDEN_DATASET_RE.search(v):
                    ok = False
                    break
            if not ok:
                with lock:
                    stats["fail"] += 1
                continue
            o["drug"] = name
            o["target_genes"] = sanitize_hgnc_list(o.get("target_genes"), hgnc_upper, 6)
            pws = o.get("pathways", [])
            o["pathways"] = [str(x).strip() for x in pws if str(x).strip()][:5] if isinstance(pws, list) else []
            o["anchors"] = meta.get(name, {})
            if not o["pathways"]:
                with lock:
                    stats["fail"] += 1
                continue
            valid_objs.append(o)

        with lock:
            with out_jsonl.open("a", encoding="utf-8") as f:
                for o in valid_objs:
                    f.write(json.dumps(o, ensure_ascii=False) + "\n")
                    done.add(o["drug"].lower())
            stats["ok"] += len(valid_objs)
            stats["tokens"] += int(usage.get("total_tokens", 0))
            if (bi + 1) % 5 == 0 or bi + 1 == len(batches):
                print(
                    f"  [DrugV5] batch {bi+1}/{len(batches)} | +{len(valid_objs)}/{len(batch)} "
                    f"| total_ok={stats['ok']} fail={stats['fail']} tok={stats['tokens']:,} dt={time.time()-t0:.1f}s",
                    flush=True,
                )

    with ThreadPoolExecutor(max_workers=workers) as ex:
        for fut in as_completed([ex.submit(worker, i, b) for i, b in enumerate(batches)]):
            fut.result()

    missing = [d for d in drug_names if d.lower() not in done]
    if missing and len(missing) < len(todo):
        print(f"[DrugV5] retrying {len(missing)} dropped drugs...", flush=True)
        rbatches = [missing[i : i + 6] for i in range(0, len(missing), 6)]
        with ThreadPoolExecutor(max_workers=min(workers, len(rbatches))) as ex:
            for fut in as_completed([ex.submit(worker, i, b) for i, b in enumerate(rbatches)]):
                fut.result()

    print(f"[DrugV5] COMPLETE: {len(done)}/{len(drug_names)} saved -> {out_jsonl}", flush=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--mode", choices=["genes", "drugs", "all"], default="all")
    ap.add_argument("--dry_run", action="store_true")
    ap.add_argument("--max_genes", type=int, default=3400)
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--effort", type=str, default="low")
    args = ap.parse_args()

    hgnc_meta = load_hgnc_metadata()
    hgnc_upper = set(hgnc_meta.keys())
    no_kd_g, no_kd_d = load_all_full_census_no_kd()
    print(f"[EntityV5] Preserved strict holdouts: {len(no_kd_g)} No-KD genes, {len(no_kd_d)} No-KD drugs", flush=True)

    out_dir = ROOT / "data/bio_knowledge_v5" / ("dryrun" if args.dry_run else "entities")
    out_dir.mkdir(parents=True, exist_ok=True)

    if args.mode in ("genes", "all"):
        collectri = load_collectri(hgnc_upper)
        corum_c2g, corum_g2c = load_corum_gene_index(hgnc_upper)
        _, _, g2h = load_pathway_indexes(hgnc_upper)
        if args.dry_run:
            gene_pool = [g for g in ["AP2S1", "DHDDS", "RFT1", "OXA1L", "PSMD4", "HAUS6", "MEAF6", "ACTR8", "MARS1", "PHB2"] if g not in no_kd_g]
        else:
            gene_pool = build_v5_gene_pool(hgnc_meta, collectri, corum_g2c, g2h, no_kd_g, max_genes=args.max_genes)
        go_anchors = load_gene_go_anchors(set(gene_pool))
        run_genes(gene_pool, hgnc_meta, go_anchors, corum_g2c, corum_c2g, g2h, collectri, no_kd_g, out_dir / "genes_v5.jsonl", batch_size=12, workers=args.workers, effort=args.effort)

    if args.mode in ("drugs", "all"):
        meta = load_tahoe_drug_table()
        if args.dry_run:
            drug_pool = [d for d in ["Bortezomib", "Temsirolimus", "Capmatinib", "Bexarotene", "Topotecan (hydrochloride)", "Methotrexate"] if d in meta and d.lower() not in no_kd_d]
        else:
            drug_pool = sorted(d for d in meta.keys() if d.lower() not in no_kd_d)
        run_drugs(drug_pool, meta, hgnc_upper, out_dir / "drugs_v5.jsonl", batch_size=10, workers=args.workers, effort=args.effort)


if __name__ == "__main__":
    main()
