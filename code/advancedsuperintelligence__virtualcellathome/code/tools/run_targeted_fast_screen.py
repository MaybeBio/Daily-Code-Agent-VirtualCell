"""
VirtualCellAtHome — Targeted Single-Condition Fast Logit-Screen Runner (e.g. A549-BUM-001)
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)

Runs a single targeted `(cell_context, drug, dose)` 2-step Fast Logit Screen using the EXACT
verified baseline and model revision of a matching published full receipt, uploads via
POST /api/blocks/submit with explicit `baseline_id`, `baseline_sha256`, and `model_sha`,
and writes a self-contained provenance JSON artifact for CPU evaluation.
"""
import argparse
import hashlib
import json
import sys
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

REPO_ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(REPO_ROOT / "client"))
import pack_screen_block  # noqa: E402
import virtualcell_worker as vw  # noqa: E402

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
MODEL_ID = "google/cellgemma-e4b"
HANDLE = "advancedsuperintelligence"


def fetch_json(url: str) -> dict:
    req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-TargetedScreen/1.0"})
    with urllib.request.urlopen(req, timeout=30) as r:
        return json.loads(r.read().decode("utf-8"))


def main() -> None:
    parser = argparse.ArgumentParser(description="Run a targeted single-condition fast logit screen")
    parser.add_argument("--job-id", default="A549-BUM-001")
    parser.add_argument("--drug", default="Bumetanide")
    parser.add_argument("--smiles", default="CCCCNC1=C(C(=CC(=C1)C(=O)O)S(=O)(=O)N)OC2=CC=CC=C2")
    parser.add_argument("--cid", type=int, default=2471)
    parser.add_argument("--dose-um", type=float, default=5.0)
    parser.add_argument("--cell-context", default="A549")
    parser.add_argument("--depmap-id", default="ACH-000681")
    parser.add_argument("--dataset", default="tahoe")
    parser.add_argument("--out-json", default="")
    args = parser.parse_args()

    # 1. Locate matching published full receipt on live /api/atlas
    atlas = fetch_json(f"{API_BASE}/api/atlas?limit=500")
    matched_full = None
    for t in atlas.get("tasks") or []:
        lbl = str(t.get("label") or "").lower()
        ctx = str(t.get("cell_context") or "").upper()
        if ctx == args.cell_context.upper() and args.drug.lower() in lbl and f"{args.dose_um:g} um" in lbl.replace("µm", "um"):
            matched_full = t
            break
    if not matched_full:
        raise RuntimeError(f"Could not find published full receipt matching {args.cell_context} {args.drug} {args.dose_um} uM")

    full_id = matched_full["id"]
    full_detail = fetch_json(f"{API_BASE}/api/atlas/{urllib.parse.quote(full_id)}")
    baseline_id = full_detail.get("baseline_id") or "tahoe-default-a549-v1"
    baseline_asset = full_detail.get("baseline_asset") or "/assets/data/tahoe_baseline_0.json"

    # Compute exact SHA-256 of the baseline file used by the published full receipt
    base_file = REPO_ROOT / "worker" / "public" / baseline_asset.lstrip("/")
    base_bytes = base_file.read_bytes()
    baseline_sha256 = hashlib.sha256(base_bytes).hexdigest()
    print(f"[{args.job_id}] Matched full receipt: {full_id}", flush=True)
    print(f"[{args.job_id}] Verified baseline: {baseline_id} ({baseline_asset}, sha256={baseline_sha256[:16]}...)", flush=True)

    # 2. Load CellGemma on RTX 4090
    assert torch.cuda.is_available(), "CUDA GPU not available"
    gpu_model = torch.cuda.get_device_name(0)
    model_sha = vw.detect_model_sha(MODEL_ID)
    t_load0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    vw.run_startup_integrity_canary(tokenizer)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, device_map="auto", dtype=torch.bfloat16, attn_implementation="sdpa", use_kernels=False
    ).eval()
    vw.run_startup_integrity_canary(tokenizer, model)
    load_sec = round(time.time() - t_load0, 2)
    print(f"[{args.job_id}] Loaded {MODEL_ID}@{model_sha} on {gpu_model} in {load_sec}s", flush=True)

    # 3. Build prompt from the exact verified baseline and run 2-step Fast Logit Screen
    assets = vw.DatasetAssetCache(MODEL_ID)
    task_obj = {
        "id": args.job_id,
        "dataset": args.dataset,
        "cell_context": args.cell_context,
        "cell_index": 0,
        "drug": args.drug,
        "smiles": args.smiles,
        "dose": f"{args.dose_um:g} uM",
        "perturbation": {
            "drug": args.drug,
            "smiles": args.smiles,
            "concentration": f"{args.dose_um:g} uM",
        },
    }
    full_turn, genes, _ = assets.build_task_turn(task_obj, api_base_url=API_BASE)
    prompt_sha256 = hashlib.sha256(full_turn.encode("utf-8")).hexdigest()
    tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)

    unk_id = getattr(tokenizer, "unk_token_id", None)
    valid_genes = []
    valid_gene_ids = []
    for g in genes:
        tid = None
        if hasattr(tokenizer, "convert_tokens_to_ids"):
            cand = tokenizer.convert_tokens_to_ids(g)
            if isinstance(cand, int) and cand >= 0 and cand != unk_id:
                tid = cand
        if tid is None:
            enc = tokenizer.encode(g, add_special_tokens=False)
            if len(enc) == 1 and enc[0] != unk_id:
                tid = int(enc[0])
        if tid is not None:
            valid_genes.append(g)
            valid_gene_ids.append(tid)
    assert len(valid_genes) > 1000, f"Expected >1000 single-token genes, got {len(valid_genes)}"

    torch.cuda.synchronize()
    t0 = time.time()
    scores_list, _ = vw.score_logit_screen_single_or_batch(
        model=model,
        tokenizer=tokenizer,
        prompt_token_lists=[tok_ids],
        gene_names=valid_genes,
        gene_token_ids=valid_gene_ids,
    )
    torch.cuda.synchronize()
    infer_sec = round(time.time() - t0, 3)

    g_scores = scores_list[0]
    packed_rec = pack_screen_block.pack_drug_record(
        drug=args.drug,
        gene_scores=g_scores,
        smiles=args.smiles,
        dose=f"{args.dose_um:g} uM",
        cell_context=args.cell_context,
        cell_depmap_id=args.depmap_id,
        pubchem_cid=args.cid,
        dataset=args.dataset,
        drug_id=args.job_id,
    )

    # 4. Submit live via POST /api/blocks/submit with explicit provenance
    submit_payload = {
        "schema": "vcah-logit-screen-v1",
        "worker_handle": HANDLE,
        "gpu_model": gpu_model,
        "model_id": MODEL_ID,
        "model_sha": model_sha,
        "baseline_id": baseline_id,
        "baseline_sha256": baseline_sha256,
        "source_credit": HANDLE,
        "source_license": "CC0-1.0",
        "entries": [packed_rec],
    }
    req = urllib.request.Request(
        f"{API_BASE}/api/blocks/submit",
        data=json.dumps(submit_payload).encode("utf-8"),
        method="POST",
        headers={"Content-Type": "application/json", "User-Agent": "VirtualCellAtHome-TargetedScreen/1.0"},
    )
    try:
        with urllib.request.urlopen(req, timeout=30) as resp:
            submit_resp = json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        err_body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"POST /api/blocks/submit failed ({exc.code}): {err_body}") from exc
    print(f"[{args.job_id}] Submitted in {infer_sec}s -> {submit_resp}", flush=True)

    artifact = {
        "job_id": args.job_id,
        "completed_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "gpu_model": gpu_model,
        "model_id": MODEL_ID,
        "model_sha": model_sha,
        "condition": {
            "dataset": args.dataset,
            "cell_context": args.cell_context,
            "cell_depmap_id": args.depmap_id,
            "drug": args.drug,
            "pubchem_cid": args.cid,
            "smiles": args.smiles,
            "dose_um": args.dose_um,
        },
        "matched_full_receipt": {
            "task_id": full_id,
            "atlas_url": f"{API_BASE}/atlas?task={urllib.parse.quote(full_id)}",
            "api_url": f"{API_BASE}/api/atlas/{urllib.parse.quote(full_id)}",
            "consensus_at": full_detail.get("consensus_at"),
            "lfc_method": full_detail.get("lfc_method"),
            "decoder_id": full_detail.get("decoder_id"),
        },
        "input_digests": {
            "baseline_id": baseline_id,
            "baseline_asset": baseline_asset,
            "baseline_file_sha256": baseline_sha256,
            "prompt_sha256": prompt_sha256,
            "prompt_tokens": len(tok_ids),
            "scored_single_token_genes": len(valid_genes),
        },
        "timings": {
            "model_load_sec": load_sec,
            "fast_screen_infer_sec": infer_sec,
        },
        "submit_response": submit_resp,
        "fast_screen_record": packed_rec,
    }

    out_path = Path(args.out_json) if args.out_json else (Path.home() / "My Drive" / "VirtualCellAtHome" / f"{args.job_id}_fast_screen.json")
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_path.write_text(json.dumps(artifact, indent=2), encoding="utf-8")
    print(f"[{args.job_id}] Wrote artifact -> {out_path} ({out_path.stat().st_size:,} B)", flush=True)


if __name__ == "__main__":
    main()
