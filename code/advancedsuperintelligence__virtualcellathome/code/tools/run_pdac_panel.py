"""
VirtualCellAtHome — End-to-End ADULT_PDAC 3-Drug × 3-Line + 3 DMSO Controls GPU Runner & Scorer
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)

Executes the exact handoff protocol:
  1. Verifies live API rejects unsupported context (`BXPC-3`) and mismatched baseline digest (`HTTP 400`).
  2. Smoke-tests 1 pancreatic job (`Furosemide 0.5 uM` in `PANC-1 / ACH-000164`) end-to-end on the live site:
     POST /api/custom-task -> idempotent re-post check -> POST /api/lease (with `per_line_baselines_v1`) ->
     RTX 4090 full 8,192-token CellGemma run -> POST /api/submit -> GET /api/atlas/<id> receipt verification!
  3. On the SAME loaded model, queues and executes the remaining 8 drug runs + 3 matched `DMSO 0.0 uM` controls
     at Batch=4 with lossless sign-spec decoding, tracking exact GPU elapsed time.
  4. Computes the frozen pre-registered 29-gene control-subtracted ADULT_PDAC score for all 9 drug runs,
     then appends the labeled retrospective Tahoe-100M plate5 `Furosemide 0.5 uM` reference, and updates
     `worker/public/assets/data/pdac_panel.json`.
"""
import json
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

sys.path.insert(0, str(Path(__file__).resolve().parent.parent / "client"))
import virtualcell_worker as vw  # noqa: E402

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
MODEL_ID = "google/cellgemma-e4b"
HANDLE = "advancedsuperintelligence"

PDAC_LINES = [
    {
        "cell_context": "PANC-1",
        "depmap_id": "ACH-000164",
        "cellosaur_id": "CVCL_0480",
        "baseline_id": "tahoe-plate5-dmso-ach-000164-v1",
        "baseline_sha256": "4adfe3017b1fe6545801904eaefabd061ea739cfedb8602193921f8a292040a0",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000164.json",
        "n_cells_used": 118,
    },
    {
        "cell_context": "MIA PaCa-2",
        "depmap_id": "ACH-000601",
        "cellosaur_id": "CVCL_0428",
        "baseline_id": "tahoe-plate5-dmso-ach-000601-v1",
        "baseline_sha256": "85e4642c82f1b2b35bdec866a97a26dc512914d7cffc731050984840938d9350",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000601.json",
        "n_cells_used": 42,
    },
    {
        "cell_context": "AsPC-1",
        "depmap_id": "ACH-000222",
        "cellosaur_id": "CVCL_0152",
        "baseline_id": "tahoe-plate5-dmso-ach-000222-v1",
        "baseline_sha256": "f80789598605783837ab575dbffe3073282f0eb14fc3a1afd25ebf0049431de9",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000222.json",
        "n_cells_used": 53,
    },
]

PDAC_DRUGS = [
    {"compound": "Furosemide", "cid": 3440, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": 16.014, "published_rank": 1, "blind_k1000": {"PANC-1": 9.962, "MIA PaCa-2": 14.509, "AsPC-1": 12.698}},
    {"compound": "Piretanide", "cid": 4849, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": 8.469, "published_rank": 2, "blind_k1000": None},
    {"compound": "Bumetanide", "cid": 2471, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": -0.133, "published_rank": 3, "blind_k1000": None},
    {"compound": "DMSO", "cid": 679, "dose": "0.0 uM", "is_control": True, "published_stage1_mean": None, "published_rank": None, "blind_k1000": None},
]

# Exact frozen 29-gene ADULT_PDAC signature from fast_screen_provenance.json
SIG_UP = ["HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TACSTD2", "CD276"]
SIG_DN = ["MYC", "ODC1", "LDHA", "PKM", "CAD", "IMPDH2", "MCL1"]
SIG_STRESS = ["HSPA1A", "HSPA1B", "HSPA5", "HSPA6", "HSP90AA1", "HSPH1", "DNAJB1", "BAG3", "DDIT3", "ATF3", "ATF4", "GDF15", "SQSTM1", "HMOX1"]
SIG_ESCAPE = ["CD274"]
SIG_ALL = SIG_UP + SIG_DN + SIG_STRESS + SIG_ESCAPE


def http_json(method: str, path: str, payload: dict | None = None) -> tuple[int, dict]:
    url = f"{API_BASE}{path}"
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    req = urllib.request.Request(
        url,
        data=data,
        method=method,
        headers={
            "Content-Type": "application/json",
            "User-Agent": "VirtualCellAtHome-PDACRunner/1.0",
        },
    )
    try:
        with urllib.request.urlopen(req, timeout=45) as resp:
            return resp.status, json.loads(resp.read().decode("utf-8"))
    except urllib.error.HTTPError as err:
        body = err.read().decode("utf-8", errors="replace")
        try:
            return err.code, json.loads(body)
        except Exception:
            return err.code, {"error": body}


def queue_job(line: dict, drug: dict) -> dict:
    status, resp = http_json("POST", "/api/custom-task", {
        "dataset": "tahoe",
        "cell_context": line["cell_context"],
        "baseline_id": line["baseline_id"],
        "baseline_sha256": line["baseline_sha256"],
        "mode": "single_drug",
        "drug": drug["compound"],
        "dose": drug["dose"],
    })
    if status not in (200, 201):
        raise RuntimeError(f"Failed to queue {drug['compound']} in {line['cell_context']}: HTTP {status} {resp}")
    return resp


def score_pdac_signature_from_lfc(drug_lfc: dict[str, float], ctrl_lfc: dict[str, float]) -> tuple[float, int]:
    reported = sum(1 for g in SIG_ALL if g in drug_lfc)

    def delta(g: str) -> float:
        return drug_lfc.get(g, 0.0) - ctrl_lfc.get(g, 0.0)

    u_up = sum(delta(g) for g in SIG_UP) / len(SIG_UP)
    u_dn = sum(delta(g) for g in SIG_DN) / len(SIG_DN)
    u_stress = sum(delta(g) for g in SIG_STRESS) / len(SIG_STRESS)
    u_escape = sum(delta(g) for g in SIG_ESCAPE) / len(SIG_ESCAPE)
    score = u_up - u_dn - 0.35 * max(0.0, u_stress) - 0.35 * max(0.0, u_escape)
    return round(score, 4), reported


def fetch_retrospective_tahoe_furosemide() -> dict:
    """Fetch retrospective Tahoe-100M plate5 Furosemide 0.5 uM pseudobulk DE for PANC-1, MIA PaCa-2, AsPC-1."""
    by_line = {}
    for line in PDAC_LINES:
        cvcl = line["cellosaur_id"]
        or_genes = " OR ".join(f'"gene_name"=\'{g}\'' for g in SIG_ALL)
        # Try pseudobulk_differential_expression in 2 chunks to stay concise
        lfc_map: dict[str, float] = {}
        for chunk in (SIG_ALL[:15], SIG_ALL[15:]):
            clause = " OR ".join(f'"gene_name"=\'{g}\'' for g in chunk)
            where = f'"drug"=\'Furosemide\' AND "cell_line_id"=\'{cvcl}\' AND ({clause})'
            q = urllib.parse.urlencode({
                "dataset": "tahoebio/Tahoe-100M",
                "config": "pseudobulk_differential_expression",
                "split": "train",
                "where": where,
                "offset": 0,
                "length": 100,
            })
            try:
                req = urllib.request.Request(
                    f"https://datasets-server.huggingface.co/filter?{q}",
                    headers={"User-Agent": "VirtualCellAtHome-PDACRunner/1.0"},
                )
                res = json.loads(urllib.request.urlopen(req, timeout=30).read().decode("utf-8"))
                for item in res.get("rows") or []:
                    row = item.get("row") or item
                    conc = row.get("concentration")
                    if conc is not None and abs(float(conc) - 0.5) > 1e-4:
                        continue
                    g = str(row.get("gene_name") or "").upper()
                    val = row.get("log2FoldChange")
                    if g and val is not None:
                        lfc_map[g] = float(val)
            except Exception as exc:
                print(f"  [warn] retrospective Tahoe DE fetch error for {line['cell_context']}: {exc}", flush=True)
        score, rep = score_pdac_signature_from_lfc(lfc_map, {})
        by_line[line["cell_context"]] = {"score": score, "reported_genes": rep, "lfc_map": lfc_map}
    valid_scores = [v["score"] for v in by_line.values() if v["reported_genes"] > 0]
    mean_score = round(sum(valid_scores) / len(valid_scores), 4) if valid_scores else None
    return {
        "available": len(valid_scores) > 0,
        "three_line_mean_score": mean_score,
        "by_line": by_line,
        "note": "Tahoe-100M pseudobulk DE at 0.5 uM (in-training retrospective ref, NOT independent validation)",
    }


def run_batch_on_gpu(
    client: vw.VirtualCellClient,
    assets: vw.DatasetAssetCache,
    model,
    tokenizer,
    gpu_model: str,
    model_sha: str,
    task_ids: list[str],
    batch_size: int = 4,
) -> tuple[float, list[dict]]:
    """Lease each specific task_id with `per_line_baselines_v1`, run on GPU, and submit."""
    leased_tasks = []
    lease_ids = {}
    for tid in task_ids:
        lid, tasks = client.lease(
            worker_handle=HANDLE,
            batch_size=1,
            gpu_model=gpu_model,
            model_id=MODEL_ID,
            model_sha=model_sha,
            task_id=tid,
        )
        if not tasks:
            print(f"  [skip] Task {tid} not queued (already published or leased).", flush=True)
            continue
        leased_tasks.append(tasks[0])
        lease_ids[tid] = lid

    if not leased_tasks:
        return 0.0, []

    prepared = []
    for t in leased_tasks:
        tid = t["id"]
        full_turn, genes, gene_to_idx = assets.build_task_turn(t, api_base_url=API_BASE)
        tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
        prepared.append({
            "task": t,
            "task_id": tid,
            "genes": genes,
            "gene_to_idx": gene_to_idx,
            "tok_ids": tok_ids,
            "temp": 0.7,
            "max_new": 8192,
        })

    prepared.sort(key=lambda x: len(x["tok_ids"]))
    torch.cuda.synchronize()
    t0 = time.time()
    gen_lists = []
    for start in range(0, len(prepared), batch_size):
        chunk = prepared[start : start + batch_size]
        chunk_gen, stats = vw.generate_sign_spec_batch(
            model=model,
            tokenizer=tokenizer,
            prompt_token_lists=[p["tok_ids"] for p in chunk],
            temps=[p["temp"] for p in chunk],
            max_new_tokens=8192,
        )
        gen_lists.extend(chunk_gen)
        torch.cuda.empty_cache()
    torch.cuda.synchronize()
    gpu_sec = time.time() - t0

    submitted = []
    for item, gids in zip(prepared, gen_lists):
        text = tokenizer.decode(gids, skip_special_tokens=True).strip()
        up, down, invalid = vw.parse_genes(text, item["gene_to_idx"])
        stage1_b64, packed_bytes = vw.pack_stage1_b64(up, down, item["gene_to_idx"])
        t_obj = item["task"]
        sub_entry = {
            "task_id": item["task_id"],
            "n_up": len(up),
            "n_down": len(down),
            "n_invalid": invalid,
            "packed_bytes": packed_bytes,
            "stage1_b64": stage1_b64,
            "top_up": up[:10],
            "top_down": down[:10],
            "n_tokens": len(gids),
            "elapsed_sec": round(gpu_sec / len(prepared), 2),
            "baseline_id": t_obj.get("baseline_id"),
            "baseline_sha256": t_obj.get("baseline_sha256"),
        }
        resp = client.submit(
            lease_id=lease_ids.get(item["task_id"]),
            worker_handle=HANDLE,
            gpu_model=gpu_model,
            model_sha=model_sha,
            results=[sub_entry],
            runtime_precision="pytorch-bf16",
        )
        print(f"  [submitted] {item['task_id']} ({len(gids)} tok, +{len(up)}/-{len(down)}, {packed_bytes} B) -> {resp.get('accepted')} accepted", flush=True)
        submitted.append({"task_id": item["task_id"], "resp": resp, "n_tokens": len(gids)})
    return gpu_sec, submitted


def main() -> None:
    print("=== 1. Verifying live API fail-closed baseline rejection ===", flush=True)
    st_bad, body_bad = http_json("POST", "/api/custom-task", {
        "dataset": "tahoe", "cell_context": "BXPC-3-UNSUPPORTED", "mode": "single_drug", "drug": "Furosemide", "dose": "0.5 uM"
    })
    assert st_bad == 400, f"Expected HTTP 400 for unsupported cell_context, got {st_bad}: {body_bad}"
    st_sha, body_sha = http_json("POST", "/api/custom-task", {
        "dataset": "tahoe", "cell_context": "PANC-1", "baseline_id": "tahoe-plate5-dmso-ach-000164-v1",
        "baseline_sha256": "0000deadbeef", "mode": "single_drug", "drug": "Furosemide", "dose": "0.5 uM"
    })
    assert st_sha == 400, f"Expected HTTP 400 for mismatched baseline_sha256, got {st_sha}: {body_sha}"
    print("  [PASS] Live API rejected unsupported context (400) & mismatched baseline SHA-256 (400).", flush=True)

    print("\n=== 2. Loading google/cellgemma-e4b ONCE onto RTX 4090 ===", flush=True)
    assert torch.cuda.is_available(), "CUDA GPU not available!"
    gpu_model = torch.cuda.get_device_name(0)
    model_sha = vw.detect_model_sha(MODEL_ID)
    t_load0 = time.time()
    tokenizer = AutoTokenizer.from_pretrained(MODEL_ID)
    vw.run_startup_integrity_canary(tokenizer)
    model = AutoModelForCausalLM.from_pretrained(
        MODEL_ID, device_map="auto", dtype=torch.bfloat16, attn_implementation="sdpa", use_kernels=False
    ).eval()
    vw.run_startup_integrity_canary(tokenizer, model)
    print(f"  Loaded {MODEL_ID}@{model_sha} on {gpu_model} in {time.time() - t_load0:.1f}s", flush=True)

    assets = vw.DatasetAssetCache(MODEL_ID)
    client = vw.VirtualCellClient(API_BASE)
    total_gpu_sec = 0.0

    print("\n=== 3. Smoke-testing 1 pancreatic job (Furosemide 0.5 uM in PANC-1) ===", flush=True)
    smoke_q = queue_job(PDAC_LINES[0], PDAC_DRUGS[0])
    smoke_id = smoke_q["task_id"]
    # Verify idempotent re-submission
    smoke_q2 = queue_job(PDAC_LINES[0], PDAC_DRUGS[0])
    assert smoke_q2["task_id"] == smoke_id, "Re-submitting identical task must be idempotent!"
    print(f"  Smoke task_id={smoke_id} (status={smoke_q.get('status')}, idempotent check passed)", flush=True)

    if smoke_q.get("status") != "published":
        s_sec, _ = run_batch_on_gpu(client, assets, model, tokenizer, gpu_model, model_sha, [smoke_id], batch_size=1)
        total_gpu_sec += s_sec

    # Verify live atlas receipt for smoke task
    st_r, receipt = http_json("GET", f"/api/atlas/{urllib.parse.quote(smoke_id)}")
    assert st_r == 200, f"Smoke receipt not published: HTTP {st_r} {receipt}"
    assert receipt["cell_context"] == "PANC-1", f"Wrong cell_context: {receipt.get('cell_context')}"
    assert receipt["depmap_id"] == "ACH-000164", f"Wrong depmap_id: {receipt.get('depmap_id')}"
    assert receipt["baseline_id"] == PDAC_LINES[0]["baseline_id"], f"Wrong baseline_id: {receipt.get('baseline_id')}"
    assert receipt["baseline_sha256"] == PDAC_LINES[0]["baseline_sha256"], f"Wrong baseline_sha256: {receipt.get('baseline_sha256')}"
    assert receipt["lfc_method"] == "official_expression_decoder", f"Wrong lfc_method: {receipt.get('lfc_method')}"
    print(
        f"  [PASS] Smoke receipt VERIFIED live: {smoke_id} | {receipt['cell_context']} ({receipt['depmap_id']}) | "
        f"{receipt['baseline_id']} ({receipt['baseline_sha256'][:12]}...) | {receipt['lfc_method']}",
        flush=True,
    )

    print("\n=== 4. Queueing & executing remaining 11 jobs (8 drugs + 3 DMSO controls) on SAME runtime ===", flush=True)
    all_job_specs = []
    remaining_ids = []
    for line in PDAC_LINES:
        for drug in PDAC_DRUGS:
            q_resp = queue_job(line, drug)
            tid = q_resp["task_id"]
            all_job_specs.append({"line": line, "drug": drug, "task_id": tid})
            if q_resp.get("status") != "published":
                remaining_ids.append(tid)

    print(f"  Queued {len(remaining_ids)} remaining job(s) to run at Batch=4 ...", flush=True)
    if remaining_ids:
        rem_sec, _ = run_batch_on_gpu(client, assets, model, tokenizer, gpu_model, model_sha, remaining_ids, batch_size=4)
        total_gpu_sec += rem_sec

    print(f"\n=== 5. All GPU jobs finished! Total elapsed GPU time: {total_gpu_sec:.1f}s ===", flush=True)

    # Fetch all 12 live receipts & score using frozen pre-registered 29-gene ADULT_PDAC rule
    receipt_by_key: dict[tuple[str, str], dict] = {}
    runs_out = []
    for spec in all_job_specs:
        tid = spec["task_id"]
        st, rec = http_json("GET", f"/api/atlas/{urllib.parse.quote(tid)}")
        if st == 200:
            lfc_map = {}
            for row in rec.get("decoded_genes") or []:
                lfc_map[str(row["gene"]).upper()] = float(row["predicted_lfc"])
            receipt_by_key[(spec["line"]["cell_context"], spec["drug"]["compound"])] = {
                "receipt": rec,
                "lfc_map": lfc_map,
            }

    for spec in all_job_specs:
        line = spec["line"]
        drug = spec["drug"]
        tid = spec["task_id"]
        hit = receipt_by_key.get((line["cell_context"], drug["compound"]))
        ctrl_hit = receipt_by_key.get((line["cell_context"], "DMSO"))
        score_val = None
        rep_genes = None
        status_str = "queued"
        consensus_at = None
        if hit:
            status_str = "published"
            consensus_at = hit["receipt"].get("consensus_at")
            if drug["is_control"]:
                score_val = 0.0
                rep_genes = sum(1 for g in SIG_ALL if g in hit["lfc_map"])
            elif ctrl_hit:
                score_val, rep_genes = score_pdac_signature_from_lfc(hit["lfc_map"], ctrl_hit["lfc_map"])
            else:
                score_val, rep_genes = score_pdac_signature_from_lfc(hit["lfc_map"], {})
        runs_out.append({
            "task_id": tid,
            "cell_context": line["cell_context"],
            "depmap_id": line["depmap_id"],
            "cellosaur_id": line["cellosaur_id"],
            "compound": drug["compound"],
            "pubchem_cid": drug["cid"],
            "dose": drug["dose"],
            "is_control": drug["is_control"],
            "is_retrospective_tahoe_overlap": (drug["compound"] == "Furosemide"),
            "status": status_str,
            "consensus_at": consensus_at,
            "baseline_id": line["baseline_id"],
            "baseline_sha256": line["baseline_sha256"],
            "control_subtracted_pdac_score": score_val,
            "signature_reported_genes": rep_genes,
            "atlas_url": f"/atlas?task={urllib.parse.quote(tid)}",
        })

    # Compute 3-line unweighted means BEFORE opening retrospective Tahoe outcomes
    drug_means = {}
    for d in PDAC_DRUGS:
        if d["is_control"]:
            continue
        vals = [r["control_subtracted_pdac_score"] for r in runs_out if r["compound"] == d["compound"] and r["control_subtracted_pdac_score"] is not None]
        drug_means[d["compound"]] = round(sum(vals) / len(vals), 4) if vals else None

    ranked_compounds = sorted(
        [(v, k) for k, v in drug_means.items() if v is not None],
        key=lambda x: -x[0],
    )
    rank_labels = {}
    for idx, (val, comp) in enumerate(ranked_compounds, 1):
        rank_labels[comp] = f"Rank #{idx} (3-line unweighted mean)"

    print("\n=== 6. Fetching retrospective Tahoe-100M plate5 Furosemide 0.5 uM reference (after predictions frozen) ===", flush=True)
    retro_furo = fetch_retrospective_tahoe_furosemide()

    drug_summary = []
    for d in PDAC_DRUGS:
        if d["is_control"]:
            continue
        drug_summary.append({
            "compound": d["compound"],
            "pubchem_cid": d["cid"],
            "dose_uM": 0.5,
            "published_stage1_mean": d["published_stage1_mean"],
            "published_rank": d["published_rank"],
            "blind_k1000_by_line": d["blind_k1000"],
            "full_decoder_three_line_mean": drug_means.get(d["compound"]),
            "full_decoder_rank_label": rank_labels.get(d["compound"], "Pending"),
            "retrospective_tahoe_plate5": (
                retro_furo
                if d["compound"] == "Furosemide"
                else {"available": False, "note": "Coverage unconfirmed in Tahoe plate5"}
            ),
        })

    panel_out = {
        "schema": "vcah-pdac-panel-v1",
        "panel_version": "2026-12-03-v1",
        "scoring_frozen_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model_id": MODEL_ID,
        "model_sha": model_sha,
        "decoder_id": "tahoe_expression_decoder_v1",
        "gpu_model": gpu_model,
        "gpu_elapsed_sec": round(total_gpu_sec, 1),
        "attribution": {
            "creator": "TheMemeticist",
            "work": "CellGemma Open Repurposing",
            "source_commit": "123ef84d2f61d9c6745c63e0a42d991414bb0a34",
            "license": "CC BY 4.0",
            "license_url": "https://creativecommons.org/licenses/by/4.0/",
        },
        "baselines": PDAC_LINES,
        "drug_summary": drug_summary,
        "runs": runs_out,
    }
    out_path = Path(__file__).resolve().parent.parent / "worker/public/assets/data/pdac_panel.json"
    out_path.write_text(json.dumps(panel_out, indent=2), encoding="utf-8")
    print(f"\nWrote {out_path} ({out_path.stat().st_size:,} B)", flush=True)
    print(json.dumps({"gpu_elapsed_sec": round(total_gpu_sec, 1), "completed": sum(1 for r in runs_out if r["status"] == "published"), "total": len(runs_out), "drug_means": drug_means}, indent=2), flush=True)


if __name__ == "__main__":
    main()
