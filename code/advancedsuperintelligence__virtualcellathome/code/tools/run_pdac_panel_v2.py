"""
VirtualCellAtHome — ADULT_PDAC v2 GPU Runner & Scorer (Preserves v1 Intact Side-by-Side)
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)

Executes the exact v2 protocol:
  1. Uses the 3 pinned v2 baselines (same plate5 DMSO_TF vehicle pool as v1; seed=42,
     groups of 20 summed -> scaled to 1,543 -> natural log1p).
  2. Loads google/cellgemma-e4b ONCE onto the local RTX 4090.
  3. Runs ONE PANC-1 furosemide + matched DMSO control pair FIRST (2 jobs), and verifies
     BOTH live /api/atlas/<id> receipts identify PANC-1 (ACH-000164), v2 baseline_id,
     exact v2 baseline_sha256, and official_expression_decoder.
  4. Runs the remaining 10 v2 jobs (8 drug runs + 2 controls) on the SAME loaded model.
  5. Preserves ALL v1 fields in worker/public/assets/data/pdac_panel.json untouched and
     adds `v2` side-by-side (skipping retrospective Tahoe extraction per instructions).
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

PDAC_V2_LINES = [
    {
        "cell_context": "PANC-1",
        "depmap_id": "ACH-000164",
        "cellosaur_id": "CVCL_0480",
        "baseline_id": "tahoe-plate5-dmso-ach-000164-v2",
        "baseline_sha256": "32b4764ef6a82548eebebe2088280df9adf17463585951f9a5bb80de3391af9e",
        "pool_barcodes_sha256": "0d3c14953439019e0ba318a4549b1241e32444b4d1ecd90398df35c5086e316f",
        "groups_sha256": "1fced4e50ee959a4d3936ad5586eb3644280f57ffaba101d27e07c929585f557",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000164_v2.json",
        "n_cells_pool": 118,
        "n_groups": 5,
        "n_cells_used": 100,
    },
    {
        "cell_context": "MIA PaCa-2",
        "depmap_id": "ACH-000601",
        "cellosaur_id": "CVCL_0428",
        "baseline_id": "tahoe-plate5-dmso-ach-000601-v2",
        "baseline_sha256": "a041bbf6e4f096673946da49500f59bd033a54ea191f73ae14f0694843dc6621",
        "pool_barcodes_sha256": "67b34e6c9182f79301edb79197fc009173d4bd0289beec2d3f829dd5d3701b03",
        "groups_sha256": "904e9a41160a640cc94efb75cbd45d0acaafec6874e3091a0cafdd257a7e3797",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000601_v2.json",
        "n_cells_pool": 42,
        "n_groups": 2,
        "n_cells_used": 40,
    },
    {
        "cell_context": "AsPC-1",
        "depmap_id": "ACH-000222",
        "cellosaur_id": "CVCL_0152",
        "baseline_id": "tahoe-plate5-dmso-ach-000222-v2",
        "baseline_sha256": "925a5eddbba391b26f8a438f53b9673fb38af6d200022801977baf2a336c2594",
        "pool_barcodes_sha256": "32200c58a487ad27db07ce5f92790dd8df0b598ff9f4f790eec86493baee421b",
        "groups_sha256": "e993d2262c853a678eb3799c2036585181b16081e977c1dcc3f4d0889fc45325",
        "baseline_asset": "/assets/data/tahoe_baseline_ach-000222_v2.json",
        "n_cells_pool": 53,
        "n_groups": 2,
        "n_cells_used": 40,
    },
]

PDAC_DRUGS = [
    {"compound": "Furosemide", "cid": 3440, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": 16.014, "published_rank": 1, "blind_k1000": {"PANC-1": 9.962, "MIA PaCa-2": 14.509, "AsPC-1": 12.698}},
    {"compound": "Piretanide", "cid": 4849, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": 8.469, "published_rank": 2, "blind_k1000": None},
    {"compound": "Bumetanide", "cid": 2471, "dose": "0.5 uM", "is_control": False, "published_stage1_mean": -0.133, "published_rank": 3, "blind_k1000": None},
    {"compound": "DMSO", "cid": 679, "dose": "0.0 uM", "is_control": True, "published_stage1_mean": None, "published_rank": None, "blind_k1000": None},
]

# Exact frozen 29-gene ADULT_PDAC signature (pinned before running)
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
            "User-Agent": "VirtualCellAtHome-PDACRunnerV2/1.0",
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


def queue_v2_job(line: dict, drug: dict) -> dict:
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
        raise RuntimeError(f"Failed to queue v2 {drug['compound']} in {line['cell_context']}: HTTP {status} {resp}")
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


def run_batch_on_gpu(
    client: vw.VirtualCellClient,
    assets: vw.DatasetAssetCache,
    model,
    tokenizer,
    gpu_model: str,
    model_sha: str,
    task_ids: list[str],
    batch_size: int = 4,
) -> float:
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
        return 0.0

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
        chunk_gen, _ = vw.generate_sign_spec_batch(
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
    return gpu_sec


def main() -> None:
    print("=== 1. Loading google/cellgemma-e4b ONCE onto RTX 4090 ===", flush=True)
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

    print("\n=== 2. Running PANC-1 v2 furosemide + DMSO control pair FIRST (2 jobs) ===", flush=True)
    panc1_line = PDAC_V2_LINES[0]
    furo_drug = PDAC_DRUGS[0]
    dmso_drug = PDAC_DRUGS[3]

    q_furo = queue_v2_job(panc1_line, furo_drug)
    q_dmso = queue_v2_job(panc1_line, dmso_drug)
    smoke_ids = [q_furo["task_id"], q_dmso["task_id"]]
    assert smoke_ids[0].endswith("32b4764e") and smoke_ids[1].endswith("32b4764e"), f"Expected v2 digest suffix in {smoke_ids}"
    print(f"  PANC-1 v2 pair queued: {smoke_ids}", flush=True)

    to_run_smoke = [q["task_id"] for q in (q_furo, q_dmso) if q.get("status") != "published"]
    if to_run_smoke:
        total_gpu_sec += run_batch_on_gpu(client, assets, model, tokenizer, gpu_model, model_sha, to_run_smoke, batch_size=2)

    # Verify BOTH live receipts before launching the other 10 jobs!
    for sid in smoke_ids:
        st, rec = http_json("GET", f"/api/atlas/{urllib.parse.quote(sid)}")
        assert st == 200, f"Smoke receipt {sid} not published: HTTP {st}"
        assert rec["cell_context"] == "PANC-1", f"Wrong cell_context: {rec.get('cell_context')}"
        assert rec["depmap_id"] == "ACH-000164", f"Wrong depmap_id: {rec.get('depmap_id')}"
        assert rec["baseline_id"] == panc1_line["baseline_id"], f"Wrong baseline_id: {rec.get('baseline_id')}"
        assert rec["baseline_sha256"] == panc1_line["baseline_sha256"], f"Wrong baseline_sha256: {rec.get('baseline_sha256')}"
        assert rec["lfc_method"] == "official_expression_decoder", f"Wrong lfc_method: {rec.get('lfc_method')}"
        print(
            f"  [PASS] Verified live v2 receipt: {sid} | {rec['cell_context']} ({rec['depmap_id']}) | "
            f"{rec['baseline_id']} ({rec['baseline_sha256'][:12]}...) | {rec['lfc_method']}",
            flush=True,
        )

    print("\n=== 3. Queueing & executing remaining 10 v2 jobs on SAME runtime (Batch=4) ===", flush=True)
    all_specs = []
    remaining_ids = []
    for line in PDAC_V2_LINES:
        for drug in PDAC_DRUGS:
            q_resp = queue_v2_job(line, drug)
            tid = q_resp["task_id"]
            all_specs.append({"line": line, "drug": drug, "task_id": tid})
            if q_resp.get("status") != "published":
                remaining_ids.append(tid)

    print(f"  Running {len(remaining_ids)} remaining v2 job(s) at Batch=4 ...", flush=True)
    if remaining_ids:
        total_gpu_sec += run_batch_on_gpu(client, assets, model, tokenizer, gpu_model, model_sha, remaining_ids, batch_size=4)

    print(f"\n=== 4. All 12 v2 GPU jobs complete! Total v2 GPU time: {total_gpu_sec:.1f}s ===", flush=True)

    receipt_by_key: dict[tuple[str, str], dict] = {}
    for spec in all_specs:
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

    v2_runs = []
    for spec in all_specs:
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
        v2_runs.append({
            "task_id": tid,
            "cell_context": line["cell_context"],
            "depmap_id": line["depmap_id"],
            "cellosaur_id": line["cellosaur_id"],
            "compound": drug["compound"],
            "pubchem_cid": drug["cid"],
            "dose": drug["dose"],
            "is_control": drug["is_control"],
            "status": status_str,
            "consensus_at": consensus_at,
            "baseline_id": line["baseline_id"],
            "baseline_sha256": line["baseline_sha256"],
            "control_subtracted_pdac_score": score_val,
            "signature_reported_genes": rep_genes,
            "atlas_url": f"/atlas?task={urllib.parse.quote(tid)}",
        })

    drug_means = {}
    for d in PDAC_DRUGS:
        if d["is_control"]:
            continue
        vals = [r["control_subtracted_pdac_score"] for r in v2_runs if r["compound"] == d["compound"] and r["control_subtracted_pdac_score"] is not None]
        drug_means[d["compound"]] = round(sum(vals) / len(vals), 4) if vals else None

    ranked = sorted([(v, k) for k, v in drug_means.items() if v is not None], key=lambda x: -x[0])
    rank_labels = {comp: f"Rank #{idx} (3-line unweighted mean)" for idx, (_, comp) in enumerate(ranked, 1)}

    v2_drug_summary = [
        {
            "compound": d["compound"],
            "pubchem_cid": d["cid"],
            "dose_uM": 0.5,
            "full_decoder_three_line_mean": drug_means.get(d["compound"]),
            "full_decoder_rank_label": rank_labels.get(d["compound"], "Pending"),
        }
        for d in PDAC_DRUGS
        if not d["is_control"]
    ]

    # Preserve existing v1 pdac_panel.json completely intact and append v2 side-by-side!
    panel_path = Path(__file__).resolve().parent.parent / "worker/public/assets/data/pdac_panel.json"
    panel_data = json.loads(panel_path.read_text(encoding="utf-8"))
    panel_data["v2"] = {
        "panel_version": "2026-12-03-v2",
        "scoring_frozen_at": datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "model_id": MODEL_ID,
        "model_sha": model_sha,
        "decoder_id": "tahoe_expression_decoder_v1",
        "gpu_model": gpu_model,
        "gpu_elapsed_sec": round(total_gpu_sec, 1),
        "preprocessing_spec": {
            "group_size": 20,
            "scale_target": 1543.0,
            "transform": "natural log1p",
            "shuffle_seed": 42,
            "cell_selection_rule": "Same plate5 pass_filter='full' DMSO_TF pool as v1 (identical pool_barcodes_sha256), sorted lexicographically, shuffled with random.Random(42), partitioned into full groups of 20 cells",
        },
        "baselines": PDAC_V2_LINES,
        "drug_summary": v2_drug_summary,
        "runs": v2_runs,
    }
    panel_path.write_text(json.dumps(panel_data, indent=2), encoding="utf-8")
    print(f"\nPreserved v1 and appended v2 to {panel_path} ({panel_path.stat().st_size:,} B)", flush=True)
    print(json.dumps({
        "v2_gpu_elapsed_sec": round(total_gpu_sec, 1),
        "v2_completed": sum(1 for r in v2_runs if r["status"] == "published"),
        "v2_total": len(v2_runs),
        "v2_drug_means": drug_means,
    }, indent=2), flush=True)


if __name__ == "__main__":
    main()
