"""
VirtualCellAtHome — Persistent Local RTX 4090 Service for PDAC-BREADTH-001 & Short Research Jobs
Public Identity: @advancedsuperintelligence | License: 0BSD (code) / CC0-1.0 (data)

Features:
- Keeps ONE google/cellgemma-e4b@6212145e0131 model warm on the local RTX 4090.
- Singleton lockfile (client/.vcah_worker.lock) prevents duplicate GPU launches.
- Operator pause/resume flag (client/.vcah_worker.pause).
- Live heartbeat JSON (client/.vcah_worker_heartbeat.json) updated on startup and every sub-batch.
- Durable local outbox (client/.vcah_outbox/*.json) written BEFORE HTTP upload; pending outbox
  payloads are retried before rescoring or leasing new work.
- Leases PDAC-BREADTH-001 Speedrun chunks (prioritizing /run Speedrun requests first, then
  rotating #3 PANC-1 -> #4 MIA PaCa-2 -> #5 AsPC-1), checkpoints every sub-batch (28 drugs),
  and checks for 1 eligible short full-decoder job at each chunk boundary.
"""
import argparse
import hashlib
import json
import os
import sys
import time
import urllib.error
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from typing import Any

import torch
from transformers import AutoModelForCausalLM, AutoTokenizer

REPO_ROOT = Path(__file__).resolve().parent.parent
CLIENT_DIR = REPO_ROOT / "client"
sys.path.insert(0, str(CLIENT_DIR))

import pack_screen_block  # noqa: E402
import virtualcell_worker as vw  # noqa: E402
from worker_singleton import worker_singleton  # noqa: E402

API_BASE = "https://virtualcellathome.advancedsuperintelligence.workers.dev"
MODEL_ID = "google/cellgemma-e4b"
HANDLE = "advancedsuperintelligence"

LOCK_PATH = CLIENT_DIR / ".vcah_worker.lock"
PAUSE_PATH = CLIENT_DIR / ".vcah_worker.pause"
HEARTBEAT_PATH = CLIENT_DIR / ".vcah_worker_heartbeat.json"
OUTBOX_DIR = CLIENT_DIR / ".vcah_outbox"
PILOT_JOB_PATH = CLIENT_DIR / ".vcah_pilot_job.json"


def utc_now() -> str:
    return datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def http_json(url: str, payload: dict[str, Any] | None = None, timeout: int = 45) -> dict[str, Any]:
    data = json.dumps(payload).encode("utf-8") if payload is not None else None
    headers = {"User-Agent": "VirtualCellAtHome-PersistentService/1.0"}
    if data is not None:
        headers["Content-Type"] = "application/json"
    req = urllib.request.Request(url, data=data, method="POST" if data is not None else "GET", headers=headers)
    try:
        with urllib.request.urlopen(req, timeout=timeout) as r:
            return json.loads(r.read().decode("utf-8"))
    except urllib.error.HTTPError as exc:
        body = exc.read().decode("utf-8", errors="replace")
        raise RuntimeError(f"HTTP {exc.code} {url}: {body[:300]}") from exc


def write_heartbeat(state: dict[str, Any]) -> None:
    payload = {"updated_at": utc_now(), "pid": os.getpid(), **state}
    tmp = HEARTBEAT_PATH.with_suffix(".tmp")
    tmp.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    tmp.replace(HEARTBEAT_PATH)


def _expected_submit_task_ids(payload: dict[str, Any]) -> list[str]:
    """Extract expected task_id values from a /api/submit request payload."""
    items = payload.get("submissions")
    if not isinstance(items, list):
        items = payload.get("results")
    if isinstance(items, list):
        tids = [str(it.get("task_id") or it.get("id") or "").strip() for it in items if isinstance(it, dict)]
        return [t for t in tids if t]
    single = str(payload.get("task_id") or payload.get("id") or "").strip()
    return [single] if single else []


def is_submit_response_accepted(endpoint: str, payload: dict[str, Any], resp: Any) -> tuple[bool, str]:
    """Validate server acknowledgement for both /api/blocks/submit and /api/submit."""
    if not isinstance(resp, dict):
        return False, f"Non-dict response: {type(resp).__name__}"

    if endpoint == "/api/submit":
        results = resp.get("results")
        if not isinstance(results, list):
            return False, f"Missing results[] in /api/submit response: {resp}"
        expected_tids = _expected_submit_task_ids(payload)
        if not expected_tids:
            return False, "Cannot verify /api/submit acknowledgement: no task_id in request payload"
        by_tid: dict[str, dict[str, Any]] = {}
        for item in results:
            if isinstance(item, dict) and item.get("task_id"):
                by_tid[str(item["task_id"])] = item
        errors: list[str] = []
        ok_count = 0
        for tid in expected_tids:
            res_item = by_tid.get(tid)
            if not res_item:
                errors.append(f"{tid}: missing from server results[]")
            elif res_item.get("ok") is True:
                ok_count += 1
            else:
                errors.append(f"{tid}: {res_item.get('error') or res_item.get('reason') or 'rejected'}")
        accepted_num = int(resp.get("accepted") or 0)
        if errors or ok_count < len(expected_tids) or accepted_num < len(expected_tids):
            detail = "; ".join(errors) if errors else f"accepted={accepted_num} < expected={len(expected_tids)}"
            return False, detail
        return True, "ok"

    # Default (/api/blocks/submit and other endpoints returning top-level ok)
    if resp.get("ok") is True:
        return True, "ok"
    return False, str(resp.get("error") or resp.get("reason") or f"ok={resp.get('ok')!r}")


def _record_outbox_error(fpath: Path, item: dict[str, Any], err_msg: str) -> None:
    """Update durable outbox metadata with attempt count and last error without losing payload."""
    item["attempts"] = int(item.get("attempts") or 0) + 1
    item["last_attempt_at"] = utc_now()
    item["last_error"] = err_msg[:500]
    tmp = fpath.with_suffix(".tmp")
    tmp.write_text(json.dumps(item), encoding="utf-8")
    tmp.replace(fpath)


def flush_outbox(api_base: str) -> tuple[int, int]:
    """Retry any pending local outbox payloads BEFORE rescoring or leasing new work."""
    OUTBOX_DIR.mkdir(parents=True, exist_ok=True)
    flushed = 0
    failed = 0
    for fpath in sorted(OUTBOX_DIR.glob("*.json")):
        item: dict[str, Any] | None = None
        try:
            item = json.loads(fpath.read_text(encoding="utf-8"))
            endpoint = item["endpoint"]
            body = item["payload"]
            resp = http_json(f"{api_base}{endpoint}", body)
            ok, detail = is_submit_response_accepted(endpoint, body, resp)
            if ok:
                fpath.unlink(missing_ok=True)
                flushed += 1
                if endpoint == "/api/submit":
                    print(f"[outbox] Flushed {fpath.name} -> accepted={resp.get('accepted')} results={resp.get('results')}", flush=True)
                else:
                    print(f"[outbox] Flushed {fpath.name} -> accepted_new={resp.get('accepted_new')} dup={resp.get('duplicate_replays')}", flush=True)
            else:
                failed += 1
                _record_outbox_error(fpath, item, detail)
                print(f"[outbox] Retained {fpath.name} (not acknowledged): {detail}", flush=True)
        except Exception as exc:
            failed += 1
            if isinstance(item, dict):
                try:
                    _record_outbox_error(fpath, item, str(exc))
                except Exception:
                    pass
            print(f"[outbox] Deferred {fpath.name}: {exc}", flush=True)
    return flushed, failed


def enqueue_and_submit(api_base: str, endpoint: str, payload: dict[str, Any], tag: str) -> dict[str, Any] | None:
    """Persist payload to local durable outbox BEFORE uploading; delete only on verified server acknowledgement."""
    OUTBOX_DIR.mkdir(parents=True, exist_ok=True)
    digest = hashlib.sha256(json.dumps(payload, sort_keys=True).encode("utf-8")).hexdigest()[:12]
    safe_tag = "".join(c if (c.isalnum() or c in "-_") else "_" for c in tag)[:64]
    fname = f"{int(time.time()*1000)}_{safe_tag}_{digest}.json"
    fpath = OUTBOX_DIR / fname
    record: dict[str, Any] = {
        "endpoint": endpoint,
        "payload": payload,
        "created_at": utc_now(),
        "attempts": 0,
        "last_error": None,
    }
    fpath.write_text(json.dumps(record), encoding="utf-8")
    try:
        resp = http_json(f"{api_base}{endpoint}", payload)
        ok, detail = is_submit_response_accepted(endpoint, payload, resp)
        if ok:
            fpath.unlink(missing_ok=True)
            return resp
        _record_outbox_error(fpath, record, detail)
        print(f"[outbox] Submission not acknowledged (retained in {fpath.name}): {detail}", flush=True)
    except Exception as exc:
        _record_outbox_error(fpath, record, str(exc))
        print(f"[outbox] Upload failed (preserved in {fpath.name}): {exc}", flush=True)
    return None


def resolve_gene_tokens(tokenizer: Any, genes: list[str]) -> tuple[list[str], list[int]]:
    unk_id = getattr(tokenizer, "unk_token_id", None)
    valid_genes: list[str] = []
    valid_ids: list[int] = []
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
            valid_ids.append(tid)
    return valid_genes, valid_ids


def check_and_run_short_job(
    api_base: str,
    handle: str,
    gpu_model: str,
    model_sha: str,
    model: Any,
    tokenizer: Any,
    assets: vw.DatasetAssetCache,
    target_task_id: str | None = None,
    supported_contexts: list[str] | None = None,
) -> dict[str, Any]:
    """At chunk boundaries, run at most 1 pending short full-decoder request if queued.

    Returns a dict with status in {'none', 'completed', 'deferred_upload', 'failed'} so the
    caller can distinguish a deferred upload (persisted in outbox) from a finished task.
    """
    lease: dict[str, Any] = {}
    tasks: list[dict[str, Any]] = []
    base_lease_req: dict[str, Any] = {
        "worker_handle": handle,
        "n": 1,
        "gpu_model": gpu_model,
        "model_id": MODEL_ID,
        "model_sha": model_sha,
        "client_version": vw.CLIENT_VERSION,
        "capabilities": ["per_line_baselines_v1"],
    }
    try:
        if target_task_id:
            lease = http_json(f"{api_base}/api/lease", {**base_lease_req, "task_id": target_task_id})
            tasks = lease.get("tasks") or []
        if not tasks:
            req = dict(base_lease_req)
            if supported_contexts:
                req["supported_contexts"] = supported_contexts
            lease = http_json(f"{api_base}/api/lease", req)
            tasks = lease.get("tasks") or []
    except Exception as exc:
        print(f"[short-job] Lease check skipped: {exc}", flush=True)
        return {"status": "failed", "task_id": target_task_id, "error": str(exc)}

    if not tasks:
        return {"status": "none", "task_id": None}

    task = tasks[0]
    tid = str(task.get("task_id") or task.get("id") or "unknown")
    print(f"[short-job] Executing 1 pending full-decoder task: {tid} ({task.get('cell_context')})", flush=True)
    t0 = time.time()
    try:
        full_turn, genes, gene_to_idx = assets.build_task_turn(task, api_base_url=api_base)
        tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
        temp = float(task.get("temperature", 0.7))
        max_new = int(task.get("max_new_tokens", 8192))
        gen_lists, _gen_stats = vw.generate_standard_batch(
            model=model,
            tokenizer=tokenizer,
            prompt_token_lists=[tok_ids],
            temperature=temp,
            max_new_tokens=max_new,
        )
        gids = gen_lists[0] if gen_lists else []
        text = tokenizer.decode(gids, skip_special_tokens=True).strip()
        up, down, invalid = vw.parse_genes(text, gene_to_idx)
        stage1_b64, packed_bytes = vw.pack_stage1_b64(up, down, gene_to_idx)
        attempt_id = vw.make_attempt_id(handle, tid, stage1_b64)
        elapsed_sec = round(time.time() - t0, 2)

        t_pert = task.get("perturbation") if isinstance(task.get("perturbation"), dict) else {}
        sub_entry: dict[str, Any] = {
            "task_id": tid,
            "attempt_id": attempt_id,
            "n_up": len(up),
            "n_down": len(down),
            "n_invalid": invalid,
            "packed_bytes": packed_bytes,
            "stage1_b64": stage1_b64,
            "top_up": up[:10],
            "top_down": down[:10],
            "n_tokens": len(gids),
            "elapsed_sec": elapsed_sec,
        }
        b_id = task.get("baseline_id") or t_pert.get("baseline_id")
        b_sha = task.get("baseline_sha256") or t_pert.get("baseline_sha256")
        if b_id:
            sub_entry["baseline_id"] = b_id
        if b_sha:
            sub_entry["baseline_sha256"] = b_sha

        submit_body: dict[str, Any] = {
            "lease_id": lease.get("lease_id"),
            "worker_handle": handle,
            "gpu_model": gpu_model,
            "model_id": MODEL_ID,
            "model_sha": model_sha,
            "runtime_precision": "pytorch-bf16",
            "client_version": vw.CLIENT_VERSION,
            "submissions": [sub_entry],
        }
        resp = enqueue_and_submit(api_base, "/api/submit", submit_body, f"full_{tid}")
        if resp is None:
            print(
                f"[short-job] Deferred upload for {tid} after {elapsed_sec:.1f}s "
                f"(up={len(up)} down={len(down)} packed={packed_bytes}B; retained in outbox for retry)",
                flush=True,
            )
            return {"status": "deferred_upload", "task_id": tid, "n_up": len(up), "n_down": len(down)}

        print(
            f"[short-job] Completed {tid} in {elapsed_sec:.1f}s | up={len(up)} down={len(down)} "
            f"packed={packed_bytes}B | accepted={resp.get('accepted')} results={resp.get('results')}",
            flush=True,
        )
        return {"status": "completed", "task_id": tid, "response": resp, "n_up": len(up), "n_down": len(down)}
    except Exception as exc:
        print(f"[short-job] Failed {tid}: {exc}", flush=True)
        return {"status": "failed", "task_id": tid, "error": str(exc)}


def run_pilot_manifest_if_present(
    api_base: str,
    handle: str,
    gpu_model: str,
    model_sha: str,
    model: Any,
    tokenizer: Any,
    assets: vw.DatasetAssetCache,
    gene_tok_cache: dict[str, tuple[list[str], list[int]]],
    pilot_path: Path = PILOT_JOB_PATH,
) -> dict[str, Any] | None:
    """Execute a controlled short Speedrun pilot manifest at a breadth block boundary.

    Never submits into the ordinary CID+dose deduplication path; writes immutable versioned
    per-arm JSON artifacts keyed by arm_id + prompt_sha256, skipping already-completed arms.
    """
    if not pilot_path.exists():
        return None
    try:
        raw_bytes = pilot_path.read_bytes()
        manifest_sha = hashlib.sha256(raw_bytes).hexdigest()
        manifest = json.loads(raw_bytes.decode("utf-8"))
        campaign = str(manifest.get("campaign") or "PILOT").strip()
        slug = "".join(c.lower() if c.isalnum() else "-" for c in campaign).strip("-")
        out_dir = Path(manifest.get("output_dir") or (REPO_ROOT / "worker" / "public" / "assets" / "data" / "pilots" / slug))
        out_dir.mkdir(parents=True, exist_ok=True)

        ds = str(manifest.get("dataset") or "tahoe").lower()
        cell_ctx = str(manifest.get("cell_context") or "A549")
        cell_depmap = str(manifest.get("cell_depmap_id") or "ACH-000681")
        dose_prompt = str(manifest.get("dose_prompt") or f"{manifest.get('dose_um', 0.5)} uM")
        baseline_id = str(manifest.get("baseline_id") or "tahoe-default-a549-v1")
        baseline_asset = str(manifest.get("baseline_asset") or "/assets/data/tahoe_baseline_0.json")
        baseline_file_sha = str(manifest.get("baseline_file_sha256") or "")
        arms = manifest.get("arms") or []

        print(f"[pilot] Starting {campaign} ({len(arms)} arms, batch_size=1, manifest_sha={manifest_sha[:12]})", flush=True)

        # Pre-compile all arm prompts and verify per-drug prompts differ ONLY in SMILES
        compiled: list[dict[str, Any]] = []
        by_drug: dict[str, list[dict[str, Any]]] = {}
        for arm in arms:
            arm_id = str(arm["arm_id"])
            drug_name = str(arm["drug_name"])
            smiles = str(arm["smiles"])
            smiles_sha = hashlib.sha256(smiles.encode("utf-8")).hexdigest()
            expected_smiles_sha = str(arm.get("smiles_sha256") or "")
            if expected_smiles_sha and smiles_sha != expected_smiles_sha:
                raise ValueError(f"SMILES SHA mismatch for {arm_id}: got {smiles_sha}, expected {expected_smiles_sha}")
            task_obj: dict[str, Any] = {
                "id": arm_id,
                "dataset": ds,
                "cell_context": cell_ctx,
                "cell_depmap_id": cell_depmap,
                "baseline_id": baseline_id,
                "baseline_asset": baseline_asset,
                "baseline_file_sha256": baseline_file_sha,
                "drug": drug_name,
                "smiles": smiles,
                "dose": dose_prompt,
                "pubchem_cid": arm.get("pubchem_cid"),
                "perturbation": {
                    "drug": drug_name,
                    "smiles": smiles,
                    "dose": dose_prompt,
                    "pubchem_cid": arm.get("pubchem_cid"),
                    "baseline_id": baseline_id,
                    "baseline_asset": baseline_asset,
                },
            }
            full_turn, genes, _ = assets.build_task_turn(task_obj, api_base_url=api_base)
            if ds not in gene_tok_cache:
                gene_tok_cache[ds] = resolve_gene_tokens(tokenizer, genes)
            tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
            prompt_sha = hashlib.sha256(full_turn.encode("utf-8")).hexdigest()
            tok_sha = hashlib.sha256(json.dumps(tok_ids, separators=(",", ":")).encode("utf-8")).hexdigest()
            rec = {
                "arm": arm,
                "arm_id": arm_id,
                "drug_name": drug_name,
                "smiles": smiles,
                "smiles_sha256": smiles_sha,
                "full_turn": full_turn,
                "tok_ids": tok_ids,
                "prompt_sha256": prompt_sha,
                "token_ids_sha256": tok_sha,
            }
            compiled.append(rec)
            by_drug.setdefault(drug_name, []).append(rec)

        # Verify within each drug that compiled prompt text differs ONLY in the SMILES substring
        prompt_diff_checks: dict[str, bool] = {}
        for dname, group in by_drug.items():
            if len(group) >= 2:
                base = group[0]
                all_exact = True
                for other in group[1:]:
                    if base["smiles"] not in base["full_turn"] or other["smiles"] not in other["full_turn"]:
                        all_exact = False
                        break
                    replaced = base["full_turn"].replace(base["smiles"], other["smiles"], 1)
                    if replaced != other["full_turn"]:
                        all_exact = False
                        break
                if not all_exact:
                    raise RuntimeError(f"Prompt SMILES-only diff assertion FAILED for {dname}")
                prompt_diff_checks[dname] = True

        valid_genes, valid_gene_ids = gene_tok_cache[ds]
        index_arms: list[dict[str, Any]] = []
        for rec in compiled:
            arm = rec["arm"]
            arm_id = rec["arm_id"]
            prompt_sha = rec["prompt_sha256"]
            fname = f"{arm_id}__{prompt_sha[:12]}.json"
            fpath = out_dir / fname
            rel_url = f"/assets/data/pilots/{slug}/{fname}"
            if fpath.exists():
                print(f"[pilot] Reusing existing arm output {fname}", flush=True)
                existing = json.loads(fpath.read_text(encoding="utf-8"))
                index_arms.append({
                    "arm_id": arm_id,
                    "pubchem_cid": arm.get("pubchem_cid"),
                    "drug_name": rec["drug_name"],
                    "variant": arm.get("variant"),
                    "stereochemistry_provenance": existing.get("stereochemistry_provenance"),
                    "prompt_sha256": prompt_sha,
                    "token_ids_sha256": rec["token_ids_sha256"],
                    "artifact_url": rel_url,
                    "n_genes_scored": existing.get("n_genes_scored"),
                })
                continue

            t0 = time.time()
            # Strictly batch_size = 1 per arm
            scores_list, _ = vw.score_logit_screen_single_or_batch(
                model=model,
                tokenizer=tokenizer,
                prompt_token_lists=[rec["tok_ids"]],
                gene_names=valid_genes,
                gene_token_ids=valid_gene_ids,
            )
            elapsed_sec = round(time.time() - t0, 3)
            g_scores = scores_list[0]
            sorted_desc = sorted(g_scores.items(), key=lambda kv: (-kv[1], kv[0]))
            sorted_asc = sorted(g_scores.items(), key=lambda kv: (kv[1], kv[0]))
            variant = str(arm.get("variant") or "")
            stereo_prov = (
                "stereochemistry unspecified (historical manifest)"
                if variant == "historical"
                else "PubChem isomeric SMILES"
                if variant == "pubchem_stereo"
                else variant
            )
            arm_payload = {
                "schema": "vcah-chemistry-pilot-arm-v1",
                "campaign": campaign,
                "manifest_sha256": manifest_sha,
                "result_key": f"{arm_id}|{prompt_sha[:16]}",
                "arm_id": arm_id,
                "pubchem_cid": arm.get("pubchem_cid"),
                "drug_name": rec["drug_name"],
                "variant": variant,
                "stereochemistry_provenance": stereo_prov,
                "smiles": rec["smiles"],
                "smiles_sha256": rec["smiles_sha256"],
                "reference_inchikey": arm.get("reference_inchikey"),
                "historical_receipt": arm.get("historical_receipt"),
                "mode": manifest.get("mode") or "logit_screen_v1",
                "dataset": ds,
                "cell_context": cell_ctx,
                "cell_index": manifest.get("cell_index", 0),
                "cell_depmap_id": cell_depmap,
                "dose_um": manifest.get("dose_um", 0.5),
                "dose_prompt": dose_prompt,
                "baseline_id": baseline_id,
                "baseline_asset": baseline_asset,
                "baseline_file_sha256": baseline_file_sha,
                "model_id": MODEL_ID,
                "model_sha": model_sha,
                "tokenizer_name_or_path": getattr(tokenizer, "name_or_path", MODEL_ID),
                "runtime_precision": "pytorch-bf16",
                "batch_size": 1,
                "sampling": False,
                "gpu_model": gpu_model,
                "worker_handle": handle,
                "executed_at": utc_now(),
                "elapsed_sec": elapsed_sec,
                "prompt_sha256": prompt_sha,
                "token_ids_sha256": rec["token_ids_sha256"],
                "prompt_token_count": len(rec["tok_ids"]),
                "prompt_smiles_only_diff_verified": bool(prompt_diff_checks.get(rec["drug_name"], False)),
                "score_units": "2-step signed logit (direct logit_screen_v1)",
                "n_genes_scored": len(g_scores),
                "top_up_50": [{"gene": g, "score": round(float(s), 6)} for g, s in sorted_desc[:50]],
                "top_down_50": [{"gene": g, "score": round(float(s), 6)} for g, s in sorted_asc[:50]],
                "gene_scores": {g: round(float(s), 6) for g, s in g_scores.items()},
            }
            fpath.write_text(json.dumps(arm_payload, separators=(",", ":")), encoding="utf-8")
            print(
                f"[pilot] Completed {arm_id} in {elapsed_sec:.2f}s | genes={len(g_scores)} "
                f"| prompt_sha={prompt_sha[:12]} | top_up={sorted_desc[0][0]}({sorted_desc[0][1]:.3f})",
                flush=True,
            )
            index_arms.append({
                "arm_id": arm_id,
                "pubchem_cid": arm.get("pubchem_cid"),
                "drug_name": rec["drug_name"],
                "variant": variant,
                "stereochemistry_provenance": stereo_prov,
                "prompt_sha256": prompt_sha,
                "token_ids_sha256": rec["token_ids_sha256"],
                "artifact_url": rel_url,
                "n_genes_scored": len(g_scores),
            })

        index_payload = {
            "schema": "vcah-chemistry-pilot-index-v1",
            "campaign": campaign,
            "bounty_id": 11,
            "manifest_sha256": manifest_sha,
            "model_id": MODEL_ID,
            "model_sha": model_sha,
            "baseline_id": baseline_id,
            "baseline_asset": baseline_asset,
            "baseline_file_sha256": baseline_file_sha,
            "runtime_precision": "pytorch-bf16",
            "batch_size": 1,
            "prompt_smiles_only_diff_verified": prompt_diff_checks,
            "completed_at": utc_now(),
            "arms": index_arms,
        }
        (out_dir / "index.json").write_text(json.dumps(index_payload, indent=2), encoding="utf-8")
        done_path = pilot_path.with_suffix(".done.json")
        pilot_path.replace(done_path)
        print(f"[pilot] DONE {campaign} -> {out_dir / 'index.json'}", flush=True)
        return index_payload
    except Exception as exc:
        print(f"[pilot] Failed {pilot_path.name}: {exc}", flush=True)
        return {"status": "failed", "error": str(exc)}


def main() -> None:
    parser = argparse.ArgumentParser(description="Persistent local RTX 4090 service for PDAC-BREADTH-001")
    parser.add_argument("--api-url", default=API_BASE)
    parser.add_argument("--handle", default=HANDLE)
    parser.add_argument("--batch-size", type=int, default=4)
    parser.add_argument("--sub-batch", type=int, default=28, help="Checkpoint sub-batch size inside each chunk")
    parser.add_argument("--max-chunks", type=int, default=0, help="0 = run continuously until exhausted/paused")
    parser.add_argument("--idle-sleep", type=int, default=30)
    parser.add_argument("--short-task-id", default=None, help="Optional prioritized short full-decoder task_id to execute at the next eligible boundary")
    parser.add_argument("--run-short-first", action="store_true", help="Run 1 eligible short full-decoder task immediately on startup boundary before leasing breadth blocks")
    args = parser.parse_args()

    with worker_singleton(LOCK_PATH):
        if not torch.cuda.is_available():
            raise RuntimeError("CUDA GPU required for persistent RTX 4090 service.")
        gpu_model = torch.cuda.get_device_name(0)
        model_sha = vw.detect_model_sha(MODEL_ID)
        started_at = utc_now()

        # 1. Flush any pending outbox items before loading/leasing
        flush_outbox(args.api_url)

        # 2. Load ONE warm model on RTX 4090
        t_load0 = time.time()
        tokenizer = AutoTokenizer.from_pretrained(MODEL_ID, trust_remote_code=True)
        vw.run_startup_integrity_canary(tokenizer, MODEL_ID)
        model = AutoModelForCausalLM.from_pretrained(
            MODEL_ID,
            torch_dtype=torch.bfloat16,
            device_map="cuda:0",
            trust_remote_code=True,
            use_kernels=False,
        )
        model.eval()
        load_sec = round(time.time() - t_load0, 2)
        print(f"[service] Loaded {MODEL_ID}@{model_sha} on {gpu_model} in {load_sec}s", flush=True)

        assets = vw.DatasetAssetCache()
        short_supported_contexts = sorted(
            set(assets.get_supported_contexts()) | {"PANC-1", "MIA PaCa-2", "AsPC-1", "A-427"}
        )
        pending_short_task_id: str | None = args.short_task_id
        gene_tok_cache: dict[str, tuple[list[str], list[int]]] = {}

        chunks_done = 0
        total_accepted_new = 0
        total_replays = 0
        first_claimed_block_id: str | None = None
        last_receipt_url: str | None = None

        write_heartbeat({
            "status": "running",
            "started_at": started_at,
            "gpu_model": gpu_model,
            "model_sha": model_sha,
            "model_load_sec": load_sec,
            "chunks_done": 0,
            "total_accepted_new": 0,
            "active_block_id": None,
        })

        if args.run_short_first:
            first_short = check_and_run_short_job(
                args.api_url,
                args.handle,
                gpu_model,
                model_sha,
                model,
                tokenizer,
                assets,
                target_task_id=pending_short_task_id,
                supported_contexts=short_supported_contexts,
            )
            if first_short.get("status") == "completed" and first_short.get("task_id") == pending_short_task_id:
                pending_short_task_id = None
            run_pilot_manifest_if_present(
                args.api_url, args.handle, gpu_model, model_sha, model, tokenizer, assets, gene_tok_cache
            )

        while True:
            if args.max_chunks > 0 and chunks_done >= args.max_chunks:
                print(f"[service] Reached --max-chunks={args.max_chunks}. Exiting cleanly.", flush=True)
                break

            if PAUSE_PATH.exists():
                write_heartbeat({
                    "status": "paused",
                    "started_at": started_at,
                    "chunks_done": chunks_done,
                    "total_accepted_new": total_accepted_new,
                    "first_claimed_block_id": first_claimed_block_id,
                    "last_receipt_url": last_receipt_url,
                })
                time.sleep(10)
                continue

            flush_outbox(args.api_url)

            # Lease 1 runnable Speedrun block (auto-advances across /run Speedrun -> PDAC-BREADTH-001 -> A549-BREADTH-002 -> ...)
            lease_resp = http_json(
                f"{args.api_url}/api/blocks/lease",
                {
                    "worker_handle": args.handle,
                    "count": 1,
                    "duration": "10m",
                },
            )
            blocks = lease_resp.get("blocks") or []
            if not blocks:
                write_heartbeat({
                    "status": "idle_exhausted",
                    "started_at": started_at,
                    "chunks_done": chunks_done,
                    "total_accepted_new": total_accepted_new,
                    "first_claimed_block_id": first_claimed_block_id,
                    "last_receipt_url": last_receipt_url,
                })
                # Check short research job lane while idle
                short_res = check_and_run_short_job(
                    args.api_url,
                    args.handle,
                    gpu_model,
                    model_sha,
                    model,
                    tokenizer,
                    assets,
                    target_task_id=pending_short_task_id,
                    supported_contexts=short_supported_contexts,
                )
                if short_res.get("status") == "completed":
                    if short_res.get("task_id") == pending_short_task_id:
                        pending_short_task_id = None
                    continue
                if short_res.get("status") == "deferred_upload":
                    print(
                        f"[service] Short job {short_res.get('task_id')} deferred in outbox; "
                        f"sleeping {args.idle_sleep}s before retry...",
                        flush=True,
                    )
                else:
                    print(f"[service] No runnable Speedrun blocks; sleeping {args.idle_sleep}s...", flush=True)
                time.sleep(args.idle_sleep)
                continue

            blk = blocks[0]
            block_id = blk["block_id"]
            drugs = blk.get("drugs") or []
            if not drugs:
                print(f"[service] Skipping empty block {block_id}", flush=True)
                continue

            if first_claimed_block_id is None:
                first_claimed_block_id = block_id

            blk_t0 = time.time()
            blk_accepted = 0
            blk_replays = 0
            blk_baseline_id = blk.get("baseline_id")
            blk_baseline_sha = blk.get("baseline_sha256")
            blk_baseline_file_sha = blk.get("baseline_file_sha256")
            blk_campaign = blk.get("campaign_id") or "PDAC-BREADTH-001"
            blk_ds = (blk.get("dataset") or "tahoe").lower()
            blk_cell = blk.get("cell_name") or "PANC-1"
            blk_depmap = blk.get("cell_depmap_id") or "ACH-000164"

            print(f"[chunk] Claimed {block_id} | {blk_cell} ({blk_depmap}) | {len(drugs)} drugs | baseline={blk_baseline_id}", flush=True)
            write_heartbeat({
                "status": "running",
                "started_at": started_at,
                "active_block_id": block_id,
                "active_cell": blk_cell,
                "active_block_drugs": len(drugs),
                "chunks_done": chunks_done,
                "total_accepted_new": total_accepted_new,
                "first_claimed_block_id": first_claimed_block_id,
                "last_receipt_url": last_receipt_url,
            })

            # Process in durable checkpoint sub-batches
            sub_size = max(1, int(args.sub_batch))
            for sub_start in range(0, len(drugs), sub_size):
                sub_drugs = drugs[sub_start : sub_start + sub_size]
                is_final_sub = (sub_start + sub_size) >= len(drugs)

                prepared = []
                for raw_d in sub_drugs:
                    task_obj = vw._normalize_drug_task(raw_d, blk_ds, blk_cell)
                    # Ensure block-level provenance is always present
                    task_obj.setdefault("baseline_id", blk_baseline_id)
                    task_obj.setdefault("baseline_asset", blk.get("baseline_asset"))
                    task_obj.setdefault("baseline_sha256", blk_baseline_sha)
                    task_obj.setdefault("baseline_file_sha256", blk_baseline_file_sha)
                    task_obj.setdefault("cell_depmap_id", blk_depmap)
                    full_turn, genes, _ = assets.build_task_turn(task_obj, api_base_url=args.api_url)
                    if blk_ds not in gene_tok_cache:
                        gene_tok_cache[blk_ds] = resolve_gene_tokens(tokenizer, genes)
                    tok_ids = tokenizer.encode(full_turn, add_special_tokens=False)
                    prepared.append({"task": task_obj, "tok_ids": tok_ids})

                valid_genes, valid_gene_ids = gene_tok_cache[blk_ds]
                packed_records: list[dict[str, Any]] = []
                idx = 0
                while idx < len(prepared):
                    chunk = prepared[idx : idx + max(1, int(args.batch_size))]
                    idx += len(chunk)
                    scores_list, _ = vw.score_logit_screen_single_or_batch(
                        model=model,
                        tokenizer=tokenizer,
                        prompt_token_lists=[c["tok_ids"] for c in chunk],
                        gene_names=valid_genes,
                        gene_token_ids=valid_gene_ids,
                    )
                    for item, g_scores in zip(chunk, scores_list):
                        t = item["task"]
                        packed_records.append(
                            pack_screen_block.pack_drug_record(
                                drug=t["drug"],
                                gene_scores=g_scores,
                                smiles=t.get("smiles", ""),
                                dose=t.get("dose", "0.5 uM"),
                                cell_context=t.get("cell_context", blk_cell),
                                cell_depmap_id=t.get("cell_depmap_id") or blk_depmap,
                                pubchem_cid=t.get("pubchem_cid"),
                                dataset=t.get("dataset", blk_ds),
                                drug_id=str(t.get("id", t["drug"])),
                            )
                        )

                submit_payload = {
                    "schema": "vcah-logit-screen-v1",
                    "worker_handle": args.handle,
                    "gpu_model": gpu_model,
                    "block_id": block_id,
                    "partial": not is_final_sub,
                    "model_id": MODEL_ID,
                    "model_sha": model_sha,
                    "baseline_id": blk_baseline_id,
                    "baseline_sha256": blk_baseline_sha,
                    "baseline_file_sha256": blk_baseline_file_sha,
                    "campaign_id": blk_campaign,
                    "source_credit": args.handle,
                    "source_license": "CC0-1.0",
                    "entries": packed_records,
                }
                resp = enqueue_and_submit(args.api_url, "/api/blocks/submit", submit_payload, f"{block_id}_{sub_start}")
                if resp:
                    acc = int(resp.get("accepted_new", 0))
                    dup = int(resp.get("duplicate_replays", 0))
                    blk_accepted += acc
                    blk_replays += dup
                    total_accepted_new += acc
                    total_replays += dup
                    r_urls = resp.get("receipt_urls") or []
                    if r_urls:
                        last_receipt_url = f"{args.api_url}{r_urls[0]}"
                    print(
                        f"[sub-batch] {block_id} [{sub_start+len(sub_drugs)}/{len(drugs)}] "
                        f"accepted_new={acc} dup={dup} block_status={resp.get('block_status')} "
                        f"elapsed={time.time()-blk_t0:.1f}s",
                        flush=True,
                    )
                write_heartbeat({
                    "status": "running",
                    "started_at": started_at,
                    "active_block_id": None if is_final_sub else block_id,
                    "chunks_done": chunks_done + (1 if is_final_sub else 0),
                    "last_block_id": block_id,
                    "last_block_wall_sec": round(time.time() - blk_t0, 2),
                    "last_block_accepted_new": blk_accepted,
                    "total_accepted_new": total_accepted_new,
                    "total_replays": total_replays,
                    "first_claimed_block_id": first_claimed_block_id,
                    "last_receipt_url": last_receipt_url,
                })

            chunks_done += 1
            blk_wall = round(time.time() - blk_t0, 2)
            print(
                f"[chunk] DONE {block_id} | accepted_new={blk_accepted} dup={blk_replays} | wall={blk_wall}s "
                f"| rate={blk_accepted/(blk_wall/3600.0) if blk_wall > 0 else 0:.0f}/hr | receipt={last_receipt_url}",
                flush=True,
            )

            # Chunk boundary: execute 1 eligible pending short research job if present, then return to breadth
            short_res = check_and_run_short_job(
                args.api_url,
                args.handle,
                gpu_model,
                model_sha,
                model,
                tokenizer,
                assets,
                target_task_id=pending_short_task_id,
                supported_contexts=short_supported_contexts,
            )
            if short_res.get("status") == "completed" and short_res.get("task_id") == pending_short_task_id:
                pending_short_task_id = None
            run_pilot_manifest_if_present(
                args.api_url, args.handle, gpu_model, model_sha, model, tokenizer, assets, gene_tok_cache
            )



if __name__ == "__main__":
    main()
