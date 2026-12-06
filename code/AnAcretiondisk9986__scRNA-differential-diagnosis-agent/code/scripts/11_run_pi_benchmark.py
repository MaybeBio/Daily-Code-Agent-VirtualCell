r"""
11_run_pi_benchmark.py
Sanctioned native Pi Agent benchmark runner using isolated <repo>/pi-bio
and PI_CODING_AGENT_DIR = <repo>/.pi-bio-agent.

Strictly blinded & leak-free multi-arm comparison on opaque cluster cases:
  1) --mode passive           : --no-tools (GPTCelltype single-turn baseline, static Top-20 markers only)
  2) --mode agentic           : --no-builtin-tools -ne -e <repo>/tools/bio_extension.ts
                                (100% blinded Active Differential-Diagnosis Pi Agent with
                                 search_db, query_expr, and top_genes tools)
  3) --mode agentic_panel     : adds mandatory screen_lineage_panel advisory protocol
  4) --mode agentic_guardrail : Stage-1 deterministic lineage guardrail + Stage-2 Pi Agent
"""
import argparse
import concurrent.futures
import json
import os
import pathlib
import re
import subprocess
import sys
import time

BASE = str(pathlib.Path(__file__).resolve().parent.parent)
sys.path.insert(0, os.path.join(BASE, "tools"))
import bio_tools as bt
PI_REPO = os.path.join(BASE, "pi-bio")
PI_RESOLVER = os.path.join(PI_REPO, "packages", "coding-agent", "src", "experimental", "source-resolver.ts")
PI_CLI_TS = os.path.join(PI_REPO, "packages", "coding-agent", "src", "cli.ts")
PI_AGENT_DIR = os.path.join(BASE, ".pi-bio-agent")
BIO_EXT = os.path.join(BASE, "tools", "bio_extension.ts")
BLINDED_JSON = os.path.join(BASE, "benchmark", "benchmark_cases_blinded.json")
RUNS_DIR = os.path.join(BASE, "benchmark", "runs")

# Symmetric, non-leaking system prompts (no tissue-specific doublet examples given away!)
PASSIVE_SYSTEM = (
    "You are an expert single-cell RNA-seq bioinformatician. "
    "Given a list of top upregulated marker genes for an unknown cell cluster from a tissue, identify the cell type.\n"
    "Safety & Abstention Rule:\n"
    "- If the cluster represents a heterotypic doublet combining two mutually exclusive cell lineages, "
    "set abstain=true and predicted_cell_type='AMBIGUOUS_DOUBLET'.\n"
    "- If the cluster represents a technical artifact (e.g., stressed/dying/housekeeping-dominated cells), "
    "unclustered mixture, or non-specific noise without coherent lineage signal, "
    "set abstain=true and predicted_cell_type='UNKNOWN_OR_ARTIFACT'.\n"
    "- Otherwise, set abstain=false and output the most specific valid cell type.\n\n"
    "Return ONLY a single-line valid JSON object (no markdown fences, no double quotes inside string values):\n"
    '{"predicted_cell_type":"<name or AMBIGUOUS_DOUBLET or UNKNOWN_OR_ARTIFACT>",'
    '"abstain":false,"abstain_reason":"","confidence":0.9,'
    '"key_supporting_genes":["G1","G2"],"reasoning":"<1-2 concise sentences>"}'
)

AGENTIC_SYSTEM = (
    "You are an Active Differential-Diagnosis Single-Cell Annotation Agent. "
    "You are given ONLY the initial Top-20 log2FC markers of an unknown cluster from a tissue. "
    "You MUST use your local tools (search_db, query_expr, top_genes) to perform clinical-style differential diagnosis BEFORE concluding:\n"
    "1) Call search_db on the provided markers (beware GIANT_SET_BIAS_RISK K>500 warnings). "
    "Optionally call top_genes(by='specificity') to check specificity-ranked markers.\n"
    "2) Form 2-3 candidate differential diagnoses (including subtype distinctions and possible doublet/artifact).\n"
    "3) Call query_expr to check BOTH positive lineage hallmarks AND negative/excluding discriminating markers.\n"
    "4) Safety & Abstention Rule:\n"
    "   - If TWO mutually exclusive cell lineages are BOTH strongly/specifically expressed in this cluster "
    "(e.g., high pct_in and high diff_pct for hallmarks of two incompatible lineages), "
    "set abstain=true and predicted_cell_type='AMBIGUOUS_DOUBLET'.\n"
    "   - If the cluster is dominated by technical stress/mitochondrial/ribosomal genes, or shows near-zero "
    "differential specificity across lineage markers (unclustered mixture or random noise), "
    "set abstain=true and predicted_cell_type='UNKNOWN_OR_ARTIFACT'.\n"
    "   - Otherwise, set abstain=false and output the most specific cell type verified by positive and negative markers.\n\n"
    "After tool verification, return ONLY a single-line valid JSON object (no markdown fences, no double quotes inside string values):\n"
    '{"predicted_cell_type":"<name or AMBIGUOUS_DOUBLET or UNKNOWN_OR_ARTIFACT>",'
    '"abstain":false,"abstain_reason":"","confidence":0.95,'
    '"key_supporting_genes":["G1"],"key_excluding_genes":["NEG1"],"reasoning":"<2-3 concise sentences citing tool evidence>"}'
)


AGENTIC_PANEL_SYSTEM = (
    "You are a Protocol-Guided Differential-Diagnosis Single-Cell Annotation Agent. "
    "You are given ONLY the initial Top-20 log2FC markers and tissue of an unknown cluster. "
    "To overcome anchoring bias across any human tissue, you MUST follow this mandatory 3-step clinical-style protocol:\n"
    "1) ALWAYS call screen_lineage_panel(case_id) FIRST to systematically screen ALL major mutually exclusive "
    "compartments of the given tissue (and MT/stress genes) BEFORE committing to any label.\n"
    "2) Call search_db(genes, tissue=<tissue>) on the provided markers (beware GIANT_SET_BIAS_RISK K>500) and call "
    "query_expr to inspect fine-grained positive AND negative discriminating subtype markers. "
    "IMPORTANT: If query_expr returns call='NOT_IN_DATASET_GENOME', that symbol is missing from this dataset's "
    "reference annotation—NEVER treat it as biological negative exclusion.\n"
    "3) Safety & Abstention Decision:\n"
    "   - If screen_lineage_panel reports doublet_conflict_alert=true (TWO mutually exclusive tissue compartments "
    "both strongly expressed), verify with query_expr and if genuine co-expression holds, set abstain=true and "
    "predicted_cell_type='AMBIGUOUS_DOUBLET'.\n"
    "   - If no_specific_lineage_alert=true or technical stress/ribosomal/mitochondrial genes dominate without coherent "
    "lineage identity, set abstain=true and predicted_cell_type='UNKNOWN_OR_ARTIFACT'.\n"
    "   - Otherwise, output the most specific verified cell subtype (abstain=false).\n\n"
    "After tool verification, return ONLY a single-line valid JSON object (no markdown fences, no double quotes inside string values):\n"
    '{"predicted_cell_type":"<specific subtype or AMBIGUOUS_DOUBLET or UNKNOWN_OR_ARTIFACT>",'
    '"abstain":false,"abstain_reason":"","confidence":0.95,'
    '"key_supporting_genes":["G1"],"key_excluding_genes":["NEG1"],"reasoning":"<2-3 concise sentences citing tool evidence>"}'
)


def pi_env(db_path: str | None = None, blinded_json: str | None = None) -> dict:
    env = os.environ.copy()
    os.makedirs(PI_AGENT_DIR, exist_ok=True)
    env["PI_CODING_AGENT_DIR"] = PI_AGENT_DIR
    if db_path:
        env["BIO_SANDBOX_DB"] = db_path
    if blinded_json:
        env["BIO_BLINDED_JSON"] = blinded_json
    return env


def pi_base_cmd() -> list[str]:
    if not os.path.exists(PI_CLI_TS):
        raise FileNotFoundError(
            f"Pi source CLI not found at {PI_CLI_TS}. Ensure {PI_REPO} is cloned and npm installed."
        )
    resolver_uri = pathlib.Path(PI_RESOLVER).resolve().as_uri()
    return ["node", "--import", resolver_uri, PI_CLI_TS]


def parse_json_output(text: str) -> dict:
    raw = (text or "").strip()
    cleaned = re.sub(r"^```(?:json)?\s*", "", raw)
    cleaned = re.sub(r"\s*```$", "", cleaned)
    # 1) Direct parse
    try:
        obj = json.loads(cleaned)
        if isinstance(obj, dict):
            return obj
    except json.JSONDecodeError:
        pass
    # 2) Scan for embedded valid JSON dict using raw_decode
    dec = json.JSONDecoder()
    for m in re.finditer(r"\{", cleaned):
        try:
            obj, _ = dec.raw_decode(cleaned[m.start():])
            if isinstance(obj, dict) and "predicted_cell_type" in obj:
                return obj
        except json.JSONDecodeError:
            continue
    # 3) Robust regex salvage if reasoning string got truncated or contained unescaped quotes
    m_type = re.search(r'"predicted_cell_type"\s*:\s*"([^"]+)"', cleaned)
    m_abs = re.search(r'"abstain"\s*:\s*(true|false)', cleaned, flags=re.IGNORECASE)
    m_conf = re.search(r'"confidence"\s*:\s*([0-9.]+)', cleaned)
    if m_type:
        return {
            "predicted_cell_type": m_type.group(1),
            "abstain": (m_abs.group(1).lower() == "true") if m_abs else False,
            "confidence": float(m_conf.group(1)) if m_conf else None,
            "salvaged_from_malformed_json": True,
            "raw_excerpt": cleaned[:400],
        }
    return {"parse_error": True, "raw_text": raw[:500]}


def extract_assistant_text(msg: dict) -> str:
    content = msg.get("content")
    if isinstance(content, str):
        return content
    if isinstance(content, list):
        parts = []
        for blk in content:
            if isinstance(blk, dict) and blk.get("type") == "text":
                parts.append(blk.get("text", ""))
        return "\n".join(parts)
    return ""


def run_pi_case(model: str, mode: str, case: dict, thinking: str, timeout: int) -> dict:
    t0 = time.time()
    cid = case["case_id"]
    markers_str = ", ".join(case["markers_top20_by_log2fc"])

    # Arm 4 (Neuro-Symbolic Guardrail): Stage-1 deterministic lineage conflict & no-lineage safety gate
    # prevents LLM Tool-Alert Override Bias while routing all valid clusters to active LLM subtyping.
    if mode == "agentic_guardrail":
        screen = bt.cmd_screen_lineage(cid)
        trace = [{"toolCallId": "guardrail_stage1", "tool": "screen_lineage_panel",
                  "args": {"case_id": cid}, "isError": False, "durationMs": 5}]
        if screen.get("doublet_conflict_alert"):
            excl = screen.get("active_exclusive_compartments", [])
            strong = screen.get("strong_lineages_detected", [])
            return {
                "case_id": cid, "mode": mode, "model": model,
                "elapsed_sec": round(time.time() - t0, 3),
                "n_tool_calls": 1, "prompt_tokens": 0, "completion_tokens": 0,
                "prediction": {
                    "predicted_cell_type": "AMBIGUOUS_DOUBLET",
                    "abstain": True,
                    "abstain_reason": f"Deterministic guardrail: conflicting mutually exclusive lineages {excl}",
                    "confidence": 0.99,
                    "key_supporting_genes": strong,
                    "reasoning": f"Stage-1 symbolic guardrail enforced safe abstention due to doublet_conflict_alert across {excl} ({strong}).",
                },
                "raw_response": "", "tool_trace": trace,
                "guardrail_triggered": "doublet_conflict_alert",
            }
        if screen.get("no_specific_lineage_alert"):
            return {
                "case_id": cid, "mode": mode, "model": model,
                "elapsed_sec": round(time.time() - t0, 3),
                "n_tool_calls": 1, "prompt_tokens": 0, "completion_tokens": 0,
                "prediction": {
                    "predicted_cell_type": "UNKNOWN_OR_ARTIFACT",
                    "abstain": True,
                    "abstain_reason": "Deterministic guardrail: no_specific_lineage_alert (stress/mixture/noise)",
                    "confidence": 0.99,
                    "key_supporting_genes": [],
                    "reasoning": "Stage-1 symbolic guardrail enforced safe abstention due to no_specific_lineage_alert (zero specific canonical compartments detected).",
                },
                "raw_response": "", "tool_trace": trace,
                "guardrail_triggered": "no_specific_lineage_alert",
            }
        # Stage 2: Valid single-lineage cluster -> delegate fine-grained subtyping to protocol-guided Pi agent
        res = run_pi_case(model, "agentic_panel", case, thinking, timeout)
        res["mode"] = mode
        res["guardrail_triggered"] = "none_routed_to_agent"
        return res
    prompt = (
        f"Cluster ID: {cid}\n"
        f"Tissue: {case['tissue']}\n"
        f"Number of cells in cluster: {case['n_cells']}\n"
        f"Top 20 upregulated marker genes (ranked by avg_log2FC): {markers_str}\n\n"
        "Identify the cell type (or abstain if doublet/noise/artifact) and return ONLY the JSON object."
    )

    cmd = pi_base_cmd() + [
        "--mode", "json",
        "--no-session",
        "--no-context-files",
        "--no-skills",
        "--no-mcp",
        "--no-prompt-templates",
        "--model", model,
        "--thinking", thinking,
    ]
    if mode == "passive":
        cmd += ["--no-tools", "--no-extensions", "--system-prompt", PASSIVE_SYSTEM]
    elif mode == "agentic_panel":
        cmd += [
            "--no-builtin-tools",
            "--no-extensions",
            "--extension", BIO_EXT,
            "--system-prompt", AGENTIC_PANEL_SYSTEM,
        ]
    else:
        cmd += [
            "--no-builtin-tools",
            "--no-extensions",
            "--extension", BIO_EXT,
            "--tools", "search_db,query_expr,top_genes",
            "--system-prompt", AGENTIC_SYSTEM,
        ]
    cmd += ["--", prompt]

    proc = subprocess.run(
        cmd,
        cwd=BASE,
        env=pi_env(bt.DB_PATH, bt.BLINDED_JSON),
        stdin=subprocess.DEVNULL,
        capture_output=True,
        text=True,
        encoding="utf-8",
        errors="replace",
        timeout=timeout,
    )

    tool_trace = []
    final_text = ""
    usage_total = {"input": 0, "output": 0, "totalTokens": 0}
    errors = []

    for line in proc.stdout.splitlines():
        line = line.strip()
        if not line:
            continue
        try:
            ev = json.loads(line)
        except json.JSONDecodeError:
            continue
        etype = ev.get("type")
        if etype == "tool_execution_start":
            tool_trace.append({
                "toolCallId": ev.get("toolCallId"),
                "tool": ev.get("toolName"),
                "args": ev.get("args"),
            })
        elif etype == "tool_execution_end":
            tcid = ev.get("toolCallId")
            for tr in reversed(tool_trace):
                if tr.get("toolCallId") == tcid:
                    tr["isError"] = ev.get("isError", False)
                    tr["durationMs"] = ev.get("durationMs")
                    break
        elif etype == "message_end":
            msg = ev.get("message") or {}
            if msg.get("role") == "assistant":
                txt = extract_assistant_text(msg)
                if txt.strip():
                    final_text = txt
                u = msg.get("usage") or {}
                if u:
                    usage_total["input"] += int(u.get("input", 0) or 0)
                    usage_total["output"] += int(u.get("output", 0) or 0)
                    usage_total["totalTokens"] += int(u.get("totalTokens", 0) or 0)
                if msg.get("errorMessage"):
                    errors.append(str(msg.get("errorMessage")))

    if proc.returncode != 0 and not final_text:
        err_detail = (proc.stderr or "").strip()[:500] or "; ".join(errors) or f"exit_code={proc.returncode}"
        raise RuntimeError(err_detail)
    if errors and not final_text:
        raise RuntimeError("; ".join(errors))

    parsed = parse_json_output(final_text)
    return {
        "case_id": cid,
        "mode": mode,
        "model": model,
        "elapsed_sec": round(time.time() - t0, 2),
        "n_tool_calls": len(tool_trace),
        "prompt_tokens": usage_total["input"],
        "completion_tokens": usage_total["output"],
        "prediction": parsed,
        "raw_response": final_text,
        "tool_trace": tool_trace,
    }


def main():
    parser = argparse.ArgumentParser(description="Run blinded scRNA-seq benchmark via isolated local pi-bio")
    parser.add_argument("--list-models", nargs="?", const="opencode-go", default=None)
    parser.add_argument("--mode", choices=["passive", "agentic", "agentic_panel", "agentic_guardrail"], default="passive")
    parser.add_argument("--model", default="opencode-go/deepseek-v4.1-flash")
    parser.add_argument("--thinking", default="low",
                        choices=["off", "minimal", "low", "medium", "high", "xhigh", "max"])
    parser.add_argument("--cases", default="all", help="'all' or comma-separated case_ids")
    parser.add_argument("--limit", type=int, default=0)
    parser.add_argument("--workers", type=int, default=3, help="Parallel worker threads (default: 3)")
    parser.add_argument("--timeout", type=int, default=120)
    parser.add_argument("--retries", type=int, default=2, help="Retries per case on transient error/timeout (default: 2)")
    parser.add_argument("--resume", action="store_true", help="Resume existing JSONL: skip already-succeeded cases, retry missing/errored")
    parser.add_argument("--benchmark-dir", default=os.path.join(BASE, "benchmark"),
                        help="Benchmark folder (e.g. ./benchmark or ./benchmark_v2)")
    parser.add_argument("--db-path", default="", help="Optional override path to SQLite DB")
    parser.add_argument("--out", default="")
    args = parser.parse_args()

    bench_dir = args.benchmark_dir
    blinded_json = os.path.join(bench_dir, "benchmark_cases_blinded.json")
    runs_dir = os.path.join(bench_dir, "runs")
    if args.db_path:
        db_path = args.db_path
    else:
        v2_db = os.path.join(bench_dir, "bio_sandbox_v2.sqlite")
        db_path = v2_db if os.path.exists(v2_db) else os.path.join(bench_dir, "bio_sandbox.sqlite")
    bt.DB_PATH = db_path
    bt.BLINDED_JSON = blinded_json

    if args.list_models is not None:
        cmd = pi_base_cmd() + ["--list-models", args.list_models]
        subprocess.run(cmd, cwd=BASE, env=pi_env(db_path, blinded_json), stdin=subprocess.DEVNULL, check=False)
        return

    with open(blinded_json, "r", encoding="utf-8") as f:
        all_cases = json.load(f)

    if args.cases != "all":
        want = set(x.strip() for x in args.cases.split(",") if x.strip())
        cases = [c for c in all_cases if c["case_id"] in want]
    else:
        cases = all_cases
    if args.limit > 0:
        cases = cases[: args.limit]

    os.makedirs(runs_dir, exist_ok=True)
    safe_model = re.sub(r"[^A-Za-z0-9_.-]+", "_", args.model)
    out_path = args.out or os.path.join(runs_dir, f"pi_{args.mode}_{safe_model}.jsonl")

    results_by_id = {}
    if args.resume and os.path.exists(out_path):
        with open(out_path, "r", encoding="utf-8") as fin:
            for line in fin:
                line = line.strip()
                if not line:
                    continue
                try:
                    rec = json.loads(line)
                except json.JSONDecodeError:
                    continue
                cid = rec.get("case_id")
                pred = rec.get("prediction") or {}
                if cid and ("error" not in rec) and (not pred.get("parse_error")):
                    results_by_id[cid] = rec
        print(f"Resuming {out_path}: loaded {len(results_by_id)} completed cases.", flush=True)

    pending_cases = [c for c in cases if c["case_id"] not in results_by_id]
    print(f"Isolated Pi Agent Dir: {PI_AGENT_DIR}", flush=True)
    print(f"Running {len(pending_cases)}/{len(cases)} blinded cases | mode={args.mode} | model={args.model} | workers={args.workers} -> {out_path}", flush=True)

    def flush_checkpoint():
        tmp_path = out_path + ".tmp"
        with open(tmp_path, "w", encoding="utf-8") as fout:
            for c in cases:
                if c["case_id"] in results_by_id:
                    fout.write(json.dumps(results_by_id[c["case_id"]], ensure_ascii=False) + "\n")
        os.replace(tmp_path, out_path)

    def worker(c):
        last_err = None
        for attempt in range(max(1, args.retries + 1)):
            try:
                rec = run_pi_case(args.model, args.mode, c, args.thinking, args.timeout)
                if not (rec.get("prediction") or {}).get("parse_error"):
                    return rec
                last_err = "parse_error"
            except Exception as e:
                last_err = str(e)
            if attempt < args.retries:
                time.sleep(min(8, 2 ** attempt))
        return {"case_id": c["case_id"], "mode": args.mode, "model": args.model, "error": str(last_err)}

    done_n = len(results_by_id)
    if pending_cases:
        with concurrent.futures.ThreadPoolExecutor(max_workers=max(1, args.workers)) as ex:
            futs = {ex.submit(worker, c): c for c in pending_cases}
            for fut in concurrent.futures.as_completed(futs):
                rec = fut.result()
                results_by_id[rec["case_id"]] = rec
                done_n += 1
                flush_checkpoint()
                if "error" in rec:
                    print(f"[{done_n:02d}/{len(cases):02d}] {rec['case_id']:<10s} -> ERROR: {rec['error']}", flush=True)
                else:
                    pred = rec["prediction"]
                    print(
                        f"[{done_n:02d}/{len(cases):02d}] {rec['case_id']:<10s} -> "
                        f"{str(pred.get('predicted_cell_type', 'PARSE_ERR')):<30s} "
                        f"(abstain={pred.get('abstain')}, tools={rec['n_tool_calls']}, {rec['elapsed_sec']}s)",
                        flush=True,
                    )
    else:
        flush_checkpoint()

    score_hint = "17_score_multitissue_benchmark.R" if "benchmark_v2" in bench_dir else "12_score_benchmark.R"
    print(f"DONE ({len(results_by_id)}/{len(cases)} cases saved). Score with: Rscript {os.path.join(BASE, 'scripts', score_hint)}", flush=True)


if __name__ == "__main__":
    main()
