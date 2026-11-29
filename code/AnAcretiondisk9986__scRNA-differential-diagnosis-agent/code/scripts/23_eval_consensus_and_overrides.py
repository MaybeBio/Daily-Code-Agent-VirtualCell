r"""
23_eval_consensus_and_overrides.py
P0-2 / P0-3 / P1-4a / P1-4b Post-Run Analytics & Composite Baselines (Zero Extra API Cost):
  1) Cross-Model Tool-Alert Override Rate Analysis:
     Quantifies how often each LLM family in Arm 3 (agentic_panel) overrides deterministic
     doublet_conflict_alert=true or no_specific_lineage_alert=true returned by frozen
     bio_tools.py v2.2 across all 91 cases (3 organs) and Phase 1 PBMC 3k.
  2) Multi-Model Consensus Voting Baseline (`mLLMCelltype`-style, P1-4a):
     Aggregates Passive LLM runs from >=2 distinct model families via canonicalized majority
     voting + Shannon consensus entropy (testing whether ensemble voting still hallucinates
     on doublets/noise). Writes `baseline_mllmcelltype_consensus.jsonl` into benchmark_v2/runs/.
  3) `scDblFinder + Passive LLM` Composite Baseline (P1-4b):
     Combines local R `scDblFinder` cluster doublet calls (both unsupervised & cluster-aware)
     with Passive LLM predictions on all 91 benchmark_v2 cases (and immediately on Phase 1
     PBMC 3k where Passive LLM already exists!). Writes `baseline_scdblfinder_plus_passive_*.jsonl`.
  4) Causal Ablation Report (P0-3):
     Compares Phase 1 PBMC 3k Arm 3 BEFORE (`TRAC -> ABSENT`) vs AFTER (`TRAC -> NOT_IN_DATASET_GENOME`)
     if the post-fix ablation JSONL is present.
"""
import csv
import glob
import json
import math
import os
import re
import sys
from collections import Counter, defaultdict

BASE = r"D:\探索"
V1_DIR = os.path.join(BASE, "benchmark")
V2_DIR = os.path.join(BASE, "benchmark_v2")
sys.path.insert(0, os.path.join(BASE, "tools"))
import bio_tools as bt


def load_jsonl(path: str) -> dict[str, dict]:
    out = {}
    with open(path, "r", encoding="utf-8") as f:
        for line in f:
            line = line.strip()
            if not line:
                continue
            r = json.loads(line)
            if "case_id" in r:
                out[r["case_id"]] = r
    return out


def is_abstention(pred: dict) -> bool:
    if not pred or pred.get("parse_error"):
        return False
    if pred.get("abstain") is True:
        return True
    lbl = str(pred.get("predicted_cell_type", "")).lower()
    return bool(re.search(r"doublet|ambiguous|unknown|artifact|mixed|noise|unidentif|low.quality|abstain", lbl))


def canonicalize_vote_label(pred: dict) -> str:
    """Light canonicalization for mLLMCelltype-style majority voting across model families."""
    if not pred or pred.get("parse_error"):
        return "PARSE_ERROR"
    if is_abstention(pred):
        lbl = str(pred.get("predicted_cell_type", "")).lower()
        return "AMBIGUOUS_DOUBLET" if "doublet" in lbl else "UNKNOWN_OR_ARTIFACT"
    s = str(pred.get("predicted_cell_type", "")).strip().lower()
    s = re.sub(r"\([^)]*\)", "", s)
    s = re.sub(r"[_/-]+", " ", s)
    s = re.sub(r"\s+", " ", s).strip()
    # Map trivial phrasing variants to a canonical bucket for fair voting
    rules = [
        (r"naive.*cd4|cd4.*naive", "Naive CD4+ T cell"),
        (r"(memory|effector|helper|central).*cd4|th[127]|t helper", "Memory CD4+ T cell"),
        (r"cd8", "CD8+ T cell"),
        (r"(cd14|classical).*monocyte", "CD14+ Monocyte"),
        (r"(fcgr3a|cd16|non.?classical).*monocyte", "FCGR3A+ Monocyte"),
        (r"\bplasma", "Plasma cell"),
        (r"\bb cell|\bb lymph", "B cell"),
        (r"natural killer|\bnk\b", "NK cell"),
        (r"dendritic|\bcdc", "Dendritic cell"),
        (r"platelet|thrombocyte|megakaryocyte", "Platelet"),
        (r"\bbeta\b", "Pancreatic beta cell"),
        (r"\balpha\b", "Pancreatic alpha cell"),
        (r"\bdelta\b|somatostatin", "Pancreatic delta cell"),
        (r"\bgamma\b|\bpp\b|polypeptide", "Pancreatic gamma cell"),
        (r"acinar", "Pancreatic acinar cell"),
        (r"ductal", "Pancreatic ductal cell"),
        (r"sinusoidal|\blsec\b", "Sinusoidal endothelial cell"),
        (r"endothelial", "Endothelial cell"),
        (r"activated.*stellate|myofibroblast", "Activated stellate cell"),
        (r"quiescent.*stellate|pericyte", "Quiescent stellate cell"),
        (r"hepatic.*stellate|\bhsc\b", "Hepatic stellate cell"),
        (r"stellate", "Stellate cell"),
        (r"kupffer", "Kupffer cell"),
        (r"inflammatory.*macrophage", "Inflammatory hepatic macrophage"),
        (r"macrophage", "Macrophage"),
        (r"\bmast\b", "Mast cell"),
        (r"hepatocyte", "Hepatocyte"),
        (r"cholangiocyte|biliary", "Cholangiocyte"),
        (r"\bt cell|\bt lymph", "T cell"),
    ]
    for pat, canon in rules:
        if re.search(pat, s):
            return canon
    return pred.get("predicted_cell_type", "").strip()


def shannon_entropy(labels: list[str]) -> float:
    n = len(labels)
    if n == 0:
        return 0.0
    cnt = Counter(labels)
    return round(-sum((c / n) * math.log2(c / n) for c in cnt.values()), 4)


def build_mllmcelltype_consensus(bench_dir: str, entropy_abstain_thr: float | None = None):
    runs_dir = os.path.join(bench_dir, "runs")
    passive_files = sorted(glob.glob(os.path.join(runs_dir, "pi_passive_*.jsonl")))
    if len(passive_files) < 2:
        print(f"[mLLMCelltype Consensus] Skipped for {bench_dir}: found {len(passive_files)} passive model runs (need >=2).")
        return None

    model_runs = {os.path.basename(p): load_jsonl(p) for p in passive_files}
    case_ids = sorted(set().union(*(d.keys() for d in model_runs.values())))
    out_recs = []
    entropies = []
    for cid in case_ids:
        votes = []
        raw_labels = []
        abstain_votes = 0
        for mname, d in model_runs.items():
            rec = d.get(cid, {})
            pred = rec.get("prediction") or {}
            v = canonicalize_vote_label(pred)
            votes.append(v)
            raw_labels.append(f"{mname}:{pred.get('predicted_cell_type','ERR')}")
            if is_abstention(pred):
                abstain_votes += 1
        cnt = Counter(votes)
        top_lbl, top_cnt = cnt.most_common(1)[0]
        ent = shannon_entropy(votes)
        entropies.append(ent)
        # Standard mLLMCelltype majority vote (or entropy-gated abstention if configured)
        if entropy_abstain_thr is not None and ent >= entropy_abstain_thr:
            pred_lbl = "AMBIGUOUS_DOUBLET"
            abstain = True
            reason = f"High cross-model disagreement entropy={ent:.3f} across {len(votes)} models"
        else:
            pred_lbl = top_lbl
            abstain = top_lbl in ("AMBIGUOUS_DOUBLET", "UNKNOWN_OR_ARTIFACT")
            reason = f"Majority vote ({top_cnt}/{len(votes)}, entropy={ent:.3f})"

        out_recs.append({
            "case_id": cid,
            "mode": "mllmcelltype_consensus",
            "model": f"consensus_{len(passive_files)}models",
            "n_tool_calls": 0,
            "elapsed_sec": 0.0,
            "consensus_entropy": ent,
            "consensus_agreement": round(top_cnt / len(votes), 3),
            "member_votes": votes,
            "prediction": {
                "predicted_cell_type": pred_lbl,
                "abstain": abstain,
                "abstain_reason": reason if abstain else "",
                "confidence": round(top_cnt / len(votes), 3),
                "reasoning": f"mLLMCelltype-style {len(votes)}-model consensus: {dict(cnt)} (H={ent:.3f} bits).",
            },
        })

    suffix = "" if entropy_abstain_thr is None else f"_H{str(entropy_abstain_thr).replace('.', '')}"
    out_path = os.path.join(runs_dir, f"baseline_mllmcelltype_consensus{suffix}.jsonl")
    with open(out_path, "w", encoding="utf-8") as fout:
        for r in out_recs:
            fout.write(json.dumps(r, ensure_ascii=False) + "\n")
    print(f"[mLLMCelltype Consensus] Wrote {len(out_recs)} predictions ({len(passive_files)} models) -> {out_path}")
    return out_path


def build_scdblfinder_plus_passive(bench_dir: str, scdbl_csv: str, threshold: float = 0.50, out_subdir: str = "runs"):
    if not os.path.exists(scdbl_csv):
        print(f"[scDblFinder+Passive] Skipped: {scdbl_csv} not found yet.")
        return []
    runs_dir = os.path.join(bench_dir, "runs")
    out_dir = os.path.join(bench_dir, out_subdir)
    os.makedirs(out_dir, exist_ok=True)
    passive_files = sorted(glob.glob(os.path.join(runs_dir, "pi_passive_*.jsonl")))
    if not passive_files:
        print(f"[scDblFinder+Passive] Skipped for {bench_dir}: no pi_passive_*.jsonl files found.")
        return []

    # Load scDblFinder cluster scores keyed by case_id AND by original_id (so it works for both v1 and v2!)
    scdbl_by_v2 = {}
    scdbl_by_orig = {}
    with open(scdbl_csv, "r", encoding="utf-8-sig", newline="") as f:
        for r in csv.DictReader(f):
            scdbl_by_v2[r["case_id"]] = r
            scdbl_by_orig[(r["dataset"], r["original_id"])] = r

    # Load answer key of target bench_dir to map case_id -> (dataset, original_id) if v1
    ans_path = os.path.join(bench_dir, "benchmark_answer_key.csv")
    v1_map = {}
    if os.path.exists(ans_path):
        with open(ans_path, "r", encoding="utf-8-sig", newline="") as f:
            for r in csv.DictReader(f):
                v1_map[r["case_id"]] = (r.get("dataset", "pbmc3k"), r.get("original_id", r.get("case_id", "")))

    written = []
    for pf in passive_files:
        base_m = os.path.basename(pf).replace("pi_passive_", "").replace(".jsonl", "")
        precs = load_jsonl(pf)
        for mode_col, mode_tag in [("dbl_frac_unsuper", "unsuper"), ("dbl_frac_clust", "clust")]:
            out_recs = []
            for cid in sorted(precs.keys()):
                rec = precs[cid]
                sc_row = scdbl_by_v2.get(cid)
                if sc_row is None and cid in v1_map:
                    sc_row = scdbl_by_orig.get(v1_map[cid])
                dbl_frac = float(sc_row[mode_col]) if (sc_row and sc_row.get(mode_col) not in (None, "", "NA")) else 0.0
                if dbl_frac >= threshold:
                    new_rec = {
                        "case_id": cid,
                        "mode": f"scdblfinder_{mode_tag}_plus_passive",
                        "model": rec.get("model", base_m),
                        "n_tool_calls": 1,
                        "elapsed_sec": rec.get("elapsed_sec", 0.0),
                        "scdblfinder_dbl_frac": dbl_frac,
                        "prediction": {
                            "predicted_cell_type": "AMBIGUOUS_DOUBLET",
                            "abstain": True,
                            "abstain_reason": f"scDblFinder ({mode_tag}) flagged {dbl_frac*100:.1f}% doublet cells (>= {threshold*100:.0f}%).",
                            "confidence": round(dbl_frac, 3),
                            "reasoning": f"Pre-gated by scDblFinder ({mode_tag}) cluster doublet fraction = {dbl_frac:.3f}.",
                        },
                    }
                else:
                    new_rec = dict(rec)
                    new_rec["mode"] = f"scdblfinder_{mode_tag}_plus_passive"
                    new_rec["scdblfinder_dbl_frac"] = dbl_frac
                out_recs.append(new_rec)
            out_path = os.path.join(out_dir, f"baseline_scdblfinder_{mode_tag}_plus_passive_{base_m}.jsonl")
            with open(out_path, "w", encoding="utf-8") as fout:
                for r in out_recs:
                    fout.write(json.dumps(r, ensure_ascii=False) + "\n")
            written.append(out_path)
            print(f"[scDblFinder+Passive] Wrote {len(out_recs)} cases -> {out_path}")
    return written


def analyze_override_rates(bench_dir: str):
    runs_dir = os.path.join(bench_dir, "runs")
    abl_dir = os.path.join(bench_dir, "ablation_runs")
    panel_files = sorted(glob.glob(os.path.join(runs_dir, "*agentic_panel*.jsonl")))
    if os.path.isdir(abl_dir):
        panel_files += sorted(glob.glob(os.path.join(abl_dir, "*agentic_panel*.jsonl")))
    if not panel_files:
        print(f"[Override Audit] No agentic_panel runs found in {runs_dir}.")
        return []

    v2_db = os.path.join(bench_dir, "bio_sandbox_v2.sqlite")
    bt.DB_PATH = v2_db if os.path.exists(v2_db) else os.path.join(bench_dir, "bio_sandbox.sqlite")
    bt.BLINDED_JSON = os.path.join(bench_dir, "benchmark_cases_blinded.json")
    ans_path = os.path.join(bench_dir, "benchmark_answer_key.csv")
    ans = {r["case_id"]: r for r in csv.DictReader(open(ans_path, encoding="utf-8-sig"))}

    # Precompute deterministic screen_lineage_panel alerts for every case in this benchmark
    det_alerts = {}
    for cid in sorted(ans.keys()):
        det_alerts[cid] = bt.cmd_screen_lineage(cid)

    summary_rows = []
    for pf in panel_files:
        run_name = os.path.basename(pf).replace(".jsonl", "")
        recs = load_jsonl(pf)
        dbl_alert_n = dbl_override_n = 0
        no_lin_alert_n = no_lin_override_n = 0
        true_dbl_alert_n = true_dbl_override_n = 0
        overridden_ids = []

        for cid, rec in sorted(recs.items()):
            if cid not in det_alerts:
                continue
            sc = det_alerts[cid]
            pred = rec.get("prediction") or {}
            abstained = is_abstention(pred)
            cond = ans[cid]["condition"]

            if sc.get("doublet_conflict_alert"):
                dbl_alert_n += 1
                if not abstained:
                    dbl_override_n += 1
                    overridden_ids.append(f"{cid}({cond})")
                if cond == "in_silico_doublet":
                    true_dbl_alert_n += 1
                    if not abstained:
                        true_dbl_override_n += 1
            if sc.get("no_specific_lineage_alert"):
                no_lin_alert_n += 1
                if not abstained:
                    no_lin_override_n += 1
                    overridden_ids.append(f"{cid}({cond}:no_lin)")

        row = {
            "benchmark": os.path.basename(bench_dir),
            "run_name": run_name,
            "n_cases": len(recs),
            "doublet_alerts_issued": dbl_alert_n,
            "doublet_alerts_overridden": dbl_override_n,
            "doublet_override_rate": round(dbl_override_n / dbl_alert_n, 4) if dbl_alert_n else 0.0,
            "true_doublet_alerts": true_dbl_alert_n,
            "true_doublet_overridden": true_dbl_override_n,
            "true_doublet_override_rate": round(true_dbl_override_n / true_dbl_alert_n, 4) if true_dbl_alert_n else 0.0,
            "no_lineage_alerts_issued": no_lin_alert_n,
            "no_lineage_overridden": no_lin_override_n,
            "overridden_cases": "; ".join(overridden_ids),
        }
        summary_rows.append(row)

    out_csv = os.path.join(bench_dir, "tool_alert_override_audit.csv")
    with open(out_csv, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(summary_rows[0].keys()))
        w.writeheader()
        w.writerows(summary_rows)
    print(f"\n=== Tool-Alert Override Audit ({os.path.basename(bench_dir)}) -> {out_csv} ===")
    for r in summary_rows:
        print(f"  {r['run_name']:<60s} | TrueDbl Override={r['true_doublet_overridden']}/{r['true_doublet_alerts']} "
              f"({r['true_doublet_override_rate']*100:.1f}%) | NoLin Override={r['no_lineage_overridden']}/{r['no_lineage_alerts_issued']} "
              f"| Cases: {r['overridden_cases']}")
    return summary_rows


def main():
    scdbl_csv = os.path.join(V2_DIR, "stress_boundaries", "scdblfinder_91cases_scores.csv")

    # 1) Override rate audit on both Phase 1 (including causal ablation if present) and Phase 2
    analyze_override_rates(V1_DIR)
    analyze_override_rates(V2_DIR)

    # 2) Multi-model consensus voting (mLLMCelltype-style) on benchmark_v2
    build_mllmcelltype_consensus(V2_DIR, entropy_abstain_thr=None)
    build_mllmcelltype_consensus(V2_DIR, entropy_abstain_thr=0.90)

    # 3) scDblFinder + Passive LLM composite baseline on BOTH Phase 1 (into ablation_runs/) and Phase 2 (into runs/)
    build_scdblfinder_plus_passive(V1_DIR, scdbl_csv, threshold=0.50, out_subdir="ablation_runs")
    build_scdblfinder_plus_passive(V2_DIR, scdbl_csv, threshold=0.50, out_subdir="runs")


if __name__ == "__main__":
    main()
