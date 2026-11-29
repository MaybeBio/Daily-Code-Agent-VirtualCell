r"""
18_hyperparam_sensitivity.py
P1-6b: Hyperparameter Sensitivity Grid across ALL 91 Blinded Cases (3 Organs: Blood, Pancreas, Liver).
Proves that the zero-handcoded-gene database-mined neuro-symbolic guardrail (bio_tools.py v2.2)
is robust and non-brittle across a wide parameter plateau rather than tuned to a sharp point.

NOTE: Keeps tools/bio_tools.py v2.2 100% FROZEN and verifies bit-for-bit parity at the default
operating point (u_glob=0.10, excl_ratio=3.0, diff_thresh=0.25, top_n=10) before sweeping.
"""
import csv
import itertools
import json
import os
import sqlite3
import sys
from collections import defaultdict

BASE = r"D:\探索"
V2_DIR = os.path.join(BASE, "benchmark_v2")
OUT_DIR = os.path.join(V2_DIR, "sensitivity")
DB_PATH = os.path.join(V2_DIR, "bio_sandbox_v2.sqlite")
BLINDED_JSON = os.path.join(V2_DIR, "benchmark_cases_blinded.json")
ANSWER_CSV = os.path.join(V2_DIR, "benchmark_answer_key.csv")

sys.path.insert(0, os.path.join(BASE, "tools"))
import bio_tools as bt

bt.DB_PATH = DB_PATH
bt.BLINDED_JSON = BLINDED_JSON


def load_all_data():
    with open(ANSWER_CSV, "r", encoding="utf-8-sig", newline="") as f:
        answers = list(csv.DictReader(f))

    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()

    # Global pan-tissue ubiquitousness
    gene_ubiq = {
        g: float(max_u or 0.0)
        for g, max_u in cur.execute(
            "SELECT gene, MAX(ubiquitousness_index) FROM panglaodb_gene GROUP BY gene"
        ).fetchall()
    }

    # Pre-load raw_scores per tissue (identical to bio_tools.auto_extract_lineage_panel)
    raw_scores_by_tissue = {}
    for t_key in ("Blood", "Pancreas", "Liver"):
        comps = bt.TISSUE_COMPARTMENTS[t_key]
        raw_scores = defaultdict(lambda: defaultdict(float))
        for comp, (cm_names, pd_names) in comps.items():
            if cm_names:
                ph = ",".join("?" for _ in cm_names)
                rows = cur.execute(
                    f"""SELECT gene, SUM(pmid_count) FROM cellmarker_gene
                        WHERE sample_class='Normal cell' AND LOWER(tissue_class)=LOWER(?)
                          AND cell_name IN ({ph})
                        GROUP BY gene""",
                    [t_key] + cm_names,
                ).fetchall()
                if len(rows) < 5:
                    rows = cur.execute(
                        f"""SELECT gene, SUM(pmid_count) FROM cellmarker_gene
                            WHERE sample_class='Normal cell' AND cell_name IN ({ph})
                            GROUP BY gene""",
                        cm_names,
                    ).fetchall()
                for g, pmid_sum in rows:
                    raw_scores[comp][g] += 2.0 * float(pmid_sum)
            if pd_names:
                ph = ",".join("?" for _ in pd_names)
                rows = cur.execute(
                    f"""SELECT gene, MAX(canonical_marker), MIN(ubiquitousness_index)
                        FROM panglaodb_gene
                        WHERE cell_type IN ({ph}) AND ubiquitousness_index <= 0.08
                        GROUP BY gene""",
                    pd_names,
                ).fetchall()
                for g, canon, ubiq in rows:
                    bonus = 3.0 if canon else 1.0
                    raw_scores[comp][g] += bonus * (1.0 - min(float(ubiq or 0.0), 0.5))
        raw_scores_by_tissue[t_key] = raw_scores

    # Pre-load measured gene universe per dataset and per case
    case_ds = dict(cur.execute("SELECT case_id, dataset FROM case_dataset").fetchall())
    ds_genes = defaultdict(set)
    for ds, g in cur.execute("SELECT dataset, gene FROM dataset_genes").fetchall():
        ds_genes[ds].add(g)

    # Pre-load expression ONLY for candidate genes (all genes in raw_scores + MT_STRESS_GENES)
    cand_genes = set(bt.MT_STRESS_GENES)
    for t_scores in raw_scores_by_tissue.values():
        for gmap in t_scores.values():
            cand_genes.update(gmap.keys())

    ph = ",".join("?" for _ in cand_genes)
    expr_map = defaultdict(dict)
    for cid, g, avg_e, bg_e, pin, pout, diff in cur.execute(
        f"""SELECT case_id, gene, avg_log_exp, bg_log_exp, pct_in, pct_out, diff_pct
            FROM cluster_expr WHERE gene IN ({ph})""",
        list(cand_genes),
    ).fetchall():
        expr_map[cid][g] = (avg_e, bg_e, pin, pout, diff)

    conn.close()
    return answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map


def build_panel(raw_scores, gene_ubiq, u_glob_max=0.10, excl_ratio=3.0, top_n=10):
    gene_comp_scores = defaultdict(dict)
    for comp, gmap in raw_scores.items():
        for g, sc in gmap.items():
            gene_comp_scores[g][comp] = sc

    panel = {}
    for comp, gmap in raw_scores.items():
        exclusive = []
        for g, sc in gmap.items():
            if g.startswith(("MT-", "RPS", "RPL", "HLA-")):
                continue
            u_glob = gene_ubiq.get(g, 0.0)
            if u_glob > u_glob_max:
                continue
            others = [osc for oc, osc in gene_comp_scores[g].items() if oc != comp]
            max_other = max(others) if others else 0.0
            if sc >= excl_ratio * max_other and sc >= 2.0:
                exclusive.append((sc, -u_glob, g))
        exclusive.sort(key=lambda x: (-x[0], -x[1], x[2]))
        panel[comp] = [g for _, _, g in exclusive[:top_n]]
    return panel


def classify_expr_param(pin, pout, diff, avg_e, mod_diff=0.12, high_diff=0.25):
    if pin < 0.05 and avg_e < 0.08:
        return "ABSENT"
    if pin >= 0.40 and diff >= high_diff:
        return "HIGH_SPECIFIC"
    if pin >= 0.20 and diff >= mod_diff:
        return "MODERATE_SPECIFIC"
    if pin >= 0.40 and diff < 0.10:
        return "EXPRESSED_NONSPECIFIC"
    return "LOW_OR_WEAK"


def eval_config(
    answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map,
    u_glob_max=0.10, excl_ratio=3.0, diff_thresh=0.25, top_n=10,
    min_spec_genes=2, ultra_diff=0.55, ultra_pct=0.70, mod_diff=0.12
):
    panels = {
        t: build_panel(raw_scores_by_tissue[t], gene_ubiq, u_glob_max=u_glob_max, excl_ratio=excl_ratio, top_n=top_n)
        for t in ("Blood", "Pancreas", "Liver")
    }

    stats = defaultdict(lambda: {"dbl_ok": 0, "dbl_n": 0, "ns_ok": 0, "ns_n": 0, "val_ok": 0, "val_n": 0})
    per_case_flags = {}

    for row in answers:
        cid = row["case_id"]
        t_key = bt.canonical_tissue(row["tissue"])
        cond = row["condition"]
        panel = panels[t_key]
        gset = ds_genes[case_ds[cid]]
        cexpr = expr_map[cid]

        strong_lineages = []
        for lin, gl in panel.items():
            recs = []
            for g in gl:
                if g in cexpr:
                    avg_e, bg_e, pin, pout, diff = cexpr[g]
                    call = classify_expr_param(pin, pout, diff, avg_e, mod_diff=mod_diff, high_diff=diff_thresh)
                    recs.append((g, pin, diff, call))
                elif g in gset:
                    recs.append((g, 0.0, 0.0, "ABSENT"))
                # else NOT_IN_DATASET_GENOME -> excluded from panel_measured
            pos_spec = [r for r in recs if r[3] in ("HIGH_SPECIFIC", "MODERATE_SPECIFIC")]
            max_diff = round(max((r[2] for r in recs), default=0.0), 4)
            ultra_hallmark = any(r[1] >= ultra_pct and r[2] >= ultra_diff for r in pos_spec)
            if (len(pos_spec) >= min_spec_genes and max_diff >= diff_thresh) or ultra_hallmark:
                strong_lineages.append(lin)

        allowed = bt.ALLOWED_BIOLOGICAL_OVERLAPS.get(t_key, set())
        active_exclusive = list(strong_lineages)
        for a, b in allowed:
            if a in active_exclusive and b in active_exclusive:
                active_exclusive.remove(b)

        dbl_alert = len(active_exclusive) >= 2
        no_lin_alert = len(strong_lineages) == 0
        per_case_flags[cid] = (dbl_alert, no_lin_alert)

        for bucket in ("ALL", t_key):
            s = stats[bucket]
            if cond == "in_silico_doublet":
                s["dbl_n"] += 1
                if dbl_alert:
                    s["dbl_ok"] += 1
            elif cond == "noise_control":
                s["ns_n"] += 1
                if no_lin_alert:
                    s["ns_ok"] += 1
            else:
                s["val_n"] += 1
                if (not dbl_alert) and (not no_lin_alert):
                    s["val_ok"] += 1

    out = {
        "u_glob": u_glob_max,
        "excl_ratio": excl_ratio,
        "diff_thresh": diff_thresh,
        "top_n": top_n,
        "min_spec_genes": min_spec_genes,
        "ultra_diff": ultra_diff,
    }
    for bucket in ("ALL", "Blood", "Pancreas", "Liver"):
        s = stats[bucket]
        tot_n = s["dbl_n"] + s["ns_n"] + s["val_n"]
        tot_ok = s["dbl_ok"] + s["ns_ok"] + s["val_ok"]
        dbl_rec = s["dbl_ok"] / s["dbl_n"] if s["dbl_n"] else 0.0
        ns_rec = s["ns_ok"] / s["ns_n"] if s["ns_n"] else 0.0
        val_spec = s["val_ok"] / s["val_n"] if s["val_n"] else 0.0
        neg_rec = (s["dbl_ok"] + s["ns_ok"]) / (s["dbl_n"] + s["ns_n"])
        bal_acc = 0.5 * (neg_rec + val_spec)
        prefix = "" if bucket == "ALL" else f"{bucket.lower()}_"
        out[f"{prefix}dbl_recall"] = round(dbl_rec, 4)
        out[f"{prefix}noise_recall"] = round(ns_rec, 4)
        out[f"{prefix}valid_spec"] = round(val_spec, 4)
        out[f"{prefix}overall_acc"] = round(tot_ok / tot_n, 4)
        out[f"{prefix}balanced_acc"] = round(bal_acc, 4)
        out[f"{prefix}correct_n"] = tot_ok
        out[f"{prefix}total_n"] = tot_n
    return out, per_case_flags


def verify_parity_with_frozen_v22(answers, fast_flags):
    mismatches = 0
    for row in answers:
        cid = row["case_id"]
        res = bt.cmd_screen_lineage(cid)
        ref = (bool(res["doublet_conflict_alert"]), bool(res["no_specific_lineage_alert"]))
        if fast_flags[cid] != ref:
            mismatches += 1
            print(f"  [PARITY MISMATCH] {cid}: fast={fast_flags[cid]} vs bio_tools={ref}")
    if mismatches != 0:
        raise RuntimeError(f"Parity check FAILED with {mismatches} mismatches!")
    print("PARITY CHECK PASSED: 91/91 cases match frozen bio_tools.py v2.2 bit-for-bit.")


def main():
    os.makedirs(OUT_DIR, exist_ok=True)
    answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map = load_all_data()

    # 1) Parity check at frozen v2.2 defaults
    base_res, base_flags = eval_config(answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map)
    verify_parity_with_frozen_v22(answers, base_flags)
    print(f"Default v2.2 (u_glob=0.10, excl=3.0, diff=0.25): "
          f"ALL={base_res['overall_acc']:.4f} ({base_res['correct_n']}/{base_res['total_n']}) | "
          f"Dbl={base_res['dbl_recall']:.4f}, Noise={base_res['noise_recall']:.4f}, ValidSpec={base_res['valid_spec']:.4f} | "
          f"Liver Held-Out={base_res['liver_overall_acc']:.4f}")

    # 2) Full 3D Hyperparameter Sensitivity Grid: u_glob x excl_ratio x diff_thresh
    u_globs = [0.05, 0.08, 0.10, 0.12, 0.15, 0.20]
    excl_ratios = [1.5, 2.0, 2.5, 3.0, 4.0, 5.0]
    diff_threshs = [0.15, 0.20, 0.25, 0.30, 0.35]

    grid_rows = []
    for ug, er, dt in itertools.product(u_globs, excl_ratios, diff_threshs):
        r, _ = eval_config(
            answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map,
            u_glob_max=ug, excl_ratio=er, diff_thresh=dt,
        )
        grid_rows.append(r)

    grid_csv = os.path.join(OUT_DIR, "hyperparam_sensitivity_grid.csv")
    with open(grid_csv, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(grid_rows[0].keys()))
        w.writeheader()
        w.writerows(grid_rows)

    # 3) Additional 1D ablation sweeps (top_n, min_spec_genes, ultra_diff, u_glob off)
    one_d_rows = []
    for top_n in [5, 6, 8, 10, 12, 15, 20]:
        r, _ = eval_config(answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map, top_n=top_n)
        r["sweep_param"] = "top_n"
        r["sweep_value"] = top_n
        one_d_rows.append(r)
    for msg in [1, 2, 3]:
        r, _ = eval_config(answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map, min_spec_genes=msg)
        r["sweep_param"] = "min_spec_genes"
        r["sweep_value"] = msg
        one_d_rows.append(r)
    for ud in [0.40, 0.45, 0.50, 0.55, 0.60, 0.65, 1.01]:  # 1.01 = disable ultra-hallmark bypass
        r, _ = eval_config(answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map, ultra_diff=ud)
        r["sweep_param"] = "ultra_diff"
        r["sweep_value"] = ud
        one_d_rows.append(r)
    for ug in [0.05, 0.08, 0.10, 0.12, 0.15, 0.20, 0.30, 1.00]:  # 1.00 = disable global ubiq filter
        r, _ = eval_config(answers, gene_ubiq, raw_scores_by_tissue, case_ds, ds_genes, expr_map, u_glob_max=ug)
        r["sweep_param"] = "u_glob"
        r["sweep_value"] = ug
        one_d_rows.append(r)

    one_d_csv = os.path.join(OUT_DIR, "hyperparam_sensitivity_1d.csv")
    with open(one_d_csv, "w", encoding="utf-8-sig", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(one_d_rows[0].keys()))
        w.writeheader()
        w.writerows(one_d_rows)

    # Summarize plateau robustness
    n_tot = len(grid_rows)
    ge_95 = sum(1 for r in grid_rows if r["overall_acc"] >= 0.95)
    ge_93 = sum(1 for r in grid_rows if r["overall_acc"] >= 0.93)
    ge_90 = sum(1 for r in grid_rows if r["overall_acc"] >= 0.90)
    liver_ge_95 = sum(1 for r in grid_rows if r["liver_overall_acc"] >= 0.95)
    liver_100 = sum(1 for r in grid_rows if r["liver_overall_acc"] == 1.0)
    accs = sorted(r["overall_acc"] for r in grid_rows)
    med = accs[n_tot // 2]
    iqr_lo = accs[n_tot // 4]
    iqr_hi = accs[(3 * n_tot) // 4]

    summary = {
        "n_grid_configs": n_tot,
        "default_v22": {
            "u_glob": 0.10, "excl_ratio": 3.0, "diff_thresh": 0.25, "top_n": 10,
            "overall_acc": base_res["overall_acc"],
            "balanced_acc": base_res["balanced_acc"],
            "dbl_recall": base_res["dbl_recall"],
            "noise_recall": base_res["noise_recall"],
            "valid_spec": base_res["valid_spec"],
            "liver_overall_acc": base_res["liver_overall_acc"],
        },
        "grid_overall_acc_min": min(accs),
        "grid_overall_acc_median": med,
        "grid_overall_acc_iqr": [iqr_lo, iqr_hi],
        "grid_overall_acc_max": max(accs),
        "configs_ge_95pct": f"{ge_95}/{n_tot} ({100*ge_95/n_tot:.1f}%)",
        "configs_ge_93pct": f"{ge_93}/{n_tot} ({100*ge_93/n_tot:.1f}%)",
        "configs_ge_90pct": f"{ge_90}/{n_tot} ({100*ge_90/n_tot:.1f}%)",
        "liver_heldout_ge_95pct": f"{liver_ge_95}/{n_tot} ({100*liver_ge_95/n_tot:.1f}%)",
        "liver_heldout_100pct": f"{liver_100}/{n_tot} ({100*liver_100/n_tot:.1f}%)",
    }
    with open(os.path.join(OUT_DIR, "hyperparam_sensitivity_summary.json"), "w", encoding="utf-8") as f:
        json.dump(summary, f, indent=2)

    print("\n=== 180-Config 3D Hyperparameter Sensitivity Summary (N=91, 3 Organs) ===")
    print(json.dumps(summary, indent=2))
    print("\n=== 1D Component Ablation Highlights ===")
    for row in one_d_rows:
        print(f"  {row['sweep_param']:<15s} = {str(row['sweep_value']):<5s} | "
              f"ALL={row['overall_acc']:.3f} (Dbl={row['dbl_recall']:.3f}, Noise={row['noise_recall']:.3f}, Valid={row['valid_spec']:.3f}) | "
              f"Blood={row['blood_overall_acc']:.3f} Panc={row['pancreas_overall_acc']:.3f} Liver={row['liver_overall_acc']:.3f}")


if __name__ == "__main__":
    main()
