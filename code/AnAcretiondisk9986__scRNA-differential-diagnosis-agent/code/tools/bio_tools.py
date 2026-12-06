"""
bio_tools.py (v2 — Multi-Tissue Neuro-Symbolic Differential-Diagnosis Toolset)
Lightweight, deterministic CLI toolset for Pi Agent & automated benchmark runs.

Key methodological upgrades in v2:
  1) Genome-Annotation Missingness Awareness (`NOT_IN_DATASET_GENOME` vs `ABSENT`):
     Prevents false negative-marker exclusion when a canonical symbol (e.g. TRAC in
     hg19 10x v1) is absent from the dataset's sequencing reference rather than
     biologically unexpressed.
  2) Zero-Handcoded-Gene Tissue-Adaptive Lineage Panel (`screen-lineage`):
     Dynamically mines mutually exclusive canonical compartment anchors directly from
     CellMarker 2.0 (Normal cell multi-PMID consensus) + PanglaoDB (canonical,
     ubiquitousness <= 0.08) with >= 3x cross-compartment exclusivity filtering.
     Generalizes across Blood, Pancreas, Liver, Lung, and Kidney with 0 dataset tuning.

Commands:
  1) list-cases
  2) get-case        --case-id <ID>
  3) search-db       --genes "G1,G2,..." [--tissue Blood] [--top 6]
  4) query-expr      --case-id <ID> --genes "G1,G2,..."
  5) top-genes       --case-id <ID> [--by specificity|expression] [--limit 15]
  6) screen-lineage  --case-id <ID> [--tissue auto|Blood|Pancreas|Liver|Lung|Kidney]

Pure Python 3 stdlib (zero external packages).
"""
import argparse
import json
import math
import os
import sqlite3
from collections import defaultdict
from pathlib import Path

BASE = os.environ.get("SCDDX_ROOT", str(Path(__file__).resolve().parent.parent))
BENCH_DIR = os.path.join(BASE, "benchmark")
DB_PATH = os.environ.get("BIO_SANDBOX_DB", os.path.join(BENCH_DIR, "bio_sandbox.sqlite"))
BLINDED_JSON = os.environ.get("BIO_BLINDED_JSON", os.path.join(BENCH_DIR, "benchmark_cases_blinded.json"))
DEFAULT_BG_GENES_N = 15000

# Tissue compartment ontology mapping -> CellMarker 2.0 / PanglaoDB cell-type names.
# ZERO gene symbols are hardcoded; every marker gene is mined dynamically from SQLite.
TISSUE_COMPARTMENTS = {
    "Blood": {
        "T_lineage":        (["T cell", "CD4+ T cell", "CD8+ T cell", "Naive CD4+ T cell"], ["T cells"]),
        "B_lineage":        (["B cell", "Naive B cell", "Memory B cell", "Plasma cell"], ["B cells", "B cells naive", "B cells memory", "Plasma cells"]),
        "NK_lineage":       (["Natural killer cell"], ["NK cells"]),
        "Myeloid_lineage":  (["Monocyte", "Macrophage", "Dendritic cell", "Classical monocyte", "Non-classical monocyte"], ["Monocytes", "Macrophages", "Dendritic cells"]),
        "Platelet_lineage": (["Platelet", "Megakaryocyte"], ["Platelets", "Megakaryocytes"]),
    },
    "Pancreas": {
        "Beta_endocrine":   (["Beta cell(β cell)", "Beta cell"], ["Beta cells"]),
        "Alpha_endocrine":  (["Alpha cell (α cell)", "Alpha cell"], ["Alpha cells"]),
        "Delta_endocrine":  (["Delta cell", "Delta cell(δ cell)"], ["Delta cells"]),
        "Gamma_endocrine":  (["Gamma cell", "PP cell"], ["Gamma (PP) cells"]),
        "Acinar_exocrine":  (["Acinar cell"], ["Acinar cells"]),
        "Ductal_exocrine":  (["Ductal cell"], ["Ductal cells"]),
        "Stellate_mesench": (["Mesenchymal cell", "Stellate cell", "Pancreatic stellate cell", "Fibroblast"], ["Pancreatic stellate cells"]),
        "Endothelial":      (["Endothelial cell"], ["Endothelial cells"]),
        "Immune_myeloid":   (["Macrophage", "Mast cell", "T cell"], ["Macrophages", "Mast cells"]),
    },
    "Liver": {
        "Hepatocyte":       (["Hepatocyte"], ["Hepatocytes"]),
        "Cholangiocyte":    (["Cholangiocyte"], ["Cholangiocytes"]),
        "Endothelial":      (["Endothelial cell", "Sinusoidal endothelial cell"], ["Endothelial cells"]),
        "Stellate_mesench": (["Mesenchymal cell", "Hepatic stellate cell", "Stellate cell", "Myofibroblast"], ["Hepatic stellate cells"]),
        "Kupffer_myeloid":  (["Kupffer cell", "Macrophage", "Monocyte"], ["Kupffer cells", "Macrophages"]),
        "T_NK_lymphoid":    (["T cell", "Natural killer cell"], ["T cells", "NK cells"]),
        "B_Plasma":         (["B cell", "Plasma cell"], ["B cells", "Plasma cells"]),
    },
    "Lung": {
        "Alveolar_AT2":     (["Type II pneumocyte", "Alveolar type 2 cell"], ["Pulmonary alveolar type II cells"]),
        "Alveolar_AT1":     (["Type I pneumocyte", "Alveolar type 1 cell"], ["Pulmonary alveolar type I cells"]),
        "Ciliated_airway":  (["Ciliated cell"], ["Ciliated cells"]),
        "Secretory_club":   (["Club cell", "Goblet cell"], ["Clara cells", "Airway goblet cells"]),
        "Endothelial":      (["Endothelial cell"], ["Endothelial cells"]),
        "Fibroblast_strom": (["Fibroblast", "Myofibroblast", "Mesenchymal cell"], ["Fibroblasts"]),
        "Macrophage_myel":  (["Macrophage", "Alveolar macrophage", "Monocyte"], ["Alveolar macrophages", "Macrophages"]),
        "Lymphoid_T_B":     (["T cell", "B cell", "Natural killer cell"], ["T cells", "B cells", "NK cells"]),
    },
    "Kidney": {
        "Podocyte":         (["Podocyte"], ["Podocytes"]),
        "Proximal_tubule":  (["Proximal tubule cell", "Proximal tubular cell"], ["Proximal tubule cells"]),
        "Loop_of_Henle":    (["Loop of Henle cell"], ["Loop of Henle cells"]),
        "Distal_collect":   (["Distal tubule cell", "Principal cell", "Intercalated cell"], ["Distal tubule cells", "Principal cells", "Intercalated cells"]),
        "Endothelial":      (["Endothelial cell"], ["Endothelial cells"]),
        "Mesangial_strom":  (["Mesangial cell", "Fibroblast"], ["Mesangial cells"]),
        "Immune":           (["Macrophage", "T cell", "B cell"], ["Macrophages", "T cells", "B cells"]),
    },
}

# Biologically expected cytotoxic overlap pairs (NOT treated as heterotypic doublet conflicts)
ALLOWED_BIOLOGICAL_OVERLAPS = {
    "Blood": {("T_lineage", "NK_lineage")},
}

MT_STRESS_GENES = ["MT-CO1", "MT-CO2", "MT-CO3", "MT-ND1", "MT-ND2", "MT-ND4", "MT-ATP6", "MT-CYB"]


def canonical_tissue(tissue_text: str) -> str:
    t = (tissue_text or "").strip().lower()
    if "pancrea" in t or "islet" in t:
        return "Pancreas"
    if "liver" in t or "hepat" in t:
        return "Liver"
    if "lung" in t or "airway" in t or "pulmon" in t:
        return "Lung"
    if "kidney" in t or "renal" in t:
        return "Kidney"
    if any(k in t for k in ("blood", "pbmc", "immune", "peripheral")):
        return "Blood"
    return "Blood"


def log_comb(n: int, k: int) -> float:
    if k < 0 or k > n:
        return float("-inf")
    return math.lgamma(n + 1) - math.lgamma(k + 1) - math.lgamma(n - k + 1)


def hypergeom_sf(k_hit: int, K_set: int, N_bg: int, n_query: int) -> float:
    if k_hit <= 0:
        return 1.0
    K_set = min(K_set, N_bg)
    n_query = min(n_query, N_bg)
    max_k = min(K_set, n_query)
    if k_hit > max_k:
        return 0.0
    denom = log_comb(N_bg, n_query)
    log_terms = []
    for x in range(k_hit, max_k + 1):
        if n_query - x <= N_bg - K_set:
            lp = log_comb(K_set, x) + log_comb(N_bg - K_set, n_query - x) - denom
            log_terms.append(lp)
    if not log_terms:
        return 0.0
    m = max(log_terms)
    p = math.exp(m) * sum(math.exp(lt - m) for lt in log_terms)
    return min(1.0, max(1e-300, p))


def parse_genes(gene_str: str) -> list[str]:
    seen = set()
    out = []
    for g in gene_str.replace(";", ",").replace(" ", ",").split(","):
        g = g.strip().upper()
        if g and g not in seen:
            seen.add(g)
            out.append(g)
    return out


def load_blinded_cases() -> list[dict]:
    with open(BLINDED_JSON, "r", encoding="utf-8") as f:
        return json.load(f)


def get_case_meta(case_id: str) -> dict | None:
    if not os.path.exists(BLINDED_JSON):
        return None
    for c in load_blinded_cases():
        if c["case_id"] == case_id:
            return c
    return None


def cmd_list_cases() -> dict:
    cases = load_blinded_cases()
    return {
        "n_cases": len(cases),
        "cases": [
            {
                "case_id": c["case_id"],
                "tissue": c["tissue"],
                "dataset": c.get("dataset", ""),
                "n_cells": c["n_cells"],
            }
            for c in cases
        ],
    }


def cmd_get_case(case_id: str) -> dict:
    c = get_case_meta(case_id)
    if c is not None:
        return c
    return {"error": f"case_id '{case_id}' not found"}


def get_dataset_gene_set(conn: sqlite3.Connection, case_id: str) -> tuple[set[str] | None, int]:
    """Return the measured genome gene universe for this case's dataset if indexed."""
    cur = conn.cursor()
    # Check if optional v2 table dataset_genes & case_dataset exist
    tables = {r[0] for r in cur.execute("SELECT name FROM sqlite_master WHERE type='table'").fetchall()}
    if "case_dataset" in tables and "dataset_genes" in tables:
        row = cur.execute("SELECT dataset FROM case_dataset WHERE case_id = ?", (case_id,)).fetchone()
        if row:
            ds = row[0]
            gset = {r[0] for r in cur.execute("SELECT gene FROM dataset_genes WHERE dataset = ?", (ds,)).fetchall()}
            if gset:
                return gset, len(gset)
    # Fallback for v1 DB: infer expressed universe across all cases in cluster_expr
    gset = {r[0] for r in cur.execute("SELECT DISTINCT gene FROM cluster_expr").fetchall()}
    return (gset if gset else None), (len(gset) if gset else DEFAULT_BG_GENES_N)


def cmd_search_db(genes: list[str], tissue: str = "Blood", top_k: int = 6, normal_only: bool = True) -> dict:
    if not genes:
        return {"error": "No valid gene symbols provided"}
    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    placeholders = ",".join("?" for _ in genes)
    n_q = len(genes)
    norm_tissue = "all" if (tissue or "").lower() == "all" else canonical_tissue(tissue)
    bg_n = DEFAULT_BG_GENES_N

    # --- 1) CellMarker 2.0 ---
    cm_where = [f"g.gene IN ({placeholders})"]
    cm_params = list(genes)
    if normal_only:
        cm_where.append("g.sample_class = 'Normal cell'")
    if norm_tissue != "all":
        cm_where.append("LOWER(g.tissue_class) = LOWER(?)")
        cm_params.append(norm_tissue)

    cm_sql = f"""
        SELECT g.cell_name, g.tissue_class, s.k_genes,
               COUNT(DISTINCT g.gene) AS n_hit,
               SUM(CASE WHEN g.pmid_count >= 2 THEN 1 ELSE 0 END) AS multi_pmid_hits,
               GROUP_CONCAT(g.gene || '(' || g.pmid_count || ')', ',') AS matched
        FROM cellmarker_gene g
        JOIN cellmarker_set_size s
          ON g.cell_name = s.cell_name
         AND g.sample_class = s.sample_class
         AND g.tissue_class = s.tissue_class
        WHERE {' AND '.join(cm_where)}
        GROUP BY g.cell_name, g.tissue_class, s.k_genes
    """
    cm_rows = cur.execute(cm_sql, cm_params).fetchall()
    cm_scored = []
    for cname, tclass, k_set, n_hit, mp_hits, matched in cm_rows:
        p = hypergeom_sf(n_hit, k_set, bg_n, n_q)
        neg_log10_p = round(-math.log10(p), 2)
        warning = "GIANT_SET_BIAS_RISK(K>500)" if k_set > 500 else ""
        cm_scored.append({
            "cell_type": cname,
            "tissue": tclass,
            "K_set_size": k_set,
            "n_hit": n_hit,
            "multi_pmid_hits": mp_hits,
            "neg_log10_p": neg_log10_p,
            "matched_genes_with_pmid_n": matched,
            "warning": warning,
        })
    cm_scored.sort(key=lambda x: (-x["neg_log10_p"], x["K_set_size"]))

    # --- 2) PanglaoDB ---
    pd_where = [f"g.gene IN ({placeholders})"]
    pd_params = list(genes)
    if norm_tissue == "Blood":
        pd_where.append("g.organ IN ('Immune system', 'Blood')")
    elif norm_tissue == "Lung":
        pd_where.append("g.organ IN ('Lungs', 'Immune system')")
    elif norm_tissue != "all":
        pd_where.append("(LOWER(g.organ) LIKE LOWER(?) OR g.organ IN ('Immune system', 'Vasculature', 'Connective tissue'))")
        pd_params.append(f"%{norm_tissue}%")

    pd_sql = f"""
        SELECT g.cell_type, g.organ, s.k_genes,
               COUNT(DISTINCT g.gene) AS n_hit,
               SUM(g.canonical_marker) AS canonical_hits,
               ROUND(AVG(g.ubiquitousness_index), 3) AS avg_ubiq,
               GROUP_CONCAT(g.gene, ',') AS matched
        FROM panglaodb_gene g
        JOIN panglaodb_set_size s
          ON g.cell_type = s.cell_type AND g.organ = s.organ
        WHERE {' AND '.join(pd_where)}
        GROUP BY g.cell_type, g.organ, s.k_genes
    """
    pd_rows = cur.execute(pd_sql, pd_params).fetchall()
    pd_scored = []
    for ctype, organ, k_set, n_hit, canon_hits, avg_ubiq, matched in pd_rows:
        p = hypergeom_sf(n_hit, k_set, bg_n, n_q)
        pd_scored.append({
            "cell_type": ctype,
            "organ": organ,
            "K_set_size": k_set,
            "n_hit": n_hit,
            "canonical_hits": canon_hits,
            "avg_ubiquitousness": avg_ubiq,
            "neg_log10_p": round(-math.log10(p), 2),
            "matched_genes": matched,
        })
    pd_scored.sort(key=lambda x: (-x["neg_log10_p"], x["K_set_size"]))
    conn.close()

    return {
        "query_genes_n": n_q,
        "tissue_filter": norm_tissue,
        "cellmarker_top": cm_scored[:top_k],
        "panglaodb_top": pd_scored[:top_k],
    }


def classify_expr(pct_in: float, pct_out: float, diff_pct: float, avg_exp: float) -> str:
    if pct_in < 0.05 and avg_exp < 0.08:
        return "ABSENT"
    if pct_in >= 0.40 and diff_pct >= 0.25:
        return "HIGH_SPECIFIC"
    if pct_in >= 0.20 and diff_pct >= 0.12:
        return "MODERATE_SPECIFIC"
    if pct_in >= 0.40 and diff_pct < 0.10:
        return "EXPRESSED_NONSPECIFIC"
    return "LOW_OR_WEAK"


def cmd_query_expr(case_id: str, genes: list[str]) -> dict:
    if not genes:
        return {"error": "No valid gene symbols provided"}
    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    exists = cur.execute("SELECT 1 FROM cluster_expr WHERE case_id = ? LIMIT 1", (case_id,)).fetchone()
    if not exists:
        conn.close()
        return {"error": f"case_id '{case_id}' not found in cluster_expr"}

    ds_genes, _ = get_dataset_gene_set(conn, case_id)

    placeholders = ",".join("?" for _ in genes)
    rows = cur.execute(
        f"""SELECT gene, avg_log_exp, bg_log_exp, pct_in, pct_out, diff_pct
            FROM cluster_expr
            WHERE case_id = ? AND gene IN ({placeholders})""",
        [case_id] + genes,
    ).fetchall()
    conn.close()

    found = {r[0]: r for r in rows}
    results = []
    for g in genes:
        if g in found:
            _, avg_e, bg_e, pin, pout, diff = found[g]
            results.append({
                "gene": g,
                "avg_log_exp": avg_e,
                "bg_log_exp": bg_e,
                "pct_in": pin,
                "pct_out": pout,
                "diff_pct": diff,
                "call": classify_expr(pin, pout, diff, avg_e),
            })
        else:
            # Distinguish missing-from-reference-genome vs biologically unexpressed!
            if ds_genes is not None and g not in ds_genes:
                results.append({
                    "gene": g,
                    "avg_log_exp": None,
                    "bg_log_exp": None,
                    "pct_in": None,
                    "pct_out": None,
                    "diff_pct": None,
                    "call": "NOT_IN_DATASET_GENOME",
                    "note": "Gene symbol absent from this dataset's reference annotation; do NOT treat as biological negative exclusion.",
                })
            else:
                results.append({
                    "gene": g,
                    "avg_log_exp": 0.0,
                    "bg_log_exp": 0.0,
                    "pct_in": 0.0,
                    "pct_out": 0.0,
                    "diff_pct": 0.0,
                    "call": "ABSENT",
                })
    return {"case_id": case_id, "queried_genes": results}


def cmd_top_genes(case_id: str, by: str = "specificity", limit: int = 15) -> dict:
    conn = sqlite3.connect(DB_PATH)
    cur = conn.cursor()
    order_col = "diff_pct DESC, avg_log_exp DESC" if by == "specificity" else "avg_log_exp DESC"
    rows = cur.execute(
        f"""SELECT gene, avg_log_exp, bg_log_exp, pct_in, pct_out, diff_pct
            FROM cluster_expr
            WHERE case_id = ?
            ORDER BY {order_col}
            LIMIT ?""",
        (case_id, limit),
    ).fetchall()
    conn.close()
    if not rows:
        return {"error": f"case_id '{case_id}' not found"}
    return {
        "case_id": case_id,
        "ranked_by": by,
        "genes": [
            {
                "gene": r[0], "avg_log_exp": r[1], "bg_log_exp": r[2],
                "pct_in": r[3], "pct_out": r[4], "diff_pct": r[5],
                "call": classify_expr(r[3], r[4], r[5], r[1]),
            }
            for r in rows
        ],
    }


def auto_extract_lineage_panel(conn: sqlite3.Connection, tissue: str, top_n: int = 15) -> dict[str, list[str]]:
    """
    Mine mutually exclusive canonical compartment anchors purely from CellMarker 2.0
    (Normal cell multi-PMID consensus) + PanglaoDB (canonical, ubiquitousness <= 0.08)
    with:
      (a) Pan-tissue global ubiquitousness filtering (drops pan-stromal/housekeeping
          genes such as VIM, COL6A2, B2M, CD74, PTPRC across ALL organs), and
      (b) >= 3x cross-compartment exclusivity filtering within the target tissue.
    Zero hand-coded gene lists.
    """
    t_key = canonical_tissue(tissue)
    comps = TISSUE_COMPARTMENTS.get(t_key, TISSUE_COMPARTMENTS["Blood"])
    raw_scores: dict[str, dict[str, float]] = defaultdict(lambda: defaultdict(float))
    gene_ubiq: dict[str, float] = {}

    # Global pan-tissue specificity statistics (100% database-wide, zero dataset tuning)
    for g, max_u in conn.execute("SELECT gene, MAX(ubiquitousness_index) FROM panglaodb_gene GROUP BY gene").fetchall():
        gene_ubiq[g] = float(max_u or 0.0)
    pan_cm_counts = {
        g: int(cnt)
        for g, cnt in conn.execute(
            "SELECT gene, COUNT(DISTINCT cell_name) FROM cellmarker_gene WHERE sample_class='Normal cell' GROUP BY gene"
        ).fetchall()
    }

    for comp, (cm_names, pd_names) in comps.items():
        if cm_names:
            ph = ",".join("?" for _ in cm_names)
            rows = conn.execute(
                f"""SELECT gene, SUM(pmid_count) FROM cellmarker_gene
                    WHERE sample_class='Normal cell' AND LOWER(tissue_class)=LOWER(?)
                      AND cell_name IN ({ph})
                    GROUP BY gene""",
                [t_key] + cm_names,
            ).fetchall()
            if len(rows) < 5:
                rows = conn.execute(
                    f"""SELECT gene, SUM(pmid_count) FROM cellmarker_gene
                        WHERE sample_class='Normal cell' AND cell_name IN ({ph})
                        GROUP BY gene""",
                    cm_names,
                ).fetchall()
            for g, pmid_sum in rows:
                raw_scores[comp][g] += 2.0 * float(pmid_sum)
        if pd_names:
            ph = ",".join("?" for _ in pd_names)
            rows = conn.execute(
                f"""SELECT gene, MAX(canonical_marker), MIN(ubiquitousness_index)
                    FROM panglaodb_gene
                    WHERE cell_type IN ({ph}) AND ubiquitousness_index <= 0.08
                    GROUP BY gene""",
                pd_names,
            ).fetchall()
            for g, canon, ubiq in rows:
                bonus = 3.0 if canon else 1.0
                raw_scores[comp][g] += bonus * (1.0 - min(float(ubiq or 0.0), 0.5))

    gene_comp_scores: dict[str, dict[str, float]] = defaultdict(dict)
    for comp, gmap in raw_scores.items():
        for g, sc in gmap.items():
            gene_comp_scores[g][comp] = sc

    panel: dict[str, list[str]] = {}
    for comp, gmap in raw_scores.items():
        exclusive = []
        for g, sc in gmap.items():
            if g.startswith(("MT-", "RPS", "RPL", "HLA-")):
                continue
            # Global pan-tissue ubiquitousness exclusion (eliminates VIM, COL6A2, B2M, CD74, etc.)
            u_glob = gene_ubiq.get(g, 0.0)
            if u_glob > 0.10:
                continue
            others = [osc for oc, osc in gene_comp_scores[g].items() if oc != comp]
            max_other = max(others) if others else 0.0
            if sc >= 3.0 * max_other and sc >= 2.0:
                # Break ties by lower global ubiquitousness (NOT arbitrary A-Z order)
                exclusive.append((sc, -u_glob, g))
        exclusive.sort(key=lambda x: (-x[0], -x[1], x[2]))
        panel[comp] = [g for _, _, g in exclusive[:top_n]]
    return panel


def cmd_screen_lineage(case_id: str, tissue: str = "auto") -> dict:
    """
    Tissue-adaptive pan-lineage conflict & artifact screen using database-mined
    mutually exclusive canonical lineage anchors (zero hardcoded tissue genes).
    """
    if not tissue or tissue.lower() == "auto":
        meta = get_case_meta(case_id)
        t_key = canonical_tissue(meta["tissue"]) if meta else "Blood"
    else:
        t_key = canonical_tissue(tissue)

    conn = sqlite3.connect(DB_PATH)
    panel = auto_extract_lineage_panel(conn, t_key, top_n=10)
    conn.close()

    full_panel = dict(panel)
    full_panel["MT_Stress_Artifact"] = MT_STRESS_GENES

    all_genes = []
    seen = set()
    for gl in full_panel.values():
        for g in gl:
            if g not in seen:
                seen.add(g)
                all_genes.append(g)

    expr_res = cmd_query_expr(case_id, all_genes)
    if "error" in expr_res:
        return expr_res
    by_gene = {r["gene"]: r for r in expr_res["queried_genes"]}

    lineage_summary = {}
    strong_lineages = []
    for lin, gl in full_panel.items():
        recs = [by_gene[g] for g in gl if by_gene[g]["call"] != "NOT_IN_DATASET_GENOME"]
        pos_spec = [r for r in recs if r["call"] in ("HIGH_SPECIFIC", "MODERATE_SPECIFIC")]
        max_diff = round(max((r["diff_pct"] for r in recs), default=0.0), 4)
        max_pct = round(max((r["pct_in"] for r in recs), default=0.0), 4)
        lineage_summary[lin] = {
            "n_panel_measured": len(recs),
            "n_specific_positive": len(pos_spec),
            "max_pct_in": max_pct,
            "max_diff_pct": max_diff,
            "specific_genes": [f"{r['gene']}(in={r['pct_in']},diff={r['diff_pct']})" for r in pos_spec],
        }
        # Strong compartment evidence: >=2 specific canonical markers AND strong peak specificity (diff >= 0.25)
        # OR >=1 ultra-specific hallmark (pct_in >= 0.70 and diff_pct >= 0.55) for small endocrine compartments (e.g. SST/PPY)
        if lin != "MT_Stress_Artifact":
            ultra_hallmark = any(r["pct_in"] >= 0.70 and r["diff_pct"] >= 0.55 for r in pos_spec)
            if (len(pos_spec) >= 2 and max_diff >= 0.25) or ultra_hallmark:
                strong_lineages.append(lin)

    # Filter out biologically expected overlapping pairs (e.g. T + NK cytotoxic sharing in Blood)
    allowed = ALLOWED_BIOLOGICAL_OVERLAPS.get(t_key, set())
    active_exclusive = list(strong_lineages)
    for a, b in allowed:
        if a in active_exclusive and b in active_exclusive:
            active_exclusive.remove(b)

    conflict_flag = len(active_exclusive) >= 2
    no_lineage_flag = len(strong_lineages) == 0
    mt_info = lineage_summary.get("MT_Stress_Artifact", {})
    mt_alert = (mt_info.get("n_specific_positive", 0) >= 3) and no_lineage_flag

    return {
        "case_id": case_id,
        "tissue_panel_used": t_key,
        "panel_source": "auto_mined_CellMarker2_PanglaoDB_exclusive",
        "strong_lineages_detected": strong_lineages,
        "active_exclusive_compartments": active_exclusive,
        "doublet_conflict_alert": conflict_flag,
        "no_specific_lineage_alert": no_lineage_flag,
        "mt_stress_alert": mt_alert,
        "panel_details": lineage_summary,
    }


def main():
    parser = argparse.ArgumentParser(description="Local Bioinformatics Tools v2 (Multi-Tissue Neuro-Symbolic)")
    sub = parser.add_subparsers(dest="cmd", required=True)

    sub.add_parser("list-cases")

    p_get = sub.add_parser("get-case")
    p_get.add_argument("--case-id", required=True)

    p_db = sub.add_parser("search-db")
    p_db.add_argument("--genes", required=True, help="Comma-separated gene symbols")
    p_db.add_argument("--tissue", default="Blood", help="Tissue filter (Blood, Pancreas, Liver, Lung, Kidney, or 'all')")
    p_db.add_argument("--top", type=int, default=6)
    p_db.add_argument("--include-cancer", action="store_true")

    p_ex = sub.add_parser("query-expr")
    p_ex.add_argument("--case-id", required=True)
    p_ex.add_argument("--genes", required=True, help="Comma-separated gene symbols to inspect")

    p_top = sub.add_parser("top-genes")
    p_top.add_argument("--case-id", required=True)
    p_top.add_argument("--by", choices=["specificity", "expression"], default="specificity")
    p_top.add_argument("--limit", type=int, default=15)

    p_scr = sub.add_parser("screen-lineage")
    p_scr.add_argument("--case-id", required=True)
    p_scr.add_argument("--tissue", default="auto", help="Tissue panel ('auto' infers from blinded case metadata)")

    args = parser.parse_args()
    if args.cmd == "list-cases":
        res = cmd_list_cases()
    elif args.cmd == "get-case":
        res = cmd_get_case(args.case_id)
    elif args.cmd == "search-db":
        res = cmd_search_db(parse_genes(args.genes), tissue=args.tissue, top_k=args.top, normal_only=not args.include_cancer)
    elif args.cmd == "query-expr":
        res = cmd_query_expr(args.case_id, parse_genes(args.genes))
    elif args.cmd == "top-genes":
        res = cmd_top_genes(args.case_id, by=args.by, limit=args.limit)
    elif args.cmd == "screen-lineage":
        res = cmd_screen_lineage(args.case_id, tissue=args.tissue)
    else:
        res = {"error": "unknown command"}

    print(json.dumps(res, ensure_ascii=False, indent=2))


if __name__ == "__main__":
    main()
