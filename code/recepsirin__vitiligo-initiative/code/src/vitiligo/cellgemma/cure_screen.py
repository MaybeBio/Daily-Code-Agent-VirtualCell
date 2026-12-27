"""Multi-evidence Vitiligo Cytokine Escape-Driver & Combinatorial IFNG+IL15 Rescue Screen.

Implements `PREREG-CELLGEMMA-CURE-2026-V3` (`docs/cellgemma-cure-screen-preregistration.md`)
using exclusively the Gate-2A-validated `decoders/parse/` human PBMC modality of
`google/cellgemma-e4b` (AUROC 1.000, p = 0.0286), triangulated against:
1. Human lesional skin bulk RNA-seq (`GSE311770`, 105 punch biopsies).
2. Human vitiligo skin scRNA-seq cell-type enrichments (`GSE298871` via `genes.json`).
3. Human vitiligo GWAS Catalog associations (`data/vitiligo.db`).
4. Vitiligo Knowledge Graph drug-target links and clinical trial coverage (`data/vitiligo.db`).
"""

from __future__ import annotations

import csv
import gzip
import json
import math
import re
import sqlite3
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np

from vitiligo.cellgemma.baselines import (
    DEFAULT_HGNC_PATH,
    load_all_vitiligo_baselines,
    load_hgnc_ensembl_map,
)
from vitiligo.cellgemma.engine import CellGemmaRunner
from vitiligo.cellgemma.immune_benchmark import score_immune_prediction
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_DB_PATH = Path("data/vitiligo.db")
DEFAULT_GSE311770_PATH = Path("data/geo/GSE311770/GSE311770_all_samples_rsem_gene_counts.tsv.gz")
DEFAULT_SPACE_GENES_JSON = Path("exports/hf_space/genes.json")
DEFAULT_CURE_JSON = Path("exports/cellgemma_cure_pathway_screen.json")
DEFAULT_CURE_MD = Path("exports/cellgemma-cure-pathway-report.md")

# Pre-registered Axis 3A: 16 candidate relapse / escape drivers on healthy human PBMCs
AXIS3A_ESCAPE_DRIVERS: tuple[tuple[str, str], ...] = (
    ("IFNG", "primary_th1_driver"),
    ("IL15", "gamma_c_trm_survival"),
    ("IL7", "gamma_c_trm_survival"),
    ("IL2", "gamma_c_trm_survival"),
    ("IL21", "gamma_c_trm_survival"),
    ("IL12A", "th1_inducer"),
    ("IL12B", "th1_inducer"),
    ("IL18", "th1_inducer"),
    ("IL27", "th1_inducer"),
    ("IFNA2", "type1_type3_ifn"),
    ("IFNB1", "type1_type3_ifn"),
    ("IFNL1", "type1_type3_ifn"),
    ("IL1B", "innate_th17"),
    ("IL6", "innate_th17"),
    ("IL17A", "innate_th17"),
    ("TNF", "innate_th17"),
)

# Pre-registered Axis 3B Part 1: 10 counter-signals tested on top of active IFNG+IL15 storm
AXIS3B_RESCUE_CANDIDATES: tuple[tuple[str, str], ...] = (
    ("IL10", "tolerogenic_regulatory"),
    ("TGFB1", "tolerogenic_regulatory"),
    ("IL4", "th2_stat6_brake"),
    ("IL13", "th2_stat6_brake"),
    ("IL1RN", "innate_antagonist"),
    ("TSLP", "epithelial_type2"),
    ("IL33", "alarmin_treg_type2"),
    ("IL22", "barrier_regenerative"),
    ("CSF2", "myeloid_modulator"),
    ("TNF", "proinflammatory_comparator"),
)

# Pre-registered Axis 3B Part 2: 6 counter-signals tested directly on progressive vitiligo PBMCs
AXIS3B_PV_REPROGRAMMING: tuple[str, ...] = (
    "IL10",
    "IL4",
    "IL13",
    "TGFB1",
    "IL1RN",
    "IL2",
)

# Ligand -> cognate receptor/signaling genes for GWAS, skin expression, and KG triangulation
CYTOKINE_RECEPTOR_MAP: dict[str, tuple[str, ...]] = {
    "IFNG": ("IFNG", "IFNGR1", "IFNGR2", "JAK1", "JAK2", "STAT1"),
    "IL15": ("IL15", "IL15RA", "IL2RB", "IL2RG", "JAK1", "JAK3"),
    "IL7": ("IL7", "IL7R", "IL2RG", "JAK1", "JAK3"),
    "IL2": ("IL2", "IL2RA", "IL2RB", "IL2RG", "JAK1", "JAK3"),
    "IL21": ("IL21", "IL21R", "IL2RG", "JAK1", "JAK3"),
    "IL12A": ("IL12A", "IL12RB1", "IL12RB2", "TYK2", "JAK2"),
    "IL12B": ("IL12B", "IL12RB1", "IL12RB2", "TYK2", "JAK2"),
    "IL18": ("IL18", "IL18R1", "IL18RAP"),
    "IL27": ("IL27", "EBI3", "IL27RA", "IL6ST", "JAK1", "TYK2"),
    "IFNA2": ("IFNA2", "IFNAR1", "IFNAR2", "JAK1", "TYK2"),
    "IFNB1": ("IFNB1", "IFNAR1", "IFNAR2", "JAK1", "TYK2"),
    "IFNL1": ("IFNL1", "IFNLR1", "IL10RB", "JAK1", "TYK2"),
    "IL1B": ("IL1B", "IL1R1", "IL1RAP"),
    "IL6": ("IL6", "IL6R", "IL6ST", "JAK1", "STAT3"),
    "IL17A": ("IL17A", "IL17RA", "IL17RC"),
    "TNF": ("TNF", "TNFRSF1A", "TNFRSF1B"),
    "IL10": ("IL10", "IL10RA", "IL10RB", "STAT3"),
    "TGFB1": ("TGFB1", "TGFBR1", "TGFBR2", "SMAD3"),
    "IL4": ("IL4", "IL4R", "IL2RG", "STAT6"),
    "IL13": ("IL13", "IL13RA1", "IL4R", "STAT6"),
    "IL1RN": ("IL1RN", "IL1R1"),
    "TSLP": ("TSLP", "CRLF2", "IL7R"),
    "IL33": ("IL33", "IL1RL1"),
    "IL22": ("IL22", "IL22RA1", "IL10RB"),
    "CSF2": ("CSF2", "CSF2RA", "CSF2RB"),
}


def classify_escape_driver(ifn_lfc: float, ifn_up_hits: int, delta_trm: float) -> str:
    """Apply pre-registered PREREG-CELLGEMMA-CURE-2026-V3 Axis 3A escape-driver tier."""
    if (ifn_lfc >= 0.50 and ifn_up_hits >= 6) or (delta_trm >= 0.05 and ifn_up_hits >= 4):
        return "high_potency_escape_driver"
    if ifn_lfc >= 0.20:
        return "moderate_amplifier"
    return "minimal_or_non_driver"


def evaluate_combinatorial_rescue(
    *,
    storm_ifn_lfc: float,
    storm_delta_trm: float,
    combo_ifn_lfc: float,
    combo_delta_trm: float,
    combo_cyto_up_hits: list[str],
) -> dict[str, Any]:
    """Compute pre-registered rescue deltas for `IFNG+IL15+X` relative to `IFNG+IL15` alone."""
    delta_ifn = combo_ifn_lfc - storm_ifn_lfc
    delta_trm = combo_delta_trm - storm_delta_trm
    pct_ifn_reduction = (-delta_ifn / storm_ifn_lfc) if storm_ifn_lfc > 1e-6 else 0.0
    induces_cytotoxins = any(g in ("+GZMB", "+PRF1") for g in combo_cyto_up_hits)
    meets_bar = bool((delta_ifn <= -0.15 or delta_trm <= -0.03) and not induces_cytotoxins)
    if meets_bar:
        tier = "meaningful_in_silico_rescue"
    elif delta_ifn >= 0.10 or delta_trm >= 0.03:
        tier = "exacerbates_storm"
    else:
        tier = "neutral_or_weak"
    return {
        "rescue_delta_ifn_lfc": round(delta_ifn, 5),
        "rescue_pct_ifn_reduction": round(pct_ifn_reduction, 4),
        "rescue_delta_trm": round(delta_trm, 5),
        "induces_cytotoxins": induces_cytotoxins,
        "meets_rescue_bar": meets_bar,
        "rescue_tier": tier,
    }


def load_gse311770_skin_lfc(
    gse311770_path: Path = DEFAULT_GSE311770_PATH,
    hgnc_path: Path = DEFAULT_HGNC_PATH,
    target_genes: set[str] | None = None,
) -> dict[str, float]:
    """Compute lesional vs. healthy human skin log2FC across GSE311770 (105 1mm biopsies)."""
    if not gse311770_path.is_file():
        return {}
    ens_to_sym = load_hgnc_ensembl_map(hgnc_path)
    out: dict[str, float] = {}
    with gzip.open(gse311770_path, "rt", encoding="utf-8") as handle:
        reader = csv.reader(handle, delimiter="\t")
        header = next(reader)
        lesion_cols = [i for i, col in enumerate(header[1:], 1) if "lesioneel" in col.lower()]
        ctrl_cols = [
            i
            for i, col in enumerate(header[1:], 1)
            if "gezond" in col.lower() or "controle" in col.lower()
        ]
        if not lesion_cols or not ctrl_cols:
            return {}
        for row in reader:
            ens = row[0].split(".")[0].strip()
            sym = ens_to_sym.get(ens)
            if not sym or (target_genes is not None and sym not in target_genes):
                continue
            try:
                l_mean = float(np.mean([float(row[c]) for c in lesion_cols]))
                c_mean = float(np.mean([float(row[c]) for c in ctrl_cols]))
                out[sym] = round(math.log2((l_mean + 1.0) / (c_mean + 1.0)), 4)
            except (ValueError, IndexError):
                continue
    return out


def triangulate_axis_evidence(
    *,
    cytokine: str,
    skin_lfc_map: dict[str, float],
    space_genes_map: dict[str, dict[str, Any]],
    db_path: Path = DEFAULT_DB_PATH,
) -> dict[str, Any]:
    """Triangulate a cytokine + receptor axis against GSE311770, GSE298871, GWAS, KG drugs, and trials."""
    sym = cytokine.upper()
    axis_genes = CYTOKINE_RECEPTOR_MAP.get(sym, (sym,))
    # Direct ligand + primary receptor genes (excluding shared JAK/STAT downstream hubs when listing specific drugs)
    specific_genes = tuple(
        g
        for g in axis_genes
        if g not in ("JAK1", "JAK2", "JAK3", "TYK2", "STAT1", "STAT3", "STAT6", "SMAD3")
    ) or (sym,)

    skin_expr = {g: skin_lfc_map[g] for g in specific_genes if g in skin_lfc_map}
    sc_cells: list[dict[str, Any]] = []
    for g in specific_genes:
        entry = space_genes_map.get(g)
        if entry and entry.get("cells"):
            for cell_rec in entry["cells"]:
                sc_cells.append({"gene": g, **cell_rec})

    gwas_hits: list[dict[str, Any]] = []
    kg_drugs: list[dict[str, str]] = []
    trial_count = 0

    if db_path.is_file():
        con = sqlite3.connect(db_path)
        try:
            gwas_all = con.execute(
                "SELECT mapped_gene, p_value, odds_ratio_or_beta FROM genetic_associations "
                "WHERE mapped_gene IS NOT NULL ORDER BY p_value ASC"
            ).fetchall()
            spec_set = set(specific_genes)
            for mg, pv, orb in gwas_all:
                tokens = {tok for tok in re.split(r"[,;\s\-/]+", str(mg).upper()) if tok}
                for g in sorted(spec_set & tokens):
                    gwas_hits.append(
                        {
                            "gene": g,
                            "locus": str(mg),
                            "p_value": float(pv) if pv is not None else None,
                            "or_or_beta": float(orb) if orb is not None else None,
                        }
                    )

            seen_drugs: set[tuple[str, str]] = set()
            for g in specific_genes:
                ent = con.execute(
                    "SELECT id FROM graph_entities WHERE UPPER(name) = ? AND kind = 'TARGET' LIMIT 1",
                    (g,),
                ).fetchone()
                if not ent:
                    continue
                d_rows = con.execute(
                    "SELECT e.predicate, ge.name FROM graph_edges e "
                    "JOIN graph_entities ge ON ge.id = e.subject_id "
                    "WHERE e.object_id = ? AND ge.kind = 'DRUG' "
                    "ORDER BY e.confidence DESC LIMIT 6",
                    (ent[0],),
                ).fetchall()
                for pred, dname in d_rows:
                    key = (str(pred), str(dname).lower())
                    if key not in seen_drugs:
                        seen_drugs.add(key)
                        kg_drugs.append(
                            {
                                "target": g,
                                "predicate": str(pred),
                                "drug": str(dname),
                            }
                        )

            # Count vitiligo trials mentioning the cytokine/receptor or its specific drugs
            like_terms = [f"%{sym}%"] + [
                f"%{d['drug']}%" for d in kg_drugs[:4] if len(d["drug"]) >= 5
            ]
            where_clause = " OR ".join(
                "(UPPER(COALESCE(brief_title, '')) LIKE UPPER(?) OR UPPER(COALESCE(interventions, '')) LIKE UPPER(?))"
                for _ in like_terms
            )
            params: list[str] = []
            for term in like_terms:
                params.extend([term, term])
            row_ct = con.execute(
                f"SELECT COUNT(*) FROM trials WHERE {where_clause}",
                params,
            ).fetchone()
            trial_count = int(row_ct[0]) if row_ct else 0
        finally:
            con.close()

    # Deduplicate GWAS hits by (gene, p_value)
    dedup_gwas: list[dict[str, Any]] = []
    seen_gwas: set[tuple[str, Any]] = set()
    for gh in sorted(gwas_hits, key=lambda x: x["p_value"] if x["p_value"] is not None else 1.0):
        k = (gh["gene"], gh["p_value"])
        if k not in seen_gwas:
            seen_gwas.add(k)
            dedup_gwas.append(gh)

    max_skin_lfc = max(skin_expr.values()) if skin_expr else None
    highest_rung = (
        "human_genetics"
        if dedup_gwas
        else ("association" if (skin_expr or sc_cells) else "in_silico_only")
    )

    return {
        "axis_genes": list(specific_genes),
        "gse311770_skin_log2fc": skin_expr,
        "max_skin_log2fc": max_skin_lfc,
        "gse298871_cell_enrichments": sc_cells[:4],
        "gwas_hits": dedup_gwas[:4],
        "kg_drugs": kg_drugs[:8],
        "vitiligo_trial_mentions": trial_count,
        "corroborating_causal_rung": highest_rung,
    }


def run_cure_pathway_screen(
    *,
    runner: CellGemmaRunner | None = None,
    db_path: Path = DEFAULT_DB_PATH,
    gse311770_path: Path = DEFAULT_GSE311770_PATH,
    space_genes_json: Path = DEFAULT_SPACE_GENES_JSON,
    max_new_tokens: int = 512,
    batch_size: int = 2,
    seed: int = 42,
    temperature: float = 0.7,
    out_json: Path = DEFAULT_CURE_JSON,
    out_md: Path = DEFAULT_CURE_MD,
    force_rerun: bool = False,
) -> dict[str, Any]:
    """Execute PREREG-CELLGEMMA-CURE-2026-V3 and triangulate against human skin, GWAS, KG, and trials."""
    cg = runner or CellGemmaRunner()
    baselines = load_all_vitiligo_baselines()
    hc_all = baselines["gse231794_hc_pbmc_all"]
    pv_all = baselines["gse231794_pv_pbmc_all"]

    all_axis_genes = {g for genes in CYTOKINE_RECEPTOR_MAP.values() for g in genes}
    skin_lfc_map = load_gse311770_skin_lfc(gse311770_path, target_genes=all_axis_genes)
    space_genes_map: dict[str, dict[str, Any]] = {}
    if space_genes_json.is_file():
        raw_sg = json.loads(space_genes_json.read_text(encoding="utf-8"))
        for entry in raw_sg.get("genes", []):
            sym = str(entry.get("symbol") or "").upper()
            if sym:
                space_genes_map[sym] = entry

    # --- Reference Combinatorial Storm (`IFNG+IL15`, already cached from Gate 2A) ---
    logger.info(
        "[Cure Screen] Loading/running IFNG+IL15 storm reference on %s...", hc_all.baseline_id
    )
    storm_res = cg.predict_cytokines_batch(
        baseline=hc_all,
        cytokine_specs=[("IFNG+IL15", ["IFNG", "IL15"])],
        dataset="parse",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=1,
        force_rerun=force_rerun,
    )[0]
    storm_scored = score_immune_prediction(storm_res)
    storm_ifn_lfc = float(storm_scored["ifn_jak_module"]["mean_lfc"])
    storm_delta_trm = float(storm_scored["trm_index"]["delta_trm_score"])

    # --- Axis 3A: 16 Candidate Escape Drivers on Healthy PBMCs ---
    logger.info(
        "[Axis 3A] Screening %d escape-driver cytokines on %s...",
        len(AXIS3A_ESCAPE_DRIVERS),
        hc_all.baseline_id,
    )
    driver_specs = [(cyt, [cyt]) for cyt, _fam in AXIS3A_ESCAPE_DRIVERS]
    driver_results = cg.predict_cytokines_batch(
        baseline=hc_all,
        cytokine_specs=driver_specs,
        dataset="parse",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    escape_rows: list[dict[str, Any]] = []
    for (cyt, family), res in zip(AXIS3A_ESCAPE_DRIVERS, driver_results, strict=True):
        scored = score_immune_prediction(res)
        ifn_lfc = float(scored["ifn_jak_module"]["mean_lfc"])
        ifn_up = int(scored["ifn_jak_module"]["n_up_hits"])
        d_trm = float(scored["trm_index"]["delta_trm_score"])
        tier = classify_escape_driver(ifn_lfc, ifn_up, d_trm)
        triang = triangulate_axis_evidence(
            cytokine=cyt,
            skin_lfc_map=skin_lfc_map,
            space_genes_map=space_genes_map,
            db_path=db_path,
        )
        escape_rows.append(
            {
                "cytokine": cyt,
                "family": family,
                "escape_tier": tier,
                "ifn_jak_lfc": round(ifn_lfc, 4),
                "ifn_up_hits": ifn_up,
                "ifn_hits": scored["ifn_jak_module"]["hit_genes"],
                "trm_cytotoxic_lfc": round(float(scored["trm_cytotoxic_module"]["mean_lfc"]), 4),
                "trm_cytotoxic_hits": scored["trm_cytotoxic_module"]["hit_genes"],
                "delta_trm_score": d_trm,
                "n_up": scored["n_up"],
                "n_down": scored["n_down"],
                "top_up": [x["gene"] for x in scored["top_up"][:6]],
                "top_down": [x["gene"] for x in scored["top_down"][:6]],
                "triangulation": triang,
            }
        )
    escape_rows.sort(key=lambda r: -float(r["ifn_jak_lfc"]))
    for rank, row in enumerate(escape_rows, 1):
        row["escape_rank"] = rank

    # --- Axis 3B Part 1: Combinatorial Rescue `IFNG + IL15 + X` vs. `IFNG + IL15` ---
    logger.info(
        "[Axis 3B-1] Screening %d combinatorial IFNG+IL15+X rescues on %s...",
        len(AXIS3B_RESCUE_CANDIDATES),
        hc_all.baseline_id,
    )
    rescue_specs = [
        (f"IFNG+IL15+{cyt}", ["IFNG", "IL15", cyt]) for cyt, _fam in AXIS3B_RESCUE_CANDIDATES
    ]
    rescue_results = cg.predict_cytokines_batch(
        baseline=hc_all,
        cytokine_specs=rescue_specs,
        dataset="parse",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    rescue_rows: list[dict[str, Any]] = []
    for (cyt, family), res in zip(AXIS3B_RESCUE_CANDIDATES, rescue_results, strict=True):
        scored = score_immune_prediction(res)
        c_ifn = float(scored["ifn_jak_module"]["mean_lfc"])
        c_trm = float(scored["trm_index"]["delta_trm_score"])
        rescue_eval = evaluate_combinatorial_rescue(
            storm_ifn_lfc=storm_ifn_lfc,
            storm_delta_trm=storm_delta_trm,
            combo_ifn_lfc=c_ifn,
            combo_delta_trm=c_trm,
            combo_cyto_up_hits=scored["trm_cytotoxic_module"]["hit_genes"],
        )
        triang = triangulate_axis_evidence(
            cytokine=cyt,
            skin_lfc_map=skin_lfc_map,
            space_genes_map=space_genes_map,
            db_path=db_path,
        )
        rescue_rows.append(
            {
                "counter_cytokine": cyt,
                "combo_label": f"IFNG+IL15+{cyt}",
                "family": family,
                "combo_ifn_jak_lfc": round(c_ifn, 4),
                "combo_ifn_up_hits": int(scored["ifn_jak_module"]["n_up_hits"]),
                "combo_ifn_hits": scored["ifn_jak_module"]["hit_genes"],
                "combo_delta_trm_score": c_trm,
                "combo_trm_cyto_lfc": round(float(scored["trm_cytotoxic_module"]["mean_lfc"]), 4),
                "combo_trm_cyto_hits": scored["trm_cytotoxic_module"]["hit_genes"],
                **rescue_eval,
                "top_up": [x["gene"] for x in scored["top_up"][:6]],
                "top_down": [x["gene"] for x in scored["top_down"][:6]],
                "triangulation": triang,
            }
        )
    rescue_rows.sort(key=lambda r: float(r["rescue_delta_ifn_lfc"]))
    for rank, row in enumerate(rescue_rows, 1):
        row["rescue_rank"] = rank

    # --- Axis 3B Part 2: Direct Reprogramming on Progressive Vitiligo Patient PBMCs (PV1-PV5) ---
    logger.info(
        "[Axis 3B-2] Screening %d counter-cytokines directly on %s...",
        len(AXIS3B_PV_REPROGRAMMING),
        pv_all.baseline_id,
    )
    pv_specs = [(cyt, [cyt]) for cyt in AXIS3B_PV_REPROGRAMMING]
    pv_results = cg.predict_cytokines_batch(
        baseline=pv_all,
        cytokine_specs=pv_specs,
        dataset="parse",
        seed=seed,
        temperature=temperature,
        max_new_tokens=max_new_tokens,
        batch_size=batch_size,
        force_rerun=force_rerun,
    )
    pv_rows: list[dict[str, Any]] = []
    for cyt, res in zip(AXIS3B_PV_REPROGRAMMING, pv_results, strict=True):
        scored = score_immune_prediction(res)
        pv_rows.append(
            {
                "cytokine": cyt,
                "baseline_id": pv_all.baseline_id,
                "ifn_jak_lfc": round(float(scored["ifn_jak_module"]["mean_lfc"]), 4),
                "ifn_up_hits": int(scored["ifn_jak_module"]["n_up_hits"]),
                "ifn_hits": scored["ifn_jak_module"]["hit_genes"],
                "trm_cytotoxic_lfc": round(float(scored["trm_cytotoxic_module"]["mean_lfc"]), 4),
                "trm_cytotoxic_hits": scored["trm_cytotoxic_module"]["hit_genes"],
                "delta_trm_score": float(scored["trm_index"]["delta_trm_score"]),
                "top_up": [x["gene"] for x in scored["top_up"][:6]],
                "top_down": [x["gene"] for x in scored["top_down"][:6]],
            }
        )
    pv_rows.sort(key=lambda r: float(r["ifn_jak_lfc"]))

    high_escape = [
        r["cytokine"] for r in escape_rows if r["escape_tier"] == "high_potency_escape_driver"
    ]
    rescuers_passing = [r["counter_cytokine"] for r in rescue_rows if r["meets_rescue_bar"]]

    payload: dict[str, Any] = {
        "document_id": "PREREG-CELLGEMMA-CURE-2026-V3",
        "generated_at": datetime.now(UTC).isoformat(),
        "model_id": cg.model_id,
        "decoder": "parse",
        "prior_gate_validation": "Gate 2A PASS (AUROC 1.000, p = 0.0286 on GSE231794 PBMCs)",
        "causal_ladder_tier": "in_silico_perturbation_below_in_vitro_triangulated_with_human_genetics_and_skin_omics",
        "storm_reference": {
            "label": "IFNG+IL15",
            "baseline_id": hc_all.baseline_id,
            "ifn_jak_lfc": round(storm_ifn_lfc, 4),
            "ifn_up_hits": int(storm_scored["ifn_jak_module"]["n_up_hits"]),
            "ifn_hits": storm_scored["ifn_jak_module"]["hit_genes"],
            "delta_trm_score": storm_delta_trm,
        },
        "summary": {
            "n_escape_drivers_tested": len(escape_rows),
            "high_potency_escape_drivers": high_escape,
            "n_combinatorial_rescues_tested": len(rescue_rows),
            "rescuers_meeting_bar": rescuers_passing,
            "n_pv_reprogramming_tested": len(pv_rows),
        },
        "axis3a_escape_drivers": escape_rows,
        "axis3b_combinatorial_rescues": rescue_rows,
        "axis3b_pv_reprogramming": pv_rows,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    out_md.write_text(render_cure_screen_markdown(payload), encoding="utf-8")
    logger.info(
        "Cure screen complete: %d high-potency escape drivers (%s); %d rescuers meeting bar (%s)",
        len(high_escape),
        ", ".join(high_escape),
        len(rescuers_passing),
        ", ".join(rescuers_passing) or "none",
    )
    return payload


def render_cure_screen_markdown(payload: dict[str, Any]) -> str:
    """Render auditable Markdown report for PREREG-CELLGEMMA-CURE-2026-V3."""
    s = payload["summary"]
    st = payload["storm_reference"]
    lines = [
        "# Vitiligo Cytokine Escape-Driver & Combinatorial Rescue Screen",
        "",
        f"**Pre-Registration ID:** `{payload['document_id']}`  ",
        f"**Model:** `{payload['model_id']}` (`decoders/{payload['decoder']}/`, {payload['prior_gate_validation']})  ",
        f"**Generated:** `{payload['generated_at']}`  ",
        f"**Storm Reference (`IFNG+IL15` on healthy PBMCs):** `IFN/JAK LFC = {st['ifn_jak_lfc']:+.4f}` (`{st['ifn_up_hits']}/16` up), `Delta S_TRM = {st['delta_trm_score']:+.5f}`",
        "",
        f"- **High-potency escape drivers ({len(s['high_potency_escape_drivers'])}):** `{', '.join(s['high_potency_escape_drivers']) or 'none'}`",
        f"- **Combinatorial rescuers meeting bar ({len(s['rescuers_meeting_bar'])}):** `{', '.join(s['rescuers_meeting_bar']) or 'none'}`",
        "",
        "---",
        "",
        "## 1. Axis 3A — Relapse / Escape Driver Map (`gse231794_hc_pbmc_all`)",
        "",
        "| Rank | Cytokine | Family | Tier | IFN/JAK LFC | Up Hits | Delta S_TRM | GSE311770 Skin Max log2FC | GWAS Support | KG Drugs (top) |",
        "|---:|---|---|---|---:|---:|---:|---:|---|---|",
    ]
    for r in payload["axis3a_escape_drivers"]:
        tr = r["triangulation"]
        skin = f"`{tr['max_skin_log2fc']:+.2f}`" if tr["max_skin_log2fc"] is not None else "—"
        gwas = (
            f"{tr['gwas_hits'][0]['gene']} (p={tr['gwas_hits'][0]['p_value']:.1e})"
            if tr["gwas_hits"] and tr["gwas_hits"][0]["p_value"] is not None
            else "—"
        )
        drugs = ", ".join(d["drug"] for d in tr["kg_drugs"][:3]) or "—"
        lines.append(
            f"| **{r['escape_rank']}** | **{r['cytokine']}** | `{r['family']}` | `{r['escape_tier']}` | "
            f"`{r['ifn_jak_lfc']:+.4f}` | {r['ifn_up_hits']}/16 | `{r['delta_trm_score']:+.5f}` | "
            f"{skin} | {gwas} | {drugs} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Axis 3B — Combinatorial `IFNG + IL15 + X` Rescue Screen",
            "",
            "| Rank | Combination | Family | Tier | Combo IFN/JAK LFC | Rescue Delta IFN | % Storm Reduction | Combo Delta S_TRM | Rescue Delta S_TRM | GWAS / Skin |",
            "|---:|---|---|---|---:|---:|---:|---:|---:|---|",
        ]
    )
    for r in payload["axis3b_combinatorial_rescues"]:
        tr = r["triangulation"]
        gwas = (
            f"GWAS {tr['gwas_hits'][0]['gene']} ({tr['gwas_hits'][0]['p_value']:.1e})"
            if tr["gwas_hits"] and tr["gwas_hits"][0]["p_value"] is not None
            else (
                f"skin {tr['max_skin_log2fc']:+.2f}" if tr["max_skin_log2fc"] is not None else "—"
            )
        )
        lines.append(
            f"| **{r['rescue_rank']}** | **{r['combo_label']}** | `{r['family']}` | `{r['rescue_tier']}` | "
            f"`{r['combo_ifn_jak_lfc']:+.4f}` | **`{r['rescue_delta_ifn_lfc']:+.4f}`** | "
            f"`{r['rescue_pct_ifn_reduction'] * 100:+.1f}%` | `{r['combo_delta_trm_score']:+.5f}` | "
            f"`{r['rescue_delta_trm']:+.5f}` | {gwas} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Axis 3B (Part 2) — Direct Reprogramming on Progressive Vitiligo PBMCs (`PV1-PV5`)",
            "",
            "| Cytokine | IFN/JAK LFC | IFN Hits | TRM Cyto LFC | Delta S_TRM | Top Down Genes |",
            "|---|---:|---|---:|---:|---|",
        ]
    )
    for r in payload["axis3b_pv_reprogramming"]:
        ihits = ", ".join(r["ifn_hits"][:4]) or "—"
        tdn = ", ".join(r["top_down"][:5]) or "—"
        lines.append(
            f"| **{r['cytokine']}** | `{r['ifn_jak_lfc']:+.4f}` | {ihits} | "
            f"`{r['trm_cytotoxic_lfc']:+.4f}` | `{r['delta_trm_score']:+.5f}` | {tdn} |"
        )

    lines.append("")
    lines.append(
        "*In-silico perturbation predictions (below `perturbation_in_vitro` on the causal ladder), triangulated with human GWAS and GEO vitiligo skin data. Experimental validation required.*"
    )
    return "\n".join(lines) + "\n"
