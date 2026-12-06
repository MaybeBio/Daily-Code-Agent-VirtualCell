#!/usr/bin/env python3
"""Step 12: Human Genetic Causal Anchoring (Open Targets 26.9 eGFR/CKD/AKI GWAS + GTEx v10 Kidney_Cortex eGenes).

Tests whether the consensus human proximal-tubule AKI genes rescued across our 10 individual
adult KPMP AKI patients by Vorinostat, Bicalutamide, Telmisartan, Baricitinib, and Fenofibrate
are statistically enriched for causal human kidney genetic loci (Open Targets GWAS L2G) and
human kidney cortex cis-eQTL eGenes (GTEx v10).
"""

from __future__ import annotations

import collections
import json
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from scipy import stats

from cisprotect.config import load_config, resolve_path
from cisprotect.validation.genetics import hypergeometric_gene_overlap

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
GTEX_EGENE_URL = "https://gtexportal.org/api/v2/association/egene"


def fetch_opentargets_genetic_targets(
    efo_id: str,
    min_genetic_score: float = 0.10,
    page_size: int = 500,
) -> pd.DataFrame:
    """Paginate Open Targets Platform 26.9 associatedTargets filtered by genetic_association score."""
    query = """
    query DiseaseTargets($efoId: String!, $index: Int!, $size: Int!) {
      disease(efoId: $efoId) {
        id
        name
        associatedTargets(page: {index: $index, size: $size}) {
          count
          rows {
            target { approvedSymbol id }
            score
            datatypeScores { id score }
          }
        }
      }
    }
    """
    rows: list[dict[str, Any]] = []
    idx = 0
    total = None
    sess = requests.Session()
    while True:
        resp = sess.post(
            OT_URL,
            json={"query": query, "variables": {"efoId": efo_id, "index": idx, "size": page_size}},
            timeout=30,
        )
        resp.raise_for_status()
        disease = (resp.json().get("data") or {}).get("disease")
        if not disease:
            break
        assoc = disease["associatedTargets"]
        if total is None:
            total = int(assoc["count"])
        batch = assoc["rows"]
        if not batch:
            break
        for r in batch:
            dt = {d["id"]: float(d["score"]) for d in r.get("datatypeScores", [])}
            g_score = dt.get("genetic_association", 0.0)
            if g_score >= min_genetic_score:
                rows.append(
                    {
                        "efo_id": efo_id,
                        "disease_name": disease["name"],
                        "gene": str(r["target"]["approvedSymbol"]).upper(),
                        "ensembl_id": r["target"]["id"],
                        "overall_score": float(r["score"]),
                        "genetic_association": g_score,
                    }
                )
        idx += 1
        if idx * page_size >= total or idx >= 15:
            break
    return pd.DataFrame(rows)


def fetch_gtex_v10_kidney_cortex_egenes(qval_cutoff: float = 0.05) -> pd.DataFrame:
    """Fetch all significant GTEx v10 Kidney_Cortex cis-eQTL eGenes via GTEx v2 API."""
    rows: list[dict[str, Any]] = []
    page = 0
    page_size = 500
    sess = requests.Session()
    while True:
        r = sess.get(
            GTEX_EGENE_URL,
            params={
                "tissueSiteDetailId": "Kidney_Cortex",
                "datasetId": "gtex_v10",
                "page": page,
                "itemsPerPage": page_size,
            },
            timeout=30,
        )
        r.raise_for_status()
        payload = r.json()
        data = payload.get("data", [])
        if not data:
            break
        for d in data:
            qv = float(d.get("qValue", 1.0))
            if qv <= qval_cutoff:
                rows.append(
                    {
                        "gene": str(d.get("geneSymbol", "")).upper(),
                        "gencode_id": d.get("gencodeId"),
                        "qvalue": qv,
                        "pvalue": float(d.get("pValue", 1.0)),
                        "log2_afc": float(d.get("log2AllelicFoldChange", 0.0)),
                    }
                )
        pinfo = payload.get("paging_info") or {}
        if page + 1 >= int(pinfo.get("numberOfPages", 0)):
            break
        page += 1
    return pd.DataFrame(rows).drop_duplicates(subset=["gene"]).reset_index(drop=True)


def main() -> None:
    cfg = load_config()
    proc_dir = resolve_path(cfg, "data_processed")
    pred_dir = resolve_path(cfg, "predictions_dir")
    res_dir = resolve_path(cfg, "results_dir")

    deg = pd.read_csv(proc_dir / "kpmp_donor_level_aki_deg.csv")
    bg_genes = set(deg["gene"].astype(str).str.upper())
    bg_size = len(bg_genes)
    sig_deg = deg[deg["fdr"] < 0.05]
    aki_up = set(sig_deg[sig_deg["aki_minus_healthy_delta"] > 0]["gene"].str.upper())
    aki_dn = set(sig_deg[sig_deg["aki_minus_healthy_delta"] < 0]["gene"].str.upper())

    print("Fetching Open Targets 26.9 human kidney genetic associations...")
    ot_egfr = fetch_opentargets_genetic_targets("OBA_0003747", min_genetic_score=0.10)
    ot_ckd = fetch_opentargets_genetic_targets("MONDO_0005300", min_genetic_score=0.10)
    ot_aki = fetch_opentargets_genetic_targets("MONDO_0002492", min_genetic_score=0.05)

    egfr_all = set(ot_egfr["gene"]) & bg_genes
    egfr_hi = set(ot_egfr[ot_egfr["genetic_association"] >= 0.50]["gene"]) & bg_genes
    ckd_all = set(ot_ckd["gene"]) & bg_genes
    aki_gen = set(ot_aki["gene"]) & bg_genes

    print("Fetching GTEx v10 Kidney_Cortex cis-eQTL eGenes...")
    gtex_df = fetch_gtex_v10_kidney_cortex_egenes(qval_cutoff=0.05)
    gtex_kc = set(gtex_df["gene"]) & bg_genes

    # High-confidence kidney causal set: eGFR/CKD genetic loci that are ALSO GTEx v10 Kidney_Cortex eGenes!
    kidney_gwas_eqtl = (egfr_all | ckd_all) & gtex_kc
    print(
        f"Genetic reference sets (intersected w/ {bg_size:,} KPMP protein-coding genes):\n"
        f"  Open Targets eGFR (gen>=0.10): {len(egfr_all):,} | High-conf eGFR (gen>=0.50): {len(egfr_hi):,}\n"
        f"  Open Targets CKD  (gen>=0.10): {len(ckd_all):,} | Open Targets AKI (gen>=0.05): {len(aki_gen):,}\n"
        f"  GTEx v10 Kidney_Cortex eGenes: {len(gtex_kc):,} | GWAS x Kidney_Cortex eGene colocalized: {len(kidney_gwas_eqtl):,}"
    )

    # Save reference tables for full reproducibility
    pd.concat([ot_egfr, ot_ckd, ot_aki], ignore_index=True).to_csv(proc_dir / "opentargets_26_9_kidney_genetics.csv", index=False)
    gtex_df.to_csv(proc_dir / "gtex_v10_kidney_cortex_egenes.csv", index=False)

    # Load Exp B2 10-donor predictions & find reproducibly RESCUED genes per drug (>=3/10 AKI donors in the healthy direction!)
    b2_rows = [
        json.loads(l)
        for l in (pred_dir / "expB2_B3_10donor_and_tumor_verification_preds.jsonl").open("r", encoding="utf-8")
        if l.strip()
    ]
    b2_rows = [r for r in b2_rows if r["phase"] == "expB2_10donor_aki_verification"]

    # Map genetic scores for annotation
    egfr_score_map = dict(zip(ot_egfr["gene"], ot_egfr["genetic_association"]))
    ckd_score_map = dict(zip(ot_ckd["gene"], ot_ckd["genetic_association"]))
    gtex_q_map = dict(zip(gtex_df["gene"], gtex_df["qvalue"]))

    enrich_rows = []
    rescued_gene_details = []

    by_drug: dict[str, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in b2_rows:
        by_drug[r["candidate_drug"]].append(r)

    target_drugs = ["VORINOSTAT", "BICALUTAMIDE", "TELMISARTAN", "BARICITINIB", "FENOFIBRATE", "PANTOPRAZOLE"]
    print("\n=== HYPERGEOMETRIC HUMAN GENETIC ENRICHMENT OF 10-DONOR CONSENSUS RESCUED AKI GENES ===")
    for drug in target_drugs:
        drows = by_drug[drug]
        rescue_counts = collections.Counter()
        rescue_dir: dict[str, str] = {}
        for r in drows:
            for g in set(r["down_genes"]) & aki_up:
                rescue_counts[g] += 1
                rescue_dir[g] = "AKI_UP_SUPPRESSED"
            for g in set(r["up_genes"]) & aki_dn:
                rescue_counts[g] += 1
                rescue_dir[g] = "AKI_DN_RESTORED"

        # Consensus rescued genes: rescued in >= 3 out of 10 independent human AKI kidneys
        cons_rescued = {g for g, c in rescue_counts.items() if c >= 3}

        for ref_name, ref_set in [
            ("OT_eGFR_GWAS", egfr_all),
            ("OT_eGFR_HighConf", egfr_hi),
            ("OT_CKD_GWAS", ckd_all),
            ("GTEx_v10_KidneyCortex_eGene", gtex_kc),
            ("GWAS_x_KidneyCortex_eGene", kidney_gwas_eqtl),
        ]:
            ov = hypergeometric_gene_overlap(cons_rescued, ref_set, background_size=bg_size)
            enrich_rows.append(
                {
                    "drug": drug,
                    "n_consensus_rescued_3of10": len(cons_rescued),
                    "genetic_set": ref_name,
                    "n_overlap": int(ov["n_overlap"]),
                    "expected": round(float(ov["expected_overlap"]), 2),
                    "fold_enrichment": round(float(ov["fold_enrichment"]), 2),
                    "hypergeom_p": float(ov["hypergeom_p"]),
                    "top_overlapping_genes": ",".join(
                        sorted(
                            ov["overlapping_genes"],
                            key=lambda g: (rescue_counts[g], egfr_score_map.get(g, 0.0)),
                            reverse=True,
                        )[:12]
                    ),
                }
            )

        # Save detailed gene-level table for top genetically anchored rescued genes
        for g in sorted(cons_rescued, key=lambda x: rescue_counts[x], reverse=True):
            if g in egfr_all or g in ckd_all or g in gtex_kc:
                rescued_gene_details.append(
                    {
                        "drug": drug,
                        "gene": g,
                        "n_aki_donors_rescued": rescue_counts[g],
                        "rescue_direction": rescue_dir[g],
                        "ot_egfr_gen_score": round(egfr_score_map.get(g, 0.0), 3),
                        "ot_ckd_gen_score": round(ckd_score_map.get(g, 0.0), 3),
                        "gtex_v10_kc_qval": gtex_q_map.get(g, np.nan),
                        "is_gwas_eqtl_coloc": g in kidney_gwas_eqtl,
                    }
                )

    enr_df = pd.DataFrame(enrich_rows)
    enr_df.to_csv(res_dir / "human_genetic_enrichment_10donor.csv", index=False)
    det_df = pd.DataFrame(rescued_gene_details).sort_values(
        by=["drug", "is_gwas_eqtl_coloc", "n_aki_donors_rescued", "ot_egfr_gen_score"],
        ascending=[True, False, False, False],
    )
    det_df.to_csv(res_dir / "genetically_anchored_rescued_genes.csv", index=False)

    print(enr_df[["drug", "n_consensus_rescued_3of10", "genetic_set", "n_overlap", "expected", "fold_enrichment", "hypergeom_p", "top_overlapping_genes"]].to_string(index=False))


if __name__ == "__main__":
    main()
