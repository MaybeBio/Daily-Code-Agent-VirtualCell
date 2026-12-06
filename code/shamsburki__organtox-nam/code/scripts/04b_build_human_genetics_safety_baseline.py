"""Step 4b: Human Germline Genetics Organ-Safety NAM Baseline (ChEMBL Targets x Open Targets 26.9).

Maps each organic FDA drug in OrganTox-NAM v1.0 to its curated ChEMBL mechanism-of-action human
gene targets, then scores each drug's germline human genetic safety liability across all 5 organs
using Open Targets Platform v26.9 genetic_association scores (pure human GWAS + Mendelian genetics).
"""

from __future__ import annotations

import json
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
import requests
from sklearn.metrics import roc_auc_score

OX_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = OX_ROOT / "data" / "raw"
PROC_DIR = OX_ROOT / "data" / "processed"
RES_DIR = OX_ROOT / "results"

OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"
HEADERS = {"User-Agent": "Mozilla/5.0"}

# Authoritative Open Targets 26.9 organ-safety germline genetic endpoints (pure genetic_association)
ORGAN_OT_TRAITS: dict[str, list[str]] = {
    "liver": ["EFO_0004732", "EFO_0004533", "MONDO_0005155"],   # ALT measurement, AST/liver enzymes, liver cirrhosis
    "heart": ["EFO_0004682", "MONDO_0004994", "MONDO_0005252"], # QT interval, cardiomyopathy, heart failure
    "kidney": ["OBA_0003747", "MONDO_0005300"],                 # eGFR, CKD
    "marrow": ["EFO_0004833", "EFO_0004509", "EFO_0004308"],    # neutrophil count, hemoglobin, WBC count
    "brain": ["MONDO_0005027", "EFO_0005774"],                  # epilepsy, neuro/cognitive traits
}


def fetch_ot_trait_genes(efo_id: str, min_score: float = 0.05) -> dict[str, float]:
    query = """
    query DiseaseTargets($efoId: String!, $index: Int!, $size: Int!) {
      disease(efoId: $efoId) {
        id
        name
        associatedTargets(page: {index: $index, size: $size}) {
          count
          rows {
            target { approvedSymbol }
            datatypeScores { id score }
          }
        }
      }
    }
    """
    scores: dict[str, float] = {}
    sess = requests.Session()
    idx = 0
    while idx < 12:
        resp = sess.post(OT_URL, json={"query": query, "variables": {"efoId": efo_id, "index": idx, "size": 500}}, timeout=30)
        if resp.status_code != 200:
            break
        disease = (resp.json().get("data") or {}).get("disease")
        if not disease:
            break
        assoc = disease["associatedTargets"]
        batch = assoc["rows"]
        if not batch:
            break
        for r in batch:
            dt = {d["id"]: float(d["score"]) for d in r.get("datatypeScores", [])}
            gs = dt.get("genetic_association", 0.0)
            if gs >= min_score:
                sym = str(r["target"]["approvedSymbol"]).upper()
                scores[sym] = max(scores.get(sym, 0.0), gs)
        idx += 1
        if idx * 500 >= int(assoc["count"]):
            break
    return scores


def fetch_chembl_drug_targets(chembl_ids: list[str]) -> dict[str, list[str]]:
    """Fetch primary human gene symbols for each ChEMBL drug via mechanism + target endpoints."""
    cache = RAW_DIR / "chembl_drug_to_human_targets.json"
    if cache.exists():
        return json.loads(cache.read_text())

    sess = requests.Session()
    drug_to_tids: dict[str, set[str]] = {}
    unique_ids = sorted(set(chembl_ids))
    print(f"Fetching ChEMBL mechanisms for {len(unique_ids):,} drugs...", flush=True)
    for i in range(0, len(unique_ids), 80):
        batch = unique_ids[i : i + 80]
        url = f"https://www.ebi.ac.uk/chembl/api/data/mechanism.json?molecule_chembl_id__in={','.join(batch)}&limit=1000"
        try:
            r = sess.get(url, headers=HEADERS, timeout=25)
            if r.status_code == 200:
                for m in r.json().get("mechanisms", []):
                    cid = m.get("molecule_chembl_id")
                    tid = m.get("target_chembl_id")
                    if cid and tid:
                        drug_to_tids.setdefault(cid, set()).add(tid)
        except Exception:
            pass

    all_tids = sorted({tid for s in drug_to_tids.values() for tid in s})
    print(f"Resolving {len(all_tids):,} unique ChEMBL target IDs to HGNC gene symbols...", flush=True)
    tid_to_genes: dict[str, set[str]] = {}
    for i in range(0, len(all_tids), 80):
        batch = all_tids[i : i + 80]
        url = f"https://www.ebi.ac.uk/chembl/api/data/target.json?target_chembl_id__in={','.join(batch)}&limit=200"
        try:
            r = sess.get(url, headers=HEADERS, timeout=25)
            if r.status_code == 200:
                for t in r.json().get("targets", []):
                    tid = t.get("target_chembl_id")
                    if t.get("organism") != "Homo sapiens":
                        continue
                    syms = set()
                    for comp in t.get("target_components", []):
                        for syn in comp.get("target_component_synonyms", []):
                            if syn.get("syn_type") == "GENE_SYMBOL" and syn.get("component_synonym"):
                                syms.add(str(syn["component_synonym"]).upper())
                    if tid and syms:
                        tid_to_genes[tid] = syms
        except Exception:
            pass

    out = {
        cid: sorted({g for tid in tids for g in tid_to_genes.get(tid, set())})
        for cid, tids in drug_to_tids.items()
    }
    cache.write_text(json.dumps(out), encoding="utf-8")
    return out


def main() -> None:
    df = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    df_org = df[df["is_organic_small_mol"]].reset_index(drop=True)

    ot_cache = RAW_DIR / "opentargets_5organ_genetics.json"
    if ot_cache.exists():
        organ_gene_scores = json.loads(ot_cache.read_text())
    else:
        organ_gene_scores: dict[str, dict[str, float]] = {}
        for organ, traits in ORGAN_OT_TRAITS.items():
            merged: dict[str, float] = {}
            for tid in traits:
                sc = fetch_ot_trait_genes(tid, min_score=0.05)
                print(f"  Open Targets {organ:7s} | {tid}: {len(sc):,} genetic targets", flush=True)
                for g, v in sc.items():
                    merged[g] = max(merged.get(g, 0.0), v)
            organ_gene_scores[organ] = merged
        ot_cache.write_text(json.dumps(organ_gene_scores), encoding="utf-8")

    drug_targets = fetch_chembl_drug_targets(df_org["chembl_id"].astype(str).tolist())

    rows = []
    for r in df_org.itertuples(index=False):
        tgenes = drug_targets.get(str(r.chembl_id), [])
        rec: dict[str, Any] = {
            "inchikey14": r.inchikey14,
            "chembl_id": r.chembl_id,
            "n_human_targets": len(tgenes),
            "human_targets": ";".join(tgenes[:10]),
        }
        for organ, gmap in organ_gene_scores.items():
            vals = [gmap.get(g, 0.0) for g in tgenes]
            rec[f"gen_max_{organ}"] = round(max(vals), 4) if vals else 0.0
            rec[f"gen_sum_{organ}"] = round(sum(vals), 4) if vals else 0.0
            rec[f"gen_hit_{organ}"] = int(any(v >= 0.20 for v in vals))
        rows.append(rec)

    gen_df = pd.DataFrame(rows)
    gen_df.to_csv(PROC_DIR / "organtox_human_genetics_features.csv", index=False)

    merged = df_org.merge(gen_df, on=["inchikey14", "chembl_id"], how="left")
    print(f"\nDrugs mapped to >=1 human ChEMBL MOA target: {(merged['n_human_targets'] > 0).sum():,} / {len(merged):,}")
    print("\n=== HUMAN GERMLINE GENETICS-ONLY BASELINE AUROC (ZERO-SHOT TARGET-ORGAN LIABILITY) ===")
    ep_map = [
        ("label_liver_dili", "gen_max_liver"),
        ("label_heart_dict", "gen_max_heart"),
        ("label_heart_structural", "gen_max_heart"),
        ("label_heart_arrhythmia", "gen_max_heart"),
        ("label_kidney_nephro", "gen_max_kidney"),
        ("label_marrow_heme", "gen_max_marrow"),
        ("label_brain_neuro", "gen_max_brain"),
    ]
    for ep, gcol in ep_map:
        sub = merged[merged[ep].notna()]
        sub_t = sub[sub["n_human_targets"] > 0]
        auc_all = roc_auc_score(sub[ep], sub[gcol])
        auc_tgt = roc_auc_score(sub_t[ep], sub_t[gcol]) if len(sub_t) > 20 else np.nan
        print(f"  {ep:24s} | all drugs (n={len(sub):3d}) AUROC={auc_all:.4f} | target-mapped (n={len(sub_t):3d}) AUROC={auc_tgt:.4f}")


if __name__ == "__main__":
    main()
