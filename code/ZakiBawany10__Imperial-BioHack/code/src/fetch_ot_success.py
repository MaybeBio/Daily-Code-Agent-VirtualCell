"""Fetch Open Targets fields for the drugability v2 score (cached, run once; ~2 min).

Writes (both small, committed so the score rebuilds offline):
  ref/opentargets/prioritisation.csv  one row per target: OT target-prioritisation factors
      (geneEssentiality, hasSafetyEvent, mouseKOScore, geneticConstraint, isCancerDriverGene,
      hasHighQualityChemicalProbes, maxClinicalTrialPhase, ...) + isEssential (DepMap core essential).
  ref/opentargets/eval_associations.csv  CD / UC / IBD association scores by datatype.
      EVALUATION ONLY (proxy for the hidden list). Never used for scoring.
"""
from __future__ import annotations

import time
from pathlib import Path

import pandas as pd
import requests

URL = "https://api.platform.opentargets.org/api/v4/graphql"
OUT = Path("ref/opentargets")
DISEASES = {"CD": "MONDO_0005011", "UC": "MONDO_0005101", "IBD": "MONDO_0005265"}


def q(query: str, variables: dict, retries: int = 4) -> dict:
    for i in range(retries):
        try:
            r = requests.post(URL, json={"query": query, "variables": variables}, timeout=180)
            r.raise_for_status()
            j = r.json()
            if "errors" in j:
                raise RuntimeError(j["errors"])
            return j["data"]
        except Exception as e:  # noqa: BLE001
            print("  retry", i, e)
            time.sleep(3 * (i + 1))
    raise RuntimeError("OT query failed")


PRIO_Q = """query($ids:[String!]!){ targets(ensemblIds:$ids){ id approvedSymbol isEssential
  prioritisation { items { key value } } } }"""

ASSOC_Q = """query($efo:String!,$i:Int!){ disease(efoId:$efo){ associatedTargets(page:{index:$i,size:3000}){
  count rows{ score target{ id approvedSymbol } datatypeScores{ id score } } } } }"""


def prioritisation(ids: list[str]) -> pd.DataFrame:
    rows = []
    for i in range(0, len(ids), 500):
        for t in q(PRIO_Q, {"ids": ids[i:i + 500]})["targets"]:
            rec = {"ensembl_id": t["id"], "symbol": t["approvedSymbol"], "isEssential": t["isEssential"]}
            for it in (t.get("prioritisation") or {}).get("items") or []:
                rec[it["key"]] = it["value"]
            rows.append(rec)
        print(f"  prioritisation {min(i + 500, len(ids))}/{len(ids)}")
    return pd.DataFrame(rows)


def associations() -> pd.DataFrame:
    rows = []
    for tag, efo in DISEASES.items():
        i = 0
        while True:
            d = q(ASSOC_Q, {"efo": efo, "i": i})["disease"]["associatedTargets"]
            for r in d["rows"]:
                rec = {"disease": tag, "ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                       "overall": r["score"]}
                rec.update({f"dt_{x['id']}": x["score"] for x in r["datatypeScores"]})
                rows.append(rec)
            i += 1
            if i * 3000 >= d["count"]:
                break
        print(f"  associations {tag}: {d['count']}")
    return pd.DataFrame(rows)


if __name__ == "__main__":
    ids = pd.read_csv("scores/scores_priors.csv", usecols=["ensembl_id"]).ensembl_id.tolist()
    if not (OUT / "prioritisation.csv").exists():
        prioritisation(ids).to_csv(OUT / "prioritisation.csv", index=False)
    associations().to_csv(OUT / "eval_associations.csv", index=False)
    print("done")
