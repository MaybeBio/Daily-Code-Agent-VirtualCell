"""Packet B — priors: genetics (B2), TWAS (B3), clinical (B4), tractability (B5), blacklist (B6).

Run from repo root:  python src/40_priors.py
Every external pull is cached to data/ on first success; re-runs read the cache.

NOTE: Open Targets now uses MONDO IDs. The packet's EFO IDs return null:
  Crohn's  EFO_0000384 -> MONDO_0005011
  IBD      EFO_0003767 -> MONDO_0005265
  UC       EFO_0000729 -> MONDO_0005101
"""
import argparse
import gzip
import json
import time
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
DATA, REF, SCORES = ROOT / "data", ROOT / "ref", ROOT / "scores"
SLIM = REF / "opentargets"  # committed slim extract -> --from-cache works offline
OT_URL = "https://api.platform.opentargets.org/api/v4/graphql"

DISEASES = {"CD": "MONDO_0005011", "IBD": "MONDO_0005265", "UC": "MONDO_0005101"}


def ot_query(query, variables, retries=4):
    for i in range(retries):
        try:
            r = requests.post(OT_URL, json={"query": query, "variables": variables}, timeout=120)
            r.raise_for_status()
            out = r.json()
            if "errors" in out:
                raise RuntimeError(out["errors"])
            return out["data"]
        except Exception as e:  # noqa: BLE001
            if i == retries - 1:
                raise
            print(f"  retry {i + 1}: {e}")
            time.sleep(2 * (i + 1))


def rank_normalise_nonzero(s):
    """Non-zero values -> rank/n_nonzero on (0,1]; zeros stay 0. Never mid-rank missing."""
    s = s.fillna(0).astype(float)
    out = pd.Series(0.0, index=s.index)
    nz = s > 0
    if nz.any():
        out[nz] = s[nz].rank(method="average") / nz.sum()
    return out


# ---------------------------------------------------------------- B2 genetics
# Plain index pagination is UNSTABLE on OT (score ties reshuffle between pages -> ~1% of
# rows duplicated and the same number silently missed). So we filter by target-ID batches
# (Bs) small enough that each batch fits in ONE page (max page size 3000).
ASSOC_Q = """
query($efo:String!, $bs:[String!]) {
  disease(efoId:$efo) {
    id name
    associatedTargets(enableIndirect:false, Bs:$bs, page:{index:0, size:3000}) {
      count
      rows { target { id approvedSymbol }
             datatypeScores { id score }
             datasourceScores { id score } }
    }
  }
}"""


def pull_associations(efo, ids, batch=2000):
    cache = DATA / f"opentargets_assoc_{efo}_bs.json"
    if cache.exists():
        return json.loads(cache.read_text())
    rows = []
    for i in range(0, len(ids), batch):
        at = ot_query(ASSOC_Q, {"efo": efo, "bs": ids[i:i + batch]})["disease"]["associatedTargets"]
        assert len(at["rows"]) == at["count"], f"{efo} batch {i}: page incomplete"
        rows += at["rows"]
    got = [r["target"]["id"] for r in rows]
    assert len(got) == len(set(got)), f"{efo}: duplicates"
    print(f"  {efo}: {len(rows)} associations within universe")
    cache.write_text(json.dumps(rows))
    return rows


def genetics_table(ids, from_cache=False):
    slim = SLIM / "genetics_slim.csv"
    if from_cache:
        long = pd.read_csv(slim)
    else:
        recs = []
        for tag, efo in DISEASES.items():
            for r in pull_associations(efo, ids):
                dt = {x["id"]: x["score"] for x in r["datatypeScores"]}
                ds = {x["id"]: x["score"] for x in r["datasourceScores"]}
                recs.append({"ensembl_id": r["target"]["id"], "symbol": r["target"]["approvedSymbol"],
                             "disease": tag, "efo": efo,
                             "gen": dt.get("genetic_association", 0.0),
                             "l2g": ds.get("gwas_credible_sets", 0.0)})
        long = pd.DataFrame(recs)
        SLIM.mkdir(parents=True, exist_ok=True)
        long.to_csv(slim, index=False)
    frames = []
    for tag in DISEASES:
        df = (long[long.disease == tag]
              .rename(columns={"gen": f"gen_{tag}", "l2g": f"l2g_{tag}"})
              [["ensembl_id", "symbol", f"gen_{tag}", f"l2g_{tag}"]])
        print(f"[{tag}] {len(df)} direct assoc, {(df[f'gen_{tag}'] > 0).sum()} with genetic evidence")
        frames.append(df)
    g = frames[0]
    for f in frames[1:]:
        g = g.merge(f, on=["ensembl_id", "symbol"], how="outer")
    cols = [f"{p}_{t}" for t in ("IBD", "CD", "UC") for p in ("gen", "l2g")]
    g[cols] = g[cols].fillna(0.0)
    return g


# ------------------------------------------------- B4/B5 target annotations
# Pass 1 (all protein-coding targets, batch 500): tractability, class, location,
#   drug rows with row-level stage + indications.
# Pass 2 (only targets with drugs, small batches): clinicalReports, giving the
#   per drug x indication stage.  Live schema: knownDrugs -> drugAndClinicalCandidates.
TARGET_Q = """
query($ids:[String!]!) {
  targets(ensemblIds:$ids) {
    id approvedSymbol
    tractability { label modality value }
    targetClass { label level }
    subcellularLocations { location }
    drugAndClinicalCandidates { count rows {
      maxClinicalStage drug { id name }
      diseases { disease { id name therapeuticAreas { id } } } } }
  }
}"""

REPORT_Q = """
query($ids:[String!]!) {
  targets(ensemblIds:$ids) {
    id
    drugAndClinicalCandidates { rows {
      drug { id }
      clinicalReports { clinicalStage diseases { disease { id name therapeuticAreas { id } } } } } }
  }
}"""

STAGE = {"APPROVAL": 4, "PHASE_4": 4, "WITHDRAWAL": 4, "PREAPPROVAL": 3,
         "PHASE_3": 3, "PHASE_2_3": 3, "PHASE_2": 2, "PHASE_1_2": 2,
         "PHASE_1": 1, "EARLY_PHASE_1": 0.5, "IND": 0, "UNKNOWN": 0, None: 0}
IBD_WORDS = ("crohn", "ulcerative colitis", "inflammatory bowel")
IMMUNE_TA = "EFO_0000540"


def batched_pull(query, ids, size, tag):
    out = []
    for i in range(0, len(ids), size):
        cache = DATA / f"ot_{tag}_{i // size:04d}.json"
        if cache.exists():
            out += json.loads(cache.read_text())
            continue
        d = ot_query(query, {"ids": ids[i:i + size]})["targets"]
        cache.write_text(json.dumps(d))
        out += d
        print(f"  {tag}: {min(i + size, len(ids))}/{len(ids)}")
    return out


def indication_weight(dis):
    if dis is None:
        return 0.4, False
    name = (dis.get("name") or "").lower()
    if any(w in name for w in IBD_WORDS):
        return 1.0, True
    tas = {t["id"] for t in dis.get("therapeuticAreas") or []}
    return (0.7 if IMMUNE_TA in tas else 0.4), False


def build_slim_targets(p1, p2):
    """Raw OT target JSON (~240 MB) -> slim dict keeping only what scoring uses (few MB).
    targets: {id: {tract:[[modality,label]] (true only), classes:[], locs:[],
                   stages:[stage strings: row-level + reports with unmapped disease],
                   pairs:[[stage, disease_id]] (deduped)}}
    diseases: {disease_id: [name, [therapeutic area ids]]}"""
    targets, diseases = {}, {}
    for t in p1:
        stages = {row["maxClinicalStage"] for row in t["drugAndClinicalCandidates"]["rows"]}
        pairs = set()
        for row in (p2.get(t["id"]) or {"drugAndClinicalCandidates": {"rows": []}})["drugAndClinicalCandidates"]["rows"]:
            for rep in row["clinicalReports"]:
                for d in rep["diseases"]:
                    dis = d["disease"]
                    if dis is None:
                        stages.add(rep["clinicalStage"])
                        continue
                    pairs.add((rep["clinicalStage"], dis["id"]))
                    diseases[dis["id"]] = [dis.get("name") or "",
                                           [x["id"] for x in dis.get("therapeuticAreas") or []]]
        targets[t["id"]] = {
            "tract": sorted([x["modality"], x["label"]] for x in t["tractability"] if x["value"]),
            "classes": [c["label"] for c in t["targetClass"]],
            "locs": [x["location"] or "" for x in t["subcellularLocations"]],
            "stages": sorted(s for s in stages if s is not None),
            "pairs": sorted([s, d] for s, d in pairs if s is not None),
        }
    return {"targets": targets, "diseases": diseases}


def load_or_build_slim(universe, from_cache):
    f = SLIM / "targets_slim.json.gz"
    if from_cache:
        return json.loads(gzip.decompress(f.read_bytes()))
    ids = universe["ensembl_id"].tolist()
    p1 = batched_pull(TARGET_Q, ids, 500, "targets")
    drugged = [t["id"] for t in p1 if t["drugAndClinicalCandidates"]["count"] > 0]
    print(f"[clinical] {len(drugged)} targets with drugs/candidates")
    p2 = {t["id"]: t for t in batched_pull(REPORT_Q, drugged, 10, "reports")}
    slim = build_slim_targets(p1, p2)
    SLIM.mkdir(parents=True, exist_ok=True)
    f.write_bytes(gzip.compress(json.dumps(slim, sort_keys=True).encode(), mtime=0))
    return slim


def clinical_and_tract(universe, from_cache=False):
    slim = load_or_build_slim(universe, from_cache)
    D = slim["diseases"]

    recs = []
    for tid, t in slim["targets"].items():
        # ---- clinical: (stage, weight) per drug x indication pair
        all_stages = [STAGE.get(s, 0) for s in t["stages"]] + [STAGE.get(s, 0) for s, _ in t["pairs"]]
        max_phase = max(all_stages, default=0)
        clin_ibd, score = 0, 0.0
        for s, did in t["pairs"]:
            st = STAGE.get(s, 0)
            name, tas = D[did]
            w, is_ibd = indication_weight({"name": name, "therapeuticAreas": [{"id": x} for x in tas]})
            if is_ibd and st > 0:
                clin_ibd = 1
            score = max(score, st / 4 * w)

        # ---- tractability
        tract = t["tract"]
        ab = any(m == "AB" for m, _ in tract)
        classes = " | ".join(c.lower() for c in t["classes"])
        loc_list = [l.lower().strip() for l in t["locs"]]
        locs = " | ".join(loc_list)
        # UniProt's generic "Membrane ; Single-pass ..." counts as surface membrane (OSMR case);
        # organelle membranes ("nuclear membrane", "golgi ... membrane") don't start with "membrane".
        # Antibody-reachable surface protein needs (a) a plasma/generic membrane location that is
        # not purely peripheral-cytoplasmic, and (b) evidence of a TM helix / signal peptide
        # (OT AB label "UniProt SigP or TMHMM") or an explicit pass/GPI topology. Without (b),
        # cytoplasmic adaptors annotated "cell membrane" (LPP, SNX20, ERRFI1, CYLD) got 1.0.
        mem = [l for l in loc_list if "cell membrane" in l or "plasma membrane" in l
               or l.startswith("membrane")]
        mem = [l for l in mem if not ("peripheral" in l and "cytoplasmic side" in l)]
        topo = any(k in l for l in mem for k in ("single-pass", "multi-pass", "gpi-anchor", "gpi-like"))
        sigp_tm = any(m == "AB" and lab == "UniProt SigP or TMHMM" for m, lab in tract)
        surface = bool(mem) and (topo or sigp_tm)
        if not tract:
            tc = "none"
        elif any(k in classes for k in RE_CLASSES) or (surface and ab):
            tc = "receptor_enzyme"
        elif "secreted" in locs or "extracellular" in locs or "secreted" in classes:
            tc = "secreted"
        else:
            tc = "other"
        recs.append({"ensembl_id": tid, "clin_max_phase": max_phase, "clin_ibd": clin_ibd,
                     "score_clinical": round(score, 6), "tract_class": tc,
                     "tract_multiplier": TRACT_MULT[tc], "_classes": classes})
    return pd.DataFrame(recs)


RE_CLASSES = ("enzyme", "kinase", "protease", "membrane receptor", "gpcr", "ion channel",
              "transporter", "nuclear receptor")
TRACT_MULT = {"receptor_enzyme": 1.0, "secreted": 0.8, "other": 0.5, "none": 0.0}


# ---------------------------------------------------------------- B3 TWAS
def twas_ids():
    f = REF / "twas_devall2022.csv"
    if not f.exists():
        print("[twas] ref/twas_devall2022.csv missing -> twas_hit = 0 for all genes")
        return set()
    t = pd.read_csv(f)
    return set(t.ensembl_id.dropna())


# ---------------------------------------------------------------- B7 assemble
def assert_join(left, right, key="ensembl_id", min_rate=0.9, name=""):
    rate = left[key].isin(right[key]).mean()
    print(f"[join {name}] {rate:.1%} of left keys matched")
    assert rate >= min_rate, f"join {name} matched only {rate:.1%} — check gene IDs"


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--from-cache", action="store_true",
                    help="rebuild offline from ref/opentargets/ (no API, no data/ needed)")
    args = ap.parse_args()
    universe = pd.read_csv(REF / "ot_targets.csv")[["ensembl_id", "symbol"]]
    gen = genetics_table(universe.ensembl_id.tolist(), args.from_cache)
    ct = clinical_and_tract(universe, args.from_cache)

    # genes with genetic evidence must land in the protein-coding universe
    assert_join(gen[(gen.gen_CD > 0) | (gen.gen_IBD > 0)], universe, name="genetics->universe", min_rate=0.85)
    assert_join(universe, ct, name="universe->targets", min_rate=0.99)

    df = universe.merge(gen.drop(columns="symbol"), on="ensembl_id", how="left")
    df = df.merge(ct.drop(columns="_classes"), on="ensembl_id", how="left")
    num = ["gen_IBD", "gen_CD", "gen_UC", "l2g_IBD", "l2g_CD", "l2g_UC",
           "clin_max_phase", "clin_ibd", "score_clinical"]
    df[num] = df[num].fillna(0)
    df["tract_class"] = df.tract_class.fillna("none")
    df["tract_multiplier"] = df.tract_class.map(TRACT_MULT)

    tw = twas_ids()
    df["twas_hit"] = df.ensembl_id.isin(tw).astype(int)
    raw = 0.7 * df.gen_CD + 0.3 * df.gen_IBD
    raw = raw.where(df.twas_hit == 0, raw.clip(lower=0.5))
    df["genetic_raw"] = raw
    df["score_genetic"] = rank_normalise_nonzero(raw).round(6)
    # Manual clinical overrides for OT linking gaps (ref/clinical_overrides.csv, each cited).
    # Only ever RAISES evidence: max(existing, override); IBD indication -> weight 1.0.
    ov = pd.read_csv(REF / "clinical_overrides.csv")
    for r in ov.itertuples():
        m = df.ensembl_id == r.ensembl_id
        assert m.sum() == 1 and df.loc[m, "symbol"].item() == r.symbol, f"override {r.symbol}: ID mismatch"
        before = df.loc[m, ["clin_max_phase", "clin_ibd", "score_clinical"]].values[0].tolist()
        df.loc[m, "clin_max_phase"] = max(before[0], r.clin_max_phase)
        df.loc[m, "clin_ibd"] = max(before[1], r.clin_ibd)
        df.loc[m, "score_clinical"] = max(before[2], r.clin_max_phase / 4 * (1.0 if r.clin_ibd else 0.4))
        after = df.loc[m, ["clin_max_phase", "clin_ibd", "score_clinical"]].values[0].tolist()
        print(f"[override] {r.symbol}: (phase, ibd, score) {before} -> {after}  [{r.drug}]")
    df["clin_ibd"] = df.clin_ibd.astype(int)

    cols =["ensembl_id", "symbol", "gen_IBD", "gen_CD", "gen_UC", "l2g_IBD", "l2g_CD", "l2g_UC",
            "twas_hit", "score_genetic", "clin_max_phase", "clin_ibd", "score_clinical",
            "tract_class", "tract_multiplier"]
    SCORES.mkdir(exist_ok=True)
    df[cols].to_csv(SCORES / "scores_priors.csv", index=False)

    print(df.tract_class.value_counts().to_string())
    print(f"genetic>0: {(df.score_genetic > 0).sum()}  clinical>0: {(df.score_clinical > 0).sum()}  "
          f"clin_ibd: {df.clin_ibd.sum()}  twas: {df.twas_hit.sum()}")
    known = ["TNF", "TNFSF15", "ITGA4", "ITGB7", "IL23A", "IL12B", "JAK1", "JAK2", "JAK3",
             "S1PR1", "IL6ST", "OSMR", "IL11", "IL7R"]
    print(df[df.symbol.isin(known)][["symbol", "score_genetic", "clin_max_phase", "clin_ibd",
                                     "score_clinical", "tract_class"]].to_string(index=False))
    df["prior_eye"] = (0.3 * df.score_genetic + 0.2 * df.score_clinical) * df.tract_multiplier
    print("\nTop 25 by priors only (eye check):")
    print(df.nlargest(25, "prior_eye")[["symbol", "score_genetic", "score_clinical", "tract_class"]].to_string(index=False))
