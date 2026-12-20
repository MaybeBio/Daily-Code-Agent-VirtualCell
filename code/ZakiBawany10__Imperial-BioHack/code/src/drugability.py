"""Drugability v2: "can it be drugged" x "should it be drugged", as a drop-in for tract_multiplier.

Standalone and non-invasive: reads existing files, writes only to out/drugability/. Does NOT edit
merge.py or scores/. Run from the repo root:

    .venv/Scripts/python.exe src/drugability.py                       # recommended settings
    .venv/Scripts/python.exe src/drugability.py --direction all       # also demote genetics-backed flags
    .venv/Scripts/python.exe src/drugability.py --floor 0.4           # strong (acts as a filter, see doc)
    .venv/Scripts/python.exe src/drugability_eval.py                  # sweep + proxy-hit evaluation

Per gene:
  tier       CAN it be drugged: best of four routes from Open Targets tractability (small molecule,
             antibody, other clinical modality, PROTAC) + protein-family prior for pocket routes
             (unchanged from v1).
  safety     SHOULD it be drugged, systematic part: DepMap core-essential (Open Targets isEssential)
             -> excluded, unless a drug against it reached phase >= 3 in an immune-mediated disease
             (score_clinical > 0.5): DHFR/methotrexate and IMPDH2/mycophenolate have shown a therapeutic
             window in chronic inflammation; proteasome or polymerase subunits with oncology-only drugs
             have not. Replaces v1's hand-written housekeeping regex.
  direction  SHOULD it be drugged, curated part: Avani's ref/direction_flags.csv (hand-check of the B
             top 100, one reason per gene). Default mode 'artefact' applies a flag only where the
             gene has NO human genetic evidence (score_genetic == 0), i.e. its only support is a
             clinical record we judge spurious (co-medication in an IBD trial: PPIs, SGLT2, IMiD
             machinery...). Flagged genes WITH genetics (GPR65, PTPN2, IL2RA, CYLD...) stay in and get
             an intended-modality note: a target can be agonised or restored, not only inhibited.
             Flagged genes lose anchor status (variant B) and get x DIRECTION_FACTOR.

    drug_score      = tier                                  in [0, 1]
    drug_multiplier = floor + (1 - floor) * drug_score      no tractability / essential-undrugged -> 0
    final           = weighted evidence * drug_multiplier * soft_downweight * direction_factor

drug_multiplier REPLACES tract_multiplier (stacking both double-penalises the same thing).
OT safety-event and cancer-driver flags were tested and deliberately NOT used: they hit TNF, JAK1,
JAK2, IL6ST (core validated IBD targets). P2Rank was not used: see docs/drugability_weighting.md.
"""
from __future__ import annotations

import argparse
import contextlib
import gzip
import io
import json
import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import merge  # noqa: E402  (reuses build_ranking so the baseline is exactly the current pipeline)

SLIM = Path("ref/opentargets/targets_slim.json.gz")
PRIO = Path("ref/opentargets/prioritisation.csv")      # from src/fetch_ot_success.py
FLAGS = Path("ref/direction_flags.csv")                # Avani, A5
OUT = Path("out/drugability")

SM_TIER = {"Approved Drug": 1.0, "Advanced Clinical": 0.95, "Phase 1 Clinical": 0.80,
           "High-Quality Ligand": 0.80, "High-Quality Pocket": 0.70, "Structure with Ligand": 0.65,
           "Med-Quality Pocket": 0.55, "Druggable Family": 0.50}
AB_CLIN = {"Approved Drug": 1.0, "Advanced Clinical": 0.95, "Phase 1 Clinical": 0.80}
OC_TIER = {"Approved Drug": 0.90, "Advanced Clinical": 0.85, "Phase 1 Clinical": 0.70}
PR_TIER = {"Advanced Clinical": 0.85, "Phase 1 Clinical": 0.70, "Small Molecule Binder": 0.45,
           "Literature": 0.35}
PR_WEAK = 0.20          # ubiquitination / half-life labels alone: 11k genes carry them, i.e. noise
AB_SURFACE_HIGH = 0.80  # TM/signal peptide + high-confidence membrane location
AB_SURFACE = 0.60       # surface-annotated, lower confidence
AB_SECRETED = 0.70      # soluble ligand: antibodies work well (TNF, IL-23, IL-12/23)
MULTI_ROUTE_BONUS = 0.05  # per extra independent route scoring >= 0.5, tier capped at 1.0
ESSENTIAL_KEEP_CLIN = 0.5  # essential gene kept only if score_clinical > this: phase >= 3 in an immune-mediated
                           # disease (0.7 x stage/4) or IBD (1.0 x stage/4). Oncology-only drugs (proteasome,
                           # polymerases: 0.4 x stage/4) do not show a therapeutic window for a chronic disease.

CLASS_FACTORS = [
    (("gpcr", "g protein-coupled", "protein kinase", "kinase", "protease", "ion channel", "membrane receptor",
      "nuclear receptor", "phosphatase", "transporter", "secreted protein", "cytokine"), 1.00),
    (("hydrolase", "transferase", "oxidoreductase", "lyase", "isomerase", "ligase", "enzyme"), 0.90),
    (("epigenetic", "reader", "writer", "eraser"), 0.80),
    (("transcription factor",), 0.60),
]
CLASS_DEFAULT = 0.75    # unclassified / adaptors / scaffolds

DIRECTION_FACTOR = 0.5
# Which of Avani's concern categories count as "not a valid target" (vs "intervene the other way").
ARTEFACT_CATS = ("anchor artefact", "not a real target", "not a selective target")
# Flags we do not apply, with a reason (reviewed 28 Nov evening, Finn's agent):
FLAG_OVERRIDES = {
    "S1PR4": "etrasimod (approved, UC) is an S1P1/S1P4/S1P5 modulator: S1PR4 is a drug target, not a bystander",
    "PTGS1": "IBD clinical record comes from mesalazine (5-ASA), first-line in UC, which ChEMBL maps to COX",
    "PTGS2": "as PTGS1 (mesalazine)",
    "PPAT": "thiopurine metabolites inhibit PPAT: part of the mechanism of a standard CD therapy",
}
# Intended modality for genetics-backed flagged genes (kept in the list, annotated):
AGONIST_HINT = ("agonis", "stimulation", "low-dose", "protective")


# ----------------------------------------------------------------- tier (unchanged from v1)
def surface_flags(t: dict) -> tuple[bool, bool, bool]:
    """(surface, high_conf, secreted); same membrane logic as 40_priors.clinical_and_tract."""
    locs = [l.lower().strip() for l in t["locs"]]
    mem = [l for l in locs if "cell membrane" in l or "plasma membrane" in l or l.startswith("membrane")]
    mem = [l for l in mem if not ("peripheral" in l and "cytoplasmic side" in l)]
    topo = any(k in l for l in mem for k in ("single-pass", "multi-pass", "gpi-anchor", "gpi-like"))
    labels = {lab for m, lab in t["tract"] if m == "AB"}
    sigp = "UniProt SigP or TMHMM" in labels
    surface = bool(mem) and (topo or sigp)
    high = surface and sigp and bool(labels & {"GO CC high conf", "UniProt loc high conf"})
    joined = " | ".join(locs)
    secreted = ("secreted" in joined or "extracellular" in joined
                or "secreted protein" in " | ".join(c.lower() for c in t["classes"]))
    return surface, high, secreted


def route_scores(t: dict) -> dict[str, float]:
    sm = max([SM_TIER[l] for m, l in t["tract"] if m == "SM" and l in SM_TIER], default=0.0)
    oc = max([OC_TIER[l] for m, l in t["tract"] if m == "OC" and l in OC_TIER], default=0.0)
    pr = max([PR_TIER[l] for m, l in t["tract"] if m == "PR" and l in PR_TIER], default=0.0)
    if pr == 0 and any(m == "PR" for m, _ in t["tract"]):
        pr = PR_WEAK
    surface, high, secreted = surface_flags(t)
    ab = max([AB_CLIN[l] for m, l in t["tract"] if m == "AB" and l in AB_CLIN], default=0.0)
    if surface:
        ab = max(ab, AB_SURFACE_HIGH if high else AB_SURFACE)
    elif secreted and any(m == "AB" for m, _ in t["tract"]):
        ab = max(ab, AB_SECRETED)
    return {"small_molecule": sm, "antibody": ab, "other_clinical": oc, "protac": pr}


def class_factor(classes: list[str]) -> float:
    text = [c.lower() for c in classes]
    best = 0.0
    for keys, f in CLASS_FACTORS:
        if any(k in c for c in text for k in keys):
            best = max(best, f)
    return best or CLASS_DEFAULT


def score_gene(t: dict) -> dict:
    cf = class_factor(t["classes"])
    routes = route_scores(t)
    routes = {r: v * (cf if r in ("small_molecule", "protac") else 1.0) for r, v in routes.items()}
    best_route, tier = max(routes.items(), key=lambda kv: kv[1])
    extra = sum(1 for r, v in routes.items() if r != best_route and v >= 0.5)
    tier = min(1.0, tier + MULTI_ROUTE_BONUS * extra) if tier > 0 else 0.0
    return {"best_route": best_route if tier > 0 else "none", "n_routes": int(tier > 0) + extra,
            "tier": round(tier, 3), "class_factor": cf}


# ----------------------------------------------------------------- direction flags
def load_flags(mode: str, genetic: pd.Series) -> pd.DataFrame:
    """mode: off | artefact (default) | all. Returns ensembl_id, direction_factor, flag_status, note."""
    f = pd.read_csv(FLAGS, comment="#")
    f["category"] = f.concern.str.split(":").str[0].str.strip()
    f["has_genetics"] = f.ensembl_id.map(genetic).fillna(0) > 0
    f["artefact"] = f.category.isin(ARTEFACT_CATS)
    f["override"] = f.symbol.map(FLAG_OVERRIDES)
    if mode == "off":
        applied = pd.Series(False, index=f.index)
    elif mode == "all":
        applied = f.override.isna() & f.confidence.isin(["high", "medium"])
    else:  # artefact: "not a valid target" categories, and only where support is not human genetics
        applied = f.override.isna() & f.confidence.isin(["high", "medium"]) & ~f.has_genetics & f.artefact
    f["direction_factor"] = np.where(applied, DIRECTION_FACTOR, 1.0)
    agon = f.concern.str.lower().str.contains("|".join(AGONIST_HINT))
    f["flag_status"] = np.select(
        [applied, f.override.notna(), agon, f.has_genetics, f.confidence == "low"],
        ["applied", "overridden", "kept: intended modality agonist/restore", "kept: genetics",
         "kept: low confidence"],
        "kept: direction only (mode 'all' applies it)")
    f["flag_note"] = np.where(f.override.notna(), "override: " + f.override.fillna(""), f.concern)
    return f[["ensembl_id", "direction_factor", "flag_status", "flag_note"]]


# ----------------------------------------------------------------- build
def build_scores(floor: float, direction: str = "artefact", essential: bool = True) -> pd.DataFrame:
    targets = json.loads(gzip.decompress(SLIM.read_bytes()))["targets"]
    priors = pd.read_csv("scores/scores_priors.csv",
                         usecols=["ensembl_id", "symbol", "tract_class", "score_genetic", "score_clinical"])
    rows = []
    for eid in priors.ensembl_id:
        t = targets.get(eid)
        rows.append({"ensembl_id": eid, **(score_gene(t) if t else
                     {"best_route": "none", "n_routes": 0, "tier": 0.0, "class_factor": 0.0})})
    df = priors.merge(pd.DataFrame(rows), on="ensembl_id", validate="one_to_one")

    prio = pd.read_csv(PRIO, usecols=["ensembl_id", "isEssential"])
    df = df.merge(prio, on="ensembl_id", how="left")
    df["essential"] = (df.isEssential == True).astype(int)  # noqa: E712 (NaN -> 0)
    window = df.score_clinical > ESSENTIAL_KEEP_CLIN
    df["essential_excluded"] = ((df.essential == 1) & ~window & essential).astype(int)

    fl = load_flags(direction, df.set_index("ensembl_id").score_genetic)
    df = df.merge(fl, on="ensembl_id", how="left")
    df["direction_factor"] = df.direction_factor.fillna(1.0)
    df["flag_status"] = df.flag_status.fillna("")
    df["flag_note"] = df.flag_note.fillna("")

    df["drug_score"] = df.tier.round(4)
    df["drug_multiplier"] = np.where(df.tier > 0, floor + (1 - floor) * df.drug_score, 0.0).round(4)
    df.loc[df.essential_excluded == 1, "drug_multiplier"] = 0.0
    return df.drop(columns=["score_genetic", "score_clinical", "isEssential"])


DRUG_COLS = ["best_route", "n_routes", "tier", "class_factor", "essential", "essential_excluded",
             "direction_factor", "flag_status", "flag_note", "drug_score", "drug_multiplier"]


def baseline(anchors: bool = True, weights: dict | None = None) -> pd.DataFrame:
    with contextlib.redirect_stdout(io.StringIO()):
        return merge.build_ranking(dict(weights or merge.WEIGHTS), anchors=anchors)


def rerank(drug: pd.DataFrame, anchors: bool = True, weights: dict | None = None,
           base: pd.DataFrame | None = None) -> pd.DataFrame:
    """Drug-weighted full ranking (same channel weights, filters and anchor rule as merge.py)."""
    weights = dict(weights or merge.WEIGHTS)
    base = baseline(anchors, weights) if base is None else base
    new = base.merge(drug[["ensembl_id", *DRUG_COLS]], on="ensembl_id", validate="one_to_one")
    weighted = sum(new[c] * w for c, w in weights.items())
    soft = np.where(new.soft_downweighted == 1, merge.SOFT_FACTOR, 1.0)
    new["final_score_old"] = new.final_score
    new["final_score"] = weighted * new.drug_multiplier * soft * new.direction_factor
    new = new[new.drug_multiplier > 0].sort_values(["final_score", "symbol"], ascending=[False, True])
    new["rank_old"] = new["rank"]
    if anchors:  # merge.py variant B rule, but a flagged gene is not an anchor
        new["anchor"] = ((new.score_clinical >= merge.ANCHOR_MIN_CLINICAL) & (new.direction_factor == 1)).astype(int)
        fill = new[new.anchor == 0].head(merge.TOP_N - int(new.anchor.sum())).index
        keep = new.index.isin(fill) | (new.anchor == 1).values
        new = pd.concat([new[keep], new[~keep]])
    new["rank"] = np.arange(1, len(new) + 1)
    return new.reset_index(drop=True)


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--floor", type=float, default=0.7, help="multiplier at drug_score 0 (default 0.7)")
    ap.add_argument("--direction", choices=["off", "artefact", "all"], default="artefact")
    ap.add_argument("--no-essential", action="store_true", help="do not exclude undrugged DepMap essentials")
    ap.add_argument("--no-anchors", action="store_true", help="compare against the no-anchor pipeline instead of B")
    args = ap.parse_args()
    OUT.mkdir(parents=True, exist_ok=True)

    drug = build_scores(args.floor, args.direction, essential=not args.no_essential)
    drug.to_csv(OUT / "drugability_scores.csv", index=False)
    anchors = not args.no_anchors
    base = baseline(anchors)
    new = rerank(drug, anchors, base=base)
    top_old, top_new = base.head(100), new.head(100)
    new.to_csv(OUT / "ranking_full_drugweighted.csv", index=False)
    top_new[["rank", "symbol"]].rename(columns={"symbol": "gene"}).to_csv(OUT / "submission_drugweighted.csv", index=False)
    top_new.to_csv(OUT / "submission_drugweighted_annotated.csv", index=False)

    print(f"settings: floor {args.floor}, direction {args.direction}, essential-exclusion {not args.no_essential}, "
          f"baseline {'B (anchors)' if anchors else 'no anchors'}")
    print(f"essential undrugged genes excluded: {int(drug.essential_excluded.sum())}")
    entered = sorted(set(top_new.symbol) - set(top_old.symbol))
    left = sorted(set(top_old.symbol) - set(top_new.symbol))
    print(f"\nenter ({len(entered)}): {entered}\nleave ({len(left)}): {left}")
    smoke = ["TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"]
    print(f"smoke in top 100: {sum(s in set(top_old.symbol) for s in smoke)}/9 -> "
          f"{sum(s in set(top_new.symbol) for s in smoke)}/9")
    print("\nflags in B's top 100:")
    fl = new[new.flag_status != ""][["symbol", "rank_old", "rank", "flag_status"]]
    print(fl[fl.rank_old <= 100].to_string(index=False))
    print("\nnew top 25:")
    print(top_new.head(25)[["rank", "rank_old", "symbol", "cell_type", "best_route", "tier",
                            "drug_multiplier", "final_score"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
