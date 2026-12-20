"""Sweep drugability settings and score each top 100 against proxy hidden lists.

    .venv/Scripts/python.exe src/drugability_eval.py   -> out/drugability/eval.csv (+ printed table)

The hidden list is unknown ("genetic, clinical and experimental evidence"). Proxies, EVALUATION ONLY:
  ot100/200/300  top 100 / 200 / 300 targets by Open Targets overall association, max over CD / UC / IBD
  genetic  OT genetic_association >= 0.5 (any of CD / UC / IBD)
  clinical OT clinical (ChEMBL) >= 0.5; includes the co-medication artefacts, so it rewards keeping them
  exper    OT animal_model >= 0.4 or literature >= 0.6 ("experimental")
  pursued  hand-written list of targets with an IBD drug programme at phase >= 2 (approved or trialled),
           independent of our pipeline's code; see PURSUED below
Caveat: ot300 / genetic / clinical share sources with our genetic and clinical channels, so they
compare variants with each other; they are not an absolute estimate of the leaderboard score.
Metrics: hits in top 100, and AP@100 (precision at each hit, averaged; rewards hits placed high).
"""
from __future__ import annotations

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).parent))
import drugability as D  # noqa: E402
import merge  # noqa: E402

# Targets of IBD drug programmes at phase >= 2 (drug in brackets), written from the literature.
PURSUED = {
    "TNF": "infliximab/adalimumab", "IL12B": "ustekinumab", "IL23A": "risankizumab/mirikizumab",
    "ITGA4": "vedolizumab/natalizumab", "ITGB7": "vedolizumab/etrolizumab", "MADCAM1": "ontamalimab",
    "JAK1": "upadacitinib/filgotinib", "JAK2": "tofacitinib", "JAK3": "tofacitinib/ritlecitinib",
    "TYK2": "deucravacitinib/brepocitinib", "S1PR1": "ozanimod/etrasimod", "S1PR5": "ozanimod/etrasimod",
    "S1PR4": "etrasimod", "TNFSF15": "tulisokibart/duvakitug", "NR3C1": "budesonide",
    "DHFR": "methotrexate", "PPARG": "mesalazine", "PTGS2": "mesalazine", "SMAD7": "mongersen",
    "CCR9": "vercirnon", "ICAM1": "alicaforsen", "CXCL10": "eldelumab", "MMP9": "andecaliximab",
    "IL6": "PF-04236921/olamkicept", "IL13": "tralokinumab", "IL17A": "secukinumab", "IFNG": "fontolizumab",
    "TLR9": "cobitolimod", "PDE4A": "apremilast", "PDE4B": "apremilast", "IL36R": "spesolimab",  # was IL1RL2: renamed IL36R; OT + our scores use the new symbol
    "MAP3K8": "tilpisertib", "PTGER4": "EP4 agonist", "IL7R": "lusvertikimab", "CD40": "iscalimab",
    "IL22RA1": "IL-22Fc", "CSF2RA": "sargramostim", "IL2RA": "low-dose IL-2/basiliximab", "IL6ST": "olamkicept",
    "IMPDH2": "mycophenolate", "CCL11": "bertilimumab", "IL10": "ilodecakin", "ITGAL": "efalizumab",
}


def proxies() -> dict[str, set[str]]:
    a = pd.read_csv("ref/opentargets/eval_associations.csv")
    m = a.groupby("symbol").max(numeric_only=True).fillna(0)
    return {
        "ot100": set(m.overall.nlargest(100).index),
        "ot200": set(m.overall.nlargest(200).index),
        "ot300": set(m.overall.nlargest(300).index),
        "genetic": set(m.index[m.dt_genetic_association >= 0.5]),
        "clinical": set(m.index[m.dt_clinical >= 0.5]),
        "exper": set(m.index[(m.dt_animal_model >= 0.4) | (m.dt_literature >= 0.6)]),
        "pursued": set(PURSUED),
    }


def ap100(order: list[str], truth: set[str]) -> float:
    hits, s = 0, 0.0
    for k, g in enumerate(order[:100], 1):
        if g in truth:
            hits += 1
            s += hits / k
    return s / max(1, min(len(truth), 100))


def score(top: pd.DataFrame, P: dict[str, set[str]]) -> dict:
    order = top.symbol.tolist()[:100]
    out = {}
    for k, t in P.items():
        out[f"{k}_hits"] = sum(g in t for g in order)
        out[f"{k}_ap"] = round(ap100(order, t), 4)
    t100 = top.head(100)
    out["fibro/macro/tie"] = "/".join(str(int((t100.cell_type == c).sum())) for c in ["fibroblast", "macrophage", "tie"])
    out["novel_phase0"] = int((t100.clin_max_phase == 0).sum())
    out["smoke9"] = sum(s in set(order) for s in ["TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"])
    return out


def main() -> None:
    P = proxies()
    print({k: len(v) for k, v in P.items()})
    base = D.baseline(anchors=True)
    priors = pd.read_csv("scores/scores_priors.csv", usecols=["ensembl_id", "tract_multiplier"])
    rows = [{"variant": "B alone (Sub 1)", **score(base, P), "changed": 0}]
    b100 = set(base.head(100).symbol)

    def run(name, floor, direction, essential, old_tract=False):
        drug = D.build_scores(floor, direction, essential)
        if old_tract:  # keep the 1.0/0.8/0.5 buckets; only the two "should we" filters act
            drug = drug.drop(columns="drug_multiplier").merge(priors, on="ensembl_id")
            drug["drug_multiplier"] = np.where(drug.essential_excluded == 1, 0.0, drug.tract_multiplier)
        new = D.rerank(drug, anchors=True, base=base)
        rows.append({"variant": name, **score(new, P), "changed": len(set(new.head(100).symbol) - b100)})
        return new

    run("filters only (old tract buckets) + essential + artefact flags", 0, "artefact", True, old_tract=True)
    for fl in [0.4, 0.5, 0.6, 0.7, 0.8]:
        run(f"tier only, floor {fl}", fl, "off", False)
    for fl in [0.5, 0.6, 0.7]:
        run(f"tier + essential, floor {fl}", fl, "off", True)
    for fl in [0.5, 0.6, 0.7, 0.8]:
        run(f"FULL: tier + essential + artefact flags, floor {fl}", fl, "artefact", True)
    run("tier + essential + ALL flags, floor 0.7", 0.7, "all", True)
    df = pd.DataFrame(rows)
    D.OUT.mkdir(parents=True, exist_ok=True)
    df.to_csv(D.OUT / "eval.csv", index=False)
    pd.set_option("display.width", 250)
    hit_cols = [c for c in df.columns if c.endswith("_hits")]
    df["mean_hits"] = df[hit_cols].mean(axis=1).round(1)
    df.to_csv(D.OUT / "eval.csv", index=False)
    cols = ["variant", "changed", "smoke9", "pursued_hits", "pursued_ap", "ot100_hits", "ot100_ap", "ot200_hits",
            "ot300_hits", "genetic_hits", "clinical_hits", "exper_hits", "mean_hits", "novel_phase0", "fibro/macro/tie"]
    print(df[cols].to_string(index=False))


if __name__ == "__main__":
    main()
