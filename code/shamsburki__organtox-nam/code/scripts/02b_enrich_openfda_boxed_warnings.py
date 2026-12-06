"""Step 2b: Query Official OpenFDA Drug Labeling API for Organ-Specific FDA Boxed Warnings.

Directly queries `https://api.fda.gov/drug/label.json` for official US FDA Boxed Warnings
mentioning organ-specific clinical toxicities across Liver, Heart, Kidney, Bone Marrow, and Brain,
enriching `organtox_master_drugs.csv` (especially FDA boxed-warning nephrotoxins!).
"""

from __future__ import annotations

import json
import re
import urllib.parse
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd

OX_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = OX_ROOT / "data" / "raw"
PROC_DIR = OX_ROOT / "data" / "processed"

ORGAN_BW_QUERIES: dict[str, str] = {
    "liver": 'boxed_warning:("hepatotoxicity" OR "hepatic failure" OR "liver injury" OR "liver failure" OR "fulminant hepatitis" OR "fatal hepatotoxicity")',
    "heart": 'boxed_warning:("cardiotoxicity" OR "heart failure" OR "myocardial infarction" OR "cardiomyopathy" OR "qt prolongation" OR "torsades de pointes" OR "ventricular arrhythmia")',
    "kidney": 'boxed_warning:("nephrotoxicity" OR "renal failure" OR "acute kidney injury" OR "renal impairment" OR "renal toxicity" OR "tubular necrosis")',
    "marrow": 'boxed_warning:("myelosuppression" OR "agranulocytosis" OR "aplastic anemia" OR "bone marrow suppression" OR "pancytopenia" OR "severe neutropenia")',
    "brain": 'boxed_warning:("neurotoxicity" OR "seizures" OR "encephalopathy" OR "progressive multifocal leukoencephalopathy" OR "central nervous system depression" OR "neuroleptic malignant")',
}


def normalize_drug_name(name: str) -> str:
    s = str(name).strip().upper()
    for salt in [
        " HYDROCHLORIDE", " HCL", " SODIUM", " POTASSIUM", " SULFATE", " MESYLATE",
        " MALEATE", " TARTRATE", " CITRATE", " ACETATE", " PHOSPHATE", " FUMARATE",
        " BESYLATE", " CALCIUM", " BROMIDE", " CHLORIDE", " SUCCINATE", " TOSYLATE",
        " DISODIUM", " MONOHYDRATE", " DIHYDRATE", " ANHYDROUS", " LIPOSOMAL",
    ]:
        if s.endswith(salt):
            s = s[: -len(salt)].strip()
    return re.sub(r"\s+", " ", s)


def fetch_openfda_bw_generics(query: str) -> set[str]:
    url = (
        "https://api.fda.gov/drug/label.json?search="
        + urllib.parse.quote(query, safe="")
        + "&count=openfda.generic_name.exact&limit=1000"
    )
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    data = json.loads(urllib.request.urlopen(req, timeout=25).read().decode("utf-8"))
    out = set()
    for item in data.get("results", []):
        term = str(item.get("term", ""))
        # Split multi-ingredient combination products only if exact single-agent match or take individual clean names
        if " AND " in term.upper() or ";" in term or "," in term:
            continue  # exclude combo labels to prevent false attribution to benign co-ingredients!
        norm = normalize_drug_name(term)
        if norm:
            out.add(norm)
    return out


def main() -> None:
    cache = RAW_DIR / "openfda_boxed_warnings_by_organ.json"
    if cache.exists():
        bw_sets = {k: set(v) for k, v in json.loads(cache.read_text()).items()}
    else:
        bw_sets = {}
        for organ, q in ORGAN_BW_QUERIES.items():
            s = fetch_openfda_bw_generics(q)
            bw_sets[organ] = s
            print(f"  OpenFDA single-ingredient Boxed Warning [{organ:6s}]: {len(s):3d} generic names", flush=True)
        cache.write_text(json.dumps({k: sorted(v) for k, v in bw_sets.items()}, indent=1), encoding="utf-8")

    df = pd.read_csv(PROC_DIR / "organtox_master_drugs.csv")
    norm_col = df["norm_name"].astype(str).str.upper()

    for organ in ("liver", "heart", "kidney", "marrow", "brain"):
        df[f"openfda_bw_{organ}"] = norm_col.isin(bw_sets[organ])

    # Update clean binary labels integrating official OpenFDA single-ingredient Boxed Warnings!
    df["label_liver_dili"] = np.where(
        (df["dilirank2_concern"] == "vmost-dili-concern") | df["dw_liver"] | df["openfda_bw_liver"],
        1.0,
        np.where((df["dilirank2_concern"] == "vno-dili-concern") & (~df["dw_liver"]) & (~df["openfda_bw_liver"]), 0.0, np.nan),
    )
    df["label_heart_dict"] = np.where(
        (df["dictrank_concern"] == "most") | df["dw_heart"] | df["openfda_bw_heart"],
        1.0,
        np.where((df["dictrank_concern"] == "no") & (~df["dw_heart"]) & (~df["openfda_bw_heart"]), 0.0, np.nan),
    )
    any_bw = df["chembl_boxed_warning"] | df["openfda_bw_liver"] | df["openfda_bw_heart"] | df["openfda_bw_kidney"] | df["openfda_bw_marrow"] | df["openfda_bw_brain"]
    clean_base = (~df["chembl_withdrawn"]) & (~any_bw) & (df["dilirank2_concern"] == "vno-dili-concern")

    df["label_kidney_nephro"] = np.where(df["dw_kidney"] | df["openfda_bw_kidney"], 1.0, np.where(clean_base, 0.0, np.nan))
    df["label_marrow_heme"] = np.where(df["dw_marrow"] | df["openfda_bw_marrow"], 1.0, np.where(clean_base, 0.0, np.nan))
    df["label_brain_neuro"] = np.where(df["dw_brain"] | df["openfda_bw_brain"], 1.0, np.where(clean_base, 0.0, np.nan))

    df.to_csv(PROC_DIR / "organtox_master_drugs.csv", index=False)

    org = df[df["is_organic_small_mol"]]
    print("\nUpdated Organic Small-Molecule 5-Organ Ground Truth (DILIrank 2.0 + DICTrank + ChEMBL Warnings + OpenFDA Boxed Warnings):")
    for col in ["label_liver_dili", "label_heart_dict", "label_heart_structural", "label_heart_arrhythmia", "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro"]:
        pos = int((org[col] == 1.0).sum())
        neg = int((org[col] == 0.0).sum())
        ood = int(((org[col] == 1.0) & (~org["in_tahoe_100m"])).sum())
        print(f"  {col:24s}: pos={pos:4d} (unseen OOD={ood:4d}) | clean neg={neg:4d}")
    print("\nSample FDA Boxed-Warning / Withdrawn Kidney Nephrotoxins:", org[org["label_kidney_nephro"] == 1.0]["drug_name"].head(20).tolist())


if __name__ == "__main__":
    main()
