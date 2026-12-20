"""Build canonical RDKit-validated SMILES caches for Sci-Plex-3 and D-SPIN drugs.

Resolution order per drug:
  1. Local reference tables shipped in ``chemCPA/embeddings/``
     (``trapnell_drugs_smiles.csv`` and ``lincs_drugs_smiles.csv``).
  2. ChEMBL REST API via ``adata.obs['chembl-ID']`` (when available).
  3. PubChem PUG-REST API by compound name (with fallback name variants:
     full label, text before parentheses, text inside parentheses, salt-stripped).

Every resolved SMILES is canonicalized and validated with RDKit. Output JSONs
map exact dataset drug labels -> canonical SMILES (plus a ``_missing`` list if
any compound could not be resolved).

Run from EPPT root::

    python scripts/model_result_comparison/build_drug_smiles_cache.py
"""

import argparse
import json
import re
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

import anndata as ad
import pandas as pd
from rdkit import Chem, RDLogger

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[3]
TRAPNELL_CSV = ROOT / "chemCPA/embeddings/trapnell_drugs_smiles.csv"
LINCS_CSV = ROOT / "chemCPA/embeddings/lincs_drugs_smiles.csv"

SCIPLEX_H5AD = ROOT / "datasets/scrna-seq/sciplex-3/sciplex3_processed.h5ad"
SCIPLEX_SPLIT = ROOT / "datasets/ctd_files/sciplex-3/ctd_json/sciplex_drug_split.json"
SCIPLEX_OUT = ROOT / "datasets/ctd_files/sciplex-3/ctd_json/sciplex3_drug_smiles.json"

DSPIN_H5AD = ROOT / "datasets/scrna-seq/d-spin/d-spin_processed.h5ad"
DSPIN_SPLIT = ROOT / "datasets/ctd_files/d-spin/ctd_json/d-spin_drug_split.json"
DSPIN_OUT = ROOT / "datasets/ctd_files/d-spin/ctd_json/dspin_drug_smiles.json"

# Organometallic complexes absent from standard PubChem name lookup (RDKit-validated).
MANUAL_SMILES_OVERRIDES = {
    "AS101": "Cl[Te-]1(Cl)(Cl)OCCO1.[NH4+]",
    "CORM-3": "NCC(=O)[O-].[C-]#[O+].[C-]#[O+].[C-]#[O+].[Cl-].[Ru+2]",
}

# Known stereochemistry / spelling / catalog overrides where raw label differs
# from PubChem / Trapnell table keys.
MANUAL_NAME_ALIASES = {
    "(+)-JQ1": "JQ1",
    "Dexrazoxane HCI": "Dexrazoxane hydrochloride",
    "Dexrazoxane HCl": "Dexrazoxane hydrochloride",
    "(+/-)-Sulfinpyrazone": "Sulfinpyrazone",
    "(+:-)-Sulfinpyrazone": "Sulfinpyrazone",
    "(-)Epicatechin": "(-)-Epicatechin",
    "(-)Catechin": "(-)-Catechin",
    "BMS202 (PD-1/PD-L1 inhibitor 2)": "BMS-202",
    "PD-1/PD-L1 inhibitor 1": "BMS-1",
    "AS101": "Ammonium trichloro(dioxoethylene-O,O')tellurate",
    "GKT137831": "Setanaxib",
    "2-Acetylphenothiazine (ML171)": "2-Acetylphenothiazine",
    "Alvespimycin (17-DMAG) HCl": "Alvespimycin",
    "Tanespimycin (17-AAG)": "Tanespimycin",
    "2-Methoxyestradiol (2-MeOE2)": "2-Methoxyestradiol",
    "Fluorouracil (5-Fluoracil, 5-FU)": "Fluorouracil",
    "Bisindolylmaleimide IX (Ro 31-8220 Mesylate)": "Bisindolylmaleimide IX",
    "Anacardic Acid": "Anacardic acid",
    "Divalproex Sodium": "Divalproex",
    "Sodium Phenylbutyrate": "Sodium phenylbutyrate",
    "Valproic acid sodium salt (Sodium valproate)": "Valproic acid",
    "Alendronate sodium trihydrate": "Alendronate",
    "S-Ruxolitinib (INCB018424)": "Ruxolitinib",
    "Ruxolitinib (INCB018424)": "Ruxolitinib",
}


def canonicalize(smiles: str | None) -> str | None:
    if not smiles or not isinstance(smiles, str):
        return None
    s = smiles.strip()
    if not s or s.lower() in ("nan", "none"):
        return None
    mol = Chem.MolFromSmiles(s)
    if mol is None:
        return None
    return Chem.MolToSmiles(mol, isomericSmiles=True)


def _norm_key(name: str) -> str:
    return re.sub(r"[^a-z0-9]+", "", name.strip().lower())


def load_local_smiles_tables() -> dict[str, str]:
    """Load local Trapnell (Sci-Plex-3) and LINCS SMILES tables."""
    lookup: dict[str, str] = {}
    if TRAPNELL_CSV.exists():
        df = pd.read_csv(TRAPNELL_CSV, header=None, names=["name", "smiles", "pathway"])
        for _, row in df.iterrows():
            canon = canonicalize(str(row["smiles"]))
            if canon:
                name = str(row["name"]).strip()
                lookup[name.lower()] = canon
                lookup[_norm_key(name)] = canon
    if LINCS_CSV.exists():
        df = pd.read_csv(LINCS_CSV)
        name_col = next((c for c in df.columns if "name" in c.lower() or "drug" in c.lower() or "pert" in c.lower()), df.columns[0])
        smi_col = next((c for c in df.columns if "smile" in c.lower()), df.columns[1])
        for _, row in df.iterrows():
            canon = canonicalize(str(row[smi_col]))
            if canon:
                name = str(row[name_col]).strip()
                lookup.setdefault(name.lower(), canon)
                lookup.setdefault(_norm_key(name), canon)
    return lookup


def name_candidates(drug: str) -> list[str]:
    """Generate ordered query candidates for a drug label."""
    raw = drug.strip()
    cands = []
    if raw in MANUAL_NAME_ALIASES:
        cands.append(MANUAL_NAME_ALIASES[raw])
    cands.append(raw)
    # Fix OCR 'HCI' -> 'HCl'
    if "HCI" in raw:
        cands.append(raw.replace("HCI", "HCl"))
    # Text before parentheses
    before = re.sub(r"\s*\([^)]*\)", "", raw).strip()
    if before and before != raw:
        cands.append(before)
    # First word (Trapnell table uses short first token e.g. 'Alendronate', 'Divalproex')
    first_tok = before.split()[0] if before else raw.split()[0]
    if first_tok and len(first_tok) >= 4:
        cands.append(first_tok)
    # Text inside parentheses (split by comma)
    for grp in re.findall(r"\(([^)]+)\)", raw):
        for part in grp.split(","):
            p = part.strip()
            if len(p) >= 3:
                cands.append(p)
    # Salt-stripped forms
    for base in list(cands):
        stripped = re.sub(
            r"\b(2?HCl|HCI|hydrochloride|sodium|potassium|citrate|phosphate|mesylate|ditosylate|tosylate|maleate|tartrate|acetate|trihydrate|dihydrate|monohydrate|free base|salt)\b",
            "",
            base,
            flags=re.IGNORECASE,
        ).strip(" ,-")
        if stripped and len(stripped) >= 3:
            cands.append(stripped)
    return list(dict.fromkeys(cands))


def fetch_json(url: str, timeout: float = 15.0) -> dict | None:
    req = urllib.request.Request(url, headers={"User-Agent": "EPPT-SMILES-Cache/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=timeout) as resp:
            return json.loads(resp.read().decode("utf-8"))
    except (urllib.error.URLError, urllib.error.HTTPError, TimeoutError, json.JSONDecodeError):
        return None


def lookup_chembl(chembl_id: str) -> str | None:
    if not chembl_id or str(chembl_id).lower() in ("nan", "none"):
        return None
    for cid in str(chembl_id).split(";"):
        cid = cid.strip()
        if not cid.startswith("CHEMBL"):
            continue
        data = fetch_json(f"https://www.ebi.ac.uk/chembl/api/data/molecule/{cid}.json")
        if data:
            structs = data.get("molecule_structures") or {}
            canon = canonicalize(structs.get("canonical_smiles"))
            if canon:
                return canon
    return None


def lookup_pubchem(query: str) -> str | None:
    encoded = urllib.parse.quote(query, safe="")
    url = (
        "https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/"
        f"{encoded}/property/IsomericSMILES,CanonicalSMILES,ConnectivitySMILES/JSON"
    )
    data = fetch_json(url)
    if not data:
        return None
    props = data.get("PropertyTable", {}).get("Properties", [])
    for p in props:
        for key in ("IsomericSMILES", "SMILES", "CanonicalSMILES", "ConnectivitySMILES"):
            canon = canonicalize(p.get(key))
            if canon:
                return canon
    return None


def resolve_drugs(
    drug_names: list[str],
    local_lookup: dict[str, str],
    chembl_map: dict[str, str] | None = None,
    existing: dict[str, str] | None = None,
    allow_network: bool = True,
    sleep_s: float = 0.22,
) -> tuple[dict[str, str], list[str], dict[str, int]]:
    resolved = dict(existing or {})
    stats = {"cached": 0, "local": 0, "chembl": 0, "pubchem": 0, "missing": 0}
    missing = []

    for drug in drug_names:
        key = drug.strip()
        if key in resolved and canonicalize(resolved[key]):
            stats["cached"] += 1
            continue

        if key in MANUAL_SMILES_OVERRIDES:
            canon = canonicalize(MANUAL_SMILES_OVERRIDES[key])
            if canon:
                resolved[key] = canon
                stats["local"] += 1
                continue

        # 1. Local lookup (Trapnell / LINCS CSVs)
        found = None
        for cand in name_candidates(key):
            found = local_lookup.get(cand.lower()) or local_lookup.get(_norm_key(cand))
            if found:
                break
        if found:
            resolved[key] = found
            stats["local"] += 1
            continue

        if not allow_network:
            missing.append(key)
            stats["missing"] += 1
            continue

        # 2. ChEMBL ID lookup
        if chembl_map and key in chembl_map:
            found = lookup_chembl(chembl_map[key])
            time.sleep(sleep_s)
            if found:
                resolved[key] = found
                stats["chembl"] += 1
                continue

        # 3. PubChem name lookup
        for cand in name_candidates(key):
            found = lookup_pubchem(cand)
            time.sleep(sleep_s)
            if found:
                resolved[key] = found
                stats["pubchem"] += 1
                break
        else:
            missing.append(key)
            stats["missing"] += 1

    return resolved, missing, stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--datasets",
        nargs="+",
        choices=["sciplex3", "dspin"],
        default=["sciplex3", "dspin"],
    )
    parser.add_argument(
        "--offline",
        action="store_true",
        help="Only use local Trapnell/LINCS tables (no ChEMBL/PubChem queries)",
    )
    parser.add_argument("--sleep", type=float, default=0.22)
    args = parser.parse_args()

    local_lookup = load_local_smiles_tables()
    print(f"Loaded {len(local_lookup)} local SMILES keys from chemCPA/embeddings/")

    if "sciplex3" in args.datasets:
        with open(SCIPLEX_SPLIT) as f:
            sp_drugs = [d.strip() for d in json.load(f)["all_active_drugs"]]
        adata = ad.read_h5ad(SCIPLEX_H5AD, backed="r")
        obs = adata.obs[["perturbation", "chembl-ID"]].drop_duplicates("perturbation")
        chembl_map = {
            str(r["perturbation"]).strip(): str(r["chembl-ID"])
            for _, r in obs.iterrows()
            if pd.notna(r["chembl-ID"])
        }
        existing = {}
        if SCIPLEX_OUT.exists():
            existing = {
                k: v for k, v in json.load(open(SCIPLEX_OUT)).items() if not k.startswith("_")
            }
        resolved, missing, stats = resolve_drugs(
            sp_drugs,
            local_lookup,
            chembl_map=chembl_map,
            existing=existing,
            allow_network=not args.offline,
            sleep_s=args.sleep,
        )
        payload = dict(sorted(resolved.items()))
        if missing:
            payload["_missing"] = sorted(missing)
        SCIPLEX_OUT.parent.mkdir(parents=True, exist_ok=True)
        with open(SCIPLEX_OUT, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"Sci-Plex-3 ({len(sp_drugs)} drugs): {stats}")
        if missing:
            print(f"  Missing ({len(missing)}): {missing[:20]}")

    if "dspin" in args.datasets:
        with open(DSPIN_SPLIT) as f:
            ds_drugs = [d.strip() for d in json.load(f)["drugs"]]
        existing = {}
        if DSPIN_OUT.exists():
            existing = {
                k: v for k, v in json.load(open(DSPIN_OUT)).items() if not k.startswith("_")
            }
        resolved, missing, stats = resolve_drugs(
            ds_drugs,
            local_lookup,
            chembl_map=None,
            existing=existing,
            allow_network=not args.offline,
            sleep_s=args.sleep,
        )
        payload = dict(sorted(resolved.items()))
        if missing:
            payload["_missing"] = sorted(missing)
        DSPIN_OUT.parent.mkdir(parents=True, exist_ok=True)
        with open(DSPIN_OUT, "w") as f:
            json.dump(payload, f, indent=2)
        print(f"D-SPIN ({len(ds_drugs)} drugs): {stats}")
        if missing:
            print(f"  Missing ({len(missing)}): {missing[:20]}")


if __name__ == "__main__":
    main()
