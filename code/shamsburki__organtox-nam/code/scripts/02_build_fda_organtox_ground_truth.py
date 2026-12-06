"""Step 2: Build Harmonized Multi-Organ FDA Clinical Toxicity Benchmark (OrganTox-NAM v1.0).

Harmonizes five authoritative public regulatory & pretraining sources by RDKit salt-stripped
parent InChIKey-14 connectivity block and Bemis-Murcko chemical scaffold:
  1. Official FDA NCTR DILIrank 2.0 (1,336 FDA-approved drugs, fda.gov/media/113052)
  2. Official FDA NCTR DICTrank (1,318 FDA-approved drugs w/ Heart Damage vs Arrhythmia subtype)
  3. Official ChEMBL v34 drug_warning API (2,304 Black Box Warnings & Withdrawn Drugs w/ organ & year)
  4. Official ChEMBL FDA small-molecule registry (canonical SMILES, first_approval, max_phase)
  5. Official Tahoe-100M drug_metadata.parquet (379 pretraining drugs -> exact in_tahoe_100m flag)
"""

from __future__ import annotations

import collections
import io
import json
import re
import urllib.request
from pathlib import Path
from typing import Any

import numpy as np
import pandas as pd
from rdkit import Chem, RDLogger
from rdkit.Chem import Descriptors, QED
from rdkit.Chem.MolStandardize import rdMolStandardize
from rdkit.Chem.Scaffolds import MurckoScaffold

RDLogger.DisableLog("rdApp.*")

ROOT = Path(__file__).resolve().parents[2]
OX_ROOT = Path(__file__).resolve().parents[1]
RAW_DIR = OX_ROOT / "data" / "raw"
PROC_DIR = OX_ROOT / "data" / "processed"
RAW_DIR.mkdir(parents=True, exist_ok=True)
PROC_DIR.mkdir(parents=True, exist_ok=True)

HEADERS = {"User-Agent": "Mozilla/5.0 (Macintosh; Intel Mac OS X 10_15_7)"}
LFC = rdMolStandardize.LargestFragmentChooser()


def fetch_bytes(url: str, cache_path: Path, timeout: int = 30) -> bytes:
    if cache_path.exists() and cache_path.stat().st_size > 100:
        return cache_path.read_bytes()
    req = urllib.request.Request(url, headers=HEADERS)
    data = urllib.request.urlopen(req, timeout=timeout).read()
    cache_path.write_bytes(data)
    return data


def normalize_drug_name(name: str) -> str:
    if not isinstance(name, str):
        return ""
    s = name.strip().upper()
    # Strip common salt suffixes for clean name matching fallback
    salts = [
        " HYDROCHLORIDE", " HCL", " SODIUM", " POTASSIUM", " SULFATE", " MESYLATE",
        " MALEATE", " TARTRATE", " CITRATE", " ACETATE", " PHOSPHATE", " FUMARATE",
        " BESYLATE", " CALCIUM", " BROMIDE", " CHLORIDE", " SUCCINATE", " TOSYLATE",
        " OXALATE", " NITRATE", " LACTATE", " PAMOATE", " BENZATHINE", " PALMITATE",
        " VALERATE", " PROPIONATE", " DIPROPIONATE", " MONOHYDRATE", " DIHYDRATE",
        " ANHYDROUS", " DISODIUM", " TROMETHAMINE", " MEGLUMINE", " MALATE", " GLUCONATE",
    ]
    for salt in salts:
        if s.endswith(salt):
            s = s[: -len(salt)].strip()
    s = re.sub(r"\s+", " ", s)
    return s


def compute_bemis_murcko_scaffold(mol: Chem.Mol) -> str:
    """Exact Bemis-Murcko scaffold (all ring systems + linker chains connecting ring systems).

    Implemented cleanly via iterative leaf-pruning on non-ring degree-1 atoms (exact graph-theoretic
    definition of Bemis & Murcko, J Med Chem 1996) to avoid RDKit 2026.09 MurckoDecompose ABI issues.
    """
    if mol is None:
        return ""
    try:
        return MurckoScaffold.MurckoScaffoldSmiles(mol=mol)
    except Exception:
        pass
    rw = Chem.RWMol(mol)
    ring_atoms = set()
    for ring in mol.GetRingInfo().AtomRings():
        ring_atoms.update(ring)
    if not ring_atoms:
        return ""
    # Iteratively prune all degree-1 non-ring atoms (terminal side chains) until only rings + linkers remain
    changed = True
    while changed:
        changed = False
        to_remove = []
        for atom in rw.GetAtoms():
            if (not atom.IsInRing()) and atom.GetDegree() <= 1:
                to_remove.append(atom.GetIdx())
        if to_remove:
            for idx in sorted(to_remove, reverse=True):
                rw.RemoveAtom(idx)
            changed = True
    if rw.GetNumAtoms() == 0:
        return ""
    try:
        scaf = rw.GetMol()
        Chem.SanitizeMol(scaf)
        return Chem.MolToSmiles(scaf, isomericSmiles=False, canonical=True)
    except Exception:
        return Chem.MolToSmiles(rw.GetMol(), isomericSmiles=False, canonical=True)


def standardize_smiles(smiles: str) -> dict[str, Any]:
    """Return RDKit salt-stripped parent canonical SMILES, InChIKey-14, Bemis-Murcko scaffold, and properties."""
    empty = {
        "parent_smiles": "",
        "inchikey": "",
        "inchikey14": "",
        "murcko_scaffold": "",
        "mw": np.nan,
        "logp": np.nan,
        "tpsa": np.nan,
        "hbd": np.nan,
        "hba": np.nan,
        "rot_bonds": np.nan,
        "qed": np.nan,
        "has_heavy_metal": False,
        "is_organic_small_mol": False,
    }
    if not isinstance(smiles, str) or not smiles.strip():
        return empty
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        return empty
    try:
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=False)
        parent = max(frags, key=lambda m: m.GetNumHeavyAtoms())
        Chem.SanitizeMol(parent)
        psmi = Chem.MolToSmiles(parent, isomericSmiles=True, canonical=True)
        ik = Chem.MolToInchiKey(parent)
        ik14 = ik[:14] if ik else ""
        scaf = compute_bemis_murcko_scaffold(parent)
        mw = float(Descriptors.MolWt(parent))
        logp = float(Descriptors.MolLogP(parent))
        tpsa = float(Descriptors.TPSA(parent))
        hbd = int(Descriptors.NumHDonors(parent))
        hba = int(Descriptors.NumHAcceptors(parent))
        rot = int(Descriptors.NumRotatableBonds(parent))
        qed_val = float(QED.qed(parent))
        atoms = {a.GetSymbol() for a in parent.GetAtoms()}
        allowed_organic = {"C", "H", "N", "O", "S", "P", "F", "Cl", "Br", "I", "B", "Si"}
        has_metal = bool(atoms - allowed_organic)
        is_org = ("C" in atoms) and (not has_metal) and (100.0 <= mw <= 1000.0)
        return {
            "parent_smiles": psmi,
            "inchikey": ik,
            "inchikey14": ik14,
            "murcko_scaffold": scaf,
            "mw": round(mw, 2),
            "logp": round(logp, 3),
            "tpsa": round(tpsa, 2),
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rot,
            "qed": round(qed_val, 3),
            "has_heavy_metal": has_metal,
            "is_organic_small_mol": is_org,
        }
    except Exception:
        return empty


def fetch_chembl_molecules_by_ids(chembl_ids: list[str], batch_size: int = 80) -> dict[str, dict[str, Any]]:
    cache = RAW_DIR / "chembl_warning_molecules.json"
    out: dict[str, dict[str, Any]] = json.loads(cache.read_text()) if cache.exists() else {}
    missing = [cid for cid in sorted(set(chembl_ids)) if cid and cid not in out]
    for i in range(0, len(missing), batch_size):
        batch = missing[i : i + batch_size]
        url = f"https://www.ebi.ac.uk/chembl/api/data/molecule.json?molecule_chembl_id__in={','.join(batch)}&limit=100"
        req = urllib.request.Request(url, headers=HEADERS)
        try:
            d = json.loads(urllib.request.urlopen(req, timeout=25).read().decode("utf-8"))
            for m in d.get("molecules", []):
                cid = m["molecule_chembl_id"]
                ms = m.get("molecule_structures") or {}
                out[cid] = {
                    "chembl_id": cid,
                    "pref_name": m.get("pref_name") or "",
                    "smiles": ms.get("canonical_smiles") or "",
                    "molecule_type": m.get("molecule_type") or "",
                    "first_approval": m.get("first_approval"),
                    "max_phase": m.get("max_phase"),
                    "withdrawn_flag": bool(m.get("withdrawn_flag")),
                    "black_box_warning": bool(m.get("black_box_warning")),
                    "oral": bool(m.get("oral")),
                    "parenteral": bool(m.get("parenteral")),
                }
        except Exception as e:
            print(f"  WARN ChEMBL batch {i} failed: {e}")
    cache.write_text(json.dumps(out, indent=1), encoding="utf-8")
    return out


def fetch_all_chembl_approved_small_molecules(max_records: int = 4000) -> pd.DataFrame:
    """Fetch ALL ChEMBL Phase 4 FDA/approved small molecules with SMILES & first_approval."""
    cache = RAW_DIR / "chembl_approved_small_mols.parquet"
    if cache.exists():
        return pd.read_parquet(cache)
    rows = []
    offset = 0
    limit = 500
    while offset < max_records:
        url = (
            "https://www.ebi.ac.uk/chembl/api/data/molecule.json"
            f"?max_phase=4&molecule_type=Small+molecule&limit={limit}&offset={offset}"
        )
        d = json.loads(urllib.request.urlopen(urllib.request.Request(url, headers=HEADERS), timeout=30).read().decode())
        mols = d.get("molecules", [])
        if not mols:
            break
        for m in mols:
            ms = m.get("molecule_structures") or {}
            smi = ms.get("canonical_smiles") or ""
            if not smi:
                continue
            atc = m.get("atc_classifications") or []
            rows.append({
                "chembl_id": m["molecule_chembl_id"],
                "pref_name": m.get("pref_name") or "",
                "smiles": smi,
                "first_approval": m.get("first_approval"),
                "withdrawn_flag": bool(m.get("withdrawn_flag")),
                "black_box_warning": bool(m.get("black_box_warning")),
                "oral": bool(m.get("oral")),
                "parenteral": bool(m.get("parenteral")),
                "atc_codes": ";".join(atc) if isinstance(atc, list) else str(atc),
            })
        offset += len(mols)
        if not d.get("page_meta", {}).get("next"):
            break
    df = pd.DataFrame(rows)
    df.to_parquet(cache, index=False)
    return df


def main() -> None:
    print("[1/6] Downloading & loading Tahoe-100M exact 379 pretraining drugs...")
    tahoe_raw = fetch_bytes(
        "https://huggingface.co/datasets/tahoebio/Tahoe-100M/resolve/main/metadata/drug_metadata.parquet",
        RAW_DIR / "tahoe_100m_drug_metadata.parquet",
    )
    tahoe_df = pd.read_parquet(io.BytesIO(tahoe_raw))
    tahoe_ik14: set[str] = set()
    tahoe_names: set[str] = set()
    for r in tahoe_df.itertuples(index=False):
        tahoe_names.add(normalize_drug_name(str(r.drug)))
        st = standardize_smiles(str(r.canonical_smiles))
        if st["inchikey14"]:
            tahoe_ik14.add(st["inchikey14"])
    print(f"  Tahoe-100M exact unique parent InChIKey-14: {len(tahoe_ik14)} (from {len(tahoe_df)} rows)")

    print("[2/6] Downloading official FDA NCTR DILIrank 2.0 (1,336 drugs)...")
    dili_raw = fetch_bytes(
        "https://www.fda.gov/media/113052/download?attachment",
        RAW_DIR / "fda_dilirank_2_0.xlsx",
    )
    dili_df = pd.read_excel(io.BytesIO(dili_raw), sheet_name="version 2", header=1)
    dili_df.columns = [str(c).strip() for c in dili_df.columns]
    dili_df["norm_name"] = dili_df["CompoundName"].astype(str).apply(normalize_drug_name)
    dili_df["concern_clean"] = dili_df["vDILI-Concern"].astype(str).str.strip().str.lower()
    print(f"  FDA DILIrank 2.0 rows: {len(dili_df)} | counts: {dili_df['concern_clean'].value_counts().to_dict()}")

    print("[3/6] Downloading official FDA NCTR DICTrank (1,318 drugs)...")
    dict_raw = fetch_bytes(
        "https://huggingface.co/datasets/agenticx/DICTrank/resolve/main/DICTrank.csv",
        RAW_DIR / "fda_dictrank.csv",
    )
    dict_df = pd.read_csv(io.BytesIO(dict_raw))
    dict_df["norm_name"] = dict_df["Active Ingredient(s)"].fillna(dict_df["Generic/Proper Name(s)"]).astype(str).apply(normalize_drug_name)
    dict_df["dict_concern_clean"] = dict_df["DICT Concern"].astype(str).str.strip().str.lower()
    dict_df["cardio_subtype"] = dict_df["Cardiotoxicity"].fillna("None").astype(str).str.strip()
    print(f"  FDA DICTrank rows: {len(dict_df)} | counts: {dict_df['dict_concern_clean'].value_counts().to_dict()}")

    print("[4/6] Downloading ALL ChEMBL v34 drug_warning records (Black Box Warnings + Withdrawals)...")
    dw_cache = RAW_DIR / "chembl_drug_warnings_all.json"
    if dw_cache.exists():
        all_dw = json.loads(dw_cache.read_text())
    else:
        all_dw = []
        for off in range(0, 4000, 1000):
            u = f"https://www.ebi.ac.uk/chembl/api/data/drug_warning.json?limit=1000&offset={off}"
            d = json.loads(urllib.request.urlopen(urllib.request.Request(u, headers=HEADERS), timeout=25).read().decode())
            batch = d.get("drug_warnings", [])
            all_dw.extend(batch)
            if not d.get("page_meta", {}).get("next"):
                break
        dw_cache.write_text(json.dumps(all_dw), encoding="utf-8")
    print(f"  ChEMBL drug_warnings fetched: {len(all_dw):,}")

    # Aggregate ChEMBL warnings per parent_molecule_chembl_id
    dw_by_parent: dict[str, dict[str, Any]] = {}
    for w in all_dw:
        pid = w.get("parent_molecule_chembl_id") or w.get("molecule_chembl_id")
        if not pid:
            continue
        rec = dw_by_parent.setdefault(pid, {
            "chembl_withdrawn": False,
            "chembl_boxed_warning": False,
            "warning_classes": set(),
            "warning_years": [],
            "withdrawn_classes": set(),
            "boxed_classes": set(),
            "warning_terms": set(),
        })
        wt = str(w.get("warning_type") or "")
        wc = str(w.get("warning_class") or "").lower().strip()
        et = str(w.get("efo_term") or "").lower().strip()
        yr = w.get("warning_year")
        if yr is not None:
            try:
                rec["warning_years"].append(int(yr))
            except Exception:
                pass
        if wc:
            rec["warning_classes"].add(wc)
        if et:
            rec["warning_terms"].add(et)
        if wt == "Withdrawn":
            rec["chembl_withdrawn"] = True
            if wc:
                rec["withdrawn_classes"].add(wc)
        elif wt == "Black Box Warning":
            rec["chembl_boxed_warning"] = True
            if wc:
                rec["boxed_classes"].add(wc)

    print(f"  Unique ChEMBL parent molecules with warnings/withdrawals: {len(dw_by_parent):,}")

    print("[5/6] Fetching ChEMBL approved small molecules + warned/withdrawn parent molecules...")
    approved_df = fetch_all_chembl_approved_small_molecules(max_records=4500)
    warn_mols = fetch_chembl_molecules_by_ids(list(dw_by_parent.keys()))
    print(f"  ChEMBL approved small molecules: {len(approved_df):,} | warned parent molecules fetched: {len(warn_mols):,}")

    # Merge all ChEMBL molecules by chembl_id
    mol_records: dict[str, dict[str, Any]] = {}
    for r in approved_df.to_dict("records"):
        mol_records[r["chembl_id"]] = r
    for cid, m in warn_mols.items():
        if cid not in mol_records and m.get("smiles"):
            mol_records[cid] = {
                "chembl_id": cid,
                "pref_name": m["pref_name"],
                "smiles": m["smiles"],
                "first_approval": m["first_approval"],
                "withdrawn_flag": m["withdrawn_flag"],
                "black_box_warning": m["black_box_warning"],
                "oral": m["oral"],
                "parenteral": m["parenteral"],
                "atc_codes": "",
            }

    # Standardize all molecules with RDKit & deduplicate by parent InChIKey-14
    print("[6/6] Standardizing SMILES with RDKit (parent InChIKey-14 + Bemis-Murcko scaffolds) & joining FDA DILIrank 2.0 + DICTrank...")
    dili_map = {}
    for r in dili_df.itertuples(index=False):
        k = r.norm_name
        if not k:
            continue
        # Prioritize most severe if duplicate salt forms exist
        rank = {"vmost-dili-concern": 3, "vless-dili-concern": 2, "ambiguous dili-concern": 1, "vno-dili-concern": 0}.get(r.concern_clean, -1)
        prev = dili_map.get(k)
        if prev is None or rank > prev["rank"]:
            dili_map[k] = {
                "rank": rank,
                "dilirank2_concern": r.concern_clean,
                "dilirank2_severity": r.SeverityClass,
                "dilirank2_label_section": str(r.LabelSection),
                "dilirank2_comment": str(r.Comment),
            }

    dict_map = {}
    for r in dict_df.itertuples(index=False):
        k = r.norm_name
        if not k:
            continue
        rank = {"most": 3, "less": 2, "ambiguous": 1, "no": 0}.get(r.dict_concern_clean, -1)
        prev = dict_map.get(k)
        if prev is None or rank > prev["rank"]:
            dict_map[k] = {
                "rank": rank,
                "dictrank_concern": r.dict_concern_clean,
                "dictrank_subtype": r.cardio_subtype,
                "dictrank_severity": str(r._6) if len(r) > 6 else "",
                "dictrank_keywords": str(r.Keywords) if pd.notna(r.Keywords) else "",
            }

    by_ik14: dict[str, dict[str, Any]] = {}
    for cid, m in mol_records.items():
        st = standardize_smiles(m["smiles"])
        if not st["inchikey14"]:
            continue
        norm_name = normalize_drug_name(m["pref_name"])
        dw = dw_by_parent.get(cid, {})
        wc_set = dw.get("warning_classes", set())
        wt_set = dw.get("warning_terms", set())
        wc_joined = ";".join(sorted(wc_set))
        wt_joined = ";".join(sorted(wt_set))

        dili_info = dili_map.get(norm_name, {})
        dict_info = dict_map.get(norm_name, {})

        # Organ toxicity flags (harmonized FDA clinical ground truth)
        is_liver_dw = "hepatotoxicity" in wc_set
        is_heart_dw = "cardiotoxicity" in wc_set
        is_kidney_dw = ("nephrotoxicity" in wc_set) or any(
            k in wt_joined for k in ["acute kidney", "nephrotox", "renal failure", "renal tubular", "renal injury"]
        )
        is_marrow_dw = ("hematological toxicity" in wc_set) or any(
            k in wt_joined for k in ["agranulocytosis", "aplastic anemia", "myelosuppression", "pancytopenia", "neutropenia", "bone marrow"]
        )
        is_brain_dw = ("neurotoxicity" in wc_set) or any(
            k in wt_joined for k in ["neurotox", "seizure", "encephalopathy", "neuropathy"]
        )

        # Combine records sharing identical parent InChIKey-14 (different salt forms in ChEMBL)
        ik14 = st["inchikey14"]
        row = {
            "inchikey14": ik14,
            "inchikey": st["inchikey"],
            "chembl_id": cid,
            "drug_name": m["pref_name"],
            "norm_name": norm_name,
            "parent_smiles": st["parent_smiles"],
            "murcko_scaffold": st["murcko_scaffold"],
            "mw": st["mw"],
            "logp": st["logp"],
            "tpsa": st["tpsa"],
            "hbd": st["hbd"],
            "hba": st["hba"],
            "rot_bonds": st["rot_bonds"],
            "qed": st["qed"],
            "has_heavy_metal": st["has_heavy_metal"],
            "is_organic_small_mol": st["is_organic_small_mol"],
            "first_approval_year": m["first_approval"],
            "first_warning_year": min(dw["warning_years"]) if dw.get("warning_years") else np.nan,
            "oral": m["oral"],
            "parenteral": m["parenteral"],
            "atc_codes": m["atc_codes"],
            "in_tahoe_100m": (ik14 in tahoe_ik14) or (norm_name in tahoe_names),
            "chembl_withdrawn": bool(dw.get("chembl_withdrawn", False) or m.get("withdrawn_flag", False)),
            "chembl_boxed_warning": bool(dw.get("chembl_boxed_warning", False) or m.get("black_box_warning", False)),
            "chembl_warning_classes": wc_joined,
            "dilirank2_concern": dili_info.get("dilirank2_concern", ""),
            "dilirank2_severity": dili_info.get("dilirank2_severity", np.nan),
            "dilirank2_comment": dili_info.get("dilirank2_comment", ""),
            "dictrank_concern": dict_info.get("dictrank_concern", ""),
            "dictrank_subtype": dict_info.get("dictrank_subtype", ""),
            "dictrank_keywords": dict_info.get("dictrank_keywords", ""),
            "dw_liver": is_liver_dw,
            "dw_heart": is_heart_dw,
            "dw_kidney": is_kidney_dw,
            "dw_marrow": is_marrow_dw,
            "dw_brain": is_brain_dw,
        }
        if ik14 not in by_ik14:
            by_ik14[ik14] = row
        else:
            # Merge salt-form annotations (logical OR for flags, keep non-empty DILI/DICT)
            ex = by_ik14[ik14]
            for bcol in ("in_tahoe_100m", "chembl_withdrawn", "chembl_boxed_warning", "dw_liver", "dw_heart", "dw_kidney", "dw_marrow", "dw_brain", "oral", "parenteral"):
                ex[bcol] = bool(ex[bcol] or row[bcol])
            if not ex["dilirank2_concern"] and row["dilirank2_concern"]:
                ex["dilirank2_concern"] = row["dilirank2_concern"]
                ex["dilirank2_severity"] = row["dilirank2_severity"]
                ex["dilirank2_comment"] = row["dilirank2_comment"]
            if not ex["dictrank_concern"] and row["dictrank_concern"]:
                ex["dictrank_concern"] = row["dictrank_concern"]
                ex["dictrank_subtype"] = row["dictrank_subtype"]
                ex["dictrank_keywords"] = row["dictrank_keywords"]
            if pd.isna(ex["first_approval_year"]) and pd.notna(row["first_approval_year"]):
                ex["first_approval_year"] = row["first_approval_year"]
            if pd.isna(ex["first_warning_year"]) and pd.notna(row["first_warning_year"]):
                ex["first_warning_year"] = row["first_warning_year"]
            elif pd.notna(ex["first_warning_year"]) and pd.notna(row["first_warning_year"]):
                ex["first_warning_year"] = min(ex["first_warning_year"], row["first_warning_year"])
            if row["chembl_warning_classes"]:
                merged_wc = set(filter(None, ex["chembl_warning_classes"].split(";"))) | set(filter(None, row["chembl_warning_classes"].split(";")))
                ex["chembl_warning_classes"] = ";".join(sorted(merged_wc))

    master = pd.DataFrame(list(by_ik14.values()))

    # Binary clean FDA clinical organ-toxicity labels (1=High-Confidence Toxic, 0=Clean Safe Control, NaN=Ambiguous/Intermediate)
    master["label_liver_dili"] = np.where(
        (master["dilirank2_concern"] == "vmost-dili-concern") | master["dw_liver"],
        1.0,
        np.where((master["dilirank2_concern"] == "vno-dili-concern") & (~master["dw_liver"]), 0.0, np.nan),
    )
    master["label_heart_dict"] = np.where(
        (master["dictrank_concern"] == "most") | master["dw_heart"],
        1.0,
        np.where((master["dictrank_concern"] == "no") & (~master["dw_heart"]), 0.0, np.nan),
    )
    master["label_heart_structural"] = np.where(
        (master["dictrank_concern"] == "most") & (master["dictrank_subtype"].isin(["Heart Damage", "Mixed"])),
        1.0,
        np.where((master["dictrank_concern"] == "no") & (~master["dw_heart"]), 0.0, np.nan),
    )
    master["label_heart_arrhythmia"] = np.where(
        (master["dictrank_concern"] == "most") & (master["dictrank_subtype"] == "Arrhythmia"),
        1.0,
        np.where((master["dictrank_concern"] == "no") & (~master["dw_heart"]), 0.0, np.nan),
    )
    master["label_kidney_nephro"] = np.where(
        master["dw_kidney"],
        1.0,
        np.where((~master["chembl_withdrawn"]) & (~master["chembl_boxed_warning"]) & (master["dilirank2_concern"] == "vno-dili-concern"), 0.0, np.nan),
    )
    master["label_marrow_heme"] = np.where(
        master["dw_marrow"],
        1.0,
        np.where((~master["chembl_withdrawn"]) & (~master["chembl_boxed_warning"]) & (master["dilirank2_concern"] == "vno-dili-concern"), 0.0, np.nan),
    )
    master["label_brain_neuro"] = np.where(
        master["dw_brain"],
        1.0,
        np.where((~master["chembl_withdrawn"]) & (~master["chembl_boxed_warning"]) & (master["dilirank2_concern"] == "vno-dili-concern"), 0.0, np.nan),
    )
    master["label_any_severe_fda_tox"] = np.where(
        master["chembl_withdrawn"] | master["chembl_boxed_warning"] | (master["dilirank2_concern"] == "vmost-dili-concern") | (master["dictrank_concern"] == "most"),
        1.0,
        np.where(
            (~master["chembl_withdrawn"]) & (~master["chembl_boxed_warning"])
            & (master["dilirank2_concern"].isin(["vno-dili-concern", ""]))
            & (master["dictrank_concern"].isin(["no", ""])),
            0.0,
            np.nan,
        ),
    )

    out_csv = PROC_DIR / "organtox_master_drugs.csv"
    master.to_csv(out_csv, index=False)

    org = master[master["is_organic_small_mol"]].copy()
    print(f"\n=== HARMONIZED ORGANTOX-NAM v1.0 MASTER DATASET ({out_csv}) ===")
    print(f"Total deduplicated unique parent drugs: {len(master):,} (Organic small molecules 100-1000 Da: {len(org):,})")
    print(f"Unique Bemis-Murcko scaffolds (organic): {org['murcko_scaffold'].nunique():,}")
    print(f"Exact Tahoe-100M overlap: {int(org['in_tahoe_100m'].sum())} In-Tahoe | {int((~org['in_tahoe_100m']).sum())} Strictly Unseen OOD")
    print(f"FDA Withdrawn drugs (organic): {int(org['chembl_withdrawn'].sum())} | Black Box Warnings (organic): {int(org['chembl_boxed_warning'].sum())}")
    for col in ["label_liver_dili", "label_heart_dict", "label_heart_structural", "label_heart_arrhythmia", "label_kidney_nephro", "label_marrow_heme", "label_brain_neuro"]:
        pos = int((org[col] == 1.0).sum())
        neg = int((org[col] == 0.0).sum())
        pos_ood = int(((org[col] == 1.0) & (~org["in_tahoe_100m"])).sum())
        print(f"  {col:26s}: pos={pos:4d} (unseen OOD={pos_ood:4d}) | clean neg={neg:4d}")


if __name__ == "__main__":
    main()
