"""Fetch and curate FDA-approved (Phase 4) small-molecule drugs with SMILES from ChEMBL."""

from __future__ import annotations

import time
from pathlib import Path
from typing import Any

import pandas as pd
import requests


def fetch_chembl_approved_small_molecules(
    output_csv: Path,
    api_base: str = "https://www.ebi.ac.uk/chembl/api/data",
    max_records: int = 2500,
    exclude_substrings: list[str] | None = None,
    page_size: int = 500,
    force_refresh: bool = False,
) -> pd.DataFrame:
    """Download Phase-4 approved small molecules with canonical SMILES from ChEMBL REST API."""
    output_csv = Path(output_csv)
    if output_csv.exists() and not force_refresh:
        df = pd.read_csv(output_csv)
        if len(df) >= min(max_records, 50):
            return df.head(max_records).copy()

    exclude_upper = [s.upper() for s in (exclude_substrings or [])]
    rows: list[dict[str, Any]] = []
    seen_names: set[str] = set()
    offset = 0

    session = requests.Session()
    session.headers.update({"Accept": "application/json"})

    while len(rows) < max_records:
        params = {
            "max_phase": 4,
            "molecule_type": "Small molecule",
            "limit": min(page_size, 1000),
            "offset": offset,
        }
        url = f"{api_base}/molecule.json"
        resp = session.get(url, params=params, timeout=30)
        resp.raise_for_status()
        payload = resp.json()
        molecules = payload.get("molecules", [])
        if not molecules:
            break

        for mol in molecules:
            pref_name = mol.get("pref_name")
            structs = mol.get("molecule_structures") or {}
            smiles = structs.get("canonical_smiles")
            if not pref_name or not smiles:
                continue

            name_upper = str(pref_name).strip().upper()
            if name_upper in seen_names:
                continue
            if any(bad in name_upper for bad in exclude_upper):
                continue
            # Skip multi-component mixtures/salts with heavy metals unless explicitly desired
            if "[Pt" in smiles or "[Gd" in smiles or "[Tc" in smiles:
                continue

            props = mol.get("molecule_properties") or {}
            mw = props.get("full_mwt")
            try:
                mw_val = float(mw) if mw is not None else None
            except (TypeError, ValueError):
                mw_val = None

            # Filter typical small-molecule drug-like range (100 - 1200 Da)
            if mw_val is not None and (mw_val < 100.0 or mw_val > 1200.0):
                continue

            seen_names.add(name_upper)
            rows.append(
                {
                    "chembl_id": mol.get("molecule_chembl_id"),
                    "drug_name": str(pref_name).strip().title(),
                    "drug_name_upper": name_upper,
                    "smiles": str(smiles).strip(),
                    "molecular_weight": mw_val,
                    "oral": bool(mol.get("oral", False)),
                    "parenteral": bool(mol.get("parenteral", False)),
                    "topical": bool(mol.get("topical", False)),
                    "black_box_warning": bool(mol.get("black_box_warning", False)),
                    "first_approval": mol.get("first_approval"),
                    "atc_codes": ";".join(mol.get("atc_classifications") or []),
                }
            )
            if len(rows) >= max_records:
                break

        page_meta = payload.get("page_meta") or {}
        if not page_meta.get("next"):
            break
        offset += page_size
        time.sleep(0.15)

    df = pd.DataFrame(rows)
    # Prioritize systemic oral/parenteral agents without black-box warnings near the top for pilot screens
    if not df.empty:
        df["is_systemic"] = df["oral"] | df["parenteral"]
        df = df.sort_values(
            by=["is_systemic", "black_box_warning", "first_approval"],
            ascending=[False, True, False],
            na_position="last",
        ).reset_index(drop=True)

    output_csv.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(output_csv, index=False)
    return df
