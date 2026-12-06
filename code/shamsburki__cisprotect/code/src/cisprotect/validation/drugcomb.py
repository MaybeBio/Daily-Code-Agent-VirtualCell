"""DrugComb v1.5 empirical cancer drug-combination synergy verifier.

Streams `summary_v_1_5.csv` (~1.4 GB from Zenodo 15235991 / drugcomb.fimm.fi) in memory-safe chunks
to verify that candidate cytoprotectants do NOT antagonize cisplatin killing in human cancer lines.
"""

from __future__ import annotations

from pathlib import Path
from typing import Iterable

import numpy as np
import pandas as pd


def extract_cisplatin_synergy_from_drugcomb(
    drugcomb_csv: Path,
    candidate_drugs: Iterable[str] | None = None,
    chunksize: int = 100_000,
    antagonism_threshold: float = -5.0,
    synergy_threshold: float = 5.0,
) -> pd.DataFrame:
    """Summarize empirical ZIP/Bliss/Loewe/HSA synergy scores with cisplatin across cancer cell lines."""
    drugcomb_csv = Path(drugcomb_csv)
    if not drugcomb_csv.exists():
        raise FileNotFoundError(
            f"DrugComb CSV not found at {drugcomb_csv}. Download `summary_v_1_5.csv` from "
            "https://zenodo.org/records/15235991 or https://drugcomb.fimm.fi/jing/summary_v_1_5.csv"
        )

    cand_set = {d.strip().upper() for d in candidate_drugs} if candidate_drugs else None
    matched_chunks: list[pd.DataFrame] = []

    usecols = [
        "drug_row",
        "drug_col",
        "cell_line_name",
        "tissue_name",
        "synergy_zip",
        "synergy_bliss",
        "synergy_loewe",
        "synergy_hsa",
    ]

    for chunk in pd.read_csv(drugcomb_csv, usecols=lambda c: c in usecols, chunksize=chunksize, low_memory=False):
        r_up = chunk["drug_row"].astype(str).str.strip().str.upper()
        c_up = chunk["drug_col"].astype(str).str.strip().str.upper()
        is_cisp = (r_up == "CISPLATIN") | (c_up == "CISPLATIN")
        sub = chunk.loc[is_cisp].copy()
        if sub.empty:
            continue
        sub["partner_drug"] = np.where(
            r_up.loc[is_cisp] == "CISPLATIN",
            c_up.loc[is_cisp],
            r_up.loc[is_cisp],
        )
        if cand_set is not None:
            sub = sub.loc[sub["partner_drug"].isin(cand_set)]
        if not sub.empty:
            matched_chunks.append(sub)

    if not matched_chunks:
        return pd.DataFrame(
            columns=[
                "partner_drug",
                "n_screens",
                "n_cell_lines",
                "median_zip",
                "median_bliss",
                "median_loewe",
                "median_hsa",
                "oncology_verdict",
            ]
        )

    combined = pd.concat(matched_chunks, ignore_index=True)
    for col in ("synergy_zip", "synergy_bliss", "synergy_loewe", "synergy_hsa"):
        if col in combined.columns:
            combined[col] = pd.to_numeric(combined[col], errors="coerce")

    agg = (
        combined.groupby("partner_drug", as_index=False)
        .agg(
            n_screens=("partner_drug", "count"),
            n_cell_lines=("cell_line_name", "nunique"),
            median_zip=("synergy_zip", "median"),
            median_bliss=("synergy_bliss", "median"),
            median_loewe=("synergy_loewe", "median"),
            median_hsa=("synergy_hsa", "median"),
        )
    )

    def _verdict(r: pd.Series) -> str:
        scores = [v for v in (r["median_zip"], r["median_bliss"], r["median_hsa"]) if pd.notna(v)]
        if not scores:
            return "UNKNOWN"
        med = float(np.median(scores))
        if med <= antagonism_threshold:
            return "ANTAGONISTIC_REJECT"
        if med >= synergy_threshold:
            return "SYNERGISTIC_BONUS"
        return "NEUTRAL_SAFE"

    agg["oncology_verdict"] = agg.apply(_verdict, axis=1)
    return agg.sort_values(by=["oncology_verdict", "median_zip"], ascending=[True, False]).reset_index(drop=True)
