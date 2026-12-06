#!/usr/bin/env python3
"""Step 5 (Local Mac): Zero-wet-lab real-world validation via OpenFDA FAERS & DrugComb v1.5."""

from __future__ import annotations

import argparse
from pathlib import Path

import pandas as pd

from cisprotect.config import load_config, resolve_path
from cisprotect.validation.drugcomb import extract_cisplatin_synergy_from_drugcomb
from cisprotect.validation.faers import OpenFdaFaersClient


def main() -> None:
    parser = argparse.ArgumentParser(description="Validate candidates in OpenFDA FAERS & DrugComb v1.5.")
    parser.add_argument("--config", type=str, default=None)
    parser.add_argument("--run-faers-controls", action="store_true", help="Include positive nephrotoxin & clinical benchmarks")
    parser.add_argument("--pareto-csv", type=str, default=None, help="Optional Phase 2 pareto rankings CSV")
    parser.add_argument("--top-n-pareto", type=int, default=25, help="How many top Pareto candidates to query in FAERS")
    parser.add_argument("--drugcomb-csv", type=str, default=None, help="Optional local DrugComb summary_v_1_5.csv")
    parser.add_argument("--openfda-api-key", type=str, default=None, help="Optional OpenFDA API key for higher rate limits")
    args = parser.parse_args()

    cfg = load_config(args.config)
    res_dir = resolve_path(cfg, "results_dir")
    faers_cfg = cfg["faers"]

    drugs_to_test: list[str] = []
    role_map: dict[str, str] = {}

    if args.run_faers_controls or not args.pareto_csv:
        for d in faers_cfg["positive_nephrotoxin_controls"]:
            du = d.strip().upper()
            drugs_to_test.append(du)
            role_map[du] = "positive_nephrotoxin_control"
        for d in faers_cfg["exploratory_protective_benchmarks"]:
            du = d.strip().upper()
            if du.startswith("STATIN_PROXY"):
                continue
            if du not in role_map:
                drugs_to_test.append(du)
                role_map[du] = "clinical_benchmark"

    pareto_path = Path(args.pareto_csv) if args.pareto_csv else (res_dir / "phase2_pareto_rankings.csv")
    if pareto_path.exists():
        p_df = pd.read_csv(pareto_path)
        top_cands = (
            p_df.loc[p_df["passes_oncology_safety"], "candidate_drug"]
            .head(args.top_n_pareto)
            .astype(str)
            .str.upper()
            .tolist()
        )
        for d in top_cands:
            if d not in role_map:
                drugs_to_test.append(d)
                role_map[d] = "cellgemma_pareto_candidate"

    print(f"Querying OpenFDA FAERS cisplatin-AKI cohort for {len(drugs_to_test)} drugs...")
    client = OpenFdaFaersClient(
        api_url=faers_cfg["api_url"],
        index_drug=faers_cfg["index_drug"],
        aki_smq_terms=faers_cfg["aki_smq_terms"],
        api_key=args.openfda_api_key,
    )
    faers_df = client.evaluate_candidate_drugs(
        drug_names=drugs_to_test,
        role_map=role_map,
        min_coexposure=int(faers_cfg["min_coexposure_reports"]),
    )
    out_faers = res_dir / "faers_cisplatin_aki_validation.csv"
    faers_df.to_csv(out_faers, index=False)
    print(f"\n=== OpenFDA FAERS Cisplatin-AKI Disproportionality Results ({out_faers}) ===")
    cols = [
        c
        for c in (
            "drug_name",
            "role",
            "coexposure_total",
            "aki_with_drug_a",
            "aki_rate_with_drug",
            "ror",
            "ror_ci_low",
            "ror_ci_high",
            "fdr_bh",
            "signal_class",
        )
        if c in faers_df.columns
    ]
    print(faers_df[cols].to_string(index=False))

    if args.drugcomb_csv:
        print(f"\nScanning DrugComb v1.5 ({args.drugcomb_csv}) for empirical cisplatin synergy/non-antagonism...")
        dc_df = extract_cisplatin_synergy_from_drugcomb(
            drugcomb_csv=Path(args.drugcomb_csv),
            candidate_drugs=drugs_to_test,
        )
        out_dc = res_dir / "drugcomb_cisplatin_synergy.csv"
        dc_df.to_csv(out_dc, index=False)
        print(dc_df.to_string(index=False))


if __name__ == "__main__":
    main()
