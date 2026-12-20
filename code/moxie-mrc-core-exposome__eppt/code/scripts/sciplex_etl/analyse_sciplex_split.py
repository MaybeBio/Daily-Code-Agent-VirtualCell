"""Analyze SciPlex drug data split and verify CTD-to-h5ad name matching.

Produces:
  1. Drug-by-drug cell count and categorisation (high/low data)
  2. Verification that CTD gene lists link to h5ad perturbation names

Run: python scripts/analyse_sciplex_split.py
"""

import json
import scanpy as sc

H5AD_PATH = "path/to/sciplex3_processed.h5ad"
MAPPING_PATH = "path/to/ctd_to_sciplex_mapping.json"
EXCLUDED_DRUGS = {
    "A-366",
    "AG-14361",
    "AZ 960",
    "Altretamine",
    "Aurora A Inhibitor I",
    "BMS-265246",
    "BMS-911543",
    "CUDC-101",
    "CYC116",
    "Carmofur",
    "Cediranib (AZD2171)",
    "Cerdulatinib (PRT062070, PRT2070)",
    "Clevudine ",
    "Cyclocytidine HCl",
    "Danusertib (PHA-739358)",
    "EED226",
    "ENMD-2076",
    "ENMD-2076 L-(+)-Tartaric acid ",
    "Filgotinib (GLPG0634)",
    "G007-LK",
    "GSK J1",
    "GSK-LSD1 2HCl",
    "GSK1070916",
    "Givinostat (ITF2357)",
    "Glesatinib?(MGCD265)",
    "Hesperadin",
    "IOX2",
    "ITSA-1 (ITSA1)",
    "Iniparib (BSI-201)",
    "Ivosidenib (AG-120)",
    "JNJ-26854165 (Serdemetan)",
    "JNJ-7706621",
    "KW-2449",
    "Ki8751",
    "Linifanib (ABT-869)",
    "MK-0752",
    "MK-5108 (VX-689)",
    "MLN8054",
    "Meprednisone",
    "Motesanib Diphosphate (AMG-706)",
    "PCI-34051",
    "PFI-1 (PF-6405761)",
    "PHA-680632",
    "Quisinostat (JNJ-26481585) 2HCl",
    "Resminostat",
    "SGI-1776 free base",
    "SNS-314",
    "SRT2104 (GSK2245840)",
    "Sorafenib Tosylate",
    "TAK-901",
    "TG101209",
    "TMP195",
    "Tazemetostat (EPZ-6438)",
    "Tie2 kinase inhibitor",
    "Tucidinostat (Chidamide)",
    "UNC0631",
    "UNC1999",
    "WHI-P154",
}


def main():
    # Load data
    print("Loading processed h5ad...")
    adata = sc.read_h5ad(H5AD_PATH)

    with open(MAPPING_PATH) as f:
        mapping = json.load(f)

    # Build reverse mapping: sciplex_name -> ctd_filename
    sciplex_to_ctd = {v.strip(): k for k, v in mapping.items()}

    # Get all drugs in h5ad (excluding control)
    drugs_in_h5ad = sorted(
        [p for p in adata.obs["perturbation"].unique() if p != "control"]
    )

    # Get all drugs that have CTD gene lists
    drugs_with_ctd = set(sciplex_to_ctd.keys())

    # Classify each drug
    drug_stats = []
    for drug in drugs_in_h5ad:
        n_cells = int((adata.obs["perturbation"] == drug).sum())
        has_ctd = drug.strip() in drugs_with_ctd
        is_excluded = drug in EXCLUDED_DRUGS
        ctd_name = sciplex_to_ctd.get(drug.strip(), "NO MATCH")
        drug_stats.append(
            {
                "drug": drug,
                "n_cells": n_cells,
                "has_ctd": has_ctd,
                "ctd_file": ctd_name,
                "excluded": is_excluded,
            }
        )

    # Sort by cell count
    drug_stats.sort(key=lambda x: x["n_cells"], reverse=True)

    # Print analysis
    print(f"\n{'=' * 70}")
    print("SCIPLEX DRUG ANALYSIS")
    print(f"{'=' * 70}")
    print(f"Total drugs in h5ad: {len(drugs_in_h5ad)}")
    print(f"Drugs with CTD gene lists: {sum(1 for d in drug_stats if d['has_ctd'])}")
    print(f"Drugs excluded: {len(EXCLUDED_DRUGS)}")

    # CTD name matching verification
    print(f"\n{'=' * 70}")
    print("CTD NAME MATCHING VERIFICATION")
    print(f"{'=' * 70}")
    unmatched = [d for d in drug_stats if not d["has_ctd"] and not d["excluded"]]
    if unmatched:
        print(f"UNMATCHED (no CTD, not excluded): {len(unmatched)}")
        for d in unmatched:
            print(f"  {d['drug']} ({d['n_cells']:,} cells)")
    else:
        print("All non-excluded drugs have CTD gene list matches.")

    matched_excluded = [d for d in drug_stats if d["has_ctd"] and d["excluded"]]
    if matched_excluded:
        print(f"\nExcluded but HAS CTD gene list: {len(matched_excluded)}")
        for d in matched_excluded:
            print(f"  {d['drug']} -> {d['ctd_file']}")

    # Data split analysis
    print(f"\n{'=' * 70}")
    print("DATA SPLIT ANALYSIS")
    print(f"{'=' * 70}")

    active_drugs = [d for d in drug_stats if not d["excluded"]]
    total_cells = sum(d["n_cells"] for d in active_drugs)

    # High data threshold: median cell count
    cell_counts = [d["n_cells"] for d in active_drugs]
    cell_counts.sort()
    median_cells = cell_counts[len(cell_counts) // 2]
    p75_cells = cell_counts[int(len(cell_counts) * 0.75)]

    print(f"\nActive drugs: {len(active_drugs)}")
    print(f"Total cells: {total_cells:,}")
    print(f"Median cells per drug: {median_cells:,}")
    print(f"75th percentile: {p75_cells:,}")
    print(f"Min: {cell_counts[0]:,}")
    print(f"Max: {cell_counts[-1]:,}")

    # Suggest threshold
    threshold = p75_cells
    high_data = [d for d in active_drugs if d["n_cells"] >= threshold]
    low_data = [d for d in active_drugs if d["n_cells"] < threshold]
    high_cells = sum(d["n_cells"] for d in high_data)
    low_cells = sum(d["n_cells"] for d in low_data)

    print(f"\nSuggested threshold (75th percentile): {threshold:,} cells")
    print(
        f"  High data: {len(high_data)} drugs, {high_cells:,} cells ({high_cells / total_cells * 100:.1f}%)"
    )
    print(
        f"  Low data:  {len(low_data)} drugs, {low_cells:,} cells ({low_cells / total_cells * 100:.1f}%)"
    )

    print(f"\n{'=' * 70}")
    print("HIGH DATA DRUGS (Phase 1)")
    print(f"{'=' * 70}")
    for d in high_data:
        print(f"  {d['n_cells']:>6,}  {d['drug']}")

    print(f"\n{'=' * 70}")
    print("LOW DATA DRUGS (Phase 2 only)")
    print(f"{'=' * 70}")
    for d in low_data:
        print(f"  {d['n_cells']:>6,}  {d['drug']}")

    # Save for use by training script
    output = {
        "high_data_drugs": [d["drug"] for d in high_data],
        "low_data_drugs": [d["drug"] for d in low_data],
        "all_active_drugs": [d["drug"] for d in active_drugs],
        "threshold": threshold,
        "total_cells": total_cells,
    }
    out_path = "path/to/sciplex_drug_split.json"
    with open(out_path, "w") as f:
        json.dump(output, f, indent=2)
    print(f"\nSaved split to {out_path}")


if __name__ == "__main__":
    main()
