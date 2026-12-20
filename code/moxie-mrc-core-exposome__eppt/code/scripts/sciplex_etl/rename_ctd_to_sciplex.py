"""Rename CTD gene list CSVs to match h5ad perturbation names.

Each CTD filename is manually matched to the SciPlex perturbation column.
Outputs a mapping JSON and renames files in place.

Run: python scripts/rename_ctd_to_sciplex.py
"""

import os
import json
import shutil

# Manual mapping: CTD filename -> h5ad perturbation name
# Matched by hand using drug name, synonym, brand name, and CAS context.
# CTD files that are duplicates (same drug, different synonym) are noted.
CTD_TO_SCIPLEX = {
    "17-DMAG": "Alvespimycin (17-DMAG) HCl",
    "2-MeOE2": "2-Methoxyestradiol (2-MeOE2)",
    "ABT-737": "ABT-737",
    "AG-14361": "AG-14361",
    "AMG-900": "AMG-900",
    "AR-42": "AR-42",
    "AT9283": "AT9283",
    "AZD1480": "AZD1480",
    "Abexinostat": "Abexinostat (PCI-24781)",
    "Acadesine": "AICAR (Acadesine)",
    "Alendronate sodium trihydrate": "Alendronate sodium trihydrate",
    "Alisertib": "Alisertib (MLN8237)",
    "Aminoglutethimide": "Aminoglutethimide ",
    "Amisulpride": "Amisulpride",
    "Anacardic Acid": "Anacardic Acid",
    "Andarine": "Andarine",
    "Avagacestat": "Avagacestat (BMS-708163)",
    "Azacitidine": "Azacitidine ",
    "BMS-536924": "BMS-536924",
    "BMS-599626": "AC480 (BMS-599626)",
    "BMS-708163": "Avagacestat (BMS-708163)",
    "BMS-754807": "BMS-754807",
    "BRD4770": "BRD4770",
    "Barasertib": "Barasertib (AZD1152-HQPA)",
    "Baricitinib": "Baricitinib (LY3009104, INCB028050)",
    "Belinostat": "Belinostat (PXD101)",
    "Bisindolylmaleimide IX": "Bisindolylmaleimide IX (Ro 31-8220 Mesylate)",
    "Bosutinib": "Bosutinib (SKI-606)",
    "Busulfan": "Busulfan ",
    "CEP-33779": "CEP-33779",
    "CUDC-907": "CUDC-907",
    "Capecitabine": "Capecitabine ",
    "Celecoxib": "Celecoxib",
    "Cimetidine": "Cimetidine ",
    "Costunolide": "Costunolide",
    "Crizotinib": "Crizotinib (PF-02341066)",
    "Curcumin": "Curcumin",
    "Dacinostat": "Dacinostat (LAQ824)",
    "Daphnetin": "Daphnetin",
    "Dasatinib": "Dasatinib",
    "Disulfiram": "Disulfiram ",
    "Divalproex Sodium": "Divalproex Sodium",
    "Droxinostat": "Droxinostat",
    "Ellagic acid": "Ellagic acid",
    "Entacapone": "Entacapone",
    "Entinostat": "Entinostat (MS-275)",
    "Enzastaurin": "Enzastaurin (LY317615)",
    "Epothilone A": "Epothilone A",
    "FLLL32": "FLLL32",
    "Fasudil": "Fasudil (HA-1077) HCl",
    "Fedratinib": "Fedratinib (SAR302503, TG101348)",
    "Flavopiridol": "Flavopiridol HCl",
    "Fluorouracil": "Fluorouracil (5-Fluoracil, 5-FU)",
    "Fulvestrant": "Fulvestrant",
    "Gandotinib": "Gandotinib (LY2784544)",
    "INO-1001": "INO-1001 (3-Aminobenzamide)",
    "JQ1": "(+)-JQ1",
    "Ki16425": "Ki16425",
    "Lapatinib": "Lapatinib (GW-572016) Ditosylate",
    "Lenalidomide": "Lenalidomide (CC-5013)",
    "Lomustine": "Lomustine ",
    "Luminespib": "Luminespib (AUY-922, NVP-AUY922)",
    "M344": "M344",
    "MC1568": "MC1568",
    "Maraviroc": "Maraviroc",
    "Mercaptopurine": "Mercaptopurine (6-MP)",
    "Mesna": "Mesna ",
    "Mocetinostat": "Mocetinostat (MGCD0103)",
    "Momelotinib": "Momelotinib (CYT387)",
    "NVP-BSK805": "NVP-BSK805 2HCl",
    "Navitoclax": "Navitoclax (ABT-263)",
    "Nilotinib": "Nilotinib (AMN-107)",
    "Nintedanib": "Nintedanib (BIBF 1120)",
    "Obatoclax Mesylate": "Obatoclax Mesylate (GX15-070)",
    "Ofloxacin": "Ofloxacin",
    "PD173074": "PD173074",
    "PD98059": "PD98059",
    "PF-3845": "PF-3845",
    "PF-573228": "PF-573228",
    "PJ34": "PJ34",
    "Panobinostat": "Panobinostat (LBH589)",
    "Patupilone": "Patupilone (EPO906, Epothilone B)",
    "Pelitinib": "Pelitinib (EKB-569)",
    "Pirarubicin": "Pirarubicin",
    "Pracinostat": "Pracinostat (SB939)",
    "Prednisone": "Prednisone ",
    "Quercetin": "Quercetin",
    "RG108": "RG108",
    "Raltitrexed": "Raltitrexed",
    "Ramelteon": "Ramelteon",
    "Regorafenib": "Regorafenib (BAY 73-4506)",
    "Resveratrol": "Resveratrol",
    "Rigosertib": "Rigosertib (ON-01910)",
    "Roscovitine": "Roscovitine (Seliciclib,CYC202)",
    "Roxadustat": "Roxadustat (FG-4592)",
    "Rucaparib": "Rucaparib (AG-014699,PF-01367338) phosphate",
    "Ruxolitinib": "Ruxolitinib (INCB018424)",
    "S-Ruxolitinib": "S-Ruxolitinib (INCB018424)",
    "S3I-201": "S3I-201",
    "SB431542": "SB431542",
    "SL-327": "SL-327",
    "SRT1720": "SRT1720 HCl",
    "SRT3025": "SRT3025 HCl",
    "Selisistat": "Selisistat (EX 527)",
    "Sirtinol": "Sirtinol",
    "Sodium Phenylbutyrate": "Sodium Phenylbutyrate",
    "Sodium valproate": "Valproic acid sodium salt (Sodium valproate)",
    "Sorafenib Tosylate": "Sorafenib Tosylate",
    "Streptozotocin": "Streptozotocin (STZ)",
    "TGX-221": "TGX-221",
    "Tacedinaline": "Tacedinaline (CI994)",
    "Tanespimycin": "Tanespimycin (17-AAG)",
    "Temsirolimus": "Temsirolimus (CCI-779, NSC 683864)",
    "Thalidomide": "Thalidomide",
    "Thiotepa": "Thiotepa",
    "Tofacitinib": "Tofacitinib (CP-690550) Citrate",
    "Toremifene": "Toremifene Citrate",
    "Tozasertib": "Tozasertib (VX-680, MK-0457)",
    "Trametinib": "Trametinib (GSK1120212)",
    "Tranylcypromine": "Tranylcypromine (2-PCPA) HCl",
    "Triamcinolone Acetonide": "Triamcinolone Acetonide",
    "Trichostatin A": "Trichostatin A (TSA)",
    "Tubastatin A": "Tubastatin A HCl",
    "Tyrphostin_B42": "AG-490 (Tyrphostin B42)",
    "UNC0379": "UNC0379",
    "Vandetanib": "Vandetanib (ZD6474)",
    "Veliparib": "Veliparib (ABT-888)",
    "WP1066": "WP1066",
    "XAV-939": "XAV-939",
    "YM155": "YM155 (Sepantronium Bromide)",
    "ZM 447439": "ZM 447439",
    "Zileuton": "Zileuton",
}


def main():
    ctd_dir = "path/to/ctd_genelists_filtered"
    output_dir = "path/to/ctd_genelists_renamed"
    os.makedirs(output_dir, exist_ok=True)

    # Save mapping as JSON
    mapping_path = "path/to/ctd_to_sciplex_mapping.json"
    with open(mapping_path, "w") as f:
        json.dump(CTD_TO_SCIPLEX, f, indent=2, sort_keys=True)
    print(f"Saved mapping to {mapping_path}")

    # Copy and rename CSVs
    copied = 0
    missing = 0
    for ctd_name, sciplex_name in CTD_TO_SCIPLEX.items():
        src = os.path.join(ctd_dir, f"{ctd_name}_genelist.csv")
        if not os.path.exists(src):
            print(f"  MISSING: {src}")
            missing += 1
            continue
        safe_name = sciplex_name.strip().replace("/", "_").replace("?", "")
        dst = os.path.join(output_dir, f"{safe_name}_genelist.csv")
        shutil.copy2(src, dst)
        copied += 1

    print(f"\nCopied {copied} files to {output_dir}")
    print(f"Missing: {missing}")

    # Identify duplicates (same drug, different CTD synonym)
    seen = {}
    for ctd_name, sciplex_name in CTD_TO_SCIPLEX.items():
        if sciplex_name not in seen:
            seen[sciplex_name] = [ctd_name]
        else:
            seen[sciplex_name].append(ctd_name)

    duplicates = {k: v for k, v in seen.items() if len(v) > 1}
    if duplicates:
        print("\nDuplicate CTD files (same drug, different synonym):")
        for drug, files in duplicates.items():
            print(f"  {drug}: {files}")


if __name__ == "__main__":
    main()
