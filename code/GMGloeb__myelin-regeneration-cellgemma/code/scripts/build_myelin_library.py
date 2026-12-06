"""Step 2: Resolve canonical PubChem SMILES & audit RDKit physicochemical + PAINS/Brenk alerts
for the 24-compound Myelin Regeneration, Sterol-8,9 Axis, & Pyroptosis-Sparing Library.
"""

from __future__ import annotations

import time
import urllib.parse
from pathlib import Path

import pandas as pd
import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, QED, rdMolDescriptors

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-myelin-regeneration")
OUT_CSV = BASE / "data" / "myelin_drug_library.csv"

# 24 compounds across 6 mechanistic classes
LIBRARY_SPEC = [
    # 1. Clinical Muscarinic / Histamine Remyelinating Standards
    ("Clemastine", "Muscarinic_Histamine_Remyel", "CHRM1/H1R/EBP", 1.0, "GSE297672 / Mei2014 / TRAP-MS"),
    ("Benztropine", "Muscarinic_Histamine_Remyel", "CHRM1/CHRM3/EBP", 1.5, "Deshmukh2013"),
    ("Oxybutynin", "Muscarinic_Histamine_Remyel", "CHRM1/CHRM3", 5.0, "OPCScreen_mAChR"),
    ("Quetiapine", "Muscarinic_Histamine_Remyel", "D2/5HT2A/OPCDiff", 1.0, "ClinicalTrial_MS"),
    # 2. Selective 8,9-Unsaturated Sterol / EBP & CYP51 Axis
    ("TASIN-1", "Sterol_EBP_CYP51", "EBP_Selective", 0.5, "Hubler2018_Nature"),
    ("Bazedoxifene", "Sterol_EBP_CYP51", "EBP/SERM_Clinical", 0.5, "Rankin2019_Clinical"),
    ("Tamoxifen", "Sterol_EBP_CYP51", "EBP/SERM", 1.0, "Gonzalez2016_Clinical"),
    ("U18666A", "Sterol_EBP_CYP51", "EBP_CoCrystal_6OHT", 1.0, "PDB_6OHT_Ref"),
    ("Miconazole", "Sterol_EBP_CYP51", "CYP51A1_Inhibitor", 1.0, "Najm2015_Nature"),
    ("Ketoconazole", "Sterol_EBP_CYP51", "CYP51A1_CoCrystal_3LD6", 1.0, "Hubler2018_3LD6"),
    # 3. Nuclear Receptor, Thyroid, & Sirtuin OPC Drivers
    ("Sobetirome", "Nuclear_Thyroid_Sirtuin", "THRB_Selective", 0.1, "Hartley2019_JCIInsight"),
    ("Liothyronine", "Nuclear_Thyroid_Sirtuin", "THRA/THRB_T3_Ctrl", 0.05, "PositiveCtrl_OPCDiff"),
    ("Bexarotene", "Nuclear_Thyroid_Sirtuin", "RXRG_Agonist", 1.0, "Huang2011_CCMR1"),
    ("T0901317", "Nuclear_Thyroid_Sirtuin", "LXR_NR1H3_Agonist", 1.0, "Meffre2015_Remyel"),
    # 4. Tankyrase / AMPK / Stress-Resilient Remyelination
    ("XAV939", "Wnt_AMPK_Metabolic", "TNKS1/2_Axin", 1.0, "GSE297672 / Organoid"),
    ("Clobetasol", "Wnt_AMPK_Metabolic", "SMO/GR_Remyel", 1.0, "Najm2015_Nature"),
    ("Metformin", "Wnt_AMPK_Metabolic", "AMPK_OPC_Rejuvenation", 100.0, "Neumann2019_CellStemCell"),
    ("Nicotinamide", "Wnt_AMPK_Metabolic", "NAD_SIRT2_Circadian", 1000.0, "GSE330029_BMAL1_SIRT2"),
    # 5. Pyroptosis, P2RX7, & Glial-Toxicity Buffers
    ("JNJ-47965567", "Pyroptosis_Glial_Buffer", "P2RX7_BrainPenetrant", 1.0, "PMID40371642_Rescue"),
    ("MCC950", "Pyroptosis_Glial_Buffer", "NLRP3_Inflammasome", 1.0, "PyroptosisBlockade"),
    ("Dimethyl fumarate", "Pyroptosis_Glial_Buffer", "NRF2/GSDMD_ClinicalMS", 10.0, "FDA_MS_Standard"),
    ("TUDCA", "Pyroptosis_Glial_Buffer", "ER_Stress_Chaperone", 100.0, "NeuroprotectiveClinical"),
    # 6. Negative Controls (Demyelination & Pyroptosis Triggers)
    ("Cuprizone", "Negative_Demyel_Pyro", "CopperChelator_OLDeath", 100.0, "DemyelinationModel"),
    ("Adenosine 5'-triphosphate", "Negative_Demyel_Pyro", "P2RX7_PyroptosisTrigger", 1000.0, "GSE268150_ATP_Trigger"),
]

# Fallback names if PubChem query differs slightly
ALIASES = {
    "TASIN-1": ["TASIN-1", "TASIN 1", "N-[4-[[2-[4-(trifluoromethyl)phenyl]acetyl]amino]phenyl]-4-methoxybenzamide"],
    "T0901317": ["T0901317", "T 0901317", "TO901317"],
    "JNJ-47965567": ["JNJ-47965567", "JNJ 47965567"],
    "TUDCA": ["Tauroursodeoxycholic acid", "TUDCA"],
    "Adenosine 5'-triphosphate": ["Adenosine triphosphate", "Adenosine 5'-triphosphate"],
    "U18666A": ["U18666A", "U-18666A"],
}


def resolve_pubchem(name: str) -> tuple[int, str]:
    candidates = ALIASES.get(name, [name])
    for cand in candidates:
        q = urllib.parse.quote(cand, safe="")
        url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q}/property/CanonicalSMILES,IsomericSMILES,ConnectivitySMILES/JSON"
        r = requests.get(url, timeout=20)
        if r.status_code == 200:
            props = r.json()["PropertyTable"]["Properties"][0]
            cid = int(props["CID"])
            smi = props.get("CanonicalSMILES") or props.get("IsomericSMILES") or props.get("ConnectivitySMILES")
            if smi:
                return cid, smi
        time.sleep(0.2)
    raise RuntimeError(f"Failed PubChem resolution for {name}")


def main() -> None:
    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    # Import SA scorer via RDKit contrib if available, else compute clean fallback
    try:
        from rdkit.Contrib.SA_Score import sascorer  # type: ignore
        def sa_fn(m): return float(sascorer.calculateScore(m))
    except Exception:
        from rdkit.Chem import RDConfig
        import sys
        sys.path.append(str(Path(RDConfig.RDContribDir) / "SA_Score"))
        import sascorer  # type: ignore
        def sa_fn(m): return float(sascorer.calculateScore(m))

    rows = []
    for name, mcls, target, conc, origin in LIBRARY_SPEC:
        cid, raw_smi = resolve_pubchem(name)
        mol = Chem.MolFromSmiles(raw_smi)
        assert mol is not None, f"RDKit failed on {name}: {raw_smi}"
        # Desalt to largest organic fragment (e.g. if chloride salt)
        frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
        mol = max(frags, key=lambda m: m.GetNumHeavyAtoms())
        can_smi = Chem.MolToSmiles(mol, isomericSmiles=False, canonical=True)

        pains_matches = pains_cat.GetMatches(mol)
        brenk_matches = brenk_cat.GetMatches(mol)
        rows.append({
            "compound_name": name,
            "pubchem_cid": cid,
            "mech_class": mcls,
            "sub_target": target,
            "concentration_um": conc,
            "source_origin": origin,
            "canonical_smiles": can_smi,
            "mw": round(float(Descriptors.MolWt(mol)), 2),
            "clogp": round(float(Descriptors.MolLogP(mol)), 3),
            "tpsa": round(float(rdMolDescriptors.CalcTPSA(mol)), 2),
            "hbd": int(rdMolDescriptors.CalcNumHBD(mol)),
            "hba": int(rdMolDescriptors.CalcNumHBA(mol)),
            "rot_bonds": int(rdMolDescriptors.CalcNumRotatableBonds(mol)),
            "qed": round(float(QED.qed(mol)), 3),
            "sa_score": round(sa_fn(mol), 3),
            "n_pains": len(pains_matches),
            "pains_alerts": "; ".join(m.GetDescription() for m in pains_matches) if pains_matches else "None",
            "n_brenk": len(brenk_matches),
            "brenk_alerts": "; ".join(m.GetDescription() for m in brenk_matches) if brenk_matches else "None",
        })
        time.sleep(0.25)

    df = pd.DataFrame(rows)
    df.to_csv(OUT_CSV, index=False)
    print(f"Saved {len(df)} PubChem/RDKit-audited compounds to {OUT_CSV}")
    print(df[["compound_name", "pubchem_cid", "mech_class", "mw", "clogp", "qed", "n_pains", "n_brenk", "brenk_alerts"]].to_string(index=False))


if __name__ == "__main__":
    main()
