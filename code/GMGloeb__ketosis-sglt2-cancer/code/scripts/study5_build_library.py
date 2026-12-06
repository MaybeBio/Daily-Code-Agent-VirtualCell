"""Study 5 Step 2: Build 24-compound Ketosis, SGLT2i, and Anti-Warburg Chemical Library
verified via PubChem REST resolution and audited with RDKit physicochemical descriptors + PAINS.
"""

from __future__ import annotations

import json
import subprocess
from pathlib import Path

import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, FilterCatalog, QED, RDConfig
import sys

sys.path.append(str(Path(RDConfig.RDContribDir) / "SA_Score"))
import sascorer  # type: ignore

BASE = Path("/Users/garrettgloeb/.gemini/antigravity/scratch/cellgemma-studies")
DATA_DIR = BASE / "data"
PUBCHEM_SCRIPT = "/Users/garrettgloeb/.gemini/config/plugins/chemistry/skills/pubchem_database/scripts/pubchem_api.py"
UV_BIN = "/Users/garrettgloeb/.local/bin/uv"

CANDIDATES = [
    # SGLT2 Inhibitors (5)
    ("Canagliflozin", "SGLT2_Inhibitor", "SGLT2/ComplexI", 10.0, "Canagliflozin"),
    ("Dapagliflozin", "SGLT2_Inhibitor", "SGLT2_Selective", 10.0, "Dapagliflozin"),
    ("Empagliflozin", "SGLT2_Inhibitor", "SGLT2_Selective", 10.0, "Empagliflozin"),
    ("Ertugliflozin", "SGLT2_Inhibitor", "SGLT2_Selective", 10.0, "Ertugliflozin"),
    ("Sotagliflozin", "SGLT2_Inhibitor", "Dual_SGLT1_SGLT2", 10.0, "Sotagliflozin"),
    # Endogenous Ketones & Ketomimetics (4)
    ("Beta-Hydroxybutyrate", "Ketone_Ketomimetic", "Endogenous_BHB", 5000.0, "(R)-3-hydroxybutyric acid"),
    ("Acetoacetate", "Ketone_Ketomimetic", "Endogenous_AcAc", 5000.0, "acetoacetic acid"),
    ("Butyrate", "Ketone_Ketomimetic", "SCFA_HDACi", 1000.0, "butyric acid"),
    ("1,3-Butanediol", "Ketone_Ketomimetic", "Ketone_Precursor", 5000.0, "(R)-butane-1,3-diol"),
    # AMPK / PPARalpha Ketogenesis Activators (4)
    ("Metformin", "AMPK_FAO_Ketogenesis", "ComplexI_AMPK", 1000.0, "Metformin"),
    ("Phenformin", "AMPK_FAO_Ketogenesis", "ComplexI_AMPK", 10.0, "Phenformin"),
    ("AICAR", "AMPK_FAO_Ketogenesis", "Direct_AMPK", 500.0, "Acadesine"),
    ("Fenofibrate", "AMPK_FAO_Ketogenesis", "PPARalpha_FAO", 25.0, "Fenofibrate"),
    # Anti-Warburg Glycolysis / PDK / MCT / MPC Modulators (5)
    ("Dichloroacetate", "AntiWarburg_Flux", "PDK1_4_Inhibitor", 5000.0, "dichloroacetic acid"),
    ("2-Deoxy-D-glucose", "AntiWarburg_Flux", "HK2_Glycolysis", 2000.0, "2-deoxy-D-glucose"),
    ("Lonidamine", "AntiWarburg_Flux", "HK2_MCT_Mito", 50.0, "Lonidamine"),
    ("AZD3965", "AntiWarburg_Flux", "MCT1_Inhibitor", 1.0, "AZD3965"),
    ("UK-5099", "AntiWarburg_Flux", "MPC_Inhibitor", 10.0, "UK-5099"),
    # Fasting-Mimetic / Lipogenesis / Epigenetic (4)
    ("Rapamycin", "Fasting_Lipid_EZH2", "mTORC1_Fasting", 0.1, "Sirolimus"),
    ("Telaglenastat", "Fasting_Lipid_EZH2", "GLS1_Glutaminolysis", 1.0, "Telaglenastat"),
    ("Orlistat", "Fasting_Lipid_EZH2", "FASN_Lipogenesis", 10.0, "Orlistat"),
    ("Tazemetostat", "Fasting_Lipid_EZH2", "EZH2_Inhibitor", 1.0, "Tazemetostat"),
    # Hyperglycemic / Pro-Warburg Negative Controls (2)
    ("D-Glucose", "Negative_ProWarburg", "Glycolytic_Fuel", 10000.0, "D-glucose"),
    ("DMOG", "Negative_ProWarburg", "HIF1a_Stabilizer", 100.0, "Dimethyloxalylglycine"),
]


def resolve_pubchem(query_name: str, cache_dir: Path) -> tuple[str, str]:
    slug = "".join(c if c.isalnum() else "_" for c in query_name)
    out = cache_dir / f"{slug}.json"
    if not out.exists():
        cmd = [UV_BIN, "run", PUBCHEM_SCRIPT, "resolve", "--name", query_name, "--output", str(out)]
        subprocess.run(cmd, check=True, stdout=subprocess.DEVNULL, stderr=subprocess.DEVNULL)
    data = json.loads(out.read_text())
    props = (data.get("properties", {}).get("PropertyTable", {}).get("Properties") or [{}])[0]
    cid = str(props.get("CID") or (data.get("identifiers", {}).get("IdentifierList", {}).get("CID") or [""])[0])
    smiles = props.get("SMILES") or props.get("IsomericSMILES") or props.get("CanonicalSMILES") or props.get("ConnectivitySMILES") or ""
    if not smiles:
        raise ValueError(f"Empty SMILES for {query_name}: {data}")
    return f"CID:{cid}", smiles


def main() -> None:
    tmp_dir = DATA_DIR / "_tmp_pubchem_s5"
    tmp_dir.mkdir(parents=True, exist_ok=True)

    pains_params = FilterCatalog.FilterCatalogParams()
    pains_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
    pains_cat = FilterCatalog.FilterCatalog(pains_params)

    brenk_params = FilterCatalog.FilterCatalogParams()
    brenk_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
    brenk_cat = FilterCatalog.FilterCatalog(brenk_params)

    rows = []
    for name, mech_class, sub_target, conc_um, query in CANDIDATES:
        src, raw_smi = resolve_pubchem(query, tmp_dir)
        mol = Chem.MolFromSmiles(raw_smi)
        assert mol is not None, f"Invalid SMILES for {name}: {raw_smi}"
        can_smi = Chem.MolToSmiles(mol, canonical=True)
        mw = round(Descriptors.MolWt(mol), 2)
        clogp = round(Descriptors.MolLogP(mol), 3)
        tpsa = round(Descriptors.TPSA(mol), 2)
        hbd = Descriptors.NumHDonors(mol)
        hba = Descriptors.NumHAcceptors(mol)
        rotb = Descriptors.NumRotatableBonds(mol)
        qed_val = round(QED.qed(mol), 3)
        sa_val = round(sascorer.calculateScore(mol), 3)
        pains_hits = [m.GetDescription() for m in pains_cat.GetMatches(mol)]
        brenk_hits = [m.GetDescription() for m in brenk_cat.GetMatches(mol)]
        rows.append({
            "compound_name": name,
            "mech_class": mech_class,
            "sub_target": sub_target,
            "concentration_um": conc_um,
            "source_origin": src,
            "canonical_smiles": can_smi,
            "mw": mw,
            "clogp": clogp,
            "tpsa": tpsa,
            "hbd": hbd,
            "hba": hba,
            "rot_bonds": rotb,
            "qed": qed_val,
            "sa_score": sa_val,
            "n_pains": len(pains_hits),
            "pains_alerts": "; ".join(pains_hits) if pains_hits else "None",
            "brenk_alerts": "; ".join(brenk_hits) if brenk_hits else "None",
        })
        print(f"  [OK] {name:22s} | {src:14s} | QED={qed_val:.3f} | SA={sa_val:.2f} | PAINS={len(pains_hits)} | {can_smi[:45]}")

    df = pd.DataFrame(rows)
    out_csv = DATA_DIR / "study5_ketosis_cancer_library.csv"
    df.to_csv(out_csv, index=False)
    print(f"\nSaved {out_csv} ({len(df)} compounds, max_PAINS={df['n_pains'].max()}).")


if __name__ == "__main__":
    main()
