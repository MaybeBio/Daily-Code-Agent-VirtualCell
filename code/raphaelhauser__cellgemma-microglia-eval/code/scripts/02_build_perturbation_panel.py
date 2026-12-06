"""Build and validate the 43-perturbation neuro-longevity panel with PubChem SMILES, RDKit BBB/CNS MPO metrics, and PubMed counts."""

from __future__ import annotations

import json
import time
import urllib.parse
from pathlib import Path
from typing import Dict, List, Optional

import requests
from rdkit import Chem
from rdkit.Chem import Descriptors, QED, rdMolDescriptors

ROOT = Path(__file__).resolve().parent.parent
ASSETS_DIR = ROOT / "data" / "cellgemma_assets"
PROC_DIR = ROOT / "data" / "processed"

SMALL_MOLECULES = [
    # Longevity / mTOR / Autophagy
    {"id": "Rapamycin", "pubchem_query": "Sirolimus", "class": "mTOR / Autophagy", "role": "candidate", "expected": "positive"},
    {"id": "Everolimus", "pubchem_query": "Everolimus", "class": "mTOR / Autophagy", "role": "candidate", "expected": "positive"},
    {"id": "Torin 1", "pubchem_query": "Torin 1", "class": "mTOR / Autophagy", "role": "candidate", "expected": "positive"},
    {"id": "Spermidine", "pubchem_query": "Spermidine", "class": "mTOR / Autophagy", "role": "candidate", "expected": "positive"},
    # Senolytics
    {"id": "Dasatinib", "pubchem_query": "Dasatinib", "class": "Senolytic", "role": "candidate", "expected": "positive"},
    {"id": "Quercetin", "pubchem_query": "Quercetin", "class": "Senolytic", "role": "candidate", "expected": "positive"},
    {"id": "Fisetin", "pubchem_query": "Fisetin", "class": "Senolytic", "role": "candidate", "expected": "positive"},
    {"id": "Navitoclax", "pubchem_query": "Navitoclax", "class": "Senolytic", "role": "candidate", "expected": "positive"},
    # Neuro-anti-inflammatory / Microglial Modulators
    {"id": "Dexamethasone", "pubchem_query": "Dexamethasone", "class": "Anti-inflammatory / CNS", "role": "positive_ctrl", "expected": "positive"},
    {"id": "Minocycline", "pubchem_query": "Minocycline", "class": "Anti-inflammatory / CNS", "role": "positive_ctrl", "expected": "positive"},
    {"id": "Pioglitazone", "pubchem_query": "Pioglitazone", "class": "Anti-inflammatory / CNS", "role": "candidate", "expected": "positive"},
    {"id": "Baricitinib", "pubchem_query": "Baricitinib", "class": "JAK / STAT Inhibitor", "role": "candidate", "expected": "positive"},
    {"id": "Ruxolitinib", "pubchem_query": "Ruxolitinib", "class": "JAK / STAT Inhibitor", "role": "candidate", "expected": "positive"},
    {"id": "Pexidartinib", "pubchem_query": "Pexidartinib", "class": "CSF1R Inhibitor", "role": "microglia_modulator", "expected": "mixed"},
    {"id": "MCC950", "pubchem_query": "MCC950", "class": "NLRP3 Inflammasome", "role": "positive_ctrl", "expected": "positive"},
    {"id": "Dimethyl fumarate", "pubchem_query": "Dimethyl fumarate", "class": "Nrf2 / CNS", "role": "candidate", "expected": "positive"},
    # Epigenetic / Kinase / Metabolic Longevity
    {"id": "Vorinostat", "pubchem_query": "Vorinostat", "class": "Epigenetic / HDACi", "role": "candidate", "expected": "mixed"},
    {"id": "Panobinostat", "pubchem_query": "Panobinostat", "class": "Epigenetic / HDACi", "role": "candidate", "expected": "mixed"},
    {"id": "Trametinib", "pubchem_query": "Trametinib", "class": "MEK / Longevity", "role": "candidate", "expected": "positive"},
    {"id": "Metformin", "pubchem_query": "Metformin", "class": "Metabolic Longevity", "role": "candidate", "expected": "positive"},
    # Systemic / Weak Controls
    {"id": "Canagliflozin", "pubchem_query": "Canagliflozin", "class": "Metabolic Longevity", "role": "weak_ctrl", "expected": "neutral"},
    {"id": "Ibuprofen", "pubchem_query": "Ibuprofen", "class": "NSAID / Weak Ctrl", "role": "weak_ctrl", "expected": "neutral"},
    # Inert & Pro-aging Negative Controls
    {"id": "DMSO", "pubchem_query": "Dimethyl sulfoxide", "class": "Vehicle / Inert Ctrl", "role": "null_ctrl", "expected": "null"},
    {"id": "Sucrose", "pubchem_query": "Sucrose", "class": "Inert Osmolyte Ctrl", "role": "null_ctrl", "expected": "null"},
    {"id": "Doxorubicin", "pubchem_query": "Doxorubicin", "class": "Pro-senescence / Neg Ctrl", "role": "negative_ctrl", "expected": "negative"},
    {"id": "PMA", "pubchem_query": "Phorbol 12-myristate 13-acetate", "class": "Inflammatory / Neg Ctrl", "role": "negative_ctrl", "expected": "negative"},
]

CYTOKINES = [
    {"id": "TGFB1", "class": "Homeostatic Cytokine", "role": "positive_ctrl", "expected": "positive"},
    {"id": "IL10", "class": "Anti-inflammatory Cytokine", "role": "positive_ctrl", "expected": "positive"},
    {"id": "IL4", "class": "Alternative Activation", "role": "candidate", "expected": "positive"},
    {"id": "IFNG", "class": "Pro-inflammatory Cytokine", "role": "negative_ctrl", "expected": "negative"},
    {"id": "TNF", "class": "Pro-inflammatory Cytokine", "role": "negative_ctrl", "expected": "negative"},
    {"id": "IL1B", "class": "Pro-inflammatory Cytokine", "role": "negative_ctrl", "expected": "negative"},
    {"id": "IFNA2", "class": "Type-I Interferon", "role": "negative_ctrl", "expected": "negative"},
]

CRISPRI_BASE = [
    {"id": "NFKB1", "class": "Inflammatory TF KD", "role": "candidate", "expected": "positive"},
    {"id": "STAT1", "class": "Interferon TF KD", "role": "candidate", "expected": "positive"},
    {"id": "MTOR", "class": "mTOR Pathway KD", "role": "candidate", "expected": "positive"},
    {"id": "NLRP3", "class": "Inflammasome KD", "role": "candidate", "expected": "positive"},
    {"id": "CD33", "class": "AD Risk / Siglec KD", "role": "candidate", "expected": "positive"},
    {"id": "B2M", "class": "Aging MHC-I Factor KD", "role": "candidate", "expected": "positive"},
    {"id": "APOE", "class": "DAM / Lipid Factor KD", "role": "candidate", "expected": "mixed"},
    {"id": "TGFBR1", "class": "Homeostatic Identity Ctrl KD", "role": "negative_ctrl", "expected": "negative"},
    {"id": "CSF1R", "class": "Microglia Survival Ctrl KD", "role": "negative_ctrl", "expected": "negative"},
]


def fetch_pubchem_smiles(query: str) -> Tuple[int, str]:
    """Fetch PubChem CID and canonical/isomeric SMILES via PUG REST API."""
    enc = urllib.parse.quote(query)
    url = (
        f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/"
        "property/CanonicalSMILES,IsomericSMILES,ConnectivitySMILES/JSON"
    )
    resp = requests.get(url, timeout=15)
    resp.raise_for_status()
    props = resp.json()["PropertyTable"]["Properties"][0]
    cid = int(props["CID"])
    smiles = (
        props.get("IsomericSMILES")
        or props.get("CanonicalSMILES")
        or props.get("ConnectivitySMILES")
        or props.get("SMILES")
    )
    if not smiles:
        raise ValueError(f"No SMILES returned for {query}: {props}")
    return cid, smiles


def rdkit_bbb_metrics(smiles: str) -> Dict[str, object]:
    """Compute RDKit physicochemical descriptors and 4-component Wager CNS MPO (0-4 scale)."""
    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"RDKit failed to parse SMILES: {smiles}")
    canon = Chem.MolToSmiles(mol, isomericSmiles=True)
    mw = float(Descriptors.MolWt(mol))
    clogp = float(Descriptors.MolLogP(mol))
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(rdMolDescriptors.CalcNumHBD(mol))
    hba = int(rdMolDescriptors.CalcNumHBA(mol))
    rotb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    qed = float(QED.qed(mol))

    # Wager et al. (2010) desirability functions on the 4 RDKit structure properties (cLogP, MW, TPSA, HBD)
    def monotonic_desc(val: float, low: float, high: float) -> float:
        if val <= low:
            return 1.0
        if val >= high:
            return 0.0
        return (high - val) / (high - low)

    d_clogp = monotonic_desc(clogp, 3.0, 5.0)
    d_mw = monotonic_desc(mw, 360.0, 500.0)
    d_hbd = monotonic_desc(float(hbd), 0.5, 3.5)
    # TPSA bell-shaped desirability: 1.0 in [40, 90], linearly 0 at <=20 or >=120
    if 40.0 <= tpsa <= 90.0:
        d_tpsa = 1.0
    elif tpsa <= 20.0 or tpsa >= 120.0:
        d_tpsa = 0.0
    elif tpsa < 40.0:
        d_tpsa = (tpsa - 20.0) / 20.0
    else:
        d_tpsa = (120.0 - tpsa) / 30.0

    cns_mpo_4 = d_clogp + d_mw + d_tpsa + d_hbd
    bbb_likely = (mw <= 450.0) and (tpsa <= 90.0) and (hbd <= 3)

    return {
        "canonical_smiles": canon,
        "MW": round(mw, 2),
        "cLogP": round(clogp, 2),
        "TPSA": round(tpsa, 2),
        "HBD": hbd,
        "HBA": hba,
        "RotBonds": rotb,
        "QED": round(qed, 3),
        "CNS_MPO_4": round(cns_mpo_4, 2),  # 0-4 scale (4 RDKit structure components)
        "BBB_likely": bool(bbb_likely),
    }


def query_pubmed_count(term: str) -> int:
    """Return total PubMed hit count for a query string via NCBI E-utilities."""
    url = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/esearch.fcgi"
    params = {"db": "pubmed", "term": term, "retmax": 0, "retmode": "json"}
    resp = requests.get(url, params=params, timeout=15)
    resp.raise_for_status()
    return int(resp.json()["esearchresult"]["count"])


def main() -> None:
    with open(ASSETS_DIR / "kg_sentences.json", encoding="utf-8") as f:
        kg_sentences = json.load(f)
    with open(PROC_DIR / "microglia_metadata.json", encoding="utf-8") as f:
        mg_meta = json.load(f)
    unexpr_gene = mg_meta["unexpressed_crispri_control"]

    # Check how kg_sentences formats entries
    sample_kg = kg_sentences["IFNG"].strip()
    print(f"[check] sample kg_sentences['IFNG'][:80]: {sample_kg[:80]!r}")

    perturbations: List[dict] = []
    pubmed_cache: Dict[str, dict] = {}

    print("[panel] Fetching PubChem SMILES, RDKit BBB descriptors, and PubMed counts...")
    for item in SMALL_MOLECULES:
        cid, smiles = fetch_pubchem_smiles(item["pubchem_query"])
        desc = rdkit_bbb_metrics(smiles)
        time.sleep(0.25)

        q_name = item["pubchem_query"] if item["id"] != "Rapamycin" else "(Rapamycin OR Sirolimus)"
        n_mg = query_pubmed_count(f"{q_name} AND (microglia OR neuroinflammation)")
        time.sleep(0.35)
        n_age = query_pubmed_count(f"{q_name} AND (aging OR longevity OR senescence)")
        time.sleep(0.35)

        pubmed_cache[item["id"]] = {
            "pubmed_microglia_neuroinflammation": n_mg,
            "pubmed_aging_longevity": n_age,
        }

        pert_text = (
            f"Drug name: {item['id']}\n"
            f"Drug SMILES: {desc['canonical_smiles']}\n"
            "Concentration: 1.0 uM"
        )
        entry = {
            "id": item["id"],
            "modality": "small_molecule",
            "decoder": "tahoe",
            "class": item["class"],
            "role": item["role"],
            "expected": item["expected"],
            "pubchem_cid": cid,
            "perturbation_text": pert_text,
            **desc,
            **pubmed_cache[item["id"]],
        }
        perturbations.append(entry)
        print(
            f"  {item['id']:18s} | CID={cid:<8d} | MW={desc['MW']:6.1f} | TPSA={desc['TPSA']:5.1f} | "
            f"CNS_MPO4={desc['CNS_MPO_4']:.2f} | BBB={str(desc['BBB_likely']):5s} | "
            f"PubMed(mg={n_mg}, age={n_age})"
        )

    # Cytokines (parse decoder)
    for item in CYTOKINES:
        g = item["id"]
        if g not in kg_sentences:
            raise KeyError(f"Cytokine {g} missing from kg_sentences.json")
        kg_text = kg_sentences[g].strip()
        # kg_sentences[g] already begins with "{g}\n{g} functional ..."
        pert_text = kg_text if kg_text.startswith(f"{g}\n") else f"{g}\n{kg_text}"
        perturbations.append({
            "id": g,
            "modality": "cytokine",
            "decoder": "parse",
            "class": item["class"],
            "role": item["role"],
            "expected": item["expected"],
            "perturbation_text": pert_text,
        })

    # CRISPRi Knockdowns (k562 decoder)
    crispri_list = CRISPRI_BASE + [
        {"id": unexpr_gene, "class": "Unexpressed Olfactory Ctrl KD", "role": "null_ctrl", "expected": "null"}
    ]
    for item in crispri_list:
        g = item["id"]
        if g not in kg_sentences:
            raise KeyError(f"CRISPRi gene {g} missing from kg_sentences.json")
        kg_text = kg_sentences[g].strip()
        pert_text = f"Gene knockdown: {kg_text}"
        perturbations.append({
            "id": f"{g}_KD",
            "gene": g,
            "modality": "crispri",
            "decoder": "k562",
            "class": item["class"],
            "role": item["role"],
            "expected": item["expected"],
            "perturbation_text": pert_text,
        })

    with open(PROC_DIR / "perturbations.json", "w", encoding="utf-8") as f:
        json.dump(perturbations, f, indent=2)
    with open(PROC_DIR / "pubmed_evidence.json", "w", encoding="utf-8") as f:
        json.dump(pubmed_cache, f, indent=2)

    print(f"[done] Validated and saved {len(perturbations)} perturbations -> {PROC_DIR / 'perturbations.json'}")


if __name__ == "__main__":
    main()
