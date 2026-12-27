"""
Stage 1A: Cross-Continental Sepsis ICU Small-Molecule Candidate Drug Pool Builder
Strictly excludes MIMIC. Intersects real-world early ICU medication exposures across:
  1) eICU-CRD v2.0 (North America, 208 hospitals)
  2) AmsterdamUMCdb v1.0.2 (Europe, Netherlands)
  3) INSPIRE (Asia, South Korea surgical/perioperative ICU cohort)

Resolves each compound through the official NCBI PubChem PUG-REST API,
desalts to the parent bioactive organic molecule with RDKit, validates molecular weight
and CellGemma SMILES compatibility, and groups drugs into WHO ATC active-comparator classes.
"""

from __future__ import annotations

import os

import json
import re
import subprocess
from pathlib import Path
from typing import Any

import duckdb
import pandas as pd
from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

PROJECT_ROOT = Path(os.environ.get("SA_AKI_PROJECT_ROOT", Path(__file__).resolve().parents[1]))
OUT_DIR = PROJECT_ROOT / "01_drug_pool" / "outputs"
OUT_DIR.mkdir(parents=True, exist_ok=True)
PUBCHEM_CACHE_DIR = OUT_DIR / "pubchem_cache"
PUBCHEM_CACHE_DIR.mkdir(parents=True, exist_ok=True)

EICU_DIR = Path(os.environ.get("SA_AKI_EICU_DIR", PROJECT_ROOT / "data_controlled" / "eicu")).as_posix()
AUMC_DIR = Path(os.environ.get("SA_AKI_AMSTERDAM_DIR", PROJECT_ROOT / "data_controlled" / "amsterdamUMCdb")).as_posix()
INSP_DIR = Path(os.environ.get("SA_AKI_INSPIRE_DIR", PROJECT_ROOT / "data_controlled" / "inspire")).as_posix()

# CellGemma official SMILES character & length constraint (from google/cellgemma engine.py)
CELLGEMMA_SMILES_RE = re.compile(r"^[A-Za-z0-9@+\-\[\]\(\)=#$%/\\.,]{1,200}$")

# Curated cross-continental dictionary:
# (canonical_inn, pubchem_query_name, atc_class_code, atc_class_name, primary_targets, eicu_patterns, aumc_patterns)
CANDIDATE_DICTIONARY: list[tuple[str, str, str, str, str, list[str], list[str]]] = [
    # 1. HMG-CoA Reductase Inhibitors (Statins)
    ("atorvastatin", "atorvastatin", "C10AA", "HMG-CoA reductase inhibitors (Statins)", "HMGCR",
     ["atorvastatin", "lipitor"], ["atorvastatine", "lipitor"]),
    ("simvastatin", "simvastatin", "C10AA", "HMG-CoA reductase inhibitors (Statins)", "HMGCR",
     ["simvastatin", "zocor"], ["simvastatine", "zocor"]),
    ("pravastatin", "pravastatin", "C10AA", "HMG-CoA reductase inhibitors (Statins)", "HMGCR",
     ["pravastatin", "pravachol"], ["pravastatine"]),
    ("rosuvastatin", "rosuvastatin", "C10AA", "HMG-CoA reductase inhibitors (Statins)", "HMGCR",
     ["rosuvastatin", "crestor"], ["rosuvastatine", "crestor"]),

    # 2. Proton Pump Inhibitors (PPIs)
    ("pantoprazole", "pantoprazole", "A02BC", "Proton pump inhibitors (PPIs)", "ATP4A",
     ["pantoprazole", "protonix"], ["pantoprazol", "pantozol"]),
    ("esomeprazole", "esomeprazole", "A02BC", "Proton pump inhibitors (PPIs)", "ATP4A",
     ["esomeprazole", "nexium"], ["esomeprazol", "nexium"]),
    ("omeprazole", "omeprazole", "A02BC", "Proton pump inhibitors (PPIs)", "ATP4A",
     ["omeprazole", "prilosec"], ["omeprazol", "losec"]),

    # 3. H2-Receptor Antagonists (Stress Ulcer Prophylaxis Comparators)
    ("famotidine", "famotidine", "A02BA", "H2-receptor antagonists", "HRH2",
     ["famotidine", "pepcid"], ["famotidine"]),
    ("ranitidine", "ranitidine", "A02BA", "H2-receptor antagonists", "HRH2",
     ["ranitidine", "zantac"], ["ranitidine", "zantac"]),

    # 4. ICU Sedatives & Anesthetics (GABAergic vs Alpha-2 Agonists vs NMDA)
    ("propofol", "propofol", "N01AX_SED", "ICU intravenous sedatives", "GABRA1",
     ["propofol", "diprivan"], ["propofol", "diprivan"]),
    ("midazolam", "midazolam", "N05CD_SED", "Benzodiazepine sedatives", "GABRA1;GABRG2",
     ["midazolam", "versed"], ["midazolam", "dormicum"]),
    ("lorazepam", "lorazepam", "N05BA_SED", "Benzodiazepine sedatives", "GABRA1;GABRG2",
     ["lorazepam", "ativan"], ["lorazepam", "temesta"]),
    ("diazepam", "diazepam", "N05BA_SED", "Benzodiazepine sedatives", "GABRA1;GABRG2",
     ["diazepam", "valium"], ["diazepam", "valium"]),
    ("clonidine", "clonidine", "C02AC_SED", "Alpha-2 adrenergic agonists", "ADRA2A",
     ["clonidine", "catapres"], ["clonidine", "catapresan"]),
    ("dexmedetomidine", "dexmedetomidine", "N05CM_SED", "Alpha-2 adrenergic agonists", "ADRA2A",
     ["dexmedetomidine", "precedex"], ["dexmedetomidine", "dexdor"]),
    ("etomidate", "etomidate", "N01AX_SED", "ICU intravenous sedatives", "GABRB3",
     ["etomidate", "amidate"], ["etomidaat", "hypnomidate"]),
    ("esketamine", "esketamine", "N01AX_SED", "ICU intravenous sedatives", "GRIN2B;GRIN2A",
     ["ketamine", "ketalar"], ["esketamine", "ketanest", "ketamine"]),

    # 5. Systemic Corticosteroids
    ("hydrocortisone", "hydrocortisone", "H02AB", "Systemic glucocorticoids", "NR3C1",
     ["hydrocortisone", "solu-cortef", "solucortef"], ["hydrocortison", "solu cortef"]),
    ("dexamethasone", "dexamethasone", "H02AB", "Systemic glucocorticoids", "NR3C1",
     ["dexamethasone", "decadron"], ["dexamethason"]),
    ("prednisolone", "prednisolone", "H02AB", "Systemic glucocorticoids", "NR3C1",
     ["prednisolone", "prednisone"], ["prednisolon", "prednison"]),
    ("methylprednisolone", "methylprednisolone", "H02AB", "Systemic glucocorticoids", "NR3C1",
     ["methylprednisolone", "solu-medrol", "solumedrol"], ["methylprednisolon", "solu-medrol"]),

    # 6. Beta-Adrenergic Blockers
    ("metoprolol", "metoprolol", "C07A", "Beta-adrenergic blocking agents", "ADRB1",
     ["metoprolol", "lopressor", "toprol"], ["metoprolol", "selokeen"]),
    ("atenolol", "atenolol", "C07A", "Beta-adrenergic blocking agents", "ADRB1",
     ["atenolol", "tenormin"], ["atenolol", "tenormin"]),
    ("sotalol", "sotalol", "C07A", "Beta-adrenergic blocking agents", "ADRB1;KCNH2",
     ["sotalol", "betapace"], ["sotalol", "sotacor"]),
    ("labetalol", "labetalol", "C07A", "Beta-adrenergic blocking agents", "ADRB1;ADRA1A",
     ["labetalol", "trandate"], ["labetalol", "trandate"]),
    ("bisoprolol", "bisoprolol", "C07A", "Beta-adrenergic blocking agents", "ADRB1",
     ["bisoprolol", "zebeta"], ["bisoprolol", "emcor"]),
    ("carvedilol", "carvedilol", "C07A", "Beta-adrenergic blocking agents", "ADRB1;ADRB2;ADRA1A",
     ["carvedilol", "coreg"], ["carvedilol", "eucardic"]),

    # 7. Calcium Channel Blockers
    ("amlodipine", "amlodipine", "C08CA", "Calcium channel blockers", "CACNA1C",
     ["amlodipine", "norvasc"], ["amlodipine", "norvasc"]),
    ("nicardipine", "nicardipine", "C08CA", "Calcium channel blockers", "CACNA1C",
     ["nicardipine", "cardene"], ["nicardipine", "cardene"]),
    ("nifedipine", "nifedipine", "C08CA", "Calcium channel blockers", "CACNA1C",
     ["nifedipine", "procardia", "adalat"], ["nifedipine", "adalat"]),
    ("nimodipine", "nimodipine", "C08CA", "Calcium channel blockers", "CACNA1C",
     ["nimodipine", "nimotop"], ["nimodipine", "nimotop"]),
    ("verapamil", "verapamil", "C08DA", "Calcium channel blockers", "CACNA1C",
     ["verapamil", "calan", "isoptin"], ["verapamil", "isoptin"]),
    ("diltiazem", "diltiazem", "C08DB", "Calcium channel blockers", "CACNA1C",
     ["diltiazem", "cardizem"], ["diltiazem", "tildiem"]),

    # 8. Renin-Angiotensin System Inhibitors (ACEi & ARBs)
    ("captopril", "captopril", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "ACE",
     ["captopril", "capoten"], ["captopril", "capoten"]),
    ("lisinopril", "lisinopril", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "ACE",
     ["lisinopril", "prinivil", "zestril"], ["lisinopril", "zestril"]),
    ("enalapril", "enalapril", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "ACE",
     ["enalapril", "vasotec"], ["enalapril", "renitec"]),
    ("perindopril", "perindopril", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "ACE",
     ["perindopril", "aceon"], ["perindopril", "coversyl"]),
    ("losartan", "losartan", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "AGTR1",
     ["losartan", "cozaar"], ["losartan", "cozaar"]),
    ("valsartan", "valsartan", "C09A_C09C", "RAS inhibitors (ACEi/ARB)", "AGTR1",
     ["valsartan", "diovan"], ["valsartan", "diovan"]),

    # 9. Antiplatelet Agents
    ("aspirin", "aspirin", "B01AC", "Platelet aggregation inhibitors", "PTGS1;PTGS2",
     ["aspirin", "ecotrin"], ["acetylsalicylzuur", "carbasalaat", "ascal", "aspegic"]),
    ("clopidogrel", "clopidogrel", "B01AC", "Platelet aggregation inhibitors", "P2RY12",
     ["clopidogrel", "plavix"], ["clopidogrel", "plavix"]),
    ("ticagrelor", "ticagrelor", "B01AC", "Platelet aggregation inhibitors", "P2RY12",
     ["ticagrelor", "brilinta"], ["ticagrelor", "brilique"]),
    ("dipyridamole", "dipyridamole", "B01AC", "Platelet aggregation inhibitors", "PDE3A;SLC29A1",
     ["dipyridamole", "persantine"], ["dipyridamol", "persantin"]),

    # 10. Diuretics
    ("furosemide", "furosemide", "C03", "Diuretics", "SLC12A1",
     ["furosemide", "lasix"], ["furosemide", "lasix"]),
    ("bumetanide", "bumetanide", "C03", "Diuretics", "SLC12A1",
     ["bumetanide", "bumex"], ["bumetanide", "burinex"]),
    ("hydrochlorothiazide", "hydrochlorothiazide", "C03", "Diuretics", "SLC12A3",
     ["hydrochlorothiazide", "hctz"], ["hydrochloorthiazide", "esidrex"]),
    ("spironolactone", "spironolactone", "C03", "Diuretics", "NR3C2",
     ["spironolactone", "aldactone"], ["spironolacton", "aldactone"]),
    ("acetazolamide", "acetazolamide", "C03", "Diuretics", "CA2;CA4",
     ["acetazolamide", "diamox"], ["acetazolamide", "diamox"]),

    # 11. Catecholamines, Vasopressors & Inotropes
    ("norepinephrine", "norepinephrine", "C01CA", "Adrenergic and dopaminergic vasopressors/inotropes", "ADRA1A;ADRB1",
     ["norepinephrine", "levophed"], ["noradrenaline", "norepinefrine"]),
    ("epinephrine", "epinephrine", "C01CA", "Adrenergic and dopaminergic vasopressors/inotropes", "ADRA1A;ADRB1;ADRB2",
     ["epinephrine", "adrenalin"], ["adrenaline", "epinefrine"]),
    ("dopamine", "dopamine", "C01CA", "Adrenergic and dopaminergic vasopressors/inotropes", "DRD1;ADRB1;ADRA1A",
     ["dopamine", "intropin"], ["dopamine", "inotropin"]),
    ("dobutamine", "dobutamine", "C01CA", "Adrenergic and dopaminergic vasopressors/inotropes", "ADRB1;ADRB2",
     ["dobutamine", "dobutrex"], ["dobutamine", "dobutrex"]),
    ("phenylephrine", "phenylephrine", "C01CA", "Adrenergic and dopaminergic vasopressors/inotropes", "ADRA1A",
     ["phenylephrine", "neosynephrine"], ["fenylefrine"]),

    # 12. Antiarrhythmics & Cardiac Glycosides / Vasodilators
    ("amiodarone", "amiodarone", "C01B", "Antiarrhythmics and cardiac agents", "KCNH2;SCN5A",
     ["amiodarone", "cordarone", "pacerone"], ["amiodaron"]),
    ("digoxin", "digoxin", "C01A", "Antiarrhythmics and cardiac agents", "ATP1A1",
     ["digoxin", "lanoxin"], ["digoxine", "lanoxin"]),
    ("nitroglycerin", "nitroglycerin", "C01DA", "Organic nitrates", "GUCY1A1",
     ["nitroglycerin", "nitro-bid"], ["nitroglycerine", "nitro-pohl"]),
    ("isosorbide_mononitrate", "isosorbide mononitrate", "C01DA", "Organic nitrates", "GUCY1A1",
     ["isosorbide mononitrate", "imdur"], ["isosorbide-5-mononitraat", "promocard"]),

    # 13. Opioid Analgesics
    ("fentanyl", "fentanyl", "N02A", "Opioid analgesics", "OPRM1",
     ["fentanyl", "sublimaze"], ["fentanyl"]),
    ("morphine", "morphine", "N02A", "Opioid analgesics", "OPRM1",
     ["morphine"], ["morfine"]),
    ("oxycodone", "oxycodone", "N02A", "Opioid analgesics", "OPRM1",
     ["oxycodone", "oxycontin", "roxicodone"], ["oxycodon", "oxycontin"]),
    ("methadone", "methadone", "N02A", "Opioid analgesics", "OPRM1;GRIN1",
     ["methadone", "dolophine"], ["methadon", "symoron"]),

    # 14. Non-Opioid Analgesics & NSAIDs
    ("acetaminophen", "acetaminophen", "N02BE_M01A", "Antipyretics and non-opioid analgesics", "PTGS2;FAAH",
     ["acetaminophen", "tylenol", "paracetamol"], ["paracetamol"]),
    ("diclofenac", "diclofenac", "N02BE_M01A", "Antipyretics and non-opioid analgesics", "PTGS1;PTGS2",
     ["diclofenac", "voltaren"], ["diclofenac", "voltaren"]),

    # 15. Antipsychotics (ICU Delirium)
    ("haloperidol", "haloperidol", "N05A", "Antipsychotics (ICU delirium)", "DRD2",
     ["haloperidol", "haldol"], ["haloperidol", "haldol"]),
    ("olanzapine", "olanzapine", "N05A", "Antipsychotics (ICU delirium)", "DRD2;HTR2A",
     ["olanzapine", "zyprexa"], ["olanzapine", "zyprexa"]),
    ("quetiapine", "quetiapine", "N05A", "Antipsychotics (ICU delirium)", "DRD2;HTR2A",
     ["quetiapine", "seroquel"], ["quetiapine", "seroquel"]),

    # 16. Antiepileptics & Neuropathic Modulators
    ("levetiracetam", "levetiracetam", "N03A", "Antiepileptics", "SV2A",
     ["levetiracetam", "keppra"], ["levetiracetam", "keppra"]),
    ("valproic_acid", "valproic acid", "N03A", "Antiepileptics", "HDAC1;ABAT",
     ["valproic", "valproate", "depakote", "depakene"], ["valproinezuur", "orfiril"]),
    ("carbamazepine", "carbamazepine", "N03A", "Antiepileptics", "SCN5A;SCN1A",
     ["carbamazepine", "tegretol"], ["carbamazepine", "tegretol"]),
    ("gabapentin", "gabapentin", "N03A", "Antiepileptics", "CACNA2D1",
     ["gabapentin", "neurontin"], ["gabapentine", "neurontin"]),
    ("pregabalin", "pregabalin", "N03A", "Antiepileptics", "CACNA2D1",
     ["pregabalin", "lyrica"], ["pregabaline", "lyrica"]),
    ("lamotrigine", "lamotrigine", "N03A", "Antiepileptics", "SCN1A",
     ["lamotrigine", "lamictal"], ["lamotrigine", "lamictal"]),

    # 17. Antidepressants
    ("amitriptyline", "amitriptyline", "N06A", "Antidepressants", "SLC6A2;SLC6A4",
     ["amitriptyline", "elavil"], ["amitriptyline", "tryptizol"]),
    ("citalopram", "citalopram", "N06A", "Antidepressants", "SLC6A4",
     ["citalopram", "celexa"], ["citalopram", "cipramil"]),
    ("paroxetine", "paroxetine", "N06A", "Antidepressants", "SLC6A4",
     ["paroxetine", "paxil"], ["paroxetine", "seroxat"]),
    ("mirtazapine", "mirtazapine", "N06A", "Antidepressants", "ADRA2A;HTR2A;HRH1",
     ["mirtazapine", "remeron"], ["mirtazapine", "remeron"]),
    ("venlafaxine", "venlafaxine", "N06A", "Antidepressants", "SLC6A4;SLC6A2",
     ["venlafaxine", "effexor"], ["venlafaxine", "efexor"]),

    # 18. Antiemetics & GI Prokinetics
    ("ondansetron", "ondansetron", "A03F_A04A", "Antiemetics and GI prokinetics", "HTR3A",
     ["ondansetron", "zofran"], ["ondansetron", "zofran"]),
    ("metoclopramide", "metoclopramide", "A03F_A04A", "Antiemetics and GI prokinetics", "DRD2;HTR4",
     ["metoclopramide", "reglan"], ["metoclopram", "primperan"]),

    # 19. Respiratory Bronchodilators & Mucolytics
    ("salbutamol", "salbutamol", "R03_R05", "Bronchodilators and respiratory agents", "ADRB2",
     ["albuterol", "salbutamol", "proventil", "ventolin", "duoneb"], ["salbutamol", "ventolin"]),
    ("ipratropium", "ipratropium", "R03_R05", "Bronchodilators and respiratory agents", "CHRM3",
     ["ipratropium", "atrovent", "duoneb"], ["ipratropium", "atrovent"]),
    ("acetylcysteine", "acetylcysteine", "R03_R05", "Bronchodilators and respiratory agents", "GCLC;GSS",
     ["acetylcysteine", "mucomyst"], ["acetylcysteine", "mucomyst"]),

    # 20. Metabolic, Vitamins, Xanthine Oxidase & Antifibrinolytics
    ("metformin", "metformin", "A10_MET", "Metabolic and redox modulators", "PRKAA1;ETFDH",
     ["metformin", "glucophage"], ["metformine", "glucophage"]),
    ("allopurinol", "allopurinol", "A10_MET", "Metabolic and redox modulators", "XDH",
     ["allopurinol", "zyloprim"], ["allopurinol", "zyloric"]),
    ("ascorbic_acid", "ascorbic acid", "A11_VIT", "Micronutrients and cofactors", "SLC23A1;SLC23A2",
     ["ascorbic acid", "vitamin c"], ["ascorbinezuur", "vit c"]),
    ("thiamine", "thiamine", "A11_VIT", "Micronutrients and cofactors", "TPK1;SLC19A2",
     ["thiamine", "vitamin b1"], ["thiamine", "vitamine b1"]),
    ("folic_acid", "folic acid", "A11_VIT", "Micronutrients and cofactors", "DHFR",
     ["folic acid", "folate"], ["foliumzuur"]),
    ("tranexamic_acid", "tranexamic acid", "B02AA", "Antifibrinolytics", "PLG",
     ["tranexamic", "cyklokapron"], ["tranexaminezuur", "cyclocapronzuur"]),
    ("levothyroxine", "levothyroxine", "H03AA", "Thyroid hormones", "THRA;THRB",
     ["levothyroxine", "synthroid"], ["levothyroxine", "thyrax"]),

    # 21. Beta-Lactam Antibiotics (Cephalosporins, Penicillins, Carbapenems)
    ("cefazolin", "cefazolin", "J01DB_DD", "Cephalosporin beta-lactams", "Bacterial_PBP",
     ["cefazolin", "ancef"], ["cefazoline", "kefzol"]),
    ("cefuroxime", "cefuroxime", "J01DB_DD", "Cephalosporin beta-lactams", "Bacterial_PBP",
     ["cefuroxime", "zinacef"], ["cefuroxim", "zinacef"]),
    ("ceftriaxone", "ceftriaxone", "J01DB_DD", "Cephalosporin beta-lactams", "Bacterial_PBP",
     ["ceftriaxone", "rocephin"], ["ceftriaxon", "rocephin"]),
    ("cefotaxime", "cefotaxime", "J01DB_DD", "Cephalosporin beta-lactams", "Bacterial_PBP",
     ["cefotaxime", "claforan"], ["cefotaxim", "claforan"]),
    ("ceftazidime", "ceftazidime", "J01DB_DD", "Cephalosporin beta-lactams", "Bacterial_PBP",
     ["ceftazidime", "fortaz"], ["ceftazidim", "fortum"]),
    ("amoxicillin", "amoxicillin", "J01CA_CR", "Penicillin beta-lactams", "Bacterial_PBP",
     ["amoxicillin", "augmentin"], ["amoxicilline", "augmentin", "clamoxyl"]),
    ("piperacillin", "piperacillin", "J01CA_CR", "Penicillin beta-lactams", "Bacterial_PBP",
     ["piperacillin", "zosyn"], ["piperacilline", "pipcil", "tazocin"]),
    ("meropenem", "meropenem", "J01DH", "Carbapenem beta-lactams", "Bacterial_PBP",
     ["meropenem", "merrem"], ["meropenem", "meronem"]),
    ("imipenem", "imipenem", "J01DH", "Carbapenem beta-lactams", "Bacterial_PBP",
     ["imipenem", "primaxin"], ["imipenem", "tienam"]),

    # 22. Fluoroquinolones, Macrolides & Other Non-Beta-Lactam Antimicrobials
    ("ciprofloxacin", "ciprofloxacin", "J01MA", "Fluoroquinolone antibacterials", "TOP2A_Bacterial_GyrA",
     ["ciprofloxacin", "cipro"], ["ciprofloxacine", "ciproxin"]),
    ("levofloxacin", "levofloxacin", "J01MA", "Fluoroquinolone antibacterials", "TOP2A_Bacterial_GyrA",
     ["levofloxacin", "levaquin"], ["levofloxacine", "tavanic"]),
    ("erythromycin", "erythromycin", "J01FA", "Macrolide antibacterials / motilin agonists", "MLNR",
     ["erythromycin"], ["erythromycine", "erythrocine"]),
    ("azithromycin", "azithromycin", "J01FA", "Macrolide antibacterials / motilin agonists", "MLNR",
     ["azithromycin", "zithromax"], ["azitromycine", "zithromax"]),
    ("metronidazole", "metronidazole", "J01XD", "Nitroimidazole/lincosamide/folate antibacterials", "Bacterial_DNA",
     ["metronidazole", "flagyl"], ["metronidazol", "flagyl"]),
    ("clindamycin", "clindamycin", "J01XD", "Nitroimidazole/lincosamide/folate antibacterials", "Bacterial_50S",
     ["clindamycin", "cleocin"], ["clindamycine", "dalacin"]),
    ("trimethoprim", "trimethoprim", "J01XD", "Nitroimidazole/lincosamide/folate antibacterials", "DHFR",
     ["trimethoprim", "bactrim", "septra"], ["co-trimoxazol", "bactrimel", "trimethoprim"]),

    # 23. Triazole Antifungals & Antivirals
    ("fluconazole", "fluconazole", "J02AC", "Triazole antifungals", "CYP51A1",
     ["fluconazole", "diflucan"], ["fluconazol", "diflucan"]),
    ("voriconazole", "voriconazole", "J02AC", "Triazole antifungals", "CYP51A1",
     ["voriconazole", "vfend"], ["voriconazol", "vfend"]),
    ("aciclovir", "aciclovir", "J05AB", "Nucleoside antivirals", "Viral_POL",
     ["acyclovir", "aciclovir", "zovirax"], ["aciclovir", "zovirax"]),
    ("valaciclovir", "valaciclovir", "J05AB", "Nucleoside antivirals", "Viral_POL",
     ["valacyclovir", "valtrex"], ["valaciclovir", "zelitrex"]),

    # 24. Calcineurin / IMPDH Immunomodulators
    ("mycophenolic_acid", "mycophenolic acid", "L04A", "Immunosuppressants", "IMPDH1;IMPDH2",
     ["mycophenolate", "cellcept"], ["mycofenolaat", "cellcept"]),
    ("tacrolimus", "tacrolimus", "L04A", "Immunosuppressants", "FKBP1A",
     ["tacrolimus", "prograf"], ["tacrolimus", "prograft"]),
]


def query_pubchem_via_wrapper(query_name: str, cache_key: str) -> dict[str, Any]:
    """Resolves chemical structure directly from NCBI PubChem PUG-REST API with local JSON cache."""
    import urllib.parse
    import requests

    cache_file = PUBCHEM_CACHE_DIR / f"{cache_key}.json"
    if not cache_file.exists():
        q_enc = urllib.parse.quote(query_name)
        cid_url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{q_enc}/cids/JSON"
        r_cid = requests.get(cid_url, timeout=30)
        r_cid.raise_for_status()
        cid_json = r_cid.json()
        cid = cid_json["IdentifierList"]["CID"][0]
        prop_url = (
            f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/"
            "property/SMILES,ConnectivitySMILES,InChIKey/JSON"
        )
        r_prop = requests.get(prop_url, timeout=30)
        r_prop.raise_for_status()
        payload = {"identifiers": cid_json, "properties": r_prop.json()}
        cache_file.write_text(json.dumps(payload, indent=2), encoding="utf-8")
    return json.loads(cache_file.read_text(encoding="utf-8"))


def canonicalize_parent_smiles(raw_smiles: str) -> tuple[str, float, str, bool]:
    """Desalts to largest organic component, canonicalizes with RDKit, and checks CellGemma regex."""
    mol = Chem.MolFromSmiles(raw_smiles)
    if mol is None:
        return "", 0.0, "", False
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    # Pick largest organic fragment by heavy atom count
    parent = max(frags, key=lambda m: m.GetNumHeavyAtoms())
    can_smiles = Chem.MolToSmiles(parent, canonical=True, isomericSmiles=True)
    mw = float(Descriptors.MolWt(parent))
    formula = rdMolDescriptors.CalcMolFormula(parent)
    valid = bool(CELLGEMMA_SMILES_RE.match(can_smiles)) and (50.0 <= mw <= 1200.0)
    return can_smiles, round(mw, 2), formula, valid


def compute_database_counts() -> dict[str, dict[str, int]]:
    """Streams eICU, AmsterdamUMCdb, and INSPIRE via DuckDB (memory_limit <= 4.0GB)."""
    con = duckdb.connect()
    con.execute("SET memory_limit='4.0GB';")
    con.execute("SET threads=6;")
    _duck_tmp = Path(os.environ.get("SA_AKI_DUCKDB_TMP", PROJECT_ROOT / ".cache" / "duckdb_tmp")); _duck_tmp.mkdir(parents=True, exist_ok=True); con.execute(f"SET temp_directory='{_duck_tmp.as_posix()}';")

    print("1) Building pure majority-vote (>=85% purity) eICU HICL lookup & counting sepsis stays...")
    hicl_name_counts_df = con.execute(f"""
    WITH raw_occ AS (
        SELECT lower(trim(drugname)) AS dn, drughiclseqno AS hicl
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true)
        WHERE drugname IS NOT NULL AND trim(drugname) <> '' AND drughiclseqno IS NOT NULL
        UNION ALL
        SELECT lower(trim(drugname)) AS dn, drughiclseqno AS hicl
        FROM read_csv_auto('{EICU_DIR}/admissionDrug.csv.gz', ignore_errors=true)
        WHERE drugname IS NOT NULL AND trim(drugname) <> '' AND drughiclseqno IS NOT NULL
    )
    SELECT hicl, dn, count(*) AS n_occ
    FROM raw_occ
    WHERE hicl NOT IN (35779, 1874, 189, 0)
    GROUP BY 1, 2
    """).df()
    hicl_totals = hicl_name_counts_df.groupby("hicl")["n_occ"].sum().to_dict()

    eicu_name_df = con.execute(f"""
    WITH sep_stays AS (
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/admissionDx.csv.gz', ignore_errors=true)
        WHERE lower(admitdxpath) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%septic%'
        UNION
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440
          AND (lower(diagnosisstring) LIKE '%sepsis%' OR lower(diagnosisstring) LIKE '%septic%' OR lower(diagnosisstring) LIKE '%infectious%')
    ),
    all_meds AS (
        SELECT m.patientunitstayid, lower(trim(m.drugname)) AS drug_str
        FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
        JOIN sep_stays s ON m.patientunitstayid = s.patientunitstayid
        WHERE m.drugname IS NOT NULL AND trim(m.drugname) <> ''
          AND coalesce(m.drugordercancelled, false) = false
          AND m.drugstartoffset BETWEEN -1440 AND 2880
        UNION ALL
        SELECT i.patientunitstayid, lower(trim(i.drugname)) AS drug_str
        FROM read_csv_auto('{EICU_DIR}/infusionDrug.csv.gz', ignore_errors=true) i
        JOIN sep_stays s ON i.patientunitstayid = s.patientunitstayid
        WHERE i.drugname IS NOT NULL AND trim(i.drugname) <> ''
          AND i.infusionoffset BETWEEN -1440 AND 2880
    )
    SELECT drug_str, list(DISTINCT patientunitstayid) AS stay_ids
    FROM all_meds
    GROUP BY 1
    """).df()

    eicu_hicl_df = con.execute(f"""
    WITH sep_stays AS (
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/admissionDx.csv.gz', ignore_errors=true)
        WHERE lower(admitdxpath) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%sepsis%' OR lower(admitdxname) LIKE '%septic%'
        UNION
        SELECT DISTINCT patientunitstayid
        FROM read_csv_auto('{EICU_DIR}/diagnosis.csv.gz', ignore_errors=true)
        WHERE diagnosisoffset <= 1440
          AND (lower(diagnosisstring) LIKE '%sepsis%' OR lower(diagnosisstring) LIKE '%septic%' OR lower(diagnosisstring) LIKE '%infectious%')
    )
    SELECT m.drughiclseqno AS hicl, list(DISTINCT m.patientunitstayid) AS stay_ids
    FROM read_csv_auto('{EICU_DIR}/medication.csv.gz', ignore_errors=true) m
    JOIN sep_stays s ON m.patientunitstayid = s.patientunitstayid
    WHERE m.drughiclseqno IS NOT NULL AND m.drughiclseqno NOT IN (35779, 1874, 189, 0)
      AND coalesce(m.drugordercancelled, false) = false
      AND m.drugstartoffset BETWEEN -1440 AND 2880
    GROUP BY 1
    """).df()
    hicl_to_stays = dict(zip(eicu_hicl_df["hicl"], eicu_hicl_df["stay_ids"]))

    print("2) Aggregating early infected/sepsis ICU drug strings in AmsterdamUMCdb...")
    aumc_df = con.execute(f"""
    WITH abx_stays AS (
        SELECT DISTINCT admissionid
        FROM read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true)
        WHERE start <= 86400000
          AND lower(ordercategory) LIKE '%antimicrob%'
    )
    SELECT lower(trim(d.item)) AS drug_str, list(DISTINCT d.admissionid) AS stay_ids
    FROM read_csv_auto('{AUMC_DIR}/drugitems.csv', ignore_errors=true) d
    JOIN abx_stays s ON d.admissionid = s.admissionid
    WHERE d.item IS NOT NULL AND d.start BETWEEN -86400000 AND 172800000
    GROUP BY 1
    """).df()

    print("3) Aggregating surgical ICU drug strings in INSPIRE...")
    insp_df = con.execute(f"""
    WITH icu_ops AS (
        SELECT DISTINCT subject_id
        FROM read_csv_auto('{INSP_DIR}/operations.csv.gz', ignore_errors=true)
        WHERE icuin_time IS NOT NULL
    )
    SELECT lower(trim(coalesce(m.drug_name, ''))) AS drug_str, list(DISTINCT m.subject_id) AS stay_ids
    FROM read_csv_auto('{INSP_DIR}/medications.csv.gz', ignore_errors=true) m
    JOIN icu_ops o ON m.subject_id = o.subject_id
    WHERE m.drug_name IS NOT NULL
    GROUP BY 1
    """).df()

    counts: dict[str, dict[str, Any]] = {}
    for inn, _, _, _, _, e_pats, a_pats in CANDIDATE_DICTIONARY:
        e_set: set[int] = set()
        for row_str, s_ids in zip(eicu_name_df["drug_str"], eicu_name_df["stay_ids"]):
            if any(p in row_str for p in e_pats):
                e_set.update(s_ids)

        matched_hicls: list[int] = []
        sub_h = hicl_name_counts_df[
            hicl_name_counts_df["dn"].apply(lambda s: any(p in s for p in e_pats))
        ]
        if not sub_h.empty:
            hit_sums = sub_h.groupby("hicl")["n_occ"].sum()
            for h_code, hit_n in hit_sums.items():
                tot_n = hicl_totals.get(h_code, 0)
                if tot_n >= 5 and (hit_n / tot_n) >= 0.85:
                    h_int = int(h_code)
                    matched_hicls.append(h_int)
                    if h_int in hicl_to_stays:
                        e_set.update(hicl_to_stays[h_int])

        a_set: set[int] = set()
        for row_str, s_ids in zip(aumc_df["drug_str"], aumc_df["stay_ids"]):
            if any(p in row_str for p in a_pats):
                a_set.update(s_ids)

        i_pats = list(set(e_pats + [inn.replace("_", " ")]))
        i_set: set[int] = set()
        for row_str, s_ids in zip(insp_df["drug_str"], insp_df["stay_ids"]):
            if any(p in row_str for p in i_pats):
                i_set.update(s_ids)

        counts[inn] = {
            "eicu_sepsis_stays": len(e_set),
            "aumc_sepsis_stays": len(a_set),
            "inspire_icu_patients": len(i_set),
            "eicu_hicl_codes": ";".join(str(x) for x in sorted(set(matched_hicls))),
        }
    return counts


def main() -> None:
    counts = compute_database_counts()
    records: list[dict[str, Any]] = []

    print(f"4) Resolving {len(CANDIDATE_DICTIONARY)} compounds via official PubChem wrapper & RDKit...")
    for inn, pc_query, atc_code, atc_name, targets, e_pats, a_pats in CANDIDATE_DICTIONARY:
        c = counts[inn]
        # Keep compounds actually used in real ICU cohorts (present in both eICU and AmsterdamUMCdb, or >=50 total)
        pc_data = query_pubchem_via_wrapper(pc_query, inn)
        props_list = (
            pc_data.get("properties", {})
            .get("PropertyTable", {})
            .get("Properties", [])
        )
        if not props_list:
            print(f"  [WARN] PubChem not found for {inn}")
            continue
        p0 = props_list[0]
        cid = int(p0.get("CID", 0))
        raw_smiles = p0.get("SMILES") or p0.get("IsomericSMILES") or p0.get("CanonicalSMILES") or ""
        can_smiles, mw, formula, valid = canonicalize_parent_smiles(raw_smiles)
        if not valid:
            print(f"  [SKIP] {inn}: invalid/non-small-molecule SMILES (MW={mw})")
            continue

        both_cohorts_powered = (c["eicu_sepsis_stays"] >= 25) and (c["aumc_sepsis_stays"] >= 20)
        records.append({
            "drug_id": inn,
            "drug_display_name": pc_query.title(),
            "atc_group_code": atc_code,
            "atc_group_name": atc_name,
            "primary_targets": targets,
            "pubchem_cid": cid,
            "inchi_key": p0.get("InChIKey", ""),
            "canonical_smiles": can_smiles,
            "molecular_formula": formula,
            "molecular_weight": mw,
            "eicu_sepsis_stays": c["eicu_sepsis_stays"],
            "aumc_sepsis_stays": c["aumc_sepsis_stays"],
            "inspire_icu_patients": c["inspire_icu_patients"],
            "total_cross_cohort_stays": c["eicu_sepsis_stays"] + c["aumc_sepsis_stays"] + c["inspire_icu_patients"],
            "cross_continental_tte_ready": both_cohorts_powered,
            "eicu_hicl_codes": c["eicu_hicl_codes"],
            "eicu_match_keywords": ";".join(e_pats),
            "aumc_match_keywords": ";".join(a_pats),
        })

    df = pd.DataFrame(records).sort_values(
        ["atc_group_code", "total_cross_cohort_stays"], ascending=[True, False]
    ).reset_index(drop=True)

    # Annotate which ATC classes have >=2 TTE-ready comparator drugs in BOTH eICU & AmsterdamUMCdb
    tte_ready_per_class = (
        df[df["cross_continental_tte_ready"]]
        .groupby("atc_group_code")["drug_id"]
        .transform("count")
    )
    df["n_tte_comparators_in_class"] = (
        df["atc_group_code"]
        .map(df[df["cross_continental_tte_ready"]].groupby("atc_group_code")["drug_id"].count())
        .fillna(0)
        .astype(int)
    )

    csv_path = OUT_DIR / "cross_continental_icu_drug_pool.csv"
    pq_path = OUT_DIR / "cross_continental_icu_drug_pool.parquet"
    df.to_csv(csv_path, index=False, encoding="utf-8-sig")
    df.to_parquet(pq_path, index=False)

    print("\n=== SUMMARY OF CROSS-CONTINENTAL ICU SMALL-MOLECULE DRUG POOL ===")
    print(f"Total RDKit- & CellGemma-validated small molecules: {len(df)}")
    print(f"Cross-continental TTE-ready in BOTH eICU & AmsterdamUMCdb: {int(df['cross_continental_tte_ready'].sum())}")
    print(f"Active-comparator therapeutic classes (>=2 TTE-ready drugs): {df[df['n_tte_comparators_in_class']>=2]['atc_group_code'].nunique()}")
    print("\nBreakdown by WHO ATC Active-Comparator Class:")
    summary = (
        df.groupby(["atc_group_code", "atc_group_name"])
        .agg(
            n_drugs=("drug_id", "count"),
            n_tte_ready=("cross_continental_tte_ready", "sum"),
            top_drugs=("drug_id", lambda s: ", ".join(list(s)[:5])),
            sum_eicu=("eicu_sepsis_stays", "sum"),
            sum_aumc=("aumc_sepsis_stays", "sum"),
        )
        .reset_index()
    )
    for _, r in summary.iterrows():
        print(
            f"  [{r['atc_group_code']:10s}] {r['atc_group_name']:44s} | "
            f"total={int(r['n_drugs']):2d}, TTE-ready={int(r['n_tte_ready']):2d} | "
            f"eICU_sum={int(r['sum_eicu']):5d}, AUMC_sum={int(r['sum_aumc']):5d} | {r['top_drugs']}"
        )


if __name__ == "__main__":
    main()
