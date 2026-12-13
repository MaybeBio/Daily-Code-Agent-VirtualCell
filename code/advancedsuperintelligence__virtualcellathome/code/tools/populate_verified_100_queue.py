"""
VirtualCellAtHome — PubChem-Verified Stereochemical SMILES & 100-Task Queue Builder
Fetches exact IsomericSMILES directly from NIH PubChem REST API (never hand-typed!),
subtracts all 379 Tahoe-100M wet-lab drugs from wetlab_catalog.json, verifies every
CRISPR gene against CellGemma's kg_sentences.json, fixes Sirolimus/Sotorasib SMILES,
and outputs a clean SQL migration for remote D1.
"""
import hashlib
import json
import time
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path
from huggingface_hub import hf_hub_download

# Real FDA-approved / clinical drugs (broad oncology, immunology, metabolism, neuro, cardio repurposing)
# Every single one will be checked against Tahoe-100M's 379 drugs and fetched live from PubChem!
CANDIDATE_FDA_DRUGS = [
    # Oncology / targeted / epigenetic / immunomodulatory
    ("Lenalidomide", "1 uM", "IMiD / CRBN E3 ligase modulator (FDA-approved)"),
    ("Pomalidomide", "1 uM", "IMiD / CRBN E3 ligase modulator (FDA-approved)"),
    ("Thalidomide", "5 uM", "IMiD / CRBN modulator (FDA-approved)"),
    ("Azacitidine", "1 uM", "DNMT hypomethylating agent (FDA-approved)"),
    ("Decitabine", "1 uM", "DNMT hypomethylating agent (FDA-approved)"),
    ("Romidepsin", "0.1 uM", "Class I selective HDAC inhibitor (FDA-approved)"),
    ("Belinostat", "1 uM", "Pan-HDAC inhibitor (FDA-approved)"),
    ("Tazemetostat", "1 uM", "EZH2 methyltransferase inhibitor (FDA-approved)"),
    ("Selinexor", "0.5 uM", "XPO1 nuclear export inhibitor (FDA-approved)"),
    ("Ivosidenib", "1 uM", "Mutant IDH1 inhibitor (FDA-approved)"),
    ("Enasidenib", "1 uM", "Mutant IDH2 inhibitor (FDA-approved)"),
    ("Midostaurin", "0.5 uM", "Multi-kinase / FLT3 inhibitor (FDA-approved)"),
    ("Gilteritinib", "0.5 uM", "FLT3/AXL tyrosine kinase inhibitor (FDA-approved)"),
    ("Acalabrutinib", "1 uM", "2nd-gen covalent BTK inhibitor (FDA-approved)"),
    ("Zanubrutinib", "1 uM", "Selective covalent BTK inhibitor (FDA-approved)"),
    ("Pirtobrutinib", "1 uM", "Non-covalent BTK inhibitor (FDA-approved)"),
    ("Copanlisib", "0.5 uM", "PI3K alpha/delta inhibitor (FDA-approved)"),
    ("Duvelisib", "1 uM", "PI3K delta/gamma inhibitor (FDA-approved)"),
    ("Umbralisib", "1 uM", "PI3K delta / CK1-epsilon inhibitor (FDA-approved)"),
    ("Alectinib", "0.5 uM", "2nd-gen ALK tyrosine kinase inhibitor (FDA-approved)"),
    ("Brigatinib", "0.5 uM", "ALK/EGFR tyrosine kinase inhibitor (FDA-approved)"),
    ("Lorlatinib", "0.5 uM", "3rd-gen ALK/ROS1 inhibitor (FDA-approved)"),
    ("Entrectinib", "0.5 uM", "TRK/ROS1/ALK inhibitor (FDA-approved)"),
    ("Larotrectinib", "0.5 uM", "Selective TRKA/B/C inhibitor (FDA-approved)"),
    ("Selpercatinib", "0.5 uM", "Selective RET kinase inhibitor (FDA-approved)"),
    ("Pralsetinib", "0.5 uM", "Selective RET kinase inhibitor (FDA-approved)"),
    ("Capmatinib", "0.5 uM", "Selective MET kinase inhibitor (FDA-approved)"),
    ("Tepotinib", "0.5 uM", "Selective MET kinase inhibitor (FDA-approved)"),
    ("Adagrasib", "0.5 uM", "KRAS G12C covalent inhibitor (FDA-approved)"),
    ("Tucatinib", "0.5 uM", "HER2-selective tyrosine kinase inhibitor (FDA-approved)"),
    ("Neratinib", "0.5 uM", "Irreversible pan-HER inhibitor (FDA-approved)"),
    ("Dacomitinib", "0.5 uM", "Irreversible pan-EGFR inhibitor (FDA-approved)"),
    ("Avapritinib", "0.5 uM", "KIT/PDGFRA activation-loop inhibitor (FDA-approved)"),
    ("Ripretinib", "0.5 uM", "Switch-control KIT/PDGFRA inhibitor (FDA-approved)"),
    ("Pemigatinib", "0.5 uM", "FGFR1/2/3 selective inhibitor (FDA-approved)"),
    ("Tivozanib", "0.5 uM", "Selective VEGFR1/2/3 inhibitor (FDA-approved)"),
    ("Lenvatinib", "0.5 uM", "Multi-RTK VEGFR/FGFR inhibitor (FDA-approved)"),
    ("Cabozantinib", "0.5 uM", "MET/VEGFR2/AXL inhibitor (FDA-approved)"),
    ("Regorafenib", "1 uM", "Multi-kinase RAF/VEGFR inhibitor (FDA-approved)"),
    ("Pazopanib", "1 uM", "Multi-RTK angiogenesis inhibitor (FDA-approved)"),
    ("Axitinib", "0.5 uM", "Selective VEGFR inhibitor (FDA-approved)"),
    ("Vandetanib", "1 uM", "RET/VEGFR/EGFR inhibitor (FDA-approved)"),
    ("Rucaparib", "1 uM", "PARP1/2/3 inhibitor (FDA-approved)"),
    ("Niraparib", "1 uM", "PARP1/2 inhibitor (FDA-approved)"),
    ("Talazoparib", "0.5 uM", "High-potency PARP trapper (FDA-approved)"),
    ("Ribociclib", "1 uM", "CDK4/6 selective inhibitor (FDA-approved)"),
    ("Trilaciclib", "1 uM", "Short-acting CDK4/6 inhibitor (FDA-approved)"),
    ("Encorafenib", "0.5 uM", "BRAF V600E/K inhibitor (FDA-approved)"),
    ("Vemurafenib", "1 uM", "BRAF V600E inhibitor (FDA-approved)"),
    ("Cobimetinib", "0.5 uM", "MEK1/2 allosteric inhibitor (FDA-approved)"),
    ("Temsirolimus", "0.5 uM", "mTORC1 inhibitor (FDA-approved)"),
    ("Vismodegib", "1 uM", "Smoothened / Hedgehog inhibitor (FDA-approved)"),
    ("Sonidegib", "1 uM", "Smoothened / Hedgehog inhibitor (FDA-approved)"),
    ("Glasdegib", "1 uM", "Smoothened / Hedgehog inhibitor (FDA-approved)"),
    # High-value off-patent FDA repurposing drugs (metabolism, immune, anti-inflammatory, autophagy)
    ("Hydroxychloroquine", "5 uM", "Autophagy / lysosomal inhibitor (FDA-approved, off-patent)"),
    ("Chloroquine", "5 uM", "Autophagy / lysosomal inhibitor (FDA-approved, off-patent)"),
    ("Itraconazole", "1 uM", "Hedgehog / angiogenesis / lanosterol inhibitor (FDA-approved, off-patent)"),
    ("Mebendazole", "1 uM", "Microtubule / Hedgehog repurposing candidate (FDA-approved, off-patent)"),
    ("Albendazole", "1 uM", "Microtubule / STAT3 repurposing candidate (FDA-approved, off-patent)"),
    ("Ivermectin", "1 uM", "PAK1 / WNT-TCF / importin repurposing candidate (FDA-approved, off-patent)"),
    ("Propranolol", "5 uM", "Beta-adrenergic / angiogenesis blocker (FDA-approved, off-patent)"),
    ("Losartan", "5 uM", "AT1R / TGF-beta stromal modulator (FDA-approved, off-patent)"),
    ("Simvastatin", "5 uM", "Mevalonate / YAP-TAZ pathway inhibitor (FDA-approved, off-patent)"),
    ("Fluvastatin", "5 uM", "HMG-CoA reductase inhibitor (FDA-approved, off-patent)"),
    ("Pioglitazone", "5 uM", "PPAR-gamma agonist (FDA-approved, off-patent)"),
    ("Diclofenac", "5 uM", "COX-2 / MYC-lactate modulator (FDA-approved, off-patent)"),
    ("Indomethacin", "5 uM", "Non-selective COX / Wnt modulator (FDA-approved, off-patent)"),
    ("Sulfasalazine", "10 uM", "xCT (SLC7A11) ferroptosis inducer (FDA-approved, off-patent)"),
    ("Auranofin", "0.5 uM", "Thioredoxin reductase (TXNRD1) inhibitor (FDA-approved)"),
    ("Baricitinib", "1 uM", "JAK1/JAK2 selective inhibitor (FDA-approved)"),
    ("Tofacitinib", "1 uM", "JAK1/JAK3 inhibitor (FDA-approved)"),
    ("Upadacitinib", "1 uM", "Selective JAK1 inhibitor (FDA-approved)"),
    ("Apremilast", "5 uM", "PDE4 immunomodulator (FDA-approved)"),
    ("Fingolimod", "1 uM", "S1PR modulator / PP2A activator (FDA-approved)"),
    ("Dimethyl Fumarate", "10 uM", "NRF2 activator / KEAP1 modifier (FDA-approved)"),
    ("Colchicine", "0.5 uM", "Microtubule / NLRP3 inflammasome inhibitor (FDA-approved, off-patent)"),
    ("Leflunomide", "5 uM", "DHODH pyrimidine synthesis inhibitor (FDA-approved, off-patent)"),
    ("Mycophenolic Acid", "1 uM", "IMPDH guanosine synthesis inhibitor (FDA-approved, off-patent)"),
    ("Doxycycline", "5 uM", "Mitochondrial biogenesis / MMP inhibitor (FDA-approved, off-patent)"),
    ("Azithromycin", "5 uM", "Autophagy / senolytic repurposing candidate (FDA-approved, off-patent)"),
    ("Quercetin", "5 uM", "Senolytic / PI3K-NFkB flavonoid (clinical repurposing)"),
]

# High-value COSMIC / DepMap Dual-CRISPR Synthetic Lethality & Immune Pairs on K562
DUAL_CRISPR_PAIRS = [
    ("KRAS", "MAP2K1", "KRAS + MEK1 vertical MAPK pathway blockade"),
    ("KRAS", "RAF1", "KRAS + CRAF synthetic lethality"),
    ("KRAS", "CDK4", "KRAS + CDK4 synthetic lethality"),
    ("KRAS", "BCL2L1", "KRAS + BCL-xL apoptotic vulnerability"),
    ("KRAS", "STK11", "KRAS + LKB1 metabolic stress interaction"),
    ("MYC", "AURKA", "MYC-driven Aurora-A mitotic synthetic lethality"),
    ("MYC", "CDK9", "MYC + CDK9 transcriptional pause-release vulnerability"),
    ("MYC", "PRMT5", "MYC + PRMT5 splicing synthetic lethality"),
    ("MYC", "CHEK1", "MYC-induced replication stress + CHK1 checkpoint"),
    ("MYC", "WEE1", "MYC + WEE1 G2/M checkpoint synthetic lethality"),
    ("MYC", "XPO1", "MYC + nuclear export synthetic lethality"),
    ("TP53", "WEE1", "p53-loss + WEE1 mitotic catastrophe"),
    ("TP53", "ATR", "p53-loss + ATR replication stress synthetic lethality"),
    ("TP53", "CHEK1", "p53-loss + CHK1 synthetic lethality"),
    ("TP53", "PLK1", "p53-loss + PLK1 mitotic vulnerability"),
    ("BRCA2", "PARP1", "Canonical HRD synthetic lethality"),
    ("ATM", "ATR", "DDR dual-checkpoint synthetic lethality"),
    ("ATM", "PARP1", "ATM-deficient PARP synthetic lethality"),
    ("ARID1A", "ATR", "SWI/SNF + ATR replication stress synthetic lethality"),
    ("ARID1A", "PIK3CA", "ARID1A + PI3K co-dependency"),
    ("SMARCA4", "SMARCA2", "Canonical paralog synthetic lethality (BRG1/BRM)"),
    ("SMARCA4", "EZH2", "SWI/SNF vs PRC2 epigenetic vulnerability"),
    ("CDK4", "CDK6", "Redundant G1/S cyclin-dependent kinase paralogs"),
    ("BCL2", "MCL1", "Dual anti-apoptotic escape blockade"),
    ("BCL2", "BCL2L1", "BCL-2 + BCL-xL dual mitochondrial apoptosis"),
    ("MCL1", "BCL2L1", "MCL-1 + BCL-xL solid/heme tumor synergy"),
    ("EGFR", "ERBB2", "EGFR + HER2 heterodimer resistance blockade"),
    ("EGFR", "PIK3CA", "EGFR + PI3K bypass signaling"),
    ("BRAF", "EGFR", "Adaptive EGFR feedback upon BRAF loss"),
    ("BRAF", "MAP2K1", "Vertical BRAF + MEK1 MAPK blockade"),
    ("PIK3CA", "MTOR", "Dual PI3K/mTOR pathway suppression"),
    ("AKT1", "MTOR", "AKT + mTOR vertical survival blockade"),
    ("HDAC1", "HDAC2", "Class I HDAC paralog synthetic lethality"),
    ("BRD4", "EP300", "Super-enhancer bromodomain + HAT co-dependency"),
    ("BRD4", "BCL2", "Epigenetic + anti-apoptotic synergy"),
    ("CD274", "JAK1", "PD-L1 + IFN-gamma JAK1 signaling axis"),
    ("CD274", "B2M", "Immune checkpoint + MHC-I antigen presentation"),
    ("STAT3", "JAK2", "JAK2/STAT3 oncogenic inflammation axis"),
    ("MTAP", "PRMT5", "Canonical metabolic synthetic lethality (9p21 loss)"),
    ("MTAP", "MAT2A", "Canonical SAM-depletion synthetic lethality"),
    ("WRN", "MSH2", "MSI-high Werner helicase synthetic lethality"),
    ("KDM6A", "EZH2", "H3K27 demethylase vs methyltransferase balance"),
    ("RB1", "AURKA", "RB1-loss + Aurora-A mitotic synthetic lethality"),
    ("RB1", "AURKB", "RB1-loss + Aurora-B synthetic lethality"),
    ("PTEN", "PIK3CB", "PTEN-loss + p110beta isoform dependency"),
]


def fetch_pubchem_isomeric_by_cid(cid: int) -> dict | None:
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/cid/{cid}/property/IsomericSMILES,ConnectivitySMILES,MolecularFormula/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-QueueBuilder/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as r:
            d = json.loads(r.read().decode("utf-8"))
        p = d["PropertyTable"]["Properties"][0]
        smi = p.get("IsomericSMILES") or p.get("SMILES") or p.get("ConnectivitySMILES")
        return {"cid": p.get("CID"), "smiles": smi, "formula": p.get("MolecularFormula")}
    except Exception:
        return None


def fetch_pubchem_isomeric_by_name(name: str) -> dict | None:
    enc = urllib.parse.quote(name)
    url = f"https://pubchem.ncbi.nlm.nih.gov/rest/pug/compound/name/{enc}/property/IsomericSMILES,ConnectivitySMILES,MolecularFormula/JSON"
    req = urllib.request.Request(url, headers={"User-Agent": "VirtualCellAtHome-QueueBuilder/1.0"})
    try:
        with urllib.request.urlopen(req, timeout=15) as r:
            d = json.loads(r.read().decode("utf-8"))
        p = d["PropertyTable"]["Properties"][0]
        smi = p.get("IsomericSMILES") or p.get("SMILES") or p.get("ConnectivitySMILES")
        if smi:
            return {"cid": p.get("CID"), "smiles": smi, "formula": p.get("MolecularFormula")}
    except Exception:
        return None
    return None


def sql_str(s: str) -> str:
    return "'" + s.replace("'", "''") + "'"


def task_hash(dataset: str, cell: str, label: str) -> str:
    return hashlib.sha256(f"{dataset}|{cell}|{label}".encode("utf-8")).hexdigest()[:16]


def main():
    # 1. Load Tahoe-100M exclusion set from distilled wetlab_catalog.json
    cat = json.loads(Path(__file__).resolve().parent.parent / "worker/public/assets/data/wetlab_catalog.json".read_text(encoding="utf-8"))
    tahoe_names = {d["name"].strip().lower() for d in cat["tahoe_drugs"]}
    print(f"Loaded {len(tahoe_names)} Tahoe-100M wet-lab drugs for exclusion.")

    # 2. Load kg_sentences.json & k562_genes.json to verify 100% of CRISPR genes
    kg_path = hf_hub_download("google/cellgemma-e4b", "kg_sentences.json", local_files_only=True)
    kg_genes = set(json.load(open(kg_path, encoding="utf-8")).keys())
    k562_genes = set(json.loads(Path(__file__).resolve().parent.parent / "worker/public/assets/data/k562_genes.json".read_text(encoding="utf-8")))
    print(f"Loaded {len(kg_genes)} KG genes & {len(k562_genes)} K562 genes.")

    now = datetime.now(timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")
    stmts = []

    # 3. Fix Sirolimus (CID 5284616) and Sotorasib (CID 137278711) exact PubChem IsomericSMILES
    fixes = [
        ("tahoe-sirolimus-a549", "Sirolimus", "0.5 uM", 5284616, "mTORC1 inhibitor (FDA-approved, off-patent)"),
        ("tahoe-sotorasib-a549", "Sotorasib", "0.5 uM", 137278711, "KRAS G12C covalent inhibitor (FDA-approved)"),
    ]
    for tid, name, dose, cid, cls in fixes:
        info = fetch_pubchem_isomeric_by_cid(cid)
        assert info and info["smiles"], f"Failed PubChem CID {cid} for {name}"
        p_json = json.dumps({
            "label": f"{name} ({dose})",
            "drugs": [name],
            "smiles": [info["smiles"]],
            "doses": [dose],
            "pubchem_cid": info["cid"],
            "formula": info["formula"],
            "class": cls,
            "source": "pubchem-isomeric-verified-v2",
        }, separators=(",", ":"))
        stmts.append(
            f"UPDATE tasks SET perturbation_json = {sql_str(p_json)}, updated_at = {sql_str(now)} "
            f"WHERE id = {sql_str(tid)} AND status = 'queued';"
        )
        print(f"  [FIXED] {tid} -> CID {info['cid']} IsomericSMILES={info['smiles'][:48]}...")

    # 4. Build ~60 PubChem-verified, Tahoe-excluded FDA drugs on A549
    added_drugs = 0
    skipped_tahoe = 0
    for name, dose, cls in CANDIDATE_FDA_DRUGS:
        if name.lower() in tahoe_names:
            skipped_tahoe += 1
            continue
        info = fetch_pubchem_isomeric_by_name(name)
        time.sleep(0.18)  # polite NIH PubChem rate limit (5 req/s)
        if not info or not info["smiles"]:
            print(f"  [skip-pubchem] {name}")
            continue
        slug = name.lower().replace(" ", "-")
        tid = f"tahoe-{slug}-a549"
        p_json = json.dumps({
            "label": f"{name} ({dose})",
            "drugs": [name],
            "smiles": [info["smiles"]],
            "doses": [dose],
            "pubchem_cid": info["cid"],
            "formula": info["formula"],
            "class": cls,
            "source": "pubchem-fda-repurposing-v2",
        }, separators=(",", ":"))
        p_sha = task_hash("tahoe", "A549", f"{name}:{dose}:{info['cid']}")
        stmts.append(
            f"INSERT OR IGNORE INTO tasks "
            f"(id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, "
            f"prompt_sha256, created_at, updated_at) VALUES ("
            f"{sql_str(tid)}, 'fda-repurposing-tahoe', 'queued', 'tahoe', 'A549', 'drug', "
            f"{sql_str(p_json)}, {sql_str(p_sha)}, {sql_str(now)}, {sql_str(now)});"
        )
        added_drugs += 1
        if added_drugs >= 60:
            break

    print(f"Resolved {added_drugs} PubChem-verified unmeasured FDA drugs (excluded {skipped_tahoe} already in Tahoe-100M).")

    # 5. Build ~45 KG-verified Dual-CRISPR synthetic-lethality pairs on K562
    added_crispr = 0
    for g1, g2, rationale in DUAL_CRISPR_PAIRS:
        if g1 not in kg_genes or g2 not in kg_genes:
            print(f"  [skip-kg] {g1}+{g2}")
            continue
        tid = f"k562-{g1.lower()}-{g2.lower()}-dual-crispri"
        p_json = json.dumps({
            "label": f"{g1} + {g2} Dual CRISPRi",
            "genes": [g1, g2],
            "rationale": rationale,
            "source": "cosmic-depmap-pairs-v2",
        }, separators=(",", ":"))
        p_sha = task_hash("k562", "K562", f"{g1}+{g2}")
        stmts.append(
            f"INSERT OR IGNORE INTO tasks "
            f"(id, campaign_id, status, dataset, cell_context, perturbation_type, perturbation_json, "
            f"prompt_sha256, created_at, updated_at) VALUES ("
            f"{sql_str(tid)}, 'dual-crispr-k562', 'queued', 'k562', 'K562', 'combo', "
            f"{sql_str(p_json)}, {sql_str(p_sha)}, {sql_str(now)}, {sql_str(now)});"
        )
        added_crispr += 1

    print(f"Resolved {added_crispr} KG-verified Dual-CRISPR K562 pairs.")

    out_sql = Path(__file__).resolve().parent.parent / "worker/tmp_populate_100.sql"
    out_sql.write_text("\n".join(stmts) + "\n", encoding="utf-8")
    print(f"TOTAL SQL statements: {len(stmts)} (2 fixes + {added_drugs} drugs + {added_crispr} dual-CRISPR) -> {out_sql}")


if __name__ == "__main__":
    main()
