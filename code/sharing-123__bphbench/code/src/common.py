"""Shared paths, study/donor metadata and marker sets for the BPH scFM benchmark."""
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
H5AD = DATA / "h5ad"
OUT = ROOT / "results"
MODELS = ROOT / "models" / "geneformer_hf"
for _p in (H5AD, OUT):
    _p.mkdir(parents=True, exist_ok=True)

# Independent "study groups" used for leave-one-study-out.
# Donor IDs were matched across series from GEO sample metadata:
#   S1 = Strand-lab style names (BPH###, D##): GSE172357 (contains GSE172301 and the
#        re-analysed GSE145838/GSE145928 libraries) + BPH342 from GSE145928.
#   S2 = shared tissue IDs (003..013, 766, 1144..1652, 0118): GSE183676, GSE164695, GSE269205.
#   S3 = GSE226237, S4 = GSE330752, S5 = GSE290213.
STUDY_OF_SERIES = {
    "GSE172357": "S1", "GSE145928": "S1",
    "GSE183676": "S2", "GSE164695": "S2", "GSE269205": "S2",
    "GSE226237": "S3", "GSE330752": "S4", "GSE290213": "S5",
}

# Coarse lineage markers (HGNC symbols). Used only for marker-gated silver labels.
MARKERS = {
    "Epithelial": ["EPCAM", "KRT8", "KRT18", "KRT5", "KRT15", "KLK3", "MSMB", "TACSTD2"],
    "Fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "PDGFRA"],
    "SmoothMuscle": ["ACTA2", "MYH11", "TAGLN", "DES", "CNN1", "RGS5"],
    "Endothelial": ["PECAM1", "VWF", "PLVAP", "CLDN5", "AQP1", "ACKR1"],
    "Myeloid": ["LYZ", "CD68", "CD14", "C1QA", "C1QB", "CD163", "HLA-DRA", "FCGR3A"],
    "Tcell_NK": ["CD3D", "CD3E", "CD2", "IL7R", "NKG7", "GNLY", "CCL5"],
    "Bcell_Plasma": ["MS4A1", "CD79A", "JCHAIN", "MZB1", "IGKC"],
    "Mast": ["TPSAB1", "TPSB2", "CPA3", "KIT"],
}

# Genes for in-silico deletion (BPH-relevant biology; hypothesis generating only).
PERTURB_GENES = ["AR", "SRD5A2", "SRD5A1", "ESR1", "FGF2", "FGF7", "IL6", "IL1B", "CXCL8", "TGFB1",
                 "NKX3-1", "KLK3", "IGF1", "PDGFRA", "CD52", "LTF"]
