"""Build data/genesets/: Hallmark gmt, curated programs.json, CollecTRI regulons.

Inputs (downloaded on the login node into data/raw/msigdb/):
  h.all / c2.cp.kegg_legacy / c2.cp.reactome / c5.go.bp  v2024.1.Hs symbols gmt
  from https://data.broadinstitute.org/gsea-msigdb/msigdb/release/2024.1.Hs/
CollecTRI is fetched through decoupler (OmniPath) -- needs internet.
"""
import json
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
RAW = ROOT / "data/raw/msigdb"
OUT = ROOT / "data/genesets"
OUT.mkdir(parents=True, exist_ok=True)
VER = "v2024.1.Hs"


def read_gmt(p):
    d = {}
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        d[f[0]] = [g for g in f[2:] if g]
    return d


H = read_gmt(RAW / f"h.all.{VER}.symbols.gmt")
KEGG = read_gmt(RAW / f"c2.cp.kegg_legacy.{VER}.symbols.gmt")
REAC = read_gmt(RAW / f"c2.cp.reactome.{VER}.symbols.gmt")
GOBP = read_gmt(RAW / f"c5.go.bp.{VER}.symbols.gmt")
shutil.copy(RAW / f"h.all.{VER}.symbols.gmt", OUT / "h.all.symbols.gmt")

programs, meta = {}, {}


def add(name, genes, source, kind):
    programs[name] = sorted(set(genes))
    meta[name] = {"source": source, "kind": kind, "n_genes": len(programs[name])}


msig = f"MSigDB {VER}"
# --- activation / signalling programs
add("T_CELL_ACTIVATION_GO", GOBP["GOBP_T_CELL_ACTIVATION"], f"{msig} GOBP_T_CELL_ACTIVATION (GO:0042110)", "activation")
add("TCR_SIGNALING_KEGG", KEGG["KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY"], f"{msig} KEGG_T_CELL_RECEPTOR_SIGNALING_PATHWAY (hsa04660)", "activation")
add("TCR_SIGNALING_REACTOME", REAC["REACTOME_TCR_SIGNALING"], f"{msig} REACTOME_TCR_SIGNALING", "activation")
add("TCR_SIGNALING_GO", GOBP["GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY"], f"{msig} GOBP_T_CELL_RECEPTOR_SIGNALING_PATHWAY (GO:0050852)", "activation")
# Small hand-curated list of textbook early/late activation markers (curated by
# the data engineer from standard immunology knowledge; NOT a published signature).
add(
    "T_CELL_ACTIVATION_CORE_MARKERS",
    ["IL2RA", "CD69", "TNFRSF4", "TNFRSF9", "TNFRSF18", "IL2", "IFNG", "TNF", "CD40LG", "ICOS", "CTLA4",
     "NR4A1", "EGR1", "EGR2", "EGR3", "NFKBIA", "NFKB1", "REL", "MYC", "IRF4", "BATF", "TFRC", "MKI67",
     "TBX21", "GZMB", "LAG3", "PDCD1", "CD38", "HLA-DRA", "CD44"],
    "hand-curated textbook activation markers (not a published signature)", "activation",
)
for short, hname in [
    ("TNFA_SIGNALING_VIA_NFKB", "HALLMARK_TNFA_SIGNALING_VIA_NFKB"),
    ("IL2_STAT5_SIGNALING", "HALLMARK_IL2_STAT5_SIGNALING"),
    ("MTORC1_SIGNALING", "HALLMARK_MTORC1_SIGNALING"),
    ("MYC_TARGETS_V1", "HALLMARK_MYC_TARGETS_V1"),
    ("MYC_TARGETS_V2", "HALLMARK_MYC_TARGETS_V2"),
    ("GLYCOLYSIS", "HALLMARK_GLYCOLYSIS"),
    ("OXIDATIVE_PHOSPHORYLATION", "HALLMARK_OXIDATIVE_PHOSPHORYLATION"),
    ("E2F_TARGETS", "HALLMARK_E2F_TARGETS"),
    ("G2M_CHECKPOINT", "HALLMARK_G2M_CHECKPOINT"),
    ("INTERFERON_ALPHA_RESPONSE", "HALLMARK_INTERFERON_ALPHA_RESPONSE"),
    ("INTERFERON_GAMMA_RESPONSE", "HALLMARK_INTERFERON_GAMMA_RESPONSE"),
    ("HYPOXIA", "HALLMARK_HYPOXIA"),
    ("UNFOLDED_PROTEIN_RESPONSE", "HALLMARK_UNFOLDED_PROTEIN_RESPONSE"),
    ("INFLAMMATORY_RESPONSE", "HALLMARK_INFLAMMATORY_RESPONSE"),
    ("PI3K_AKT_MTOR_SIGNALING", "HALLMARK_PI3K_AKT_MTOR_SIGNALING"),
    ("APOPTOSIS", "HALLMARK_APOPTOSIS"),
]:
    add(short, H[hname], f"{msig} {hname}", "ubiquitous_program")

# --- housekeeping / identity sets for specificity checks
all_genes = set(g for d in (H, KEGG, REAC, GOBP) for v in d.values() for g in v)
ribo_kegg = KEGG["KEGG_RIBOSOME"]
add("RIBOSOMAL_PROTEINS", [g for g in ribo_kegg if g.startswith(("RPL", "RPS")) and not g.startswith(("RPS6K",))],
    f"{msig} KEGG_RIBOSOME restricted to RPL*/RPS* cytosolic ribosomal protein genes", "housekeeping")
add("HOUSEKEEPING_CORE",
    ["ACTB", "GAPDH", "B2M", "PPIA", "TBP", "HPRT1", "PGK1", "TUBB", "UBC", "YWHAZ", "RPLP0", "EEF1A1", "HMBS",
     "SDHA", "GUSB", "TFRC", "ALDOA", "PSMB2", "PSMB4", "RAB7A", "REEP5", "SNRPD3", "VCP", "VPS29", "CHMP2A",
     "EMC7", "GPI", "C1orf43"],
    "hand-curated: classic qPCR reference genes + Eisenberg & Levanon 2013 (Trends Genet) recommended set", "housekeeping")
add("CD4_T_IDENTITY", ["CD3D", "CD3E", "CD3G", "CD4", "CD2", "CD5", "CD7", "TRAC", "TRBC1", "TRBC2", "IL7R", "CD28",
                       "LCK", "ZAP70", "LAT", "CD247", "BCL11B", "TCF7", "LEF1", "CD6"],
    "hand-curated canonical CD4 T-cell lineage markers", "identity")
add("NAIVE_T_MARKERS", ["CCR7", "SELL", "TCF7", "LEF1", "SATB1", "BACH2", "FOXP1", "KLF2", "S1PR1", "NOSIP", "MAL",
                        "PECAM1"],
    "hand-curated canonical naive T-cell markers", "identity")
add("MEMORY_T_MARKERS", ["S100A4", "ANXA1", "KLRB1", "IL7R", "CD58", "ITGB1", "PRDM1", "MAF", "LGALS1", "S100A11",
                         "CCR6", "TNFRSF4", "GZMK", "CCL5", "AHNAK", "PTGER2"],
    "hand-curated canonical memory/effector CD4 T-cell markers", "identity")
add("B_CELL_IDENTITY", ["CD79A", "CD79B", "MS4A1", "CD19", "CD22", "CD74", "BANK1", "IGHM", "IGHD", "IGKC", "PAX5",
                        "BLK", "CD37", "TCL1A", "VPREB3", "FCER2", "CD24", "BLNK", "HLA-DRA", "HLA-DQA1"],
    "hand-curated canonical B-cell markers", "identity")
add("MONOCYTE_IDENTITY", ["CD14", "LYZ", "S100A8", "S100A9", "S100A12", "FCN1", "VCAN", "CSF1R", "FCGR3A", "MS4A7",
                          "CST3", "LGALS2", "CD68", "TYROBP", "FCER1G", "CTSS", "MNDA", "CSF3R", "SPI1", "CEBPB"],
    "hand-curated canonical monocyte markers", "identity")
add("NK_CELL_IDENTITY", ["NKG7", "GNLY", "KLRD1", "KLRF1", "NCAM1", "PRF1", "GZMB", "GZMA", "FCGR3A", "TYROBP",
                         "KLRC1", "NCR1", "SPON2", "CD160", "FGFBP2"],
    "hand-curated canonical NK-cell markers", "identity")

json.dump(programs, open(OUT / "programs.json", "w"), indent=1)
json.dump(meta, open(OUT / "programs_meta.json", "w"), indent=1)
for k, v in meta.items():
    print(f"{k:38s} n={v['n_genes']:4d}  {v['source']}")

if "--skip-collectri" not in sys.argv:
    import decoupler as dc

    net = dc.op.collectri(organism="human")
    net.to_parquet(OUT / "collectri_human.parquet")
    net.to_csv(OUT / "collectri_human.csv", index=False)
    print("collectri", net.shape, net.columns.tolist(), "n TFs", net["source"].nunique())
