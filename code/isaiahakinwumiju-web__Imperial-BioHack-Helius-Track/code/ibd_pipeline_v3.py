""
IBD target discovery v3 (your pydeseq2 pipeline + trash-gene list + candidate selection).

  de          raw atlas -> focus subset -> TRASH-GENE filter -> pseudobulk DE -> replication/severity/
              breadth scoring -> out/submission_v1.csv   (your original logic)
  candidates  eligible genes + druggability + known-IBD prior -> out/candidates_all.csv and
              out/candidates_perturb.csv (the genes to knock out in silico)
  build       ONE combined perturbation .h5ad (Healthy reference, CD_inflamed control, per-gene knockouts
              in the gene's best label, expression-matched null knockouts in every label)
  score       downloaded Helical embeddings -> shift toward Healthy vs null, identity check
  rank        DE + perturbation + druggability + prior -> out/submission_v2.csv (top 100)
  rank-hypothesis
              target-focused rerank -> out/submission_v3_hypothesis.csv plus evidence companion;
              leaves submission_v2.csv unchanged

Base data: ~/Desktop/Biohack_dataset (scRNA atlas) is NEVER modified; it is only read (backed / h5py "r")
and every derived file (focus.h5ad, perturb_input.h5ad, ...) is written to out/.

Supplied databases (read-only):
  * ~/Desktop/druggability.tsv    Open Targets IBD export. Used ONLY for: GWAS credible-set score (replaces
    the embedded list below), tractability (membrane/secreted = antibody; ligand/small-molecule/pocket/
    probe = chemistry) and a safety penalty (safety event, cancer driver, essential, constrained).
    globalScore / literature / expression-atlas association columns are priors and are NOT scored.
  * data/ot_tractability_api.csv  Open Targets Platform tractability buckets for every tested gene
    (fetched once by `candidates`; fills the ~1/3 of genes missing from the TSV).
  * Druggability = tractability x safety. No tractability evidence -> 0.1 (inaccessible). Genes below
    --min-drug (0.5) are never knocked out and never enter the top 100.
  * FINAL step = Helical in-silico perturbation: `score` then `rank` writes out/final_top100.csv
    (rank,gene; exactly 100 rows). Without perturb_scores.csv `rank` writes only a labelled preliminary list.
  * LIANA+ (`cci`): myeloid <-> fibroblast ligand-receptor cross-talk gained in CD_inflamed, scored from
    the pseudobulk DE of each arm. Component `cci` (W_CCI 0.10; 0.15 in rank-hypothesis).
  Order: de -> cci -> candidates -> build -> [Helical] -> score -> rank / rank-hypothesis
  * Unbiased by default: SEED_IBD and ESTABLISHED_IBD_TARGETS are off; --use-prior turns them back on.
    SANITY genes are therefore an independent check of the data-driven ranking.

Built-in decisions (all editable constants near the top):
  * GWAS (fallback when no OT file): the Crohn's MAPPED_GENE list is embedded (GWAS_CROHNS_TEXT) and used as a moderate prior
    (W_GWAS 0.15 final, 0.20 in candidate selection). It is evidence, not a filter: a GWAS gene must still be
    detected in the focus cells and be eligible or at least trending up in disease (padj < 0.25) to enter.
    Direct loci weigh 1.0, intergenic 'A - B' pairs 0.5 each. --gwas-all-expressed lifts the direction rule.
    `rank-hypothesis` drops a missing GWAS component rather than treating missing evidence as negative.
  * Weights: DE 0.40, perturbation 0.30, druggability 0.10, curated seed prior 0.05, GWAS 0.15.
  * The separate hypothesis ranking uses DE, supplied GWAS evidence, druggability, an explicit prior for
    established IBD drug mechanisms, and only 5% weight for the expression-edit embedding heuristic.
  * A/B plan for your two submissions: submission_v2_nogwas.csv (rank --no-gwas) vs submission_v2.csv; keep
    the better one as the LAST submission, since the last one counts.

Environment:  conda activate biohack   (anndata scanpy h5py pydeseq2 pandas numpy scipy)
Data:         python prepare_helical_data.py   -> out/focus.h5ad (Helical-ready; also the DE input cache)
Run:
  python ibd_pipeline_v3.py de
  python ibd_pipeline_v3.py candidates
  python ibd_pipeline_v3.py build            # then upload out/perturb_input.h5ad and embed (see below)
  python ibd_pipeline_v3.py score --emb modelA=embA.npy --emb modelB=embB.npy
  python ibd_pipeline_v3.py rank

Helical step between build and score (nothing here spends credit by itself):
  upload out/perturb_input.h5ad -> register -> for EACH model: queue embedding, read the platform quote,
  approve only after you say yes -> poll -> download the embedding artifact.
  NOTE: embedding the plain `focus` subset cannot score knockouts. The model must see the edited counts in
  perturb_input.h5ad.
"""

import argparse
import re
import sys
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

# ----------------------------------------------------------------------------
# CONFIG
# ----------------------------------------------------------------------------
ATLAS = str(Path.home() / "Desktop" / "Biohack_dataset")
OUT = Path(__file__).resolve().parent / "out"
OUT.mkdir(exist_ok=True)

FOCUS_LABELS = [
    "Fibroblasts",
    "Macrophages CD163-lo",
    "Macrophages CD163-hi",
    "Macrophages ITGA4+",
    "Macrophages CCL3/4+ CXCL9/10+",
    "Monocytes S100A8/9+",
    "Monocytes SOD2+",
]

MIN_CELLS_PER_DONOR = 10
MIN_DONORS_PER_GROUP = 3
# detection filter (condition-independent, applied per label x condition group instead of pooled):
# keep a gene if, in ANY group with >= MIN_GROUP_CELLS cells, it is detected in >= MIN_FRAC_DETECTED of
# the cells and in >= MIN_CELLS_DETECTED cells. Protects rare, disease-restricted genes (e.g. IL13RA2).
MIN_FRAC_DETECTED = 0.05
MIN_CELLS_DETECTED = 10
MIN_GROUP_CELLS = 20
MIN_DONORS_EXPR = 5
STRIP_STRESS = True
COVARS = ["sex", "cohort"]

PROTECT = [
    "CD163", "CXCL9", "CXCL10", "S100A8", "S100A9", "SOD2", "COL1A1", "COL3A1",
    "OSM", "TNF", "IL13RA2", "IL11", "IL11RA", "IL13", "IL13RA1",
]

# printed as a sanity check only; NOT used in scoring
SANITY = [  # Crohn's-relevant canonical anchors (positive controls; never scored)
    "TNF", "IL23A", "IL12B", "IL23R", "JAK1", "TYK2", "ITGA4", "ITGB7", "NOD2", "RIPK2", "TNFSF15", "OSM",
    "OSMR", "IL1B",
]

# ----------------------------------------------------------------------------
# TRASH GENES: removed before DE (PROTECT always wins). Regex categories live in junk_flags();
# this is the explicit gene list on top of them.
# ----------------------------------------------------------------------------
TRASH_GENES = {
    # housekeeping / ubiquitous
    "ACTB", "ACTG1", "GAPDH", "B2M", "TMSB4X", "TMSB10", "TPT1", "FTL", "FTH1", "UBC", "UBB",
    "PTMA", "NACA", "BTF3", "MYL6", "HLA-A", "HLA-B", "HLA-C",
    # dissociation / stress response (tissue digestion artefact)
    "FOS", "FOSB", "JUN", "JUNB", "JUND", "EGR1", "EGR2", "ATF3", "HSPA1A", "HSPA1B", "HSPB1",
    "HSP90AA1", "HSP90AB1", "DNAJB1", "IER2", "IER3", "IER5", "ZFP36", "ZFP36L1", "NR4A1", "NR4A2",
    "DUSP1", "BTG1", "BTG2", "KLF2", "KLF4", "KLF6", "MCL1", "PPP1R15A",
    # proliferation / cell cycle (non-specific, unsafe to inhibit)
    "MKI67", "TOP2A", "PCNA", "STMN1", "TUBB", "HMGB1", "HMGB2",
}
# extra regexes: histones, pan-essential machinery (toxic / non-specific as targets)
TRASH_REGEX = r"^HIST\d|^H[1-4][A-Z]?\d|^PSM[ABCD]\d|^POLR[123]|^EIF\d|^SNRP|^NDUF|^COX\d|^ATP5|^UQCR|^SF3[AB]|^HNRNP|^EEF\d|^TUB[AB]\d"

# ----------------------------------------------------------------------------
# CANDIDATE GENES: known IBD biology (GWAS / approved / clinical-stage mechanisms) used as a small
# prior in `candidates`/`rank` (weight W_PRIOR; set W_PRIOR = 0 to switch off). Different from SANITY,
# which is only printed.
# ----------------------------------------------------------------------------
SEED_IBD = {
    "TNF", "TNFRSF1A", "TNFRSF1B", "TNFSF15", "TNFRSF25", "TNFSF14", "TNFRSF14",
    "IL23A", "IL12B", "IL23R", "IL12RB1", "IL6", "IL6R", "IL6ST", "IL1B", "IL1R1", "IL18", "IL18R1",
    "IL36G", "IL1RL2", "IL13", "IL13RA1", "IL13RA2", "IL4R", "IL11", "IL11RA", "IL10", "IL10RA",
    "IL10RB", "IL2RA", "IL21", "IL22", "IL33", "IL1RL1", "OSM", "OSMR", "IFNG", "IFNGR1", "IFNGR2",
    "TGFB1", "TGFBR1", "TGFBR2", "SMAD3", "SMAD7", "JAK1", "JAK2", "JAK3", "TYK2", "STAT3", "STAT1",
    "NOD2", "RIPK2", "NLRP3", "CARD9", "IRAK4", "LRRK2", "PTPN2", "PTPN22", "IRF5", "MAP3K8", "SYK",
    "PDE4B", "PDE4D", "PIK3CD", "ITGA4", "ITGB7", "ITGB1", "ITGAE", "MADCAM1", "VCAM1", "ICAM1",
    "S1PR1", "S1PR5", "CCR9", "CCL25", "CCR2", "CCL2", "CCL20", "CCR6", "CXCL8", "CXCR2", "CXCL1",
    "CXCL2", "CXCL9", "CXCL10", "CXCR3", "CCL5", "CCR5", "TREM1", "TREM2", "SPP1", "CD40", "CD80",
    "CD86", "FCGR2A", "FCGR3A", "CSF1R", "CSF2", "CSF1", "MRC1", "CD163", "S100A8", "S100A9",
    "ATG16L1", "IRGM", "NLRP6", "WNT5A", "FAP", "PDPN", "THY1", "PDGFRA", "PDGFRB", "FGFR2", "GREM1",
    "CHI3L1", "CCN2", "CCN1", "LOXL2", "MMP3", "MMP9", "MMP1", "MMP2", "TIMP1", "COL1A1", "COL3A1",
    "ADAMDEC1", "TGFBI", "PTGS2", "PTGES", "CXCL12", "CXCL13", "IL7", "ECM1", "NOX4",
}

MAIN = "CD_inflamed_vs_Healthy"
CONTRASTS = [
    ("CD_inflamed", "Healthy"),
    ("CD_uninflamed", "Healthy"),
    ("CD_inflamed", "CD_uninflamed"),
]
CASE, CTRL = "CD_inflamed", "Healthy"  # perturbation moves CASE cells toward CTRL

W_REPLICATION = 0.5
W_SEVERITY = 0.3
W_BREADTH = 0.0  # v5: was 0.15; it demoted genes up across many myeloid states (OSM, JAK2, PDE4B)
MIN_LFC = 0.25  # v5: was 0.5; upstream regulators move modestly
DE_SCORE = "effect"  # "effect" = shrunken log2FC (v5); "stat" = Wald statistic (v3 behaviour)
TOP_N = 100

# final composite weights: DE, perturbation, druggability, curated seed prior (0 unless --use-prior),
# GWAS, LIANA+ myeloid<->fibroblast communication. Renormalised over the components present.
W_DE, W_PERT, W_DRUG, W_PRIOR, W_GWAS, W_CCI = 0.35, 0.25, 0.15, 0.05, 0.10, 0.10
# candidates stage preliminary score: (DE percentile, druggability, seed prior, GWAS, CCI)
PRELIM = (0.45, 0.20, 0.10, 0.10, 0.15)

# Evidence tiers for a separate, target-focused ranking. This list is deliberately narrow:
# targets of established IBD drug classes, rather than every gene associated with inflammation.
# It is a prior for prioritization, not a claim that each gene is a safe standalone target.
ESTABLISHED_IBD_TARGETS = {
    "TNF": 1.00,
    "IL12B": 0.95,
    "IL23A": 0.95,
    "ITGA4": 0.95,
    "ITGB7": 0.95,
    "JAK1": 0.95,
    "S1PR1": 0.90,
    "JAK3": 0.80,  # targeted as part of JAK1/3 inhibition, not selective JAK3 validation
}
HYPOTHESIS_WEIGHTS = {
    "de_score": 0.30,
    "gwas": 0.15,
    "drug": 0.25,
    "clinical_target_prior": 0.25,  # dropped unless --use-prior
    "pert_score": 0.05,
    "cci": 0.15,
}

# LIANA+ cell-cell communication (`cci`): which labels are myeloid vs stromal
MYELOID_LABELS = [l for l in FOCUS_LABELS if l.startswith(("Macrophages", "Monocytes"))]
STROMAL_LABELS = ["Fibroblasts"]
CCI_EXPR_PROP = 0.10  # ligand and receptor (all complex subunits) detected in >= 10% of sender/receiver

# ----------------------------------------------------------------------------
# Shared loading
# ----------------------------------------------------------------------------


def load_focus():
    focus_path = OUT / "focus.h5ad"
    if focus_path.exists():
        focus = ad.read_h5ad(focus_path)
    else:
        sys.exit("out/focus.h5ad missing: run `python prepare_helical_data.py` first (streams the 2.2 GB atlas).")
    focus.var_names_make_unique()
    X = focus.layers["counts"] if "counts" in focus.layers else focus.X
    X = sp.csr_matrix(X)
    vals = X[:2000].data
    if not np.allclose(vals, np.round(vals)):
        sys.exit(
            "Matrix is not integer counts. Look in adata.layers / adata.raw for raw counts "
            f"(layers here: {list(focus.layers.keys())})."
        )
    return focus, X


def junk_flags(var_names):
    patterns = {
        "mitochondrial": r"^MT-",
        "ribosomal": r"^RP[SL]\d+[A-Z]?\d*$|^RPLP\d$|^RPSA$|^MRP[SL]\d+",
        "haemoglobin": r"^HB[ABDEGMQZ]\d?$",
        "clone/unannotated": r"^A[CLP]\d{6}\.\d+$|^[A-Z]{1,2}\d{5,6}\.\d+$|^LINC\d+|^LOC\d+|^C\d+orf\d+$",
        "antisense/readthrough": r"-AS\d$|-DT$|-IT\d$|\.AS\d$",
        "small RNAs": r"^MIR\d|^SNOR[AD]\d|^SNHG\d|^RNU\d|^RN7S|^RNA5S|^Y_RNA",
        "Ig/TCR segments": r"^IG[HKL][VDJC]|^TR[ABDG][VDJC]",
        # plasma-cell transcripts seen in myeloid/stromal cells are ambient RNA, not cell-intrinsic
        "ambient plasma-cell Ig": r"^IGH[GAMDE]\d?P?$|^IG[KL]C$|^IGLL\d$|^JCHAIN$|^MZB1$",
        "lncRNA hotspots": r"^MALAT1$|^NEAT1$|^XIST$|^TSIX$",
    }
    patterns["histone/pan-essential"] = TRASH_REGEX
    if STRIP_STRESS:
        patterns["stress/dissociation"] = (
            r"^HSP[AB]\d|^DNAJB1$|^FOSB?$|^JUN[BD]?$|^EGR1$|^IER\d$|^ATF3$|^DUSP1$|^NR4A1$"
        )
    flags = pd.DataFrame(
        {k: var_names.str.contains(p, regex=True) for k, p in patterns.items()},
        index=var_names,
    )
    flags["housekeeping/stress/cycle list"] = var_names.isin(TRASH_GENES)
    is_junk = flags.any(axis=1)
    is_junk[is_junk.index.isin(PROTECT)] = False
    return flags, is_junk


# Druggability heuristic (symbol patterns). Override with --druggability gene,score CSV in `candidates`.
DRUG = [
    (
        r"^IL\d+[A-Z]?$|^IFN[ABGL]\d?$|^CCL\d+$|^CXCL\d+$|^TNF$|^TNFSF\d+|^OSM$|^CSF\d$|^TGFB\d$|^WNT\d+|^BMP\d+|^FGF\d+|^VEGF[ABC]$|^PDGF[ABCD]$|^GREM\d$",
        1.0,
    ),
    (
        r"^IL\d+R[A-Z0-9]*$|^IFN[ABGL]R\d$|^CCR\d+$|^CXCR\d+$|^CX3CR1$|^TNFRSF\d+|^ITG[ABEMLVX]\d*$|^TLR\d+$|^FCGR|^S1PR\d|^PDGFR|^FGFR\d|^TGFBR\d|^EGFR$|^CSF\d?R$|^TREM\d|^SIGLEC\d+|^CD\d+[A-Z]?$|^LILR|^CLEC\d",
        1.0,
    ),
    (
        r"^JAK\d$|^TYK2$|^MAP\d?K\d*$|^MAPK\d+$|^SYK$|^BTK$|^LRRK\d$|^PIK3[A-Z0-9]+$|^RIPK\d$|^IRAK\d$|^CDK\d+$|^PDE\d+[A-Z]?$|^MMP\d+$|^ADAM\d+|^PTGS\d$|^LOX[L]?\d?$|^NOX\d$|^PTPN\d+|^ACKR\d|^GPR\d+|^ADGR",
        0.9,
    ),
    (r"^STAT\d[AB]?$|^IRF\d+$|^NFKB\d$|^RELA$|^NLRP\d+$|^CARD\d+$|^SMAD\d$", 0.5),
]
_DRUG = [(re.compile(p), s) for p, s in DRUG]


def druggability(sym):
    for rx, s in _DRUG:
        if rx.search(str(sym).upper()):
            return s
    return 0.2


# ----------------------------------------------------------------------------
# GWAS (Crohn's) genetic evidence: the MAPPED_GENE list, embedded so no file is needed.
# ----------------------------------------------------------------------------
GWAS_CROHNS_TEXT = """
ATG16L1
IRGM
LRRK2
NOD2
IL23R
IL12RB2
RORC
IL12B
CCR6
JAK2
IL22
IFNG
STAT3
STAT5A
STAT5B
TYK2
ICOSLG
IL10
IL2
AHR
IL2RA
SMAD3
SOCS1
STAT3
STAT5A
STAT5B
SMAD7
IL10RB

"""


def parse_gwas(path=None):
    """MAPPED_GENE list -> ({gene: score 0-1}, {gene: n_loci}).
    Lines can hold several genes separated by ',' or ';' (jointly mapped; weight 1.0 each) and
    intergenic pairs written 'A - B' (either could be causal; weight 0.5 each). Repeated loci combine
    as 1 - prod(1 - w), so two intergenic hits reach 0.75 and any direct hit gives 1.0."""
    miss, n = {}, {}
    lines = (
        open(path, encoding="utf-8").read().splitlines()
        if path
        else GWAS_CROHNS_TEXT.splitlines()
    )
    for line in lines:
        line = line.strip()
        if not line or line.upper().startswith("MAPPED_GENE"):
            continue
        seen = set()
        for piece in re.split(r"[;,]", line):
            genes = [g.strip() for g in piece.split(" - ") if g.strip()]
            w = 1.0 if len(genes) == 1 else 0.5
            for g in genes:
                if (g, w) in seen:
                    continue
                seen.add((g, w))
                miss[g] = miss.get(g, 1.0) * (1 - w)
                n[g] = n.get(g, 0) + 1
    return {g: 1 - m for g, m in miss.items()}, n


# ----------------------------------------------------------------------------
# Supplied databases (data/). Open Targets IBD export + gene,score druggability table.
# Only three things are taken from the Open Targets file, all target-level and non-literature:
#   gwas     gwasCredibleSets (fine-mapped credible-set / L2G evidence, 0-1)
#   tract    tractability: antibody-accessible (membrane/secreted) + any chemical modality
#   safety   penalty from safety events, cancer driver, core essentiality, strong constraint
# globalScore, literature, expressionAtlas, ClinGen/Orphanet etc. are association PRIORS and are
# deliberately not scored (kept in out/opentargets_used.csv for inspection only).
# ----------------------------------------------------------------------------
DATA = Path(__file__).resolve().parent / "data"
OT_TSV = Path.home() / "Desktop" / "druggability.tsv"  # read-only
OT_API_CACHE = DATA / "ot_tractability_api.csv"
OT_API = "https://api.platform.opentargets.org/api/v4/graphql"
SAFETY_HIT = 0.4  # max fraction of druggability removed by the safety penalty
UNKNOWN_TRACT = 0.1  # no tractability evidence anywhere -> treated as inaccessible
MIN_DRUG = 0.5  # default gate for the knockout list and the final top 100 (--min-drug)
# Open Targets tractability buckets -> 0-1 (best bucket wins). Antibody needs a cell-surface or
# secreted protein; small molecule needs a ligand/pocket; PROTAC/other weaker.
TRACT_BUCKETS = {
    ("AB", "Approved Drug"): 1.0, ("AB", "Advanced Clinical"): 1.0, ("AB", "Phase 1 Clinical"): 1.0,
    ("AB", "UniProt loc high conf"): 1.0, ("AB", "GO CC high conf"): 1.0,
    ("AB", "UniProt SigP or TMHMM"): 0.8, ("AB", "UniProt loc med conf"): 0.6,
    ("AB", "GO CC med conf"): 0.6, ("AB", "Human Protein Atlas loc"): 0.5,
    ("SM", "Approved Drug"): 1.0, ("SM", "Advanced Clinical"): 1.0, ("SM", "Phase 1 Clinical"): 1.0,
    ("SM", "Structure with Ligand"): 0.8, ("SM", "High-Quality Ligand"): 0.8,
    ("SM", "High-Quality Pocket"): 0.8, ("SM", "Med-Quality Pocket"): 0.6, ("SM", "Druggable Family"): 0.5,
    ("PR", "Approved Drug"): 0.8, ("PR", "Advanced Clinical"): 0.8, ("PR", "Phase 1 Clinical"): 0.8,
    ("PR", "Small Molecule Binder"): 0.3, ("PR", "Literature"): 0.3,
    ("OC", "Approved Drug"): 0.6, ("OC", "Advanced Clinical"): 0.6, ("OC", "Phase 1 Clinical"): 0.6,
}


def load_opentargets(path=OT_TSV):
    if not Path(path).exists():
        return None
    t = pd.read_csv(path, sep="\t", na_values=["No data"], low_memory=False)
    t = t.groupby(t["symbol"].astype(str)).max(numeric_only=True)  # duplicates are ~identical
    f = lambda c: t[c] if c in t else pd.Series(np.nan, index=t.index)
    access = pd.concat([f("isInMembrane"), f("isSecreted")], axis=1).max(axis=1)
    modality = pd.concat(
        [f("hasLigand"), f("hasSmallMoleculeBinder"), f("hasPocket"), f("hasHighQualityChemicalProbes")],
        axis=1,
    ).max(axis=1)
    # membrane/secreted = antibody-tractable on its own; chemical modality alone counts 0.8
    tract = pd.concat([access, 0.8 * modality], axis=1).max(axis=1)
    penalty = pd.concat(
        [
            # recorded adverse events exist mostly BECAUSE a gene has been drugged (e.g. TNF), so half weight
            -0.5 * f("hasSafetyEvent").clip(upper=0),
            -f("isCancerDriverGene").clip(upper=0),
            -f("geneEssentiality").clip(upper=0),
            ((-f("geneticConstraint") - 0.5) / 0.5).clip(0, 1),  # only strongly constrained genes
        ],
        axis=1,
    ).max(axis=1).fillna(0)
    out = pd.DataFrame(
        {
            "ot_gwas": f("gwasCredibleSets").fillna(0.0),
            "ot_tract": tract,
            "ot_safety_penalty": penalty,
            "ot_globalScore_NOT_USED": f("globalScore"),
            # Mendelian / rare-variant IBD gene (VEO-IBD is mostly loss-of-function): inhibiting it is
            # contraindicated. Exclusion-only guardrail; never adds or promotes a gene.
            "ot_mendelian": pd.concat([f(c) for c in ("genomicsEngland", "gene2Phenotype", "orphanet", "clingen")],
                                      axis=1).fillna(0).gt(0).any(axis=1),
        }
    )
    out.index.name = "gene"
    return out


def fetch_ot_tractability(symbols, ensembl, fetch=True):
    """Open Targets Platform tractability buckets for every tested gene (one consistent scale; covers
    the ~1/3 of genes absent from the supplied TSV). Public API, sends only Ensembl IDs; cached in
    data/ot_tractability_api.csv so it runs once."""
    import json
    import urllib.request

    cache = pd.read_csv(OT_API_CACHE) if OT_API_CACHE.exists() else pd.DataFrame(columns=["gene", "ensembl_id"])
    have = set(cache["ensembl_id"].astype(str))
    todo = [(s, e) for s, e in zip(symbols, ensembl) if e and e not in have]
    if todo and fetch:
        DATA.mkdir(exist_ok=True)
        print(f"[drug] fetching Open Targets tractability for {len(todo)} genes (cached afterwards)")
        q = "query q($ids:[String!]!){targets(ensemblIds:$ids){id approvedSymbol tractability{label modality value}}}"
        e2s, rows = dict((e, s) for s, e in todo), []
        ids = [e for _, e in todo]
        for i in range(0, len(ids), 200):
            body = json.dumps({"query": q, "variables": {"ids": ids[i : i + 200]}}).encode()
            req = urllib.request.Request(OT_API, body, {"Content-Type": "application/json"})
            for t in json.load(urllib.request.urlopen(req, timeout=120))["data"]["targets"]:
                hits = {(x["modality"], x["label"]) for x in (t["tractability"] or []) if x["value"]}
                best = {m: max([v for k, v in TRACT_BUCKETS.items() if k[0] == m and k in hits], default=0.0)
                        for m in ("AB", "SM", "PR", "OC")}
                rows.append(dict(gene=e2s[t["id"]], ensembl_id=t["id"], **{f"tract_{m}": v for m, v in best.items()},
                                 tract_api=max(best.values()), labels=";".join(sorted(f"{m}:{l}" for m, l in hits))))
            print(f"  {min(i + 200, len(ids))}/{len(ids)}", end="\r")
        print()
        got = {r["ensembl_id"] for r in rows}
        rows += [dict(gene=s, ensembl_id=e, tract_api=np.nan) for s, e in todo if e not in got]
        cache = pd.concat([cache, pd.DataFrame(rows)], ignore_index=True)
        cache.to_csv(OT_API_CACHE, index=False)
    return cache.drop_duplicates("gene").set_index("gene")


def load_druggability(genes, ot=None, fetch=True):
    """gene -> druggability 0-1 = tractability x (1 - SAFETY_HIT x safety penalty).
    Tractability = mean of the supplied TSV score and the OT API bucket score (whichever exist).
    No tractability evidence at all -> UNKNOWN_TRACT (treated as inaccessible, not as neutral)."""
    genes = pd.Index(genes)
    var = ad.read_h5ad(OUT / "focus.h5ad", backed="r").var  # derived copy, read-only
    ens = var["ensembl_id"].reindex(genes).fillna("").astype(str).values
    api = fetch_ot_tractability(genes, ens, fetch=fetch)
    t_tsv = ot["ot_tract"].reindex(genes) if ot is not None else pd.Series(np.nan, index=genes)
    t_api = api["tract_api"].reindex(genes) if "tract_api" in api else pd.Series(np.nan, index=genes)
    tract = pd.concat([t_tsv, t_api], axis=1).mean(axis=1)
    src = np.select([t_tsv.notna() & t_api.notna(), t_tsv.notna(), t_api.notna()], ["tsv+api", "tsv", "api"], "none")
    pen = ot["ot_safety_penalty"].reindex(genes).fillna(0) if ot is not None else 0.0
    drug = (tract.fillna(UNKNOWN_TRACT) * (1 - SAFETY_HIT * pen)).clip(0, 1)
    labels = api["labels"].reindex(genes) if "labels" in api else pd.Series("", index=genes)
    return pd.DataFrame({"drug": drug.values, "tract": tract.values, "tract_source": src,
                         "tract_labels": labels.values}, index=genes)


# ----------------------------------------------------------------------------
# Regulator track (v5): kinases/receptors are activity-regulated, so their own mRNA rarely changes and
# DE alone cannot nominate them. PROGENy (footprints from perturbation experiments, disease-agnostic)
# scores pathway activity per label from the CD_inflamed vs Healthy DE stat; druggable signalling
# components of an ACTIVATED pathway enter as candidates. Generic KEGG signalling sets only: pathogen,
# variant, environmental-factor and disease pathways are excluded, so no IBD knowledge enters.
# ----------------------------------------------------------------------------
KEGG_SETS = DATA / "msigdb_kegg.csv"
PATHWAY_REGEX = {
    "JAK-STAT": r"JAK_STAT", "NFkB": r"NFKB|TOLL_LIKE|NOD_LIKE", "TNFa": r"TNF", "TGFb": r"TGF_BETA",
    "MAPK": r"^KEGG_MAPK_SIGNALING", "PI3K": r"PI3K", "EGFR": r"ERBB_SIGNALING|EGFR", "VEGF": r"VEGF",
    "WNT": r"WNT", "Hypoxia": r"HIF_1", "p53": r"P53_SIGNALING", "Trail": r"^KEGG_APOPTOSIS$",
}
PATH_P = 0.05  # pathway activity p-value threshold


def pathway_regulators():
    """gene -> (path_score, path_top). Cached in out/pathway_regulators.csv."""
    cache = OUT / "pathway_regulators.csv"
    if cache.exists():
        return pd.read_csv(cache).set_index("gene")
    import decoupler as dc

    de = pd.read_csv(OUT / "pseudobulk_de_all.csv")
    de = de[(de["contrast"] == MAIN) & (de["run"] == "all")].dropna(subset=["stat"])
    mat = de.pivot_table(index="label", columns="gene", values="stat").fillna(0.0)
    prog = dc.op.progeny(organism="human", top=500)
    es, pv = dc.mt.ulm(data=mat, net=prog, tmin=5, verbose=False)
    act = es.stack().rename("activity").to_frame().join(pv.stack().rename("p"))
    act.index.names = ["label", "pathway"]
    act.reset_index().to_csv(OUT / "pathway_activity.csv", index=False)
    if not KEGG_SETS.exists():
        dc.op.resource("MSigDB", organism="human").query("collection.str.contains('kegg')", engine="python") \
            .to_csv(KEGG_SETS, index=False)
    k = pd.read_csv(KEGG_SETS)
    k = k[~k["geneset"].str.contains("PATHOGEN|VARIANT|ENV_FACTOR")]
    k = k[~k["geneset"].str.startswith("KEGG_MEDICUS") | k["geneset"].str.startswith("KEGG_MEDICUS_REFERENCE")]
    members = {p: set(k[k["geneset"].str.contains(rx)]["genesymbol"]) for p, rx in PATHWAY_REGEX.items()}
    tested = de.groupby("gene")["label"].apply(set)
    rows = []
    for (lab, pw), r in act.iterrows():
        if pw not in members or r["p"] >= PATH_P or r["activity"] <= 0:
            continue
        for g in members[pw]:
            if g in tested.index and lab in tested[g]:
                rows.append((g, r["activity"], f"{pw} in {lab}"))
    reg = pd.DataFrame(rows, columns=["gene", "activity", "path_top"]).sort_values("activity", ascending=False)
    reg = reg.drop_duplicates("gene").set_index("gene")
    reg["path_score"] = reg["activity"].rank(pct=True)
    reg.reset_index().to_csv(cache, index=False)
    print(f"[pathway] activated pathways (p<{PATH_P}): "
          + "; ".join(f"{p}@{l.split()[0]}{'' if len(l.split()) == 1 else ' ' + l.split()[-1]} {a:.1f}"
                      for (l, p), (a, q) in act.iterrows() if q < PATH_P and a > 0))
    return reg


CD_UC_GWAS = DATA / "ot_gwas_cd_uc.csv"  # Open Targets gwas_credible_sets for Crohn's (MONDO_0005011) & UC (MONDO_0005101)


def load_gwas(path=None, ot=None, disease="cd"):
    """({gene: 0-1}, {gene: n}) from, in order: --gwas file (OT tsv or MAPPED_GENE list),
    Crohn's-specific credible sets (default; cohort is CD-only), the IBD-umbrella TSV column,
    or the embedded Crohn's list."""
    if not path and disease == "cd" and CD_UC_GWAS.exists():
        g = pd.read_csv(CD_UC_GWAS).set_index("gene")["cd_gwas"]
        g = g[g > 0]
        return g.to_dict(), {k: 1 for k in g.index}, f"Open Targets Crohn's disease credible sets ({CD_UC_GWAS.name})"
    if path and str(path).endswith(".tsv"):
        g = load_opentargets(path)["ot_gwas"]
        g = g[g > 0]
        return g.to_dict(), {k: 1 for k in g.index}, f"Open Targets credible sets ({path})"
    if path:
        s, n = parse_gwas(path)
        return s, n, f"MAPPED_GENE list ({path})"
    if ot is not None and (ot["ot_gwas"] > 0).any():
        g = ot["ot_gwas"][ot["ot_gwas"] > 0]
        return g.to_dict(), {k: 1 for k in g.index}, f"Open Targets credible sets ({OT_TSV.name})"
    s, n = parse_gwas(None)
    return s, n, "embedded Crohn's MAPPED_GENE list"


# ----------------------------------------------------------------------------
# Stage 1: DE
# ----------------------------------------------------------------------------


def cmd_de(args):
    from pydeseq2.dds import DeseqDataSet
    from pydeseq2.ds import DeseqStats

    focus, X = load_focus()
    obs = focus.obs
    print("\nfocus:", focus.shape)
    print(obs["condition"].value_counts())
    print("\ndonors per label x condition:")
    print(
        obs.groupby(["label", "condition"], observed=True)["individual_id"]
        .nunique()
        .unstack()
    )

    var_names = pd.Index(focus.var_names)
    flags, is_junk = junk_flags(var_names)
    # per label x condition detection (does not look at the case/control contrast)
    Xb = X.copy()
    Xb.data = np.ones_like(Xb.data)
    passes = np.zeros(len(var_names), dtype=bool)
    n_groups = 0
    for (lab, cond), idx in obs.groupby(
        ["label", "condition"], observed=True
    ).indices.items():
        if len(idx) < MIN_GROUP_CELLS:
            continue
        n_groups += 1
        det = np.asarray(Xb[idx].sum(axis=0)).ravel()
        passes |= (det >= MIN_CELLS_DETECTED) & (det / len(idx) >= MIN_FRAC_DETECTED)
    print(
        f"\ndetection filter: {n_groups} label x condition groups with >= {MIN_GROUP_CELLS} cells"
    )
    keep = (~is_junk.values) & passes
    print("junk genes by category (a gene can match several):\n", flags.sum())
    print(
        f"removed as junk: {int(is_junk.sum())} | removed for low detection (non-junk): "
        f"{int(((~is_junk.values) & ~passes).sum())} | keeping {keep.sum()} of {len(var_names)} genes"
    )
    pd.Series(var_names[keep]).to_csv(
        OUT / "kept_genes.csv", index=False, header=["gene"]
    )
    rem = pd.DataFrame(
        {
            "gene": var_names,
            "reason": np.where(is_junk.values, "junk", "low_detection"),
            "junk_categories": flags.apply(
                lambda r: ";".join(r.index[r.values]), axis=1
            ).values,
        }
    )
    rem[~keep].to_csv(OUT / "removed_genes.csv", index=False)
    Xk = X[:, np.where(keep)[0]].tocsr()
    genes = var_names[keep]

    def pseudobulk(mask):
        o = obs[mask]
        Xm = Xk[np.where(mask)[0]]
        donors = o["individual_id"].astype(str).values
        codes, uniq = pd.factorize(donors)
        M = sp.csr_matrix(
            (np.ones(len(codes)), (codes, np.arange(len(codes)))),
            shape=(len(uniq), len(codes)),
        )
        counts = (
            pd.DataFrame((M @ Xm).toarray(), index=uniq, columns=genes)
            .round()
            .astype(int)
        )
        meta = (
            o.assign(donor=donors)
            .drop_duplicates("donor")
            .set_index("donor")
            .loc[uniq, ["condition"] + COVARS]
            .astype(str)
        )
        meta["n_cells"] = np.bincount(codes)
        ok = (meta["n_cells"] >= MIN_CELLS_PER_DONOR).values
        return counts[ok], meta[ok]

    def run_deseq(counts, meta, case, ctrl):
        m = meta[meta["condition"].isin([case, ctrl])]
        n = m["condition"].value_counts().reindex([case, ctrl]).fillna(0)
        if n.min() < MIN_DONORS_PER_GROUP:
            return None
        c = counts.loc[m.index]
        c = c.loc[:, (c >= 10).sum(axis=0) >= MIN_DONORS_EXPR]
        covars = [v for v in COVARS if m[v].nunique() > 1]
        try:
            dds = DeseqDataSet(
                counts=c, metadata=m, design="~" + "+".join(["condition"] + covars)
            )
        except TypeError:
            dds = DeseqDataSet(
                counts=c, metadata=m, design_factors=["condition"] + covars
            )
        dds.deseq2()
        st = DeseqStats(dds, contrast=["condition", case, ctrl])
        st.summary()
        return st.results_df

    de_path = OUT / "pseudobulk_de_all.csv"
    if de_path.exists():
        de = pd.read_csv(de_path)
    else:
        rows = []
        for label in FOCUS_LABELS:
            lab_mask = (obs["label"] == label).values
            counts, meta = pseudobulk(lab_mask)
            for case, ctrl in CONTRASTS:
                r = run_deseq(counts, meta, case, ctrl)
                if r is None:
                    print(f"skip {label}: {case} vs {ctrl} (too few donors)")
                    continue
                rows.append(
                    r.assign(
                        label=label,
                        contrast=f"{case}_vs_{ctrl}",
                        run="all",
                        gene=r.index,
                    )
                )
            for coh in ["Discovery", "Replication"]:
                cm = lab_mask & (obs["cohort"] == coh).values
                counts, meta = pseudobulk(cm)
                r = run_deseq(counts, meta, "CD_inflamed", "Healthy")
                if r is None:
                    print(f"skip {label}: {coh} (too few donors)")
                    continue
                rows.append(r.assign(label=label, contrast=MAIN, run=coh, gene=r.index))
        de = pd.concat(rows, ignore_index=True)
        de.to_csv(de_path, index=False)

    main = de[(de["contrast"] == MAIN) & (de["run"] == "all")].dropna(
        subset=["stat", "padj"]
    ).copy()
    # EFFECT-SIZE scoring (v5): the Wald stat grows with abundance, so ranking on it favoured highly
    # expressed effector genes (lysosomal, Fc receptors) over large-change, low-count cytokines.
    # Empirical-Bayes normal shrinkage of log2FC per label (an ashr/apeglm-style estimate from lfc and
    # lfcSE): shrunk = lfc * tau2 / (tau2 + SE^2), tau2 = var(lfc) - mean(SE^2) within the label.
    def _shrink(g):
        se2 = g["lfcSE"].astype(float) ** 2
        tau2 = max(float(g["log2FoldChange"].var() - se2.mean()), 1e-3)
        return g["log2FoldChange"] * tau2 / (tau2 + se2)

    main["lfc_shrunk"] = main.groupby("label", group_keys=False).apply(_shrink)
    best = (
        main.sort_values("lfc_shrunk" if DE_SCORE == "effect" else "stat", ascending=False)
        .drop_duplicates("gene")
        .set_index("gene")
        .rename(
            columns={
                "stat": "main_stat",
                "label": "best_label",
                "log2FoldChange": "lfc",
            }
        )
    )
    idx = pd.MultiIndex.from_arrays([best.index, best["best_label"]])

    coh = de[(de["contrast"] == MAIN) & (de["run"] != "all")]
    disc = coh[coh["run"] == "Discovery"].set_index(["gene", "label"])
    repl = coh[coh["run"] == "Replication"].set_index(["gene", "label"])
    best["replicated"] = (
        (disc["log2FoldChange"].reindex(idx).values > 0)
        & (disc["pvalue"].reindex(idx).values < 0.05)
        & (repl["log2FoldChange"].reindex(idx).values > 0)
        & (repl["pvalue"].reindex(idx).values < 0.05)
    )

    sev = de[
        (de["contrast"] == "CD_inflamed_vs_CD_uninflamed") & (de["run"] == "all")
    ].set_index(["gene", "label"])
    best["sev_agree"] = sev["stat"].reindex(idx).values > 0

    n_up = (
        main[(main["padj"] < 0.05) & (main["log2FoldChange"] > 0)]
        .groupby("gene")["label"]
        .nunique()
    )
    best["n_labels_up"] = n_up.reindex(best.index).fillna(0).clip(lower=1)

    best["score"] = (
        (best["lfc_shrunk"] if DE_SCORE == "effect" else best["main_stat"]).clip(lower=0)
        * (1 + W_REPLICATION * best["replicated"])
        * (1 + W_SEVERITY * best["sev_agree"])
        / (1 + W_BREADTH * (best["n_labels_up"] - 1))
    )
    best["eligible"] = (best["padj"] < 0.05) & (best["lfc"] > MIN_LFC)
    ranked = best.sort_values(["eligible", "score"], ascending=[False, False])
    top = ranked.head(TOP_N)
    print(f"\neligible genes: {int(best['eligible'].sum())} (top {TOP_N} taken)")

    ranked.reset_index().to_csv(OUT / "gene_scores.csv", index=False)
    pd.DataFrame({"rank": range(1, len(top) + 1), "gene": top.index}).to_csv(
        OUT / "submission_v1.csv", index=False
    )
    print("\nTop 25:")
    print(
        top[
            ["best_label", "lfc", "padj", "replicated", "sev_agree", "n_labels_up", "score"]
        ].head(25)
    )
    pos = {g: i + 1 for i, g in enumerate(ranked.index)}
    print("\nSanity check (rank of known IBD genes, not used in scoring):")
    for g in SANITY:
        print(f"  {g}: {pos.get(g, 'not scored')}")


# ----------------------------------------------------------------------------
# Stage 1b: LIANA+ cell-cell communication (myeloid <-> fibroblast), built on the pseudobulk DE
# ----------------------------------------------------------------------------


def cmd_cci(args):
    """Ligand-receptor pairs between myeloid labels and fibroblasts, scored with the CD_inflamed vs
    Healthy pseudobulk DE stat of each arm (LIANA+ `df_to_lr`, consensus resource). Expression
    proportions come from CD_inflamed cells (the communication that exists in disease).
    gene score `cci` = best percentile of an interaction the gene takes part in (x0.5 if its own arm
    is not up), so it rewards ligands/receptors of disease-induced cross-talk, e.g. OSM -> OSMR."""
    import liana as li

    de = pd.read_csv(OUT / "pseudobulk_de_all.csv")
    de = de[(de["contrast"] == MAIN) & (de["run"] == "all")].dropna(subset=["stat"])
    dea = de.set_index("gene")[["label", "stat", "log2FoldChange", "padj"]]
    dea["padj"] = dea["padj"].fillna(1.0)

    focus, X = load_focus()
    kept = pd.read_csv(OUT / "kept_genes.csv")["gene"] if (OUT / "kept_genes.csv").exists() else focus.var_names
    cols = focus.var_names.get_indexer(pd.Index(kept))
    rows = np.where((focus.obs["condition"] == CASE).values)[0]
    Xs = X[rows][:, cols].tocsr().astype(np.float32)
    lib = np.asarray(Xs.sum(axis=1)).ravel()
    Xs = sp.diags(1e4 / np.maximum(lib, 1)) @ Xs
    Xs.data = np.log1p(Xs.data)
    a = ad.AnnData(X=sp.csr_matrix(Xs), obs=focus.obs.iloc[rows][["label"]].copy(),
                   var=pd.DataFrame(index=pd.Index(kept).astype(str)))
    a.obs["label"] = a.obs["label"].astype(str).astype("category")
    del focus, X, Xs

    groups = [MYELOID_LABELS, STROMAL_LABELS]
    pairs = [(s, t) for s in MYELOID_LABELS for t in STROMAL_LABELS]
    pairs += [(t, s) for s, t in pairs]
    if args.include_within:
        pairs += [(s, t) for g in groups for s in g for t in g]
    pairs = pd.DataFrame(sorted(set(pairs)), columns=["source", "target"])
    lr = li.mt.df_to_lr(
        a, dea_df=dea, groupby="label", stat_keys=["stat", "log2FoldChange", "padj"],
        resource_name="consensus", expr_prop=args.expr_prop, groupby_pairs=pairs, verbose=False,
    )
    lr["lig_up"] = (lr["ligand_padj"] < 0.05) & (lr["ligand_log2FoldChange"] > 0)
    lr["rec_up"] = (lr["receptor_padj"] < 0.05) & (lr["receptor_log2FoldChange"] > 0)
    # disease-gained: net up, at least one arm significantly up, neither arm significantly down
    q = lr[(lr["interaction_stat"] > 0) & (lr["lig_up"] | lr["rec_up"])
           & (lr[["ligand_stat", "receptor_stat"]].min(axis=1) > -1.96)].copy()
    q["cci_pct"] = q["interaction_stat"].rank(pct=True)
    q["interaction"] = (q["source"] + ":" + q["ligand_complex"] + " -> " + q["target"] + ":" + q["receptor_complex"])
    q = q.sort_values("interaction_stat", ascending=False)
    q.to_csv(OUT / "cci_interactions.csv", index=False)

    rec = []
    for side, up in (("ligand", "lig_up"), ("receptor", "rec_up")):
        for _, r in q.iterrows():
            for g in str(r[f"{side}_complex"]).split("_"):
                rec.append((g, r["cci_pct"] * (1.0 if r[up] else 0.5), side, r["interaction"]))
    g = pd.DataFrame(rec, columns=["gene", "s", "role", "interaction"]).sort_values("s", ascending=False)
    out = g.groupby("gene").agg(cci=("s", "first"), top_interaction=("interaction", "first"),
                                role=("role", "first"), n_interactions=("interaction", "nunique"))
    out = out.sort_values("cci", ascending=False)
    out.reset_index().to_csv(OUT / "cci_gene_scores.csv", index=False)
    print(f"[cci] {len(lr)} LR x sender/receiver combos tested; {len(q)} disease-gained -> cci_interactions.csv; "
          f"{len(out)} genes scored -> cci_gene_scores.csv")
    print("[cci] top interactions:")
    print(q[["interaction", "ligand_log2FoldChange", "receptor_log2FoldChange", "interaction_stat"]]
          .head(20).to_string(index=False))


# ----------------------------------------------------------------------------
# Stage 2: candidate genes
# ----------------------------------------------------------------------------


def cmd_candidates(args):
    sc = pd.read_csv(OUT / "gene_scores.csv")
    # re-apply the junk filter, so patterns added after `de` ran (e.g. ambient Ig) also apply
    _, junk = junk_flags(pd.Index(sc["gene"].astype(str)))
    if junk.any():
        print(f"[candidates] junk filter removed {int(junk.sum())} genes: {', '.join(sc['gene'][junk.values].head(12))}")
        sc = sc[~junk.values].reset_index(drop=True)
    ot = None if args.no_opentargets else load_opentargets(args.opentargets or OT_TSV)
    dr = load_druggability(sc["gene"], ot, fetch=not args.no_fetch)
    sc = sc.merge(dr, left_on="gene", right_index=True, how="left")
    if ot is not None:
        sc = sc.merge(ot, left_on="gene", right_index=True, how="left")
    print(
        "[candidates] tractability source over tested genes: "
        + ", ".join(f"{k} {v}" for k, v in sc["tract_source"].value_counts().items())
        + f" | drug >= {args.min_drug}: {int((sc['drug'] >= args.min_drug).sum())} of {len(sc)}"
    )
    # LIANA+ myeloid<->fibroblast communication score (from `cci`), 0 if not run
    cci_path = OUT / "cci_gene_scores.csv"
    if cci_path.exists() and not args.no_cci:
        cg = pd.read_csv(cci_path).set_index("gene")
        sc["cci"] = sc["gene"].map(cg["cci"]).fillna(0.0)
        sc["cci_top_interaction"] = sc["gene"].map(cg["top_interaction"])
        print(f"[candidates] CCI: {int((sc['cci'] > 0).sum())} tested genes carry a myeloid<->fibroblast interaction")
    else:
        sc["cci"], sc["cci_top_interaction"] = 0.0, np.nan
        print("[candidates] CCI: no out/cci_gene_scores.csv (run `cci` first) -> component is 0")
    # curated seed list is OFF by default (unbiased); --use-prior restores the original behaviour
    sc["prior"] = sc["gene"].isin(SEED_IBD).astype(float) if args.use_prior else 0.0
    sc["gwas"], sc["gwas_loci"] = 0.0, 0
    if not args.no_gwas:
        g_score, g_n, src = load_gwas(args.gwas, ot, disease=args.gwas_disease)
        sc["gwas"] = sc["gene"].map(g_score).fillna(0.0)
        sc["gwas_loci"] = sc["gene"].map(g_n).fillna(0).astype(int)
        missing = sorted(set(g_score) - set(sc["gene"]))
        pd.DataFrame({"gene": missing, "gwas": [g_score[g] for g in missing]}).to_csv(
            OUT / "gwas_unmatched.csv", index=False
        )
        print(
            f"[candidates] GWAS source: {src}. {len(g_score)} genes with evidence; "
            f"{int((sc['gwas'] > 0).sum())} among kept/tested genes; {len(missing)} not usable "
            f"(non-coding, filtered or undetected) -> gwas_unmatched.csv"
        )
    # indication tag (reporting only, not scored): CD-selective vs shared CD+UC genetic support
    if CD_UC_GWAS.exists():
        cu = pd.read_csv(CD_UC_GWAS).set_index("gene")
        cdv, ucv = sc["gene"].map(cu["cd_gwas"]).fillna(0), sc["gene"].map(cu["uc_gwas"]).fillna(0)
        sc["uc_gwas"] = ucv
        sc["indication_genetics"] = np.select(
            [(cdv > 0) & (ucv > 0), cdv > 0, ucv > 0], ["shared CD+UC", "CD-selective", "UC-only"], "none")
    # regulator track: druggable signalling components of pathways activated in CD (no DE needed)
    sc["path_score"], sc["path_top"] = 0.0, np.nan
    if not args.no_regulators:
        reg = pathway_regulators()
        sc["path_score"] = sc["gene"].map(reg["path_score"]).fillna(0.0)
        sc["path_top"] = sc["gene"].map(reg["path_top"])
    regulators = (sc["path_score"] > 0) & (sc["drug"] >= args.min_drug)
    # eligible by DE, or a GWAS / CCI (or, with --use-prior, seed) gene at least trending up in disease
    support = (sc["prior"] > 0) | (sc["gwas"] > 0) | (sc["cci"] > 0)
    trending = support & (sc["lfc"] > 0) & (sc["padj"] < 0.25)
    pick = sc["eligible"] | trending | regulators
    sc["track"] = np.where(sc["eligible"] | trending, "DE", "regulator")
    sc["ko_label"] = np.where((sc["track"] == "regulator") & sc["path_top"].notna(),
                              sc["path_top"].astype(str).str.split(" in ", n=1).str[-1], sc["best_label"])
    print(f"[candidates] regulator track: {int(regulators.sum())} druggable components of activated pathways "
          f"({int((regulators & ~(sc['eligible'] | trending)).sum())} new, not reachable by DE)")
    if args.gwas_all_expressed:
        pick |= sc["gwas"] > 0
    cand = sc[pick].copy()
    cand["de_score"] = cand["score"].rank(pct=True)
    # biology = best of two routes: the gene's own disease change, or membership of an activated pathway
    cand["bio_score"] = cand[["de_score", "path_score"]].max(axis=1)
    a, b, c, d, e = PRELIM
    cand["prelim"] = (
        a * cand["bio_score"] + b * cand["drug"] + c * cand["prior"] + d * cand["gwas"] + e * cand["cci"]
    )
    cand = cand.sort_values("prelim", ascending=False).reset_index(drop=True)
    cand.to_csv(OUT / "candidates_all.csv", index=False)
    # --perturb-all: knock out EVERY candidate (druggability then only acts at the final gate, so it
    # cannot distort the biology); otherwise the top n tractable candidates
    top = cand.copy() if args.perturb_all else cand[cand["drug"] >= args.min_drug].head(args.n_perturb)
    top.to_csv(OUT / "candidates_perturb.csv", index=False)
    print(
        f"[candidates] {len(cand)} candidates ({int(cand['prior'].sum())} seeds, "
        f"{int((cand['gwas'] > 0).sum())} GWAS, {int((cand['cci'] > 0).sum())} CCI, "
        f"{int((cand['drug'] >= args.min_drug).sum())} tractable); top {len(top)} tractable -> candidates_perturb.csv "
        f"({int((top['gwas'] > 0).sum())} GWAS, {int((top['cci'] > 0).sum())} CCI, "
        f"{int((top['drug'] >= 0.9).sum())} drug >= 0.9)"
    )


# ----------------------------------------------------------------------------
# Stage 3: build combined perturbation file
# ----------------------------------------------------------------------------


def cmd_build(args):
    rng = np.random.default_rng(args.seed)
    focus, X = load_focus()
    obs, sym = focus.obs, np.array(focus.var_names)
    sym_idx = pd.Series(np.arange(len(sym)), index=sym)

    sc = pd.read_csv(OUT / "candidates_perturb.csv")
    if "ko_label" in sc:
        sc["best_label"] = sc["ko_label"].fillna(sc["best_label"])
    if args.exclude_meta:
        done = set(pd.read_csv(args.exclude_meta)["perturbation"])
        print(f"[build] skipping {int(sc['gene'].isin(done).sum())} genes already knocked out in {args.exclude_meta}")
        sc = sc[~sc["gene"].isin(done)]
    sc = sc[sc["gene"].isin(sym_idx.index)]

    ref, ctl = {}, {}
    for lab in FOCUS_LABELS:
        for cond, store in ((CTRL, ref), (CASE, ctl)):
            idx = np.where(((obs["label"] == lab) & (obs["condition"] == cond)).values)[0]
            if len(idx) >= args.min_cells_label:
                store[lab] = rng.choice(
                    idx, min(len(idx), args.cells_per_label), replace=False
                )
    labs = [l for l in FOCUS_LABELS if l in ref and l in ctl]
    print(f"[build] labels with enough {CTRL} and {CASE} cells: {labs}")
    sc = sc[sc["best_label"].isin(labs)]

    # drop genes barely detected in the control cells of their own label
    keep = [
        (X[ctl[lab]][:, sym_idx[g]] > 0).mean() >= args.min_detect
        for g, lab in zip(sc["gene"], sc["best_label"])
    ]
    sc = sc[np.array(keep, dtype=bool)]
    genes = list(sc["gene"])
    print(f"[build] {len(genes)} genes to knock out in their best label")

    # expression-matched nulls: non-junk, non-candidate genes within the candidates' detection range
    all_ctl = np.concatenate(list(ctl.values()))
    det = np.asarray((X[all_ctl] > 0).mean(0)).ravel()
    cand_det = [det[sym_idx[g]] for g in genes]
    lo, hi = np.quantile(cand_det, [0.25, 0.75])
    kept = (
        set(pd.read_csv(OUT / "kept_genes.csv")["gene"])
        if (OUT / "kept_genes.csv").exists()
        else set(sym)
    )
    gset, san = set(genes), set(SANITY) | SEED_IBD
    pool = [
        i
        for i in range(len(sym))
        if lo <= det[i] <= hi
        and sym[i] in kept
        and sym[i] not in gset
        and sym[i] not in san
    ]
    nulls = list(rng.choice(pool, min(args.n_null, len(pool)), replace=False))

    def meta(idx, pert, block):
        o = obs.iloc[idx].copy()
        o["orig_cell"] = obs.index[idx].values
        o["perturbation"], o["block"] = pert, block
        o.index = [f"{c}__{pert}" for c in o["orig_cell"]]
        return o

    blocks, obs_rows = [], []
    for lab in labs:
        blocks += [X[ref[lab]], X[ctl[lab]]]
        obs_rows += [
            meta(ref[lab], "reference", "reference"),
            meta(ctl[lab], "control", "control"),
        ]

    def knockout(Xc, col):
        m = Xc.copy()
        m.data[m.indptr[col] : m.indptr[col + 1]] = 0
        m.eliminate_zeros()
        return m.tocsr()

    ctl_csc = {lab: X[ctl[lab]].tocsc() for lab in labs}
    for g, lab in zip(sc["gene"], sc["best_label"]):
        blocks.append(knockout(ctl_csc[lab], sym_idx[g]))
        obs_rows.append(meta(ctl[lab], g, "ko"))
    for j in nulls:
        for lab in labs:
            blocks.append(knockout(ctl_csc[lab], j))
            obs_rows.append(meta(ctl[lab], f"null_{sym[j]}", "null"))

    out = ad.AnnData(
        X=sp.vstack(blocks).tocsr().astype(np.float32),
        obs=pd.concat(obs_rows),
        var=focus.var.copy(),
    )
    out.obs["perturbation"] = out.obs["perturbation"].astype(str)
    # Geneformer normalises by n_counts, so it must reflect the edited (post-knockout) counts
    out.obs["n_counts"] = np.asarray(out.X.sum(axis=1)).ravel().astype(np.float32)
    out.obs["n_genes"] = np.diff(out.X.indptr).astype(np.int32)
    path = OUT / f"perturb_input{("_" + args.tag) if args.tag else ""}.h5ad"
    out.write_h5ad(path, compression="gzip")
    out.obs[["orig_cell", "label", "perturbation", "block"]].to_csv(
        OUT / f"perturb_meta{("_" + args.tag) if args.tag else ""}.csv"
    )
    print(
        f"[build] {out.n_obs} cells ({len(genes)} KO genes, {len(nulls)} nulls x {len(labs)} labels). "
        f"Wrote {path} ({path.stat().st_size / 1e6:.0f} MB)"
    )
    print(
        "[build] cost per model ~ credits_per_job + n_cells x credits_per_cell; "
        "use the platform's own quote before approving anything."
    )


# ----------------------------------------------------------------------------
# Stage 4: score embeddings
# ----------------------------------------------------------------------------


def unit(M):
    return M / (np.linalg.norm(M, axis=-1, keepdims=True) + 1e-9)


def load_emb(path, names):
    path = str(path)
    if path.endswith(".npy"):
        E = np.load(path)
    elif path.endswith((".csv", ".tsv")):
        df = pd.read_csv(path, index_col=0, sep="\t" if path.endswith(".tsv") else ",")
        if set(names) <= set(df.index):
            return df.loc[names].values.astype(np.float32)
        E = df.values
    else:
        b = ad.read_h5ad(path)
        E = (
            np.asarray(b.obsm[list(b.obsm.keys())[0]])
            if len(b.obsm)
            else np.asarray(b.X)
        )
        if set(names) <= set(b.obs_names):
            return E[b.obs_names.get_indexer(names)].astype(np.float32)
    if E.shape[0] != len(names):
        sys.exit(
            f"{path}: {E.shape[0]} rows != {len(names)} cells in perturb_input.h5ad"
        )
    print(
        f"[warn] {path}: no cell ids; ASSUMING rows follow perturb_input.h5ad order (row counts match)"
    )
    return E.astype(np.float32)


def cmd_score(args):
    meta = pd.read_csv(args.meta, index_col=0)
    names = meta.index.values
    groups = meta.groupby(["label", "perturbation"]).indices
    labs = sorted(meta["label"].unique())
    rows = []
    for spec in args.emb:
        model, path = spec.split("=", 1)
        E = unit(load_emb(path, names))
        cents = {l: unit(E[groups[(l, "control")]].mean(0)) for l in labs}
        C = np.stack(list(cents.values()), 1)
        # baseline: how often UNEDITED control cells sit nearest their own label centroid. A knockout only
        # fails identity if it drops below its own label's baseline (a fixed 0.9 failed labels whose
        # controls are themselves < 0.9, e.g. CD163-hi 0.88, CCL3/4+ 0.78).
        base_ident = {l: float((np.array(list(cents))[np.argmax(E[groups[(l, "control")]] @ C, 1)] == l).mean())
                      for l in labs}
        for lab in labs:
            H = unit(E[groups[(lab, "reference")]].mean(0))
            ctl = groups[(lab, "control")]
            ctl_ids = meta["orig_cell"].values[ctl]
            d_ctl = 1 - E[ctl] @ H
            res = {}
            for (l, p), idx in groups.items():
                if l != lab or p in ("reference", "control"):
                    continue
                order = pd.Index(ctl_ids).get_indexer(meta["orig_cell"].values[idx])
                P = E[idx][np.argsort(order)]
                shift = (d_ctl - (1 - P @ H)) / np.maximum(d_ctl, 1e-6)
                near = np.array(list(cents)).take(
                    np.argmax(np.stack([P @ v for v in cents.values()], 1), 1)
                )
                res[p] = (shift.mean(), (near == lab).mean())
            nm = np.array([v[0] for k, v in res.items() if k.startswith("null_")])
            for p, (s, ident) in res.items():
                if p.startswith("null_"):
                    continue
                rows.append(
                    dict(
                        gene=p,
                        label=lab,
                        model=model,
                        mean_shift=s,
                        margin=s - np.median(nm) if len(nm) else s,
                        null_z=(s - nm.mean()) / (nm.std() + 1e-9) if len(nm) > 2 else np.nan,
                        # empirical one-sided p vs the label's null knockouts (min 1/(n_null+1))
                        null_p=(1 + (nm >= s).sum()) / (1 + len(nm)) if len(nm) else np.nan,
                        beats_null=bool((1 + (nm >= s).sum()) / (1 + len(nm)) <= args.null_alpha)
                        if len(nm) >= 19 else bool(len(nm) and s > nm.max()),
                        identity_frac=ident,
                        identity_baseline=base_ident[lab],
                        identity_ok=bool(ident >= base_ident[lab] - args.identity_drop),
                    )
                )
    out = pd.DataFrame(rows)
    out["batch"] = Path(args.meta).stem
    if args.append and (OUT / "perturb_scores.csv").exists():
        prev = pd.read_csv(OUT / "perturb_scores.csv").drop(columns=["z_adj", "log_expr"], errors="ignore")
        prev = prev[~prev.set_index(["gene", "model"]).index.isin(out.set_index(["gene", "model"]).index)]
        out = pd.concat([prev, out], ignore_index=True)
        print(f"[score] appended to existing scores: {len(prev)} previous + {len(rows)} new rows")
    # expression adjustment: knockout size scales with how expressed the gene is, and each model has a
    # different (even opposite) bias, while the null KOs only span mid expression. Regress null_z on
    # log baseMean (quadratic) within model x label across KO genes and keep the standardised residual.
    gsp = OUT / "gene_scores.csv"
    if len(out) and gsp.exists():
        bm = pd.read_csv(gsp).set_index("gene")["baseMean"]
        out["log_expr"] = np.log1p(out["gene"].map(bm))

        def _resid(g):
            x, y = g["log_expr"].values, g["null_z"].clip(-5, 5).values
            ok = ~(np.isnan(x) | np.isnan(y))
            r = np.full(len(g), np.nan)
            if ok.sum() >= 10:
                X = np.c_[np.ones(ok.sum()), x[ok], x[ok] ** 2]
                r[ok] = y[ok] - X @ np.linalg.lstsq(X, y[ok], rcond=None)[0]
                r = (r - np.nanmean(r)) / (np.nanstd(r) + 1e-9)
            return pd.Series(r, index=g.index)

        out["z_adj"] = out.groupby(["model", "label"], group_keys=False).apply(_resid)
        if out["model"].nunique() > 1:
            w = out.pivot_table(index="gene", columns="model", values="z_adj")
            print("[score] cross-model Spearman of expression-adjusted z:\n" + w.corr(method="spearman").round(3).to_string())
    out.to_csv(OUT / "perturb_scores.csv", index=False)
    agree = out[out.beats_null].groupby("gene")["model"].nunique()
    print(
        f"[score] {len(out)} rows; genes beating null in >=2 models: {(agree >= 2).sum()}"
    )


# ----------------------------------------------------------------------------
# Stage 5: final ranking
# ----------------------------------------------------------------------------


def cmd_rank(args):
    sc = pd.read_csv(OUT / "candidates_all.csv")

    w_pert = W_PERT
    p = OUT / "perturb_scores.csv"
    if p.exists():
        ps = pd.read_csv(p)
        # model gate: a model's knockouts count only if they beat the null clearly more often than
        # chance (rate > PERT_MODEL_MIN_RATE). Excluded models are still reported in perturb_scores.csv.
        rate = ps.groupby("model")["beats_null"].mean()
        keep = rate[rate > args.pert_model_min_rate].index.tolist() if args.pert_model_min_rate > 0 else rate.index.tolist()
        print("[rank] perturbation models (beats-null rate): "
              + ", ".join(f"{m} {r:.3f}{'' if m in keep else ' EXCLUDED'}" for m, r in rate.items()))
        if not keep:
            sys.exit("[rank] no model beats the null above chance; refusing to weight perturbation")
        ps = ps[ps["model"].isin(keep)]
        if "null_z" in ps and ps["null_z"].notna().any():
            # consensus across models: Stouffer-combine each model's z vs its label's null KOs
            # (identity failures count as z = 0), then percentile across knocked-out genes
            zcol = "z_adj" if "z_adj" in ps and ps["z_adj"].notna().any() else "null_z"
            ps["z"] = ps[zcol].fillna(0).clip(-5, 5).where(ps["identity_ok"].astype(bool), 0.0)
            zc = ps.groupby("gene")["z"].agg(lambda z: z.sum() / np.sqrt(len(z))).rename("pert_z")
            pert = zc.rank(pct=True).rename("pert_score")
            sc = sc.merge(zc, on="gene", how="left")
        else:
            ps["rk"] = ps.groupby(["label", "model"])["mean_shift"].rank(pct=True)
            ps["s"] = ps["identity_ok"] * ps["rk"] * (0.5 + 0.5 * ps["beats_null"])
            pert = ps.groupby("gene")["s"].mean().rename("pert_score")
        nb = (
            ps[ps.beats_null]
            .groupby("gene")["model"]
            .nunique()
            .rename("n_models_beat_null")
        )
        sc = sc.merge(pert, on="gene", how="left").merge(nb, on="gene", how="left")
        sc["pert_score"] = sc["pert_score"].fillna(0.5)  # not perturbed (undetected / regulator track): neutral, not a penalty
        sc["n_models_beat_null"] = sc["n_models_beat_null"].fillna(0).astype(int)
    else:
        print("[rank] no perturb_scores.csv: DE + druggability only")
        sc["pert_score"], sc["n_models_beat_null"], w_pert = 0.0, 0, 0.0
    for c in ("gwas", "cci"):
        if c not in sc:
            sc[c] = 0.0
    w_gwas = 0.0 if args.no_gwas else W_GWAS
    w_cci = W_CCI if (sc["cci"] > 0).any() else 0.0
    w_prior = W_PRIOR if (sc["prior"] > 0).any() else 0.0
    sc["final"] = (
        W_DE * sc["bio_score" if "bio_score" in sc else "de_score"]
        + w_pert * sc["pert_score"]
        + W_DRUG * sc["drug"]
        + w_prior * sc["prior"]
        + w_gwas * sc["gwas"]
        + w_cci * sc["cci"]
    ) / (W_DE + w_pert + W_DRUG + w_prior + w_gwas + w_cci)
    # accessibility gate: inaccessible genes never enter the top 100 (still listed in the details file)
    sc["passes_drug_gate"] = sc["drug"] >= args.min_drug
    if "ot_mendelian" in sc and not getattr(args, "keep_mendelian", False):
        m = sc["ot_mendelian"].fillna(False).astype(bool)
        print(f"[gate] Mendelian loss-of-function IBD genes excluded from the inhibitor list: {', '.join(sc.loc[m, 'gene'].head(20))}")
        sc["passes_drug_gate"] &= ~m
    sc = sc.sort_values(["passes_drug_gate", "final"], ascending=False).reset_index(drop=True)
    sc["rank"] = np.arange(1, len(sc) + 1)
    sc.to_csv(OUT / "ranking_details.csv", index=False)
    outname = "submission_v2_nogwas.csv" if args.no_gwas else "submission_v2.csv"
    sc.head(TOP_N)[["rank", "gene"]].to_csv(OUT / outname, index=False)
    # clean final deliverable: only once the Helical in-silico perturbation has been scored
    top = sc.head(TOP_N)[["rank", "gene"]]
    if w_pert > 0:
        if len(top) != TOP_N or not top["gene"].is_unique:
            sys.exit(f"[rank] final list is not {TOP_N} unique genes ({len(top)}); not writing final_top100.csv")
        top.to_csv(OUT / "final_top100.csv", index=False)
        print(f"[rank] FINAL (with Helical perturbation) -> {OUT / 'final_top100.csv'}")
    else:
        print("[rank] PRELIMINARY only (no Helical perturbation scores yet); final_top100.csv not written")
    print(f"[rank] {int(sc['passes_drug_gate'].sum())} candidates pass drug >= {args.min_drug}; "
          f"weights used: DE {W_DE}, pert {w_pert}, drug {W_DRUG}, prior {w_prior}, GWAS {w_gwas}, CCI {w_cci}")
    print(f"[rank] wrote {OUT / outname}")
    v1 = OUT / "submission_v1.csv"
    if v1.exists():
        print(
            f"[rank] overlap with v1 (DE only): {len(set(pd.read_csv(v1).gene) & set(sc.head(TOP_N).gene))}/{TOP_N}"
        )
    pos = dict(zip(sc.gene, sc["rank"]))
    indep = not (sc["prior"] > 0).any()
    print(
        f"Rank of SANITY genes ({'independent check: seed prior is off' if indep else 'NOT independent: --use-prior was on'}):",
        {g: pos.get(g, "not eligible") for g in SANITY},
    )


def cmd_validate(args):
    """Rigor checks on the final ranking (no credits): direction, baselines, weight sensitivity,
    essentiality guardrail, modality routing + neighbour rescue, model consensus, canonical recovery.
    Writes out/final_top100_evidence.csv and out/validation_report.md."""
    rng = np.random.default_rng(0)
    d = pd.read_csv(OUT / "ranking_details.csv")
    gate = d["passes_drug_gate"].astype(bool) if "passes_drug_gate" in d else d["drug"] >= args.min_drug
    comps = {("bio_score" if "bio_score" in d else "de_score"): W_DE, "pert_score": W_PERT, "drug": W_DRUG, "gwas": W_GWAS, "cci": W_CCI}
    comps = {k: w for k, w in comps.items() if k in d and d[k].fillna(0).abs().sum() > 0}
    M = d[list(comps)].fillna(0).values
    w0 = np.array(list(comps.values()))

    def top_of(w, mask=gate.values):
        s = M @ w / w.sum()
        s = np.where(mask, s, -np.inf)
        return set(d["gene"].values[np.argsort(-s)[:TOP_N]])

    final = set(d["gene"].head(TOP_N))
    # B1. weight sensitivity: each weight jittered uniformly +-0.1 (floor 0.01), 500 draws
    freq = pd.Series(0.0, index=d["gene"])
    for _ in range(args.n_jitter):
        w = np.clip(w0 + rng.uniform(-0.1, 0.1, len(w0)), 0.01, None)
        freq[list(top_of(w))] += 1
    freq /= args.n_jitter
    d["stability"] = d["gene"].map(freq)
    # B2. simple baselines (top 100 under the same accessibility gate)
    base = {}
    for k in comps:
        w = np.array([1.0 if c == k else 0.0 for c in comps]) + 1e-9
        base[f"{k} only"] = len(top_of(w) & final)
    base["random (expected)"] = round(TOP_N * TOP_N / max(int(gate.sum()), 1), 1)
    # B3. leave-one-component-out
    loo = {}
    for i, k in enumerate(comps):
        w = w0.copy(); w[i] = 0
        loo[f"without {k}"] = len(top_of(w) & final)

    # A. direction: knockout = inhibition, valid only for genes UP in CD_inflamed
    d["direction_ok"] = d["lfc"] > 0
    # C. essentiality / safety guardrail
    # > 0.5 = essential / cancer driver / strongly constrained (a recorded adverse event alone is 0.5)
    d["safety_flag"] = d.get("ot_safety_penalty", pd.Series(0, index=d.index)).fillna(0) > 0.5
    # modality routing from the tractability buckets
    api = pd.read_csv(OT_API_CACHE).drop_duplicates("gene").set_index("gene") if OT_API_CACHE.exists() else None
    def modality(g):
        if api is None or g not in api.index:
            return "unknown"
        r = api.loc[g]
        opts = [("antibody/biologic", r.get("tract_AB", 0)), ("small molecule", r.get("tract_SM", 0)),
                ("degrader (PROTAC)", r.get("tract_PR", 0)), ("other (oligo etc.)", r.get("tract_OC", 0))]
        best = max(opts, key=lambda x: (x[1] or 0))
        return best[0] if (best[1] or 0) >= 0.5 else "hard-to-drug"
    d["modality"] = d["gene"].map(modality)
    # neighbour rescue: strong biology but fails the gate -> best tractable LIANA+ partner
    rescue = []
    if (OUT / "cci_interactions.csv").exists():
        lr = pd.read_csv(OUT / "cci_interactions.csv")
        dg = dict(zip(d["gene"], d["drug"]))
        bio = d.assign(bio=(M[:, [i for i, k in enumerate(comps) if k != "drug"]] @
                            w0[[i for i, k in enumerate(comps) if k != "drug"]]))
        for g in bio[~gate].sort_values("bio", ascending=False)["gene"].head(30):
            hit = lr[lr["ligand_complex"].str.split("_").apply(lambda x: g in x)
                     | lr["receptor_complex"].str.split("_").apply(lambda x: g in x)]
            for _, r in hit.iterrows():
                side = "receptor_complex" if g in str(r["ligand_complex"]).split("_") else "ligand_complex"
                parts = [p for p in str(r[side]).split("_") if dg.get(p, 0) >= args.min_drug]
                if parts:
                    rescue.append((g, round(dg.get(g, 0), 2), "+".join(parts), r["interaction"]))
                    break
    # model consensus
    p = OUT / "perturb_scores.csv"
    if p.exists():
        ps = pd.read_csv(p)
        d["n_models"] = d["gene"].map(ps.groupby("gene")["model"].nunique()).fillna(0).astype(int)
        d["n_models_beat_null"] = d["gene"].map(ps[ps.beats_null].groupby("gene")["model"].nunique()).fillna(0).astype(int)
        d["best_null_p"] = d["gene"].map(ps.groupby("gene")["null_p"].min()) if "null_p" in ps else np.nan
    # canonical recovery (positive controls, never scored)
    gs = pd.read_csv(OUT / "gene_scores.csv")
    pos = dict(zip(d["gene"], d["rank"]))
    canon = [(g, pos.get(g, "not a candidate"), "tested" if g in set(gs["gene"]) else "filtered/undetected")
             for g in SANITY]

    cols = ["rank", "gene", "final", "stability", "track", "best_label", "lfc", "lfc_shrunk", "padj", "direction_ok", "bio_score", "de_score", "path_score", "path_top",
            "pert_score", "n_models", "n_models_beat_null", "best_null_p", "drug", "modality", "tract_labels",
            "safety_flag", "gwas", "indication_genetics", "cci", "cci_top_interaction"]
    top = d.head(TOP_N)
    top[[c for c in cols if c in d]].to_csv(OUT / "final_top100_evidence.csv", index=False)

    L = ["# Validation report (final_top100.csv)", "",
         f"- Components and weights: {comps} (curated priors OFF; drug gate >= {args.min_drug})",
         f"- **A. Direction**: {int(top['direction_ok'].sum())}/100 are UP in CD_inflamed, so a knockout = inhibition matches the therapeutic direction",
         f"- **B1. Weight sensitivity** ({args.n_jitter} draws, each weight +-0.1): median stability {top['stability'].median():.2f}; "
         f"{int((top['stability'] >= 0.8).sum())}/100 stay in the top 100 in >= 80% of draws; {int((top['stability'] < 0.5).sum())} are fragile (< 50%)",
         "- **B2. Baselines** (overlap with final top 100): " + "; ".join(f"{k} {v}" for k, v in base.items()),
         "- **B3. Leave-one-out** (overlap with final): " + "; ".join(f"{k} {v}" for k, v in loo.items()),
         f"- **C. Essentiality/safety flag** (essential, cancer driver or constrained; penalty > 0.5): {int(top['safety_flag'].sum())}/100 -> " + ", ".join(top[top['safety_flag']]['gene']),
         "- **Direction guardrail** (Mendelian loss-of-function IBD genes, excluded from the inhibitor list): "
         + (", ".join(d.loc[d.get("ot_mendelian", pd.Series(False, index=d.index)).fillna(False).astype(bool), "gene"].head(20)) or "none"),
         "- **Modality routing**: " + "; ".join(f"{k} {v}" for k, v in top["modality"].value_counts().items())]
    if "n_models_beat_null" in top:
        L.append(f"- **Model consensus**: {int((top['n_models_beat_null'] >= 2).sum())}/100 beat the null KOs in >= 2 models; "
                 f"{int((top['n_models_beat_null'] >= 1).sum())}/100 in >= 1 model (models: {sorted(ps['model'].unique())})")
    L += ["- **Neighbour rescue** (strong biology, fails the drug gate -> tractable LIANA+ partner):"]
    L += [f"  - {g} (drug {dv}) -> {p_} via {it}" for g, dv, p_, it in rescue[:15]] or ["  - none"]
    L += ["- **Canonical Crohn's anchors** (positive controls, not scored): "
          + "; ".join(f"{g} {r} ({s})" for g, r, s in canon)]
    (OUT / "validation_report.md").write_text("\n".join(L) + "\n")
    print("\n".join(L))


def cmd_rank_hypothesis(args):
    """Create a target-focused ranking that discounts expression-only KO embeddings."""
    sc = pd.read_csv(OUT / "candidates_all.csv")
    sc["clinical_target_prior"] = sc["gene"].map(ESTABLISHED_IBD_TARGETS).fillna(0.0)

    # Drop a missing evidence component and renormalize instead of treating it as negative evidence.
    weights = HYPOTHESIS_WEIGHTS.copy()
    if not args.use_prior:
        weights.pop("clinical_target_prior")  # unbiased default: no curated drug-target list
        print("[rank-hypothesis] clinical_target_prior OFF (pass --use-prior to restore)")
    if (
        "gwas" not in sc
        or not (pd.to_numeric(sc["gwas"], errors="coerce").fillna(0) > 0).any()
    ):
        weights.pop("gwas")
        sc["gwas"] = 0.0
        print("[rank-hypothesis] no mapped GWAS evidence available; omitted that component")

    p = OUT / "perturb_scores.csv"
    if p.exists():
        ps = pd.read_csv(p)
        ps["identity_ok"] = ps["identity_ok"].astype(bool)
        ps["beats_null"] = ps["beats_null"].astype(bool)
        # Rank the shift relative to matched null knockouts; non-null-beating results are
        # shrunk halfway toward neutral. This remains exploratory embedding evidence.
        ps["margin_rank"] = ps.groupby(["label", "model"])["margin"].rank(pct=True)
        ps["pert_component"] = 0.5 + (ps["margin_rank"] - 0.5) * ps["beats_null"].astype(float)
        ps.loc[~ps["identity_ok"], "pert_component"] = 0.5
        pert = ps.groupby("gene")["pert_component"].mean().rename("pert_score")
        sc = sc.merge(pert, on="gene", how="left")
    else:
        sc["pert_score"] = np.nan
    # Missing perturbation results are neutral, not evidence for or against a target.
    sc["pert_score"] = sc["pert_score"].fillna(0.5)

    if "cci" not in sc or not (sc["cci"] > 0).any():
        weights.pop("cci", None)
        print("[rank-hypothesis] no CCI scores; omitted that component")
    available = {k: v for k, v in weights.items() if k in sc.columns}
    denom = sum(available.values())
    sc["hypothesis_score"] = sum(sc[k].fillna(0.0) * w for k, w in available.items()) / denom
    sc["passes_drug_gate"] = sc["drug"] >= args.min_drug
    if "ot_mendelian" in sc and not getattr(args, "keep_mendelian", False):
        m = sc["ot_mendelian"].fillna(False).astype(bool)
        print(f"[gate] Mendelian loss-of-function IBD genes excluded from the inhibitor list: {', '.join(sc.loc[m, 'gene'].head(20))}")
        sc["passes_drug_gate"] &= ~m
    sc["target_evidence"] = np.where(
        sc["clinical_target_prior"] > 0,
        "Established IBD drug mechanism",
        np.where(
            sc["prior"] > 0,
            "IBD biology prior; clinical benefit unproven",
            "No curated IBD target prior",
        ),
    )
    sc = sc.sort_values(["passes_drug_gate", "hypothesis_score"], ascending=False).reset_index(drop=True)
    sc["rank"] = np.arange(1, len(sc) + 1)
    sc.to_csv(OUT / "ranking_details_hypothesis.csv", index=False)
    sc.head(TOP_N)[["rank", "gene"]].to_csv(OUT / "submission_v3_hypothesis.csv", index=False)
    ev = ["rank", "gene", "hypothesis_score", "target_evidence", "best_label", "lfc", "padj", "drug",
          "tract_labels", "gwas", "cci", "cci_top_interaction", "pert_score"]
    sc.head(TOP_N)[[c for c in ev if c in sc]].to_csv(OUT / "submission_v3_hypothesis_evidence.csv", index=False)
    print("[rank-hypothesis] wrote out/submission_v3_hypothesis.csv and evidence companion")
    print("[rank-hypothesis] top 15:")
    print(sc[["rank", "gene", "hypothesis_score", "target_evidence"]].head(15).to_string(index=False))


def main():
    ap = argparse.ArgumentParser(
        description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter
    )
    sub = ap.add_subparsers(dest="cmd", required=True)
    sub.add_parser("de").set_defaults(f=cmd_de)

    p = sub.add_parser("build")
    p.add_argument("--cells-per-label", type=int, default=60)
    p.add_argument("--min-cells-label", type=int, default=30)
    p.add_argument("--n-null", type=int, default=4)
    p.add_argument("--min-detect", type=float, default=0.05)
    p.add_argument("--seed", type=int, default=0)
    p.add_argument("--exclude-meta", default=None, help="skip genes already knocked out in this perturb_meta csv")
    p.add_argument("--tag", default="", help="suffix for perturb_input_<tag>.h5ad / perturb_meta_<tag>.csv")
    p.set_defaults(f=cmd_build)

    p = sub.add_parser("score")
    p.add_argument("--emb", action="append", required=True, help="model=path (.npy/.csv/.h5ad); repeat per model")
    p.add_argument("--identity-drop", type=float, default=0.05,
                   help="max allowed drop in identity vs the label's unedited control cells")
    p.add_argument("--null-alpha", type=float, default=0.05, help="empirical p threshold vs null KOs (>=19 nulls)")
    p.add_argument("--meta", default=str(OUT / "perturb_meta.csv"), help="perturb_meta csv matching the embeddings")
    p.add_argument("--append", action="store_true", help="merge with existing perturb_scores.csv (z adjustment on the union)")
    p.set_defaults(f=cmd_score)

    p = sub.add_parser("candidates")
    p.add_argument("--n-perturb", type=int, default=100)
    p.add_argument("--opentargets", default=None, help=f"Open Targets TSV; default {OT_TSV.relative_to(OT_TSV.parents[1])}")
    p.add_argument("--no-opentargets", action="store_true", help="ignore the Open Targets file entirely")
    p.add_argument("--no-fetch", action="store_true", help="do not query the Open Targets API (use cache only)")
    p.add_argument("--perturb-all", action="store_true", help="knock out every candidate, not just the top n")
    p.add_argument("--no-regulators", action="store_true", help="disable the PROGENy pathway regulator track")
    p.add_argument("--gwas-disease", choices=["cd", "ibd"], default="cd",
                   help="cd = Crohn's credible sets (matches the CD-only cohort); ibd = umbrella TSV column")
    p.add_argument("--no-cci", action="store_true", help="ignore out/cci_gene_scores.csv")
    p.add_argument("--min-drug", type=float, default=MIN_DRUG, help="only genes >= this are sent to knockout")
    p.add_argument("--use-prior", action="store_true", help="re-enable the curated SEED_IBD prior (biased)")
    p.add_argument("--gwas", default=None, help="override GWAS: OT .tsv or MAPPED_GENE list; default = OT credible sets")
    p.add_argument("--no-gwas", action="store_true", help="ignore GWAS evidence (for an A/B comparison)")
    p.add_argument(
        "--gwas-all-expressed",
        action="store_true",
        help="include every GWAS gene that passed filters, even if not up in disease",
    )
    p.set_defaults(f=cmd_candidates)

    p = sub.add_parser("rank")
    p.add_argument("--no-gwas", action="store_true", help="zero the GWAS weight and write submission_v2_nogwas.csv (A/B test)")
    p.add_argument("--min-drug", type=float, default=MIN_DRUG, help="accessibility gate for the top 100")
    p.add_argument("--keep-mendelian", action="store_true", help="do not exclude Mendelian LoF IBD genes")
    p.add_argument("--pert-model-min-rate", type=float, default=0.075,
                   help="use a model's KOs only if its beats-null rate exceeds this (1.5x alpha); 0 = use all")
    p.set_defaults(f=cmd_rank)

    p = sub.add_parser("validate", help="rigor checks + evidence table for the final top 100 (free)")
    p.add_argument("--min-drug", type=float, default=MIN_DRUG)
    p.add_argument("--n-jitter", type=int, default=500)
    p.set_defaults(f=cmd_validate)

    p = sub.add_parser("cci", help="LIANA+ myeloid<->fibroblast ligand-receptor scores from the DE")
    p.add_argument("--expr-prop", type=float, default=CCI_EXPR_PROP)
    p.add_argument("--include-within", action="store_true", help="also myeloid<->myeloid pairs")
    p.set_defaults(f=cmd_cci)

    p = sub.add_parser(
        "rank-hypothesis",
        help="rank with target-level evidence; preserve the original v2 list",
    )
    p.add_argument("--use-prior", action="store_true", help="re-enable ESTABLISHED_IBD_TARGETS (biased)")
    p.add_argument("--min-drug", type=float, default=MIN_DRUG, help="accessibility gate for the top 100")
    p.set_defaults(f=cmd_rank_hypothesis)

    a = ap.parse_args()
    a.f(a)


if __name__ == "__main__":
    main()
