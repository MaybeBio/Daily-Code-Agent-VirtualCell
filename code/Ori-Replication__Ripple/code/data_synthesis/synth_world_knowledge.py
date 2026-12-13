"""High-density biological world-knowledge synthesis for MechCell v5 (Phase B1).

Synthesizes 4 relational, reasoning-ready world-knowledge modules via GPT-6.2-Astra,
strictly anchored in public human databases (CollecTRI, CORUM, MSigDB Hallmark, Reactome, HGNC)
and strictly isolated from any test/val perturbation DEG labels or No-KD holdout targets:

  1. regulons    (~82 canonical human TF & signaling transcriptional programs)
  2. bridges     (~104 organelle/process failure modes & macromolecular complex -> sensor -> TF bridges)
  3. context     (~85 driver-mutation epistasis rules, tissue/lineage wiring profiles, drug-class playbooks)
  4. contrastive (~400 counterfactual & differential reasoning scenarios preventing hub collapse)
"""

from __future__ import annotations

import argparse
from concurrent.futures import ThreadPoolExecutor, as_completed
import json
from pathlib import Path
import random
import sys
import threading
import time
from typing import Any

sys.path.insert(0, str(Path(__file__).resolve().parent))
from anchors import (
    FORBIDDEN_DATASET_RE,
    ROOT,
    call_astra,
    load_collectri,
    load_corum_gene_index,
    load_hgnc_metadata,
    load_no_kd_holdouts,
    load_pathway_indexes,
    parse_json_array,
    sanitize_hgnc_list,
)

OUT_DIR = ROOT / "data/bio_knowledge_v5"

# ---------------------------------------------------------------------------
# MODULE 1: ~82 Canonical Human Transcriptional Programs & TF Regulons
# Tuple: (program_id, title, primary_tfs_for_collectri, hallmark_or_reactome_keywords)
# ---------------------------------------------------------------------------
REGULON_SPECS: list[tuple[str, str, list[str], list[str]]] = [
    # Stress & Homeostasis (20)
    ("REG_ATF4_ISR", "Integrated Stress Response (GCN2 / HRI-DELE1 / PERK -> eIF2a -> ATF4)", ["ATF4", "DDIT3", "CEBPB"], ["Unfolded Protein", "Amino acid"]),
    ("REG_UPR_XBP1_ATF6", "ER Unfolded Protein Response (IRE1a-XBP1s & ATF6 ER Folding / ERAD)", ["XBP1", "ATF6"], ["Unfolded Protein Response"]),
    ("REG_NRF2_OXIDATIVE", "NRF2 / KEAP1-CUL3 Antioxidant & Electrophilic Stress Response", ["NFE2L2"], ["Reactive Oxygen", "Xenobiotic"]),
    ("REG_NFE2L1_PROTEASOME", "NFE2L1 (NRF1/TCF11) Proteasome Bounce-Back Compensation", ["NFE2L1"], ["Proteasome"]),
    ("REG_HSF1_HEATSHOCK", "HSF1 Cytosolic Heat-Shock & Chaperone Proteostasis Response", ["HSF1"], ["Heat shock", "HSP90"]),
    ("REG_TFEB_LYSOSOME", "TFEB / TFE3 CLEAR Lysosomal Biogenesis & Autophagy Network", ["TFEB", "TFE3"], ["Lysosome", "Autophagy"]),
    ("REG_TP53_CHECKPOINT", "TP53 Canonical Checkpoint, DNA Damage & Nucleolar Stress Axis", ["TP53"], ["p53 Pathway"]),
    ("REG_HIF1A_HYPOXIA", "HIF1A / EPAS1 Hypoxia & Glycolytic Reprogramming Axis", ["HIF1A", "EPAS1"], ["Hypoxia", "Glycolysis"]),
    ("REG_SREBF2_CHOLESTEROL", "SREBF2 Cholesterol Biosynthesis & LDL Uptake Feedback Axis", ["SREBF2"], ["Cholesterol Homeostasis"]),
    ("REG_SREBF1_LIPOGENESIS", "SREBF1 De Novo Lipogenesis & Fatty Acid Desaturation Axis", ["SREBF1"], ["Fatty Acid Metabolism"]),
    ("REG_PPARGC1A_MITO", "PGC-1a / NRF1 / TFAM Mitochondrial Biogenesis & OXPHOS Program", ["NRF1", "ESRRA", "GABPA"], ["Oxidative Phosphorylation"]),
    ("REG_MTF1_METAL", "MTF1 Heavy-Metal & Oxidative Metallothionein Response", ["MTF1"], ["Metallothionein"]),
    ("REG_FERROPTOSIS_IRON", "Iron Homeostasis, Glutathione-GPX4 & Ferroptosis Axis", ["NFE2L2", "ATF4"], ["Heme Metabolism", "Ferroptosis"]),
    ("REG_NUCLEOLAR_STRESS", "Ribosome Biogenesis / Nucleolar Stress (RPL5/RPL11-MDM2-TP53)", ["TP53"], ["p53 Pathway", "rRNA processing"]),
    ("REG_SPLICING_STRESS", "Spliceosome Perturbation, Intron Retention & SR/hnRNP Compensation", ["TP53", "SRSF1"], ["mRNA Splicing"]),
    ("REG_ONE_CARBON_SERINE", "One-Carbon, Folate & De Novo Serine Biosynthesis Compensation", ["ATF4", "MYC"], ["One carbon", "Serine"]),
    ("REG_NUCLEOTIDE_DEPLETION", "Purine / Pyrimidine Depletion & Replication-Stress Salvage Axis", ["TP53", "E2F1"], ["DNA Repair", "Purine"]),
    ("REG_AUTOPHAGY_ULK", "Nutrient Starvation, AMPK & ULK1/ATG Autophagic Flux Program", ["FOXO3", "TFEB"], ["Autophagy", "mTORC1"]),
    ("REG_SENESCENCE_SASP", "Cellular Senescence, CDKN1A/CDKN2A Arrest & SASP Secretome", ["TP53", "RELA", "CEBPB"], ["Inflammatory Response", "p53"]),
    ("REG_APOPTOSIS_BH3", "Intrinsic Mitochondrial vs Extrinsic Death-Receptor Apoptosis", ["TP53", "FOXO3", "DDIT3"], ["Apoptosis"]),
    # Cell Cycle & Genome Integrity (10)
    ("REG_E2F_G1S", "E2F1-3 G1/S DNA Replication & Nucleotide Synthesis Program", ["E2F1", "E2F2", "E2F3"], ["E2F Targets", "DNA Replication"]),
    ("REG_DREAM_REPRESSION", "p21-RB1 / DREAM (E2F4-LINC) Cell-Cycle Transcriptional Repression", ["E2F4", "RB1", "TP53"], ["E2F Targets", "G2-M Checkpoint"]),
    ("REG_FOXM1_G2M", "FOXM1 / MYBL2 G2/M Mitotic Entry, Spindle & Cytokinesis Program", ["FOXM1", "MYBL2"], ["G2-M Checkpoint", "Mitotic Spindle"]),
    ("REG_MYC_ANABOLIC", "MYC / MAX Ribosome Biogenesis, Translation & Anabolic Growth Axis", ["MYC"], ["Myc Targets V1", "Myc Targets V2"]),
    ("REG_ATR_CHK1_REPL", "ATR-CHK1 Replication-Fork Stalling & S-Phase Checkpoint", ["TP53", "E2F1", "ATF3"], ["DNA Repair", "UV Response"]),
    ("REG_ATM_CHK2_DSB", "ATM-CHK2 Double-Strand Break Repair & Homologous Recombination", ["TP53", "BRCA1"], ["DNA Repair", "p53 Pathway"]),
    ("REG_MITOTIC_SPINDLE_SAC", "Spindle Assembly Checkpoint, Kinetochore & Mitotic Delay Axis", ["FOXM1", "TP53"], ["Mitotic Spindle"]),
    ("REG_CDK46_RB1", "CDK4/6-Cyclin D-RB1 Restriction-Point Blockade", ["E2F1", "E2F4", "RB1"], ["E2F Targets"]),
    ("REG_AP1_IMMEDIATE_EARLY", "FOS / JUN / EGR1 Immediate-Early Stress & Mitogenic Response", ["JUN", "FOS", "EGR1", "ATF3"], ["TNF-alpha Signaling"]),
    ("REG_DNA_METHYLATION_ERV", "DNA Demethylation (DNMT1 Loss) & Endogenous Retrovirus Viral Mimicry", ["IRF7", "STAT1"], ["Interferon Alpha Response"]),
    # Oncogenic Signaling & Kinase Cascades (16)
    ("REG_MAPK_ERK", "RTK-RAS-RAF-MEK-ERK Transcriptional Output & DUSP/SPRY Feedback", ["ELK1", "ETS1", "FOSL1", "ETV4", "ETV5"], ["KRAS Signaling Up", "MAPK"]),
    ("REG_PI3K_AKT_MTOR", "PI3K-AKT-mTORC1 Anabolic Translation, Lipogenesis & IRS2 Feedback", ["SREBF1", "MYC", "FOXO3"], ["mTORC1 Signaling", "PI3K AKT mTOR"]),
    ("REG_FOXO_RELIEF", "FOXO1/FOXO3 Activation Upon PI3K/AKT/mTOR Inhibition", ["FOXO1", "FOXO3"], ["PI3K AKT mTOR"]),
    ("REG_WNT_BETA_CATENIN", "Canonical Wnt / beta-Catenin / TCF7L2-LEF1 Transcriptional Axis", ["CTNNB1", "TCF7L2", "LEF1"], ["Wnt-beta Catenin Signaling"]),
    ("REG_HIPPO_YAP_TAZ", "Hippo Pathway Inactivation & YAP1/TAZ-TEAD Mechanotransduction", ["TEAD1", "TEAD4", "YAP1"], ["Apical Junction", "Hippo"]),
    ("REG_TGFB_SMAD", "TGF-beta / SMAD2-SMAD3-SMAD4 Cytostatic & Profibrotic Program", ["SMAD2", "SMAD3", "SMAD4"], ["TGF-beta Signaling"]),
    ("REG_BMP_SMAD", "BMP / SMAD1-SMAD5-SMAD8 ID-Family Differentiation Program", ["SMAD1", "SMAD5"], ["TGF-beta Signaling", "BMP"]),
    ("REG_NOTCH_RBPJ", "Notch / NICD-RBPJ HES/HEY & T-Cell Proliferation Program", ["RBPJ", "NOTCH1"], ["Notch Signaling"]),
    ("REG_HEDGEHOG_GLI", "Hedgehog / SMO-GLI1/2 Developmental Signaling Axis", ["GLI1", "GLI2"], ["Hedgehog Signaling"]),
    ("REG_IFN_TYPE1", "Type-I Interferon (IFNA/B -> STAT1/2-IRF9 ISGF3) Antiviral Program", ["STAT1", "STAT2", "IRF7", "IRF9"], ["Interferon Alpha Response"]),
    ("REG_IFN_GAMMA_STAT1", "Interferon-Gamma / JAK1-2-STAT1-IRF1 Antigen Presentation Axis", ["STAT1", "IRF1"], ["Interferon Gamma Response"]),
    ("REG_JAK_STAT3", "IL-6 / JAK-STAT3 Acute-Phase, Survival & SOCS3 Feedback Axis", ["STAT3"], ["IL-6/JAK/STAT3 Signaling"]),
    ("REG_NFKB_CANONICAL", "Canonical NF-kB (IKK -> RELA/NFKB1) Inflammatory & Anti-Apoptotic Axis", ["RELA", "NFKB1"], ["TNF-alpha Signaling via NF-kB"]),
    ("REG_NFKB_NONCANONICAL", "Non-Canonical NF-kB (NIK -> RELB/NFKB2) Lymphoid & Survival Axis", ["RELB", "NFKB2"], ["TNF-alpha Signaling via NF-kB"]),
    ("REG_CAMP_PKA_CREB", "cAMP / PKA / CREB1 Metabolic & Neuroendocrine Axis", ["CREB1", "CREM"], ["cAMP", "PKA"]),
    ("REG_CALCINEURIN_NFAT", "Calcium / Calcineurin / NFAT Activation & Cytokine Program", ["NFATC1", "NFATC2"], ["Calcineurin", "T cell"]),
    # Nuclear Receptors & Endocrine / Metabolic (12)
    ("REG_RXR_LXR", "RXR / LXR (NR1H3/NR1H2) Cholesterol Efflux & Lipogenic Program", ["RXRA", "NR1H3", "NR1H2"], ["Cholesterol Homeostasis", "Fatty Acid"]),
    ("REG_PPARA_FAO", "PPARA / PPARD Fatty Acid Beta-Oxidation & Ketogenesis Axis", ["PPARA", "PPARD"], ["Fatty Acid Metabolism"]),
    ("REG_PPARG_ADIPO", "PPARG Lipid Storage, Adipogenic & Insulin-Sensitizing Program", ["PPARG"], ["Adipogenesis"]),
    ("REG_GR_NR3C1", "Glucocorticoid Receptor (NR3C1) Anti-Inflammatory & Stress Program", ["NR3C1"], ["Glucocorticoid"]),
    ("REG_ER_ESR1", "Estrogen Receptor Alpha (ESR1 / FOXA1) Luminal Proliferative Axis", ["ESR1", "FOXA1"], ["Estrogen Response Early", "Estrogen Response Late"]),
    ("REG_AR_ANDROGEN", "Androgen Receptor (AR) Secretory & Proliferative Program", ["AR"], ["Androgen Response"]),
    ("REG_RAR_RETINOIC", "Retinoic Acid Receptor (RARA/RARB) Differentiation Program", ["RARA", "RARB"], ["Retinoic acid"]),
    ("REG_VDR_VITAMIND", "Vitamin D Receptor (VDR) Calcium & Antiproliferative Program", ["VDR"], ["Vitamin D"]),
    ("REG_AHR_XENOBIOTIC", "Aryl Hydrocarbon Receptor (AHR-ARNT) Xenobiotic Detoxification", ["AHR"], ["Xenobiotic Metabolism"]),
    ("REG_FXR_BILE", "Farnesoid X Receptor (NR1H4) Bile Acid & Hepatic Lipid Axis", ["NR1H4"], ["Bile Acid Metabolism"]),
    ("REG_TXNIP_GLUCOSE", "MLXIP/MondoA-TXNIP Glucose-Sensing & Metabolic Arrest Axis", ["MLXIP", "FOXO1"], ["Glycolysis"]),
    ("REG_AMPK_ENERGY", "AMPK Bioenergetic Stress & Catabolic Switch", ["FOXO3", "TFEB"], ["Oxidative Phosphorylation", "AMPK"]),
    # Epigenetics, Chromatin & RNA Processing (11)
    ("REG_HDAC_HYPERACETYL", "HDAC Inhibition, Chromatin Hyperacetylation & Differentiation/CDKN1A", ["TP53", "SP1", "KLF4"], ["Chromatin", "HDAC"]),
    ("REG_BET_BRD4", "BET / BRD4 Super-Enhancer Blockade (MYC/BCL2/Lineage Collapse)", ["MYC", "BRD4"], ["Myc Targets V1"]),
    ("REG_PRC2_EZH2", "PRC2 / EZH2 H3K27me3 Depletion & Developmental Gene Derepression", ["EZH2", "SUZ12"], ["PRC2", "Polycomb"]),
    ("REG_SWISNF_BAF", "SWI/SNF (BAF/PBAF) Enhancer Accessibility & Differentiation Program", ["SMARCA4", "JUN", "FOS"], ["Chromatin remodeling"]),
    ("REG_INO80_NU4A", "INO80 / NuA4-TIP60 / HBO1 Chromatin Remodeling & Replication Coupling", ["TP53", "E2F1"], ["DNA Repair", "Chromatin"]),
    ("REG_POL2_CDK79", "RNA Pol II Pause-Release (CDK7/CDK9/P-TEFb) Short-Lived mRNA Depletion", ["MYC", "RELA"], ["Transcription", "RNA Polymerase II"]),
    ("REG_TRANSLATION_EIF4F", "Cap-Dependent Translation Initiation (eIF4F/eIF2B) Inhibition", ["ATF4", "MYC"], ["Translation", "mTORC1"]),
    ("REG_NMD_RNA_DECAY", "Nonsense-Mediated Decay (UPF1/SMG) & RNA Exosome Quality Control", ["ATF4"], ["Nonsense-Mediated Decay"]),
    ("REG_NEDD8_CULLIN", "NEDD8 / Cullin-RING E3 Ligase Blockade (NRF2 + p21 + CDT1 Re-replication)", ["NFE2L2", "TP53", "ATF4"], ["p53 Pathway", "Reactive Oxygen"]),
    ("REG_SUMO_REPAIR", "SUMOylation (SAE1/UBA2/UBE2I) Nuclear Integrity & IFN/MYC Axis", ["MYC", "STAT1"], ["SUMOylation"]),
    ("REG_HISTONE_S_PHASE", "Replication-Dependent Histone Synthesis & S-Phase Coupling", ["E2F1", "NPAT"], ["DNA Replication", "Histone"]),
    # Lineage & Cell State Master Programs (13)
    ("REG_TCELL_LYMPHOID", "T-Cell Lymphoid Identity (GATA3 / BCL11B / TCF7 / NOTCH1 / MYB / TCR)", ["GATA3", "TCF7", "MYB", "NOTCH1", "ETS1"], ["Allograft Rejection", "IL-2/STAT5"]),
    ("REG_MYELOID_ERYTHROID", "Myeloid & Erythroid-Megakaryocytic Programs (GATA1 / KLF1 / SPI1 / CEBPA)", ["GATA1", "KLF1", "SPI1", "CEBPA"], ["Heme Metabolism"]),
    ("REG_EPITHELIAL_EMT", "Epithelial Polarity vs EMT (SNAI1/ZEB1/TWIST1 Mesenchymal Switch)", ["SNAI1", "ZEB1", "TWIST1", "GRHL2"], ["Epithelial Mesenchymal Transition"]),
    ("REG_HEPATOCYTE_HNF4A", "Hepatocyte Metabolic & Secretory Identity (HNF4A / FOXA2 / CEBPA)", ["HNF4A", "FOXA2", "CEBPA"], ["Bile Acid Metabolism", "Coagulation"]),
    ("REG_NEURAL_GLIOMA", "Neural / Glioma Progenitor Identity (SOX2 / OLIG2 / ASCL1 / REST)", ["SOX2", "OLIG2", "REST"], ["Neural", "Glioma"]),
    ("REG_MELANOMA_MITF", "Melanocyte / Melanoma Lineage Program (MITF / SOX10 / PAX3)", ["MITF", "SOX10"], ["Melanogenesis", "Pigment"]),
    ("REG_RENAL_VHL_HIF", "Clear-Cell Renal VHL-Deficient Constitutive HIF2a/HIF1a Axis", ["EPAS1", "HIF1A"], ["Hypoxia", "Angiogenesis"]),
    ("REG_CYTOSKELETON_MT", "Microtubule Destabilization vs Stabilization & Rho/SRF Actin Axis", ["SRF", "TP53", "FOXM1"], ["Mitotic Spindle", "Actin"]),
    ("REG_ENDOCYTOSIS_MEMBRANE", "Clathrin Endocytosis / Secretory Trafficking -> Cholesterol & ER Coupling", ["SREBF2", "XBP1", "TFEB"], ["Cholesterol Homeostasis", "Vesicle"]),
    ("REG_COMPLEMENT_COAG", "Acute-Phase, Complement & Coagulation Secretory Program", ["STAT3", "HNF4A", "CEBPB"], ["Complement", "Coagulation"]),
    ("REG_ANGIOGENESIS_ECM", "ECM Remodeling, Integrin-FAK & Angiogenic Secretome", ["HIF1A", "SMAD3", "TEAD1"], ["Angiogenesis", "Extracellular matrix"]),
    ("REG_OXPHOS_GLYCOLYSIS_SWITCH", "Bioenergetic Shift: OXPHOS Collapse -> Glycolytic & ATF4 Adaptation", ["ATF4", "HIF1A", "MYC"], ["Oxidative Phosphorylation", "Glycolysis"]),
    ("REG_CIRCADIAN_CLOCK", "Circadian Clock Core Feedback Loop (CLOCK/BMAL1 vs PER/CRY/NR1D1)", ["CLOCK", "ARNTL", "NR1D1"], ["Circadian"]),
]

# ---------------------------------------------------------------------------
# MODULE 2: ~104 Organelle/Process Failure Modes & Macromolecular Complex Bridges
# Tuple: (bridge_id, title, corum_or_reactome_keywords)
# ---------------------------------------------------------------------------
BRIDGE_SPECS: list[tuple[str, str, list[str]]] = [
    # Trafficking, Endocytosis, ER, Golgi, Lysosome (18)
    ("BR_AP2_ENDOCYTOSIS", "AP-2 Clathrin Adaptor & Receptor-Mediated Endocytosis (LDLR/TFRC Block -> SREBF2)", ["AP-2", "clathrin", "endocytosis"]),
    ("BR_N_GLYCOSYLATION", "Dolichol-Linked N-Glycosylation & Oligosaccharyltransferase (OST) -> ER UPR", ["OST", "oligosaccharyltransferase", "dolichol", "N-linked glycosylation"]),
    ("BR_ER_TRANSLOCON", "Sec61 ER Translocon, SRP & Signal Peptidase -> ER Folding & UPR", ["Sec61", "SRP", "signal peptidase"]),
    ("BR_ERAD_RETROTRANS", "ERAD Retrotranslocation (HRD1-SEL1L-VCP/p97) -> ER Stress & Proteotoxicity", ["HRD1", "VCP", "ERAD"]),
    ("BR_ER_CHAPERONES_PDI", "ER Chaperones, Calnexin/Calreticulin & Disulfide Isomerases -> UPR", ["calnexin", "chaperone", "Unfolded Protein"]),
    ("BR_COP1_RETROGRADE", "COPI Coat Complex & ARF1/GBF1 Retrograde Golgi-to-ER Transport", ["COPI", "coatomer"]),
    ("BR_COP2_ANTEROGRADE", "COPII Coat Complex (SEC23/24/13/31/SAR1) ER-to-Golgi Export", ["COPII", "SEC23", "SEC31"]),
    ("BR_GOLGI_COG_TRAPP", "Golgi Tethering Complexes (COG, GARP, TRAPP, GOLGA) & Glycosylation", ["COG", "TRAPP", "GARP"]),
    ("BR_HOPS_CORVET_LYSO", "HOPS / CORVET Endolysosomal Fusion Complexes -> TFEB Autophagy/Lysosome", ["HOPS", "CORVET", "VPS"]),
    ("BR_VATPASE_ACIDIF", "Vacuolar H+-ATPase (V-ATPase) Lysosomal Acidification -> TFEB & Iron/Cholesterol", ["V-ATPase", "ATP6V"]),
    ("BR_ESCRT_MVB", "ESCRT-0/I/II/III Multivesicular Body Sorting & Membrane Scission", ["ESCRT"]),
    ("BR_RETROMER_COMMANDER", "Retromer / Retriever / WASH Endosomal Recycling -> Receptor Homeostasis", ["Retromer", "WASH"]),
    ("BR_EXOCYST_SECRETION", "Exocyst & SNARE Vesicle Fusion Machinery", ["Exocyst", "SNARE"]),
    ("BR_AUTOPHAGY_CORE", "ULK1 / PI3KC3 (BECN1) / ATG5-12-16L1 Autophagosome Biogenesis", ["ULK", "ATG", "autophagy"]),
    ("BR_PEROXISOME_BIOG", "Peroxisomal Biogenesis (PEX) & Very-Long-Chain Fatty Acid Oxidation", ["Peroxisome", "PEX"]),
    ("BR_LIPID_DROPLET_STEROL", "Sterol / Mevalonate Biosynthesis Enzymes -> SREBF2 Feedback Induction", ["Cholesterol", "mevalonate"]),
    ("BR_SPHINGOLIPID_CERAMIDE", "Sphingolipid & Ceramide Biosynthesis -> ER Stress & Pro-Apoptotic Signaling", ["Sphingolipid", "ceramide"]),
    ("BR_GPI_ANCHOR", "GPI-Anchor Biosynthesis (PIG Complex) -> ER Accumulation & Surface Protein Loss", ["GPI", "PIG"]),
    # Translation, Ribosome, tRNA, Nucleolus (12)
    ("BR_CYTO_AARS", "Cytosolic Aminoacyl-tRNA Synthetases -> Uncharged tRNA -> GCN2 -> ATF4 ISR", ["tRNA synthetase", "aminoacyl-tRNA", "multi-synthetase"]),
    ("BR_MITO_AARS", "Mitochondrial Aminoacyl-tRNA Synthetases -> Mito Translation Block -> DELE1-ATF4", ["mitochondrial", "tRNA"]),
    ("BR_TRNA_MOD_ELP_URM", "tRNA Wobble Uridine Modification (Elongator ELP / URM1 / UBA4) -> Codon Pausing -> ISR", ["Elongator", "tRNA modification"]),
    ("BR_RIBO_60S_BIOG", "60S Large Ribosomal Subunit & Assembly Factors -> Nucleolar Stress (RPL5/11-MDM2-p53)", ["60S ribosomal", "ribosome"]),
    ("BR_RIBO_40S_SSU", "40S Small Ribosomal Subunit & SSU Processome (UTP/NOP) -> Nucleolar Stress -> p53", ["40S ribosomal", "SSU processome"]),
    ("BR_EIF2_EIF2B", "eIF2 / eIF2B Ternary Complex Assembly -> Direct ISR / ATF4 Activation", ["eIF2B", "eIF2"]),
    ("BR_EIF3_EIF4F", "eIF3 / eIF4F Translation Initiation Complex -> Global Translation & MYC/Cell-Cycle Drop", ["eIF3", "eIF4F"]),
    ("BR_TRANSLATION_ELONG", "Translation Elongation & Termination (eEF1/eEF2/eRF) -> Ribosome Collision -> ZAKa/ISR", ["elongation", "eEF"]),
    ("BR_RNA_POL1", "RNA Polymerase I (POLR1) & SL1/UBTF rDNA Transcription -> Acute Nucleolar Stress -> p53", ["RNA polymerase I", "POLR1"]),
    ("BR_RNA_POL3", "RNA Polymerase III (POLR3 / TFIIIB) tRNA & 5S rRNA Synthesis -> ISR + Growth Arrest", ["RNA polymerase III", "TFIIIB"]),
    ("BR_NUCLEOLAR_MOD", "Box C/D & H/ACA snoRNPs (FBL/DKC1/NOP56/58) rRNA Modification -> Nucleolar Stress", ["snoRNP", "box C/D", "H/ACA"]),
    ("BR_RQC_COLLISION", "Ribosome-Associated Quality Control (ZNF598/LTN1/NEMF/PELO) -> Proteotoxic & ZAKa Stress", ["ribosome quality", "LTN1"]),
    # Mitochondria & Core Metabolism (14)
    ("BR_MITO_RIBO", "Mitochondrial Ribosome (MRPL / MRPS) -> OXPHOS Subunit Imbalance -> OMA1-DELE1-ATF4", ["mitochondrial ribosome", "55S", "39S", "28S"]),
    ("BR_MITO_IMPORT_TIM_TOM", "Mitochondrial Protein Import & Insertion (TOM / TIM / PAM / OXA1L) -> Mito ISR (ATF4)", ["TOM", "TIM23", "TIM22", "mitochondrial import"]),
    ("BR_OXPHOS_CI", "Mitochondrial Complex I (NADH Dehydrogenase) -> NAD+/NADH Imbalance & ATF4/Aspartate Stress", ["Complex I", "NADH dehydrogenase"]),
    ("BR_OXPHOS_CIII_CIV", "Mitochondrial Complex III / IV (Cytochrome bc1 / c Oxidase) -> OXPHOS Collapse & ATF4", ["Complex III", "Complex IV", "cytochrome"]),
    ("BR_OXPHOS_CV_ATPSYN", "Mitochondrial Complex V (F1Fo ATP Synthase) -> Bioenergetic Collapse & OMA1-DELE1-ATF4", ["ATP synthase", "Complex V"]),
    ("BR_MITO_QC_PROHIBITIN", "Mitochondrial Inner-Membrane Scaffolds & Proteases (PHB1/2, LONP1, CLPP, YME1L1, AFG3L2)", ["prohibitin", "mitochondrial protease"]),
    ("BR_MITO_DNA_REPLICATION", "mtDNA Replication & Transcription (POLG, TWNK, TFAM, POLRMT) -> Delayed OXPHOS ISR", ["mtDNA", "POLG", "TFAM"]),
    ("BR_FE_S_CLUSTER", "Iron-Sulfur (Fe-S) Cluster Biogenesis (NFS1/ISCU/FXN/CIA) -> DNA Repair & Mito ISR + Iron Starvation", ["iron-sulfur", "Fe-S", "ISCU"]),
    ("BR_TCA_CYCLE", "TCA Cycle Enzymes (CS, IDH, OGDH, SDH, FH) -> Oncometabolite / Pseudohypoxia / ATF4", ["TCA", "citric acid"]),
    ("BR_GLYCOLYSIS_PPP", "Glycolysis & Pentose Phosphate Pathway (HK2/PFK/PKM/G6PD) -> Energy & NADPH/Redox Stress", ["Glycolysis", "Pentose phosphate"]),
    ("BR_ONE_CARBON_FOLATE", "Folate & One-Carbon Metabolism (DHFR, MTHFD1/2, SHMT1/2, TYMS) -> dTMP Depletion + ATF4", ["One carbon", "folate"]),
    ("BR_PURINE_DE_NOVO", "De Novo Purine Biosynthesis (PPAT, GART, PFAS, PAICS, ADSL, ATIC, IMPDH, GMPS) -> p53 + S-Phase Arrest", ["Purine", "IMP"]),
    ("BR_PYRIMIDINE_DE_NOVO", "De Novo Pyrimidine Biosynthesis (CAD, DHODH, UMPS, CTPS1) -> Nucleotide Stress -> p53 + E2F Drop", ["Pyrimidine", "DHODH"]),
    ("BR_SAM_METHIONINE", "Methionine / SAM Cycle (MAT2A, AHCY) -> Methylation Loss + Splicing/Cell-Cycle Arrest", ["methionine", "MAT2A"]),
    # Proteostasis, Ubiquitin, Proteasome, Chaperones (10)
    ("BR_PROTEASOME_20S_19S", "20S Core & 19S Regulatory Proteasome Subunits -> NFE2L1 Bounce-Back + HSF1 + UPR", ["26S proteasome", "20S proteasome", "19S"]),
    ("BR_KEAP1_CUL3_NRF2", "KEAP1-Cullin3-RBX1 E3 Ubiquitin Ligase -> Constitutive NRF2 Antioxidant Activation", ["KEAP1", "CUL3", "Cullin"]),
    ("BR_COP9_NEDD8", "COP9 Signalosome (CSN) & NEDD8 Pathway (NAE1/UBA3/UBE2M) -> Pan-Cullin Blockade", ["COP9", "signalosome", "NEDD8"]),
    ("BR_SCF_FBXW7_SKP2", "SCF Ubiquitin Ligases (SKP1-CUL1-F-box: SKP2/FBXW7/BTRC) -> Cyclin/MYC/Wnt Stabilization", ["SCF", "SKP1", "CUL1"]),
    ("BR_APC_C_MITOSIS", "Anaphase-Promoting Complex / Cyclosome (APC/C) -> Mitotic Exit Block & p53/SAC Arrest", ["APC/C", "anaphase-promoting"]),
    ("BR_VHL_CUL2_HIF", "VHL-ElonginB/C-CUL2 E3 Ligase -> Constitutive HIF1A/EPAS1 Hypoxia Transcriptome", ["VHL", "Elongin"]),
    ("BR_MDM2_MDM4_P53", "MDM2 / MDM4 E3 Ligase Complex -> Direct Wild-Type TP53 Activation Without DNA Damage", ["MDM2", "TP53"]),
    ("BR_HSP90_CDC37", "HSP90-CDC37-STIP1 Chaperone Cycle -> Client Kinase Destabilization + HSF1 Heat-Shock Surge", ["HSP90", "CDC37"]),
    ("BR_CCT_TRIC", "CCT / TRiC Cytosolic Chaperonin -> Tubulin/Actin/CDC20 Misfolding -> Mitotic & Cytoskeletal Arrest", ["CCT", "TRiC", "chaperonin"]),
    ("BR_DUB_USP_UCH", "Deubiquitinases (USP7/USP10/PSMD14/BAP1) -> p53/Proteasome/Chromatin Stabilization", ["deubiquitin", "USP"]),
    # Transcription, Splicing, RNA Processing & Export (12)
    ("BR_RNA_POL2_CORE", "RNA Polymerase II Core (POLR2A-L) & General TFs (TFIIH/D/E/F) -> Short-Lived mRNA Collapse", ["RNA polymerase II", "TFIIH", "TFIID"]),
    ("BR_MEDIATOR", "Mediator Coactivator Complex (MED1-31) -> Enhancer/Super-Enhancer & MYC Axis Attenuation", ["Mediator"]),
    ("BR_PTEFB_SEC", "P-TEFb (CDK9/CCNT1) & Super Elongation Complex -> Immediate-Early & MYC Transcript Loss", ["P-TEFb", "Super Elongation"]),
    ("BR_INTEGRATOR", "Integrator Complex (INTS1-14) -> snRNA Processing & Promoter-Proximal Pol II Attenuation", ["Integrator"]),
    ("BR_SPLICEOSOME_SF3B_U2", "U2 snRNP / SF3B Spliceosome Complex -> Intron Retention, Splicing Factor Compensation & p53", ["SF3B", "U2 snRNP", "spliceosome"]),
    ("BR_SPLICEOSOME_U4U6U5", "U4/U6.U5 Tri-snRNP (PRPF3/4/6/8/31, SNRNP200) -> Pre-mRNA Splicing Arrest & p53/Mitotic Defects", ["tri-snRNP", "PRPF", "U5 snRNP"]),
    ("BR_SPLICEOSOME_PRP19", "Prp19 / NTC & B-act Catalytic Spliceosome (CDC5L, PRPF19, XAB2) -> Splicing + DNA-Repair Coupling", ["Prp19", "CDC5L"]),
    ("BR_SM_LSM_RINGS", "Sm & LSm Core snRNP Rings (SNRPD/E/F/G, LSM2-8) -> Global Splicing & mRNA Decapping Failure", ["Sm complex", "LSm"]),
    ("BR_CPSF_CLEAVAGE", "Cleavage & Polyadenylation Complexes (CPSF/CSTF/CFIm) -> 3'-End Readthrough & Stress", ["CPSF", "CSTF", "polyadenylation"]),
    ("BR_TREX_NUCLEAR_PORE", "TREX mRNA Export & Nuclear Pore Complex (NUP107-160 / NUP93) -> Export Block & Mitotic/p53 Stress", ["Nuclear pore", "NUP107", "TREX"]),
    ("BR_RNA_EXOSOME", "Nuclear/Cytosolic RNA Exosome (EXOSC1-10, DIS3) -> ncRNA/PROMPT Accumulation & Nucleolar/IFN Stress", ["exosome", "EXOSC"]),
    ("BR_NMD_EJC", "Exon Junction Complex (EIF4A3/MAGOH/RBM8A) & NMD (UPF1/2/3) -> Isoform/ISR Stabilization", ["Exon junction", "UPF1"]),
    # Chromatin, Epigenetics & DNA Replication / Repair (14)
    ("BR_SWISNF_BAF_PBAF", "SWI/SNF (BAF/PBAF/ncBAF) Remodelers -> Enhancer Closure & Lineage/Cell-Cycle Shifts", ["SWI/SNF", "BAF", "PBAF"]),
    ("BR_INO80_SWR1", "INO80 & SRCAP/SWR1 Chromatin Remodelers -> Replication-Fork Stability, H2A.Z & Subunit Feedback", ["INO80", "SRCAP"]),
    ("BR_NUA4_TIP60_HBO1", "NuA4/TIP60 (KAT5/TRRAP/EP400/MEAF6) & HBO1 HAT Complexes -> DNA Repair, Replication Origin & p53", ["NuA4", "TIP60", "HBO1"]),
    ("BR_NURD_SIN3_HDAC", "NuRD / Sin3 / CoREST HDAC Corepressor Complexes -> Hyperacetylation & Differentiation/CDKN1A", ["NuRD", "Sin3", "CoREST"]),
    ("BR_PRC1_PRC2", "Polycomb PRC2 (EZH2/EED/SUZ12) & PRC1 -> H3K27me3 Loss & Developmental Derepression", ["PRC2", "PRC1", "Polycomb"]),
    ("BR_COMPASS_MLL_SET1", "COMPASS / MLL1-4 H3K4 Methyltransferases (KMT2A-D, WDR5, RBBP5, ASH2L) -> Enhancer/Promoter Attenuation", ["COMPASS", "MLL", "SET1"]),
    ("BR_DNMT1_UHRF1", "DNMT1 / UHRF1 Maintenance DNA Methylation -> Hypomethylation, ERV/IFN Viral Mimicry & p53", ["DNMT1", "UHRF1"]),
    ("BR_REPL_MCM_GINS_CDC45", "CMG Replicative Helicase (CDC45-MCM2-7-GINS) & ORC/CDT1 -> Origin Firing Failure -> ATR/p53", ["MCM", "GINS", "ORC"]),
    ("BR_DNA_POL_REPLICATION", "Replicative DNA Polymerases (Pol a/d/e, PCNA, RFC, RPA, PRIM) -> Fork Stalling -> ATR-CHK1-p53", ["DNA polymerase", "RFC", "RPA"]),
    ("BR_TOP1_TOP2", "DNA Topoisomerases (TOP1 / TOP2A / TOP2B) -> Strand Breaks, Replication/Transcription Collision -> p53", ["Topoisomerase", "TOP2"]),
    ("BR_HR_BRCA_RAD51", "Homologous Recombination & Fanconi Anemia (BRCA1/2, PALB2, RAD51, FANCA-D2) -> DSB -> ATM/p53", ["BRCA", "Fanconi", "RAD51"]),
    ("BR_BER_NER_MMR", "Base/Nucleotide Excision & Mismatch Repair (PARP1, XRCC1, ERCC, MSH/MLH) -> Damage Accumulation", ["NER", "MMR", "ERCC"]),
    ("BR_COHESIN_SMC", "Cohesin (SMC1A/SMC3/RAD21/STAG) & NIPBL Loader -> Sister Chromatid Cohesion & 3D Enhancer Loops", ["Cohesin", "SMC1"]),
    ("BR_CONDENSIN", "Condensin I/II (SMC2/SMC4/NCAPD/G/H) -> Chromosome Condensation Defect -> Mitotic Delay -> p53", ["Condensin", "SMC2"]),
    # Mitosis, Centrosome, Cytoskeleton (10)
    ("BR_AUGMIN_SPINDLE", "Augmin (HAUS1-8) & gamma-TuRC Branching Spindle Microtubule Nucleation -> Mitotic Delay -> p53", ["Augmin", "HAUS", "gamma-tubulin"]),
    ("BR_KINETOCHORE_CCAN_NDC80", "Inner/Outer Kinetochore (CENP-A/C/H-I-K-M/N, NDC80, MIS12, KNL1) -> SAC Activation -> p53/G2M", ["Kinetochore", "NDC80", "CENP"]),
    ("BR_CPC_AURKB_INCENP", "Chromosomal Passenger Complex (AURKB/INCENP/CDCA8/BIRC5) -> Cytokinesis Failure & Polyploidy -> p53", ["Chromosomal passenger", "AURKB", "INCENP"]),
    ("BR_CENTROSOME_PLK1_AURKA", "Centrosome Maturation & Bipolar Spindle (PLK1, AURKA, TPX2, KIF11/Eg5) -> Monopolar Arrest -> p53", ["Centrosome", "PLK1", "AURKA"]),
    ("BR_TUBULIN_DYNEIN_KINESIN", "alpha/beta-Tubulin, Dynein-Dynactin & Mitotic Kinesins -> Spindle Collapse & SAC", ["Dynein", "Dynactin", "Tubulin"]),
    ("BR_ACTIN_ARP23_RHO", "Actin Cytoskeleton, Arp2/3, Formins & RhoA/ROCK -> Mechanotransduction (SRF/YAP-TAZ)", ["Arp2/3", "Actin"]),
    ("BR_NUCLEAR_LAMINA", "Nuclear Lamina (LMNA/B1/B2, EMD, LBR) -> Nuclear Envelope Fragility & DNA-Damage/Senescence", ["Lamin", "Nuclear envelope"]),
    ("BR_CYTOKINESIS_ESCRT_ANLN", "Contractile Ring & Midbody Abscission (ANLN, RACGAP1, KIF23, PRC1, CIT) -> Binucleation -> Hippo/p53", ["Centralspindlin", "cytokinesis"]),
    ("BR_TELOMERE_SHELTERIN", "Shelterin Telomere Protection (TRF1/2, POT1, TPP1, TIN2) -> Uncapped Telomeres -> ATM/ATR -> p53", ["Shelterin", "Telomere"]),
    ("BR_CILIA_IFT", "Primary Cilium / IFT-A & IFT-B Trafficking -> Hedgehog & Cell-Cycle Re-entry Modulation", ["IFT", "cilium"]),
    # Signal Transduction & Phosphatases / Kinases (14)
    ("BR_PP2A_HOLOENZYME", "PP2A Ser/Thr Phosphatase Holoenzyme (PPP2CA/R1A/R2A) -> Hyperphosphorylation, G2/M & MYC/p53", ["PP2A", "PPP2"]),
    ("BR_PP1_PHOSPHATASE", "PP1 Phosphatase Complexes (PPP1CA/B/C + PPP1R15A/B) -> eIF2a Dephosphorylation & Mitotic Exit", ["PP1", "PPP1"]),
    ("BR_MTORC1_RAGULATOR", "mTORC1 / Ragulator / GATOR Nutrient-Sensing Complex -> Translation/SREBP Down + Autophagy/FOXO/IRS2 Up", ["mTORC1", "Ragulator", "GATOR"]),
    ("BR_RTK_EGFR_HER2_MET", "Receptor Tyrosine Kinases (EGFR/ERBB2/MET/FGFR) -> RAS-ERK & PI3K-AKT Immediate-Early Suppression", ["EGFR", "ERBB2", "MET", "FGFR"]),
    ("BR_RAS_RAF_MEK_ERK", "RAS-RAF-MEK-ERK Module -> DUSP4/6, SPRY2/4, EGR1, FOSL1, ETV4/5, CCND1 Direct Control", ["RAF", "MEK", "ERK", "MAPK"]),
    ("BR_PI3K_AKT_PTEN", "Class I PI3K / AKT / PTEN Node -> FOXO Relief (IRS2/TXNIP/CDKN1B) & Metabolic Shift", ["PI3K", "AKT"]),
    ("BR_WNT_DESTRUCTION", "Wnt Destruction Complex (APC-AXIN1/2-GSK3B-CK1) -> beta-Catenin Stabilization vs Inhibition", ["APC", "AXIN", "GSK3"]),
    ("BR_HIPPO_LATS_MST", "Hippo Core Kinase Cassette (MST1/2-SAV1-LATS1/2-MOB1) -> YAP1/TAZ-TEAD Derepression", ["LATS", "Hippo", "MST"]),
    ("BR_IKK_NFKB", "IKK Complex (CHUK/IKBKB/IKBKG) & IkappaB -> NF-kB Inflammatory & Survival Axis", ["IKK", "NF-kappaB"]),
    ("BR_CGAS_STING_IFN", "cGAS-STING-TBK1-IRF3 Cytosolic DNA Sensing -> Type-I Interferon & ISG Induction", ["STING", "TBK1", "IRF3"]),
    ("BR_JAK_STAT_COMPLEX", "Cytokine Receptor-JAK1/2/3-TYK2-STAT Modules -> ISG / Acute-Phase / Hematopoietic Survival", ["JAK", "STAT"]),
    ("BR_TCR_BCR_LYMPHOID", "T-Cell Receptor Proximal Signaling (LCK/ZAP70/LAT/PLCG1/CARD11) -> NFAT, NF-kB, AP-1 & IL2/MYC", ["TCR", "ZAP70", "CARD11"]),
    ("BR_GPCR_GPROTEIN", "Heterotrimeric G-Proteins (GNAS/GNAQ/GNAI) & Adenylyl Cyclase -> cAMP-CREB vs MAPK/Calcium", ["G-protein", "GNAS"]),
    ("BR_ION_CHANNEL_CA_ATPASE", "SERCA (ATP2A2) & Na+/K+-ATPase (ATP1A1) Ion Pumps -> ER Ca2+ Depletion (UPR) & Ionic Stress", ["ATP2A", "ATP1A", "SERCA"]),
]

# ---------------------------------------------------------------------------
# MODULE 3: ~85 Context, Epistasis, Lineage & Drug-Class Mechanistic Playbooks
# ---------------------------------------------------------------------------
EPISTASIS_SPECS: list[tuple[str, str]] = [
    ("EPI_TP53_WT_VS_LOF", "TP53 Wild-Type vs Loss-of-Function / Dominant-Negative Missense Mutation: complete gating of p53 checkpoint (CDKN1A, MDM2, BTG2, GDF15, FDXR, SESN1, BBC3) vs p53-independent stress fallback (ATF3, ATF4, GADD45A, DDIT3, direct G2/M arrest)"),
    ("EPI_RB1_LOSS", "RB1 Deletion / Inactivation: uncoupling of CDK4/6-p21 restriction point from E2F1-3 repression; persistent E2F/G1-S transcription despite p53/CDKN1A activation or CDK4/6 inhibition"),
    ("EPI_CDKN2A_LOSS", "CDKN2A (p16INK4A / p14ARF) Homozygous Deletion: heightened CDK4/6 dependency and attenuated oncogenic-stress ARF-MDM2-p53 activation"),
    ("EPI_KRAS_MUT", "Activating KRAS (G12/G13/Q61) Mutation: high constitutive MAPK-ERK transcriptional output (DUSP6, FOSL1, ETV4/5, SPRY2, CCND1), resistance to upstream EGFR monotherapy, high sensitivity to MEK/ERK/SHP2 inhibition"),
    ("EPI_BRAF_V600E", "BRAF V600E Oncogenic Mutation: hyperactive ERK signaling and acute transcriptional collapse of DUSP6/EGR1/FOSL1/ETV4/5/CCND1 upon RAF/MEK/ERK blockade plus feedback RTK relief"),
    ("EPI_NRAS_MUT", "Activating NRAS Mutation: constitutive MAPK + PI3K signaling with MEK sensitivity and adaptive PI3K/AKT rebound"),
    ("EPI_PIK3CA_ACT", "Activating PIK3CA (E545K / H1047R) Mutation: elevated AKT-mTORC1-SREBP lipogenic and translational tone; heightened sensitivity to PI3K/AKT/mTOR inhibitors with strong IRS2/FOXO feedback rebound"),
    ("EPI_PTEN_LOSS", "PTEN Loss-of-Function: constitutive PIP3-AKT activation, suppressed baseline FOXO activity, strong vulnerability to PI3Kbeta/AKT/mTOR blockade"),
    ("EPI_APC_CTNNB1", "APC Truncation or CTNNB1 Stabilizing Mutation: constitutive nuclear beta-catenin/TCF7L2 transcription (AXIN2, MYC, CCND1, LGR5, NKD1) refractory to upstream Wnt ligand modulation"),
    ("EPI_KEAP1_NFE2L2", "KEAP1 Loss-of-Function or NFE2L2 Gain-of-Function: constitutively active NRF2 antioxidant program (NQO1, TXNRD1, GCLM, SLC7A11, AKR1C) blunting additional oxidative-stress induction"),
    ("EPI_MYC_AMP", "MYC Amplification / Overexpression: extreme basal ribosome biogenesis, nucleotide demand, and RNA Pol II pause-release dependency; acute sensitivity to BET/BRD4, CDK9, splicing, and translation inhibitors"),
    ("EPI_ERBB2_AMP", "ERBB2 (HER2) Amplification: dominant HER2-HER3-PI3K-AKT & ERK addiction; HER2/EGFR TKIs trigger sharp MAPK + PI3K-SREBP downregulation and FOXO/IRS2/TXNIP induction"),
    ("EPI_EGFR_MUT_AMP", "EGFR Activating Mutation or Amplification: acute RTK-ERK and metabolic dependency; EGFR TKIs strongly suppress DUSP6/EGR1/FOSL1/CCND1/MYC"),
    ("EPI_MET_FGFR_AMP", "MET or FGFR1-3 Amplification/Fusion: selective addiction to MET/FGFR TKIs driving rapid ERK immediate-early repression (DUSP6, EGR1, FOSL1, PHLDA1, CCND1) and TXNIP induction without genotoxic p53 activation"),
    ("EPI_ATM_ATR_BRCA", "ATM, BRCA1/2, or PALB2 Deficiency: impaired homologous recombination and DSB signaling; heightened replication stress and synthetic lethality to PARP, ATR, WEE1, and TOP1 inhibitors"),
    ("EPI_SMAD4_LOSS", "SMAD4 Loss-of-Function: abolition of canonical TGF-beta cytostatic CDKN1A/CDKN2B response while retaining non-canonical SMAD-independent MAPK/EMT signaling"),
    ("EPI_VHL_LOSS", "VHL Loss-of-Function (Clear-Cell Renal): constitutive HIF2a/HIF1a hypoxia & glycolytic program (VEGFA, SLC2A1, LDHA, NDRG1, ADM, CA9); sensitive to HIF2a/mTOR/VEGFR-axis perturbations"),
    ("EPI_NOTCH1_TALL", "Activating NOTCH1 Mutation (T-ALL): constitutive NICD-RBPJ-MYC-HES1 proliferative wiring in lymphoid cells; sensitive to gamma-secretase/NOTCH and BET/MYC suppression"),
    ("EPI_BCR_ABL1", "BCR-ABL1 Fusion Tyrosine Kinase (CML): constitutive STAT5, MAPK, and PI3K survival signaling; ABL TKIs trigger rapid MYC/CCND1/BCL2L1/STAT5 collapse and erythroid/megakaryocytic shift"),
    ("EPI_ARID1A_SMARCA4", "SWI/SNF Subunit Loss (ARID1A / SMARCA4 / PBRM1): enhancer-remodeling vulnerability, synthetic dependence on paralog subunits (ARID1B/SMARCA2) and EZH2/PRC2 antagonism"),
    ("EPI_ESR1_LUMINAL", "Estrogen Receptor Positive (ESR1/FOXA1/GATA3) Luminal Wiring: endocrine and CDK4/6 sensitivity; anti-estrogens directly repress TFF1/GREB1/PGR/MYC/CCND1/E2F"),
    ("EPI_TERT_PROMOTER", "TERT Promoter Activation & Immortalization: sustained telomere maintenance; unperturbed telomerase allows high replicative throughput until shelterin or replication machinery is disrupted"),
    ("EPI_STK11_LKB1", "STK11 (LKB1) Loss-of-Function: defective AMPK energy-stress checkpoint; impaired catabolic adaptation and heightened bioenergetic/mitochondrial ISR vulnerability"),
    ("EPI_NF1_LOSS", "NF1 RAS-GAP Loss: elevated RAS-GTP and MAPK output sensitizing cells to MEK/ERK and SHP2 inhibition"),
    ("EPI_MSI_MMR", "Mismatch Repair Deficiency (MLH1/MSH2/MSH6 Loss, MSI-High): high basal replicative mutational tolerance, Werner helicase (WRN) synthetic lethality, and altered DNA-damage checkpoint threshold"),
]

LINEAGE_SPECS: list[tuple[str, str]] = [
    ("LIN_TCELL_SUSPENSION", "Hematopoietic T-Cell Lymphoid Lineage (suspension T-ALL): active GATA3/BCL11B/TCF7/NOTCH1/MYB/LCK/CD3/IL2R network; complete transcriptional ABSENCE of epithelial keratins (KRT8/18/19), EPCAM, CDH1, and solid-tumor ECM; stress shifts strongly toward MYC/E2F/ribosome/apoptosis/TCR pathways"),
    ("LIN_MYELOID_ERYTHROID", "Hematopoietic Myeloid & Erythroid-Megakaryocytic Lineage (suspension CML/AML): active GATA1/KLF1/SPI1/CEBPA/MYB/HBG/GYPA network; ABSENCE of epithelial adhesion/keratin genes; differentiation shifts and heme/globin/redox responses"),
    ("LIN_BCELL_LYMPHOMA", "Hematopoietic B-Cell Lymphoid Lineage: PAX5/EBF1/BCL6/IRF4/BCR-BTK-NFkB wiring; absent epithelial genes; high sensitivity to NF-kB, proteasome, and BET inhibition"),
    ("LIN_COLORECTAL_EPI", "Colorectal Adenocarcinoma Epithelial Lineage: high KRT8/18/19, EPCAM, CDH1, CDX2/HNF4A/Wnt-MYC tone, strong epithelial adhesion and mucin/lipid metabolism; frequent APC/KRAS/PIK3CA/TP53 alterations"),
    ("LIN_NONTRANSFORMED_RPE", "Non-Transformed Diploid Epithelial / Retinal Pigment Epithelial Lineage: intact wild-type TP53, RB1, and contact inhibition; crisp canonical p53->CDKN1A->DREAM->E2F/FOXM1 arrest, strong primary-cilium and lysosomal/oxidative homeostasis"),
    ("LIN_LUNG_ADENO", "Lung Adenocarcinoma Epithelial Lineage: NKX2-1/FOXA2/surfactant/mucin and frequent KRAS/EGFR/STK11/KEAP1 alterations; high MAPK/NRF2/metabolic plasticity"),
    ("LIN_BREAST_LUMINAL_HER2", "Breast Luminal / HER2-Amplified Epithelial Lineage: GATA3/FOXA1/ESR1/ERBB2/KRT8/18 wiring; strong PI3K-AKT-mTOR-SREBP lipogenic program and endocrine/CDK4-6 responsiveness"),
    ("LIN_BREAST_BASAL", "Breast Basal / Triple-Negative Epithelial Lineage: KRT5/14/17, EGFR, high TP53 mutation and replication-stress/DNA-repair vulnerability"),
    ("LIN_HEPATOCELLULAR", "Hepatocellular Carcinoma / Hepatocyte Lineage: HNF4A/FOXA2/CEBPA/ALB/APOB/CYP/urea-cycle/cholesterol-bile acid synthesis; uniquely rich SREBF/PPAR/LXR/FXR/AHR metabolic transcriptional readouts"),
    ("LIN_PANCREATIC_DUCTAL", "Pancreatic Ductal Adenocarcinoma (PDAC) Lineage: KRAS-driven macropinocytosis, autophagy/TFEB reliance, ER-secretory load, and frequent CDKN2A/TP53/SMAD4 loss"),
    ("LIN_GLIOBLASTOMA_NEURAL", "Glioblastoma / CNS Neural-Glial Lineage: SOX2/OLIG2/VIM/GFAP/EGFR/PTEN/RB1/CDKN2A alterations; mesenchymal/neural markers instead of simple epithelial keratins; strong RTK/PI3K/cell-cycle & metabolic stress axes"),
    ("LIN_MELANOMA_NEURALCREST", "Melanoma / Neural-Crest Lineage: MITF/SOX10/PMEL/TYR/DCT identity; frequent BRAF V600E or NRAS mutation; acute sensitivity to MAPK inhibition and nuclear-receptor/lipid remodeling"),
    ("LIN_RENAL_CLEARCELL", "Clear-Cell Renal Cell Carcinoma Lineage: VHL loss, constitutive HIF2a/glycolysis/lipid-droplet accumulation, mTOR/VEGFR axis sensitivity, low epithelial keratin dependence"),
    ("LIN_EMBRYONIC_KIDNEY", "Transformed Embryonic Kidney / Adrenal-Neural-Like Epithelial Lineage: viral-oncogene-attenuated RB1/p53 checkpoints (weakened canonical p53 arrest), high basal translation and metabolic throughput"),
    ("LIN_PROSTATE_ADENO", "Prostate Adenocarcinoma Lineage: AR/FOXA1/HOXB13/KLK3/NKX3-1 secretory program; strong androgen-receptor and PI3K-PTEN cross-regulation"),
]

DRUG_CLASS_SPECS: list[tuple[str, str]] = [
    ("DC_PROTEASOME_INH", "Proteasome Inhibitors (boronates, epoxyketones): NFE2L1 proteasome bounce-back (PSMA/B/C/D up) + HSF1 heat-shock (HSPA1A/B, DNAJB1, BAG3) + ER UPR (HSPA5, DDIT3, HERPUD1); cytotoxic at high dose"),
    ("DC_HSP90_INH", "HSP90 Inhibitors (ansamycins, resorcinols, purines): acute HSF1 activation (HSPA1A/B, HSPB1, DNAJB1, BAG3, HSPH1, HSP90AA1 up) + degradation of client kinases (ERBB2/EGFR/RAF/AKT -> MAPK/PI3K target drop)"),
    ("DC_TOP1_POISON", "Topoisomerase I Poisons (camptothecins): replication-fork collision & DSB -> TP53 WT (CDKN1A, MDM2, BTG2, FDXR, SESN1, PPM1D, GADD45A, CCNG1 up) + E2F/FOXM1 down; TP53-mut shifts to ATF3/GADD45A/G2M"),
    ("DC_TOP2_POISON", "Topoisomerase II Poisons (anthracyclines, epipodophyllotoxins): DSB induction -> ATM-CHK2-TP53 up + strong G2/M & E2F downregulation"),
    ("DC_ANTIMETAB_DHFR", "Antifolates / DHFR Inhibitors (methotrexate class): dTMP/purine depletion -> compensatory DHFR + one-carbon/ISR (MTHFD2, PHGDH, ATF3, PPP1R15A, GADD45A up) + S-phase/E2F modulation"),
    ("DC_ANTIMETAB_NUCLEOSIDE", "Nucleoside Analogs & RNR/TYMS Inhibitors (gemcitabine, 5-FU, cytarabine, hydroxyurea): replication stress -> ATR-CHK1 -> p53/ATF3/GADD45A up + RRM2/TYMS feedback & E2F/mitotic repression"),
    ("DC_ALKYLATING_PLATINUM", "DNA Alkylators & Platinum Crosslinkers: interstrand crosslinks -> ATM/ATR -> p53/GADD45A/FDXR/CDKN1A up + oxidative/NRF2 + cell-cycle down"),
    ("DC_ATR_CHK1_WEE1", "ATR, CHK1, and WEE1 Kinase Inhibitors: replication-checkpoint abrogation & premature mitotic entry -> DNA damage/ATF3/GADD45A/p53 (if WT) + FOXM1/mitotic dysregulation"),
    ("DC_PARP_INH", "PARP1/2 Inhibitors: PARP trapping on single-strand breaks -> replication stress (especially in BRCA/ATM-deficient lines) -> p53/IFN-STING/replication repair"),
    ("DC_MTOR_INH", "mTORC1 / Dual mTOR Inhibitors (rapalogs, ATP-competitive): non-genotoxic anabolic arrest -> SREBF1/2 lipid axis DOWN (HMGCR, HMGCS1, LDLR, INSIG1, FASN, ACLY, SQLE, SCD) + translation/E2F DOWN + PI3K/FOXO feedback UP (IRS2, TXNIP, CDKN1B); do NOT assume strong p53 DNA-damage response"),
    ("DC_PI3K_AKT_INH", "PI3K and AKT Inhibitors: FOXO1/3 nuclear activation (IRS2, TXNIP, CDKN1B, BCL2L11, ERRFI1 up) + SREBP/MYC/CCND1/glycolysis down"),
    ("DC_MEK_ERK_INH", "MEK1/2 and ERK1/2 Inhibitors: sharp suppression of ERK transcriptional targets & negative feedback (DUSP6, DUSP4, EGR1, FOSL1, ETV4, ETV5, SPRY2, SPRY4, CCND1, PHLDA1, MYC DOWN) + TXNIP/CDKN1B/BIM UP; non-genotoxic"),
    ("DC_BRAF_INH", "BRAF V600E Inhibitors: selective MAPK transcriptional collapse (DUSP6/EGR1/FOSL1/ETV4/5/CCND1 down) in BRAF-mutant lines; paradoxical ERK activation in RAS-mutant/BRAF-WT lines"),
    ("DC_RTK_EGFR_HER2", "EGFR / ERBB2 Tyrosine Kinase Inhibitors: ERK immediate-early (DUSP6, EGR1, FOSL1, CCND1, ERRFI1, PHLDA1) + PI3K/SREBP down + TXNIP/FOXO up in EGFR/ERBB2-driven cells"),
    ("DC_RTK_MET_FGFR_ALK", "MET, FGFR, ALK, and RET Selective RTK Inhibitors: clean signaling suppression (DUSP6, EGR1, FOSL1, CCN2, CCND1, ERRFI1, PHLDA1 down; TXNIP up) WITHOUT generic DNA-damage/p53 dumping"),
    ("DC_MULTIKINASE_VEGFR", "Multikinase Angiogenesis/RTK Inhibitors (sorafenib, sunitinib, cabozantinib class): combined RTK-ERK suppression + secondary ER/ISR (DDIT3, ATF4, CHAC1) or metabolic stress"),
    ("DC_BCR_ABL_SRC", "ABL / SRC / BTK Non-Receptor Tyrosine Kinase Inhibitors: STAT5/MYC/CCND1/ERK suppression in addicted lines; modest selective cytoskeletal/adhesion shifts in non-addicted lines"),
    ("DC_CDK46_INH", "Selective CDK4/6 Inhibitors (palbociclib/ribociclib class): strictly RB1-dependent G1 arrest -> E2F1-3 targets DOWN (RRM2, TYMS, TK1, CDC6, MCM2-7, PCNA, CCNA2) WITHOUT acute p53/DNA-damage induction"),
    ("DC_PAN_CDK_TRANS", "Transcriptional CDK7/CDK9/Pan-CDK Inhibitors: global RNA Pol II pause-release block -> rapid depletion of short-half-life transcripts (MYC, MCL1, CCND1, FOSL1, EGR1, JUN, NF-kB targets)"),
    ("DC_AURORA_PLK_KIF11", "Mitotic Kinase & Kinesin Inhibitors (Aurora A/B, PLK1, KIF11): spindle/cytokinesis arrest -> G2/M perturbation + post-mitotic p53/CDKN1A (WT) or apoptosis"),
    ("DC_MT_DESTAB", "Microtubule Destabilizers (vinca, colchicine, nocodazole): spindle disassembly + GEF-H1/Rho/JNK stress -> JUN/ATF3/GADD45A + mitotic checkpoint + p53 (WT)"),
    ("DC_MT_STAB", "Microtubule Stabilizers (taxanes, epothilones): mitotic arrest + spindle checkpoint + cytokinesis/micronuclei -> p53/ISG/apoptosis"),
    ("DC_HDAC_INH", "HDAC Inhibitors (vorinostat, panobinostat, entinostat, tucidinostat): broad chromatin hyperacetylation -> strong p53-independent CDKN1A, DHRS2, metallothioneins, histone/differentiation genes UP; MYC, E2F, anti-apoptotic genes DOWN"),
    ("DC_DNMT_INH", "DNA Methyltransferase Inhibitors (5-azacytidine, decitabine): DNMT1 trapping + hypomethylation -> viral mimicry/ISG (ISG15, IFIT1/3, OAS1), p53/DNA damage, and developmental gene derepression"),
    ("DC_BET_BRD4_INH", "BET / BRD4 Bromodomain Inhibitors: super-enhancer eviction -> sharp MYC, BCL2, HEXIM1 (UP feedback!), and lineage master-TF collapse + E2F/G1 arrest"),
    ("DC_HISTONE_MET_EZH2", "Histone Methyltransferase / Demethylase Inhibitors (EZH2, DOT1L, PRMT5, LSD1): slow chromatin remodeling; PRMT5i triggers splicing defects + p53; EZH2i derepresses PRC2 targets"),
    ("DC_RXR_LXR_AGO", "RXR / LXR Nuclear Receptor Agonists (bexarotene class): clean direct transcriptional activation of ABCA1, ANGPTL4, CPT1A, LPCAT3, PLIN2, RARB, SCD, SREBF1 UP + mild CCND1 DOWN; non-cytotoxic (NO p53/MCM dumping!)"),
    ("DC_PPAR_MOD", "PPARA / PPARG Modulators (fibrates, glitazones): metabolic FAO/lipid genes (PDK4, CPT1A, ANGPTL4, PLIN2, FABP4, CD36) UP; low cytotoxicity"),
    ("DC_GLUCOCORTICOID", "Glucocorticoid Receptor (NR3C1) Agonists (dexamethasone class): direct transactivation of FKBP5, TSC22D3 (GILZ), DUSP1, SGK1, PER1, ZBTB16 UP + transrepression of NF-kB/AP-1 inflammatory genes DOWN; non-genotoxic"),
    ("DC_ER_AR_MOD", "Estrogen & Androgen Receptor Antagonists / Degraders: selective repression of ESR1 (TFF1, GREB1, PGR, MYC) or AR (KLK3, TMPRSS2, FKBP5) regulons ONLY in receptor-expressing lineages"),
    ("DC_STATIN_STEROL", "HMGCR Inhibitors (Statins) & Cholesterol-Depleting Agents: mevalonate depletion -> SREBF2 activation (HMGCR, HMGCS1, LDLR, INSIG1, IDI1, FDFT1, FDPS, DHCR7, SQLE UP) + prenylation/Rho-YAP inhibition"),
    ("DC_TRANSLATION_INH", "Ribosome / Translation Elongation Inhibitors (homoharringtonine, cycloheximide, anisomycin): ribotoxic ZAKa->p38/JNK + ISR -> ATF3, JUN, FOS, EGR1, GADD45A, PPP1R15A, DDIT3 UP + short-lived MYC/CCND1 DOWN"),
    ("DC_ER_SERCA_STRESS", "SERCA / ER-Calcium & Glycosylation Disruptors (thapsigargin, tunicamycin): acute UPR (HSPA5, HSP90B1, DDIT3, HERPUD1, DNAJB9, CRELD2, XBP1, CHAC1, ASNS UP)"),
    ("DC_LYSOSOMO_AUTOPHAGY", "Lysosomotropic & Autophagy/ULK1/V-ATPase Modulators (chloroquine, bafilomycin, ULK1i): TFEB CLEAR lysosomal genes (SQSTM1, LAMP1, CTSD, GPNMB, MCOLN1) + SREBF2 cholesterol feedback + ER/ISR stress"),
    ("DC_COX_NSAID", "COX-1/COX-2 Inhibitors & NSAIDs (celecoxib class): prostaglandin suppression + off-target SERCA/ER-Ca2+ & PDK1/CA inhibition at micromolar doses -> ATF4/DDIT3/GDF15/HSP stress + mild cell-cycle attenuation"),
    ("DC_CARDIAC_GLYCOSIDE", "Na+/K+-ATPase Inhibitors (cardiac glycosides: digoxin, ouabain): intracellular Na+/Ca2+ rise + translation/NF-kB inhibition -> immediate-early ATF3/JUN/FOS/EGR1/HSPA1A UP + MYC/survival DOWN"),
    ("DC_OXIDATIVE_FERRO", "Electrophilic, Redox & Ferroptosis Inducers (erastin, RSL3, disulfiram, auranofin): NRF2 (NQO1, TXNRD1, HMOX1, GCLM, SLC7A11) + ATF4/CHAC1/DDIT3 UP"),
    ("DC_MITO_OXPHOS_INH", "Mitochondrial OXPHOS / Complex I-V & Uncoupler Drugs (metformin/phenformin, rotenone, oligomycin, antimycin): NAD+/ATP drop -> OMA1-DELE1-ATF4 ISR (ASNS, CHAC1, DDIT4, MTHFD2, PHGDH, PSAT1, PCK2, GDF15 UP) + glycolytic shift"),
    ("DC_GPCR_ADRENERGIC", "GPCR / Adrenergic / Dopaminergic / Serotonergic Modulators: subtle, receptor-dependent cAMP-CREB or Ca2+-immediate-early shifts (EGR1, FOS, DUSP1, NR4A1, CCN1/2); avoid cytotoxic arrest unless receptor-independent toxicity"),
    ("DC_ION_CHANNEL", "Voltage-Gated Na+/Ca2+/K+ Channel Blockers (local anesthetics, calcium-channel blockers): modest transcriptional shift at low dose; Ca2+/membrane stress or mild ER/metabolic markers at high dose"),
    ("DC_JAK_STAT_INH", "JAK1/2/3 & TYK2 Inhibitors: suppression of IFN/STAT1/STAT3 basal signatures (ISG15, STAT1, IRF1, SOCS3, BCL2L1, MYC) when cytokine/JAK signaling is active"),
    ("DC_NFKB_IKK_INH", "IKK / NF-kB Pathway Inhibitors: repression of NFKBIA, TNFAIP3, BIRC3, CXCL8, ICAM1, BCL2A1, SOD2 in NF-kB-active lines"),
    ("DC_BCL2_BH3_MIMETIC", "BH3 Mimetics (BCL2 / BCL-XL / MCL1 Inhibitors): rapid mitochondrial outer membrane permeabilization with minimal upstream transcriptional remodeling vs acute stress/apoptosis markers"),
    ("DC_IMID_DEGRADER", "CRBN-Recruiting IMiDs & Molecular Glues (lenalidomide/pomalidomide class): IKZF1/3 & GSPT1 degradation -> strong lymphoid MYC/IRF4 collapse (hematopoietic) or GSPT1 translation-termination ISR"),
    ("DC_GAMMA_SEC_NOTCH", "Gamma-Secretase / Notch & Wnt/Porcupine Inhibitors: lineage-restricted suppression of HES1/HEY1/MYC (NOTCH-active T-ALL) or AXIN2/LGR5/NKD1 (Wnt-ligand-dependent tumors)"),
]


# ---------------------------------------------------------------------------
# SYSTEM PROMPTS (Ultra-high density, reasoning-ready, strictly grounded)
# ---------------------------------------------------------------------------

SYS_REGULON = """You are a senior systems biologist authoring a high-density, mechanistic transcriptional regulon reference atlas for training a biological reasoning model.

STRICT RULES:
1. You will receive a batch of canonical human transcriptional programs / TF regulons together with verified CollecTRI (human signed TF->target interactions ranked by curation effort), MSigDB Hallmark, and Reactome gene anchors.
2. Rely strictly on these anchors plus established molecular biology textbooks. Every gene symbol you list MUST be an official uppercase human protein-coding HGNC symbol.
3. NEVER mention any specific benchmark dataset (e.g., Perturb-seq, Tahoe-100M, X-Atlas, Replogle) or cite specific benchmark test results.
4. Maximize mechanistic density and reasoning utility: explicitly distinguish DIRECT transcriptional targets, UPSTREAM triggers (both genetic knockdowns AND small-molecule drug classes), GENOTYPE/LINEAGE gating (e.g., TP53 WT vs LOF), and NEGATIVE BOUNDARIES (what NOT to confuse this regulon with).
5. Output a single valid JSON array with one object per input program, exact same order, NO markdown fences or text outside the JSON array.

Exact schema per object:
- "id": string (exact input id)
- "program_name": string
- "master_regulators": list of 1-6 uppercase HGNC TF / sensor symbols
- "upstream_genetic_triggers": string (1-2 dense sentences: specific protein complexes, organelle failures, or gene classes whose loss activates or represses this program)
- "upstream_drug_triggers": string (1-2 dense sentences: specific small-molecule drug classes and MoAs that activate or repress this program)
- "canonical_up_markers": list of 10-16 uppercase HGNC genes strongly UPREGULATED when this program is activated (ordered strongest/most specific first)
- "canonical_down_markers": list of 6-12 uppercase HGNC genes strongly DOWNREGULATED when this program is activated (or repressed targets; clearly directional)
- "context_gating": string (1-2 dense sentences: driver mutations such as TP53/RB1/KRAS/PIK3CA or tissue lineages that gate, amplify, or abolish this program)
- "negative_boundary": string (1-2 dense sentences: how to distinguish this program from easily confused pathways, and when NOT to emit unrelated generic cell-cycle or p53 hubs)
- "causal_reasoning_chain": string (3-4 dense sentences written as clean mechanistic chain-of-thought connecting trigger -> sensor -> master TF -> directional HGNC target modules)
"""

SYS_BRIDGE = """You are a senior cell biologist authoring a high-density "Organelle/Process Failure -> Stress Sensor -> Transcriptional Regulon" causal bridge atlas for training a mechanistic virtual-cell reasoner.

STRICT RULES:
1. You will receive a batch of macromolecular complexes and cellular processes with verified CORUM complex subunit anchors and Reactome pathway hints.
2. Connect each biological failure mode across ALL hops: biochemical lesion -> subcellular sensor -> master transcription factor / regulon -> concrete canonical HGNC marker modules (BOTH upregulated compensatory/stress markers AND downregulated axes), plus subunit compensation behavior and common reasoning pitfalls.
3. NEVER mention specific benchmark datasets (Perturb-seq, Tahoe-100M, X-Atlas, Replogle) or specific benchmark cell-line test splits. Every gene symbol must be an official uppercase human HGNC symbol.
4. Output a single valid JSON array with one object per input bridge, exact same order, NO markdown fences.

Exact schema per object:
- "id": string (exact input id)
- "process_or_complex": string
- "key_subunits_or_enzymes": list of 3-10 uppercase HGNC symbols (from provided anchors + textbook core members)
- "biochemical_failure": string (1-2 dense sentences: exact immediate cellular/molecular defect upon loss-of-function or inhibition)
- "sensor_and_tf_bridge": string (2 sentences: exact molecular sensor and transcription factor(s) translating this biochemical defect into transcriptional remodeling)
- "activated_regulons": list of 1-4 canonical regulon names (e.g., "ATF4/ISR", "UPR (XBP1/ATF6)", "SREBF2 Cholesterol", "NFE2L1 Proteasome", "NRF2 Antioxidant", "TFEB CLEAR", "TP53 Checkpoint")
- "repressed_regulons": list of 0-3 canonical regulon names (empty if mainly compensatory/metabolic without strong proliferative shutdown)
- "canonical_up_genes": list of 6-12 uppercase HGNC genes typically upregulated (include subunit compensation genes when biologically established!)
- "canonical_down_genes": list of 0-10 uppercase HGNC genes typically downregulated (keep minimal or empty if perturbation mainly triggers specific metabolic/UPR/NRF2/TFEB upregulation rather than broad cell-cycle arrest)
- "subunit_compensation": string (1 sentence: whether knocking down one subunit triggers transcriptional bounce-back of complex partners or parallel salvage enzymes, and via what mechanism)
- "reasoning_pitfalls": string (1-2 sentences: explicit warning against wrong analogies or blindly dumping generic p53/MCM/CENPF cell-cycle genes when a specific metabolic/ER/NRF2/TFEB/proteasome axis dominates)
"""

SYS_CONTEXT = """You are a senior cancer systems biologist and molecular pharmacologist authoring high-density genotype-epistasis, lineage-wiring, and drug-class pharmacodynamics playbooks for training a mechanistic perturbation reasoner.

STRICT RULES:
1. Rely strictly on established cancer genetics, cell lineage biology, and clinical molecular pharmacology. NEVER mention benchmark datasets (Perturb-seq, Tahoe-100M, X-Atlas, Replogle) or specific test splits.
2. Be extraordinarily concrete and mechanistically dense: name exact pathway switches, exact HGNC marker genes that turn ON, turn OFF, or are transcriptionally ABSENT in a lineage/genotype, and explicitly separate non-cytotoxic signaling/metabolic responses from cytotoxic cell-cycle/p53 arrest.
3. Output a single valid JSON array with one object per input item, exact same order, NO markdown fences.

Exact schema per object:
- "id": string (exact input id)
- "category": string ("epistasis" | "lineage" | "drug_class")
- "title": string
- "mechanistic_core": string (2-3 dense sentences explaining the underlying biological wiring, mutation effect, or pharmacological mechanism)
- "transcriptional_gating_rules": string (2-3 dense sentences: IF-THEN causal rules specifying how downstream transcriptional axes change, e.g., what activates, what is blocked/absent, and what feedback loops fire)
- "signature_up_genes": list of 0-12 uppercase HGNC genes characteristically elevated / induced in this context or by this drug class
- "signature_down_genes": list of 0-12 uppercase HGNC genes characteristically suppressed / absent in this context or by this drug class
- "cytotoxic_vs_selective_note": string (1-2 sentences: explicit guidance on whether generic cell-cycle/p53 genes should be predicted or suppressed, and how genotype/dose modulates the balance)
- "reasoning_example": string (2-3 sentences written in crisp mechanistic chain-of-thought prose illustrating how to apply this rule during perturbation prediction)
"""

SYS_CONTRASTIVE = """You are a senior systems biologist creating high-density CONTRASTIVE and COUNTERFACTUAL differential-reasoning exercises to train a biological reasoning model to avoid generic hub-gene templates and make razor-sharp mechanistic distinctions.

STRICT RULES:
1. For each contrastive prompt seed, generate ONE rich differential-reasoning record comparing two perturbations, two genotypes, two lineages, or contrasting a selective perturbation against generic stress hubs.
2. NEVER mention benchmark datasets (Perturb-seq, Tahoe-100M, X-Atlas, Replogle) or test-set numbers. All gene symbols MUST be verified uppercase human protein-coding HGNC symbols.
3. The "think_trace" MUST read like genuine, crisp, expert step-by-step biological deduction (120-220 words), explicitly identifying: (a) the exact molecular difference, (b) the divergent sensor -> TF -> regulon branches, (c) concrete HGNC genes unique to Side A vs Side B, and (d) which generic genes should be EXCLUDED or restrained.
4. Output a single valid JSON array with one object per input seed, exact same order, NO markdown fences.

Exact schema per object:
- "id": string (exact input id)
- "contrast_type": string ("same_organelle_diff_regulon" | "opposite_direction" | "genotype_epistasis" | "lineage_wiring" | "anti_hub_specificity")
- "question": string (1-2 crisp sentences posing a concrete mechanistic contrast / counterfactual question to a perturbation reasoner)
- "think_trace": string (120-220 words of dense, authentic biological step-by-step deduction)
- "concise_answer": string (3-5 bullet points or crisp structured comparison summarizing Side A vs Side B distinct HGNC markers and what NOT to conflate)
- "key_genes_a": list of 4-10 uppercase HGNC genes distinguishing Side A (or specific positive target markers)
- "key_genes_b": list of 4-10 uppercase HGNC genes distinguishing Side B (or genes to restrain/exclude in anti-hub cases)
"""


def _build_regulon_anchor_text(
    spec: tuple[str, str, list[str], list[str]],
    collectri: dict[str, dict[str, list[tuple[int, str]]]],
    hallmarks: dict[str, list[str]],
    reactome: dict[str, list[str]],
    no_kd_genes: set[str],
) -> str:
    pid, title, tfs, kws = spec
    parts = [f"- ID: {pid} | Program: {title}"]
    for tf in tfs[:3]:
        d = collectri.get(tf)
        if d:
            ups = [g for _, g in d["up"] if g not in no_kd_genes][:18]
            dns = [g for _, g in d["down"] if g not in no_kd_genes][:10]
            parts.append(f"  CollecTRI({tf}) UP: {', '.join(ups) or 'none'} | DOWN: {', '.join(dns) or 'none'}")
    matched_h = []
    for kw in kws:
        kl = kw.lower()
        for hname, gs in hallmarks.items():
            if kl in hname.lower() and hname not in matched_h:
                matched_h.append(hname)
                parts.append(f"  MSigDB Hallmark[{hname}]: {', '.join([g for g in gs if g not in no_kd_genes][:20])}")
                break
    if not matched_h:
        for kw in kws[:1]:
            kl = kw.lower()
            for rname, gs in reactome.items():
                if kl in rname.lower():
                    parts.append(f"  Reactome[{rname[:55]}]: {', '.join([g for g in gs if g not in no_kd_genes][:18])}")
                    break
    return "\n".join(parts)


def _build_bridge_anchor_text(
    spec: tuple[str, str, list[str]],
    corum_c2g: dict[str, list[str]],
    reactome: dict[str, list[str]],
    no_kd_genes: set[str],
) -> str:
    bid, title, kws = spec
    parts = [f"- ID: {bid} | Bridge: {title}"]
    matched_c = []
    for kw in kws:
        kl = kw.lower()
        for cname, gs in corum_c2g.items():
            if kl in cname.lower() and cname not in matched_c:
                matched_c.append(cname)
                clean_gs = [g for g in gs if g not in no_kd_genes][:12]
                if clean_gs:
                    parts.append(f"  CORUM[{cname[:65]}]: {', '.join(clean_gs)}")
                if len(matched_c) >= 2:
                    break
        if len(matched_c) >= 2:
            break
    for kw in kws[:2]:
        kl = kw.lower()
        for rname, gs in reactome.items():
            if kl in rname.lower():
                clean_gs = [g for g in gs if g not in no_kd_genes][:14]
                if clean_gs:
                    parts.append(f"  Reactome[{rname[:60]}]: {', '.join(clean_gs)}")
                break
    return "\n".join(parts)


def _run_batched_synthesis(
    name: str,
    items: list[tuple[str, str]],  # (id, prompt_block)
    system_prompt: str,
    out_jsonl: Path,
    validator_fn,
    batch_size: int = 5,
    workers: int = 6,
    reasoning_effort: str = "medium",
    max_tokens: int = 10000,
) -> list[dict[str, Any]]:
    out_jsonl.parent.mkdir(parents=True, exist_ok=True)
    done_map: dict[str, dict[str, Any]] = {}
    if out_jsonl.exists():
        for ln in out_jsonl.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                o = json.loads(ln)
                done_map[o["id"]] = o

    todo = [(iid, blk) for iid, blk in items if iid not in done_map]
    print(f"[{name}] total={len(items)} done={len(done_map)} todo={len(todo)} bs={batch_size} workers={workers} effort={reasoning_effort}", flush=True)
    if not todo:
        return list(done_map.values())

    batches = [todo[i : i + batch_size] for i in range(0, len(todo), batch_size)]
    lock = threading.Lock()
    stats = {"ok": 0, "fail": 0, "tokens": 0}
    t0 = time.time()

    def worker(bi: int, batch: list[tuple[str, str]]) -> None:
        user_prompt = (
            "Synthesize high-density, factually verified structured JSON records for the following items:\n\n"
            + "\n\n".join(blk for _, blk in batch)
            + "\n\nReturn ONLY the JSON array matching exact input IDs and order."
        )
        try:
            raw, usage = call_astra(
                system_prompt=system_prompt,
                user_prompt=user_prompt,
                reasoning_effort=reasoning_effort,
                max_tokens=max_tokens,
            )
            arr = parse_json_array(raw)
        except Exception as exc:
            print(f"  [{name}] batch {bi+1}/{len(batches)} ERROR: {exc}", flush=True)
            with lock:
                stats["fail"] += len(batch)
            return

        by_id = {str(o.get("id", "")).strip(): o for o in arr if isinstance(o, dict)}
        valid_objs: list[dict[str, Any]] = []
        for iid, _ in batch:
            obj = by_id.get(iid)
            if obj is None:
                with lock:
                    stats["fail"] += 1
                continue
            ok, reason = validator_fn(obj, iid)
            if ok:
                valid_objs.append(obj)
            else:
                print(f"  [{name}] reject {iid}: {reason}", flush=True)
                with lock:
                    stats["fail"] += 1

        with lock:
            with out_jsonl.open("a", encoding="utf-8") as f:
                for o in valid_objs:
                    f.write(json.dumps(o, ensure_ascii=False) + "\n")
                    done_map[o["id"]] = o
            stats["ok"] += len(valid_objs)
            stats["tokens"] += int(usage.get("total_tokens", 0))
            if (bi + 1) % 3 == 0 or bi + 1 == len(batches):
                print(
                    f"  [{name}] batch {bi+1}/{len(batches)} | +{len(valid_objs)}/{len(batch)} "
                    f"| total_ok={stats['ok']} fail={stats['fail']} tok={stats['tokens']:,} dt={time.time()-t0:.1f}s",
                    flush=True,
                )

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(worker, i, b) for i, b in enumerate(batches)]
        for fut in as_completed(futs):
            fut.result()

    # One automatic retry pass for any dropped items
    retry_todo = [(iid, blk) for iid, blk in items if iid not in done_map]
    if retry_todo and len(retry_todo) < len(todo):
        print(f"[{name}] retrying {len(retry_todo)} missing items...", flush=True)
        retry_batches = [retry_todo[i : i + max(1, batch_size // 2)] for i in range(0, len(retry_todo), max(1, batch_size // 2))]
        with ThreadPoolExecutor(max_workers=min(workers, len(retry_batches))) as ex:
            futs = [ex.submit(worker, i, b) for i, b in enumerate(retry_batches)]
            for fut in as_completed(futs):
                fut.result()

    print(f"[{name}] COMPLETE: {len(done_map)}/{len(items)} saved -> {out_jsonl}", flush=True)
    return list(done_map.values())


def build_contrastive_seeds(
    regulons: list[dict[str, Any]],
    bridges: list[dict[str, Any]],
    contexts: list[dict[str, Any]],
    seed: int = 42,
) -> list[tuple[str, str]]:
    """Deterministically construct ~420 high-value contrastive / counterfactual differential seeds."""
    rng = random.Random(seed)
    seeds: list[tuple[str, str]] = []
    idx = 0

    def add(ctype: str, prompt_seed: str) -> None:
        nonlocal idx
        idx += 1
        cid = f"CON_{idx:04d}"
        seeds.append((cid, f"- ID: {cid} | Type: {ctype}\n  Scenario: {prompt_seed}"))

    # 1. Curated high-leverage mechanistic contrasts (organelle / same-pathway / opposite-direction / anti-hub)
    curated = [
        ("same_organelle_diff_regulon", "Proteasome subunit loss or bortezomib (NFE2L1 proteasome bounce-back + HSF1 + UPR) vs ER N-glycosylation block (pure IRE1a-XBP1/ATF6/PERK UPR) vs HSP90 inhibition (dominant HSF1 + client kinase loss)."),
        ("same_organelle_diff_regulon", "Cytosolic aminoacyl-tRNA synthetase depletion (uncharged tRNA -> GCN2 -> ATF4 ISR) vs mitochondrial inner-membrane/mitoribosome loss (OMA1-DELE1-HRI -> ATF4 mitochondrial ISR + OXPHOS drop) vs 60S ribosomal subunit loss (nucleolar stress RPL5/11-MDM2 -> TP53)."),
        ("same_organelle_diff_regulon", "HOPS/V-ATPase endolysosomal blockade (TFEB CLEAR lysosomal biogenesis + cholesterol trapping) vs AP-2 clathrin endocytosis blockade (blocked LDLR uptake -> SREBF2 cholesterol biosynthesis induction)."),
        ("same_organelle_diff_regulon", "KEAP1-Cullin3 E3 ligase disruption (selective NRF2 antioxidant surge: NQO1/TXNRD1/GCLM/SLC7A11) vs NEDD8/NAE1 pan-cullin inhibition (NRF2 + p21 + CDT1 re-replication DNA damage) vs MDM2 inhibition (pure wild-type TP53 activation)."),
        ("same_organelle_diff_regulon", "G1/S DNA replication origin/helicase failure (CMG/MCM/Pol -> ATR-CHK1 -> S-phase checkpoint & E2F repression) vs mitotic spindle/augmin/kinetochore failure (spindle assembly checkpoint -> post-mitotic TP53/CDKN1A + G2/M FOXM1 drop)."),
        ("same_organelle_diff_regulon", "Spliceosome U2/SF3B or tri-snRNP depletion (intron retention, splice-factor compensation, DNA-damage/p53) vs RNA Pol I depletion (acute nucleolar stress -> TP53) vs RNA Pol II CDK9 inhibition (rapid depletion of short-lived MYC/MCL1/IEG transcripts)."),
        ("same_organelle_diff_regulon", "De novo purine/pyrimidine synthesis block (nucleotide depletion -> replication stress -> p53 + E2F repression) vs antifolate DHFR inhibition (one-carbon/serine ATF4 compensation + DHFR upregulation + S-phase arrest)."),
        ("same_organelle_diff_regulon", "Chromatin remodeler INO80 or NuA4/TIP60 loss (DNA repair/replication coupling + complex compensation) vs HDAC inhibition (broad hyperacetylation, p53-independent CDKN1A/DHRS2/metallothionein induction) vs BET/BRD4 inhibition (super-enhancer MYC/BCL2 collapse + HEXIM1 rebound)."),
        ("opposite_direction", "Clathrin endocytosis (AP-2) loss or Statin HMGCR inhibition (cholesterol depletion -> SREBF2 UP: HMGCR, HMGCS1, LDLR, INSIG1, IDI1, FDFT1, SQLE) vs mTORC1/rapalog inhibition (anabolic block -> SREBF1/2 DOWN: HMGCR, LDLR, INSIG1, FASN, ACLY + IRS2 UP)."),
        ("opposite_direction", "Activating MAPK/ERK signaling (RAS/BRAF/RTK -> DUSP6, EGR1, FOSL1, ETV4/5, SPRY2, CCND1 UP) vs selective RTK/MEK/ERK kinase inhibition (DUSP6, EGR1, FOSL1, ETV4/5, CCND1, PHLDA1 DOWN + TXNIP UP)."),
        ("opposite_direction", "PI3K/AKT/mTOR hyperactivation (suppressed FOXO, elevated SREBP/translation) vs PI3K/AKT/mTOR inhibition (FOXO relief: IRS2, TXNIP, CDKN1B UP + SREBP/glycolysis/translation DOWN)."),
        ("opposite_direction", "RXR/LXR agonist treatment (ABCA1, ANGPTL4, CPT1A, PLIN2, RARB, SCD UP; cholesterol efflux) vs SREBF2 cholesterol starvation response (LDLR, HMGCR, HMGCS1, SQLE, DHCR7 UP; cholesterol uptake & synthesis)."),
        ("opposite_direction", "Wnt destruction-complex (APC/AXIN/GSK3B) disruption (beta-catenin/TCF7L2 targets AXIN2, MYC, CCND1, LGR5 UP) vs Porcupine/Tankyrase Wnt blockade in Wnt-ligand-dependent cells (AXIN2, LGR5, NKD1, MYC DOWN)."),
        ("opposite_direction", "Hippo LATS1/2-MST1/2 loss (YAP1/TAZ-TEAD targets CCN1, CCN2, ANKRD1, AMOTL2 UP) vs actin/RhoA disruption or TEAD inhibition (YAP/TAZ targets DOWN)."),
        ("opposite_direction", "Glucocorticoid receptor agonist (FKBP5, TSC22D3, DUSP1, SGK1 UP; NF-kB/AP-1 inflammatory cytokines DOWN) vs TNF/IKK activation (NFKBIA, TNFAIP3, CXCL8, BIRC3, ICAM1 UP)."),
        ("opposite_direction", "VHL loss or hypoxia (constitutive HIF1A/EPAS1: VEGFA, SLC2A1, LDHA, NDRG1, ADM, PDK1 UP) vs HIF2a inhibition in VHL-deficient clear-cell renal cells (VEGFA, CCND1, SLC2A1, NDRG1 DOWN)."),
        ("genotype_epistasis", "Topoisomerase I poison (TOP1 DNA damage) in a TP53-wild-type epithelial cell line vs a TP53-loss-of-function colon cancer line: exact divergence of CDKN1A/MDM2/BTG2/FDXR/SESN1 vs p53-independent ATF3/GADD45A/G2M arrest."),
        ("genotype_epistasis", "Selective CDK4/6 inhibitor (palbociclib) in an RB1-wild-type luminal cell line (sharp E2F1-3 repression: RRM2, TYMS, TK1, MCM2-7, CDC6, PCNA) vs an RB1-deficient glioblastoma/cancer line (transcriptional resistance of E2F targets)."),
        ("genotype_epistasis", "Selective BRAF V600E inhibitor in a BRAF-V600E melanoma line (acute DUSP6/EGR1/FOSL1/ETV4/5/CCND1 collapse) vs a KRAS-mutant carcinoma line (paradoxical CRAF-MEK-ERK activation)."),
        ("genotype_epistasis", "mTORC1 inhibitor in a PIK3CA/ERBB2-driven breast line (strong SREBF1/2 lipid collapse + IRS2/FOXO rebound) vs a KRAS-driven line with active MAPK compensation."),
        ("genotype_epistasis", "Nucleolar stress (RNA Pol I or 60S ribosome subunit KD) in a TP53-WT diploid epithelial line (strong CDKN1A/MDM2/BTG2/GDF15/RPS27L + DREAM/E2F shutdown) vs a TP53-mutant hematopoietic or carcinoma line."),
        ("genotype_epistasis", "Electrophilic oxidative drug in a KEAP1-WT line (sharp de novo NQO1/TXNRD1/GCLM/HMOX1/SLC7A11 induction) vs a KEAP1-mutant lung adenocarcinoma line (constitutively saturated baseline NRF2)."),
        ("genotype_epistasis", "PARP or ATR inhibitor in an ATM/BRCA-deficient cancer line (severe replication collapse, DNA damage & ISG/apoptosis) vs a homologous-recombination-proficient line (mild checkpoint shift)."),
        ("lineage_wiring", "Same essential splicing or translation gene knockdown in an adherent colorectal epithelial cell line vs a suspension T-cell leukemia (lymphoid) lineage: why epithelial keratins (KRT8/18/19), EPCAM, CDH1, and S100A6 must be omitted in T-cells in favor of lymphoid MYC/GATA3/BCL11B/TCR/NOTCH1/cell-cycle axes."),
        ("lineage_wiring", "BET/BRD4 inhibitor in a T-cell leukemia or myeloma lineage (collapse of MYC, BCL2, lineage super-enhancers) vs a solid-tumor epithelial line (HEXIM1 rebound + epithelial enhancer shifts)."),
        ("lineage_wiring", "Metabolic or nuclear-receptor agonist (RXR/PPAR/FXR) in a hepatocyte lineage (HNF4A-permissive lipid, bile-acid, apolipoprotein, FAO genes) vs a neural/glioma or lymphoid lineage."),
        ("lineage_wiring", "ERBB2/EGFR kinase inhibitor in an ERBB2-amplified breast line vs a non-amplified glioma or melanoma line."),
        ("anti_hub_specificity", "Why RXR/LXR agonist treatment (e.g., bexarotene) should predict ABCA1, ANGPTL4, CPT1A, LPCAT3, PLIN2, RARB, SCD UP and CCND1 DOWN, while STRICTLY avoiding generic p53 (FDXR, RPS27L, MDM2) and mitotic (CENPF, BIRC5, MCM3/5/7, S100A6) dumping."),
        ("anti_hub_specificity", "Why selective MET or FGFR kinase inhibition should predict ERK immediate-early suppression (DUSP6, EGR1, FOSL1, CCN2, CCND1, ERRFI1, PHLDA1 DOWN) and TXNIP UP, while restraining generic DNA-damage/p53 and mitotic hub lists."),
        ("anti_hub_specificity", "Why glucocorticoid receptor activation should predict FKBP5, TSC22D3, DUSP1, SGK1, PER1 UP and NF-kB cytokines DOWN without emitting cell-cycle/MCM/CENPF or p53 stress hubs."),
        ("anti_hub_specificity", "Why N-glycosylation enzyme loss should prioritize specific ER UPR chaperones/foldases (HSPA5, HSP90B1, CALR, CANX, HERPUD1, CRELD2, DNAJB9, DNAJC3, DDIT3, PDIA4) over generic mitotic arrest lists."),
        ("anti_hub_specificity", "Why AP-2 endocytosis disruption should prioritize SREBF2 cholesterol synthesis & iron uptake (HMGCR, HMGCS1, LDLR, INSIG1, IDI1, FDFT1, FDPS, DHCR7, TFRC) over generic p53/S100A6/MCM hubs."),
        ("anti_hub_specificity", "Why KEAP1-CUL3 disruption should prioritize specific NRF2 antioxidant/glutathione genes (NQO1, TXNRD1, GCLM, GSR, SLC7A11, FTH1, PRDX1, PGD, SQSTM1) rather than generic cell-cycle arrest."),
        ("anti_hub_specificity", "Why proteasome subunit knockdown should prioritize NFE2L1 proteasome bounce-back (PSMA/PSMB/PSMC/PSMD) + HSF1 chaperones + UPR rather than generic mitotic genes."),
        ("anti_hub_specificity", "Why mTORC1 inhibition (rapalogs) should prioritize SREBF1/2 lipogenic/cholesterol downregulation (ACLY, FASN, HMGCR, HMGCS1, LDLR, INSIG1, SQLE) and IRS2/TXNIP upregulation rather than generic p53 DNA-damage genes."),
        ("anti_hub_specificity", "Why aminoacyl-tRNA synthetase or mitochondrial insertase/OXPHOS knockdown should prioritize ATF4/ISR amino-acid & serine-one-carbon genes (ASNS, CHAC1, DDIT3, DDIT4, PHGDH, PSAT1, PCK2, MTHFD2, SLC7A11, SLC7A5, TRIB3) over generic mitotic hubs."),
        ("anti_hub_specificity", "Why HOPS/lysosomal-fusion disruption should prioritize TFEB CLEAR lysosomal/autophagy genes (LAMP1, CTSA, HEXA, MCOLN1, NPC2, SQSTM1, TPP1) rather than p53/MCM/CENPF hubs."),
        ("anti_hub_specificity", "Why non-cytotoxic GPCR, ion-channel, or NSAID/COX modulators at moderate dose should yield selective, restrained metabolic/signaling/ER-Ca2+ genes rather than 35+ generic cell-cycle/p53 genes."),
    ]
    for ctype, sc in curated:
        add(ctype, sc)

    # 2. Systematic cross-pairs generated from Modules 1, 2, 3 to reach ~400 high-diversity scenarios
    reg_list = list(regulons)
    br_list = list(bridges)
    epi_list = [c for c in contexts if c.get("category") == "epistasis"]
    lin_list = [c for c in contexts if c.get("category") == "lineage"]
    dc_list = [c for c in contexts if c.get("category") == "drug_class"]

    # 2a. 95 bridge-vs-bridge differential contrasts (distinct activated regulons)
    br_pairs_seen = set()
    for _ in range(300):
        if len(br_pairs_seen) >= 95 or len(br_list) < 2:
            break
        a, b = rng.sample(br_list, 2)
        ra, rb = set(a.get("activated_regulons", [])), set(b.get("activated_regulons", []))
        if ra == rb:
            continue
        pair_key = tuple(sorted((a["id"], b["id"])))
        if pair_key in br_pairs_seen:
            continue
        br_pairs_seen.add(pair_key)
        add(
            "same_organelle_diff_regulon",
            f"Compare loss-of-function of '{a['process_or_complex']}' (activates {', '.join(a.get('activated_regulons', []))}; markers e.g. {', '.join(a.get('canonical_up_genes', [])[:5])}) "
            f"versus '{b['process_or_complex']}' (activates {', '.join(b.get('activated_regulons', []))}; markers e.g. {', '.join(b.get('canonical_up_genes', [])[:5])}): "
            f"contrast their exact sensors, TF regulons, directional HGNC markers, and what overlapping generic genes NOT to confuse."
        )

    # 2b. 95 drug-class vs drug-class / anti-hub specificity contrasts
    dc_pairs_seen = set()
    for _ in range(300):
        if len(dc_pairs_seen) >= 95 or len(dc_list) < 2:
            break
        a, b = rng.sample(dc_list, 2)
        pair_key = tuple(sorted((a["id"], b["id"])))
        if pair_key in dc_pairs_seen:
            continue
        dc_pairs_seen.add(pair_key)
        add(
            "anti_hub_specificity",
            f"Differentiate the transcriptional response to '{a['title']}' versus '{b['title']}': "
            f"contrast primary signaling/metabolic regulons, specific upregulated vs downregulated HGNC genes, and whether generic p53/mitotic hubs should be included or suppressed for each class."
        )

    # 2c. 90 perturbation x genotype epistasis counterfactuals
    ge_seen = set()
    pert_pool = [(d["id"], d["title"], "drug treatment") for d in dc_list] + [(b["id"], b["process_or_complex"], "genetic knockdown") for b in br_list[:45]]
    for _ in range(300):
        if len(ge_seen) >= 90 or not epi_list or not pert_pool:
            break
        p_id, p_name, p_kind = rng.choice(pert_pool)
        e = rng.choice(epi_list)
        if (p_id, e["id"]) in ge_seen:
            continue
        ge_seen.add((p_id, e["id"]))
        add(
            "genotype_epistasis",
            f"Counterfactual genotype epistasis: how does the transcriptional response to {p_kind} targeting '{p_name}' change under genotype context '{e['title']}' compared with wild-type baseline? "
            f"Specify which HGNC marker modules disappear, which compensatory/alternative regulons emerge, and exact directional flips."
        )

    # 2d. 80 lineage-wiring & regulon-specificity contrasts (especially emphasizing hematopoietic vs epithelial vs neural/hepatic)
    lr_seen = set()
    for _ in range(250):
        if len(lr_seen) >= 80 or not lin_list or not reg_list:
            break
        l1, l2 = rng.sample(lin_list, 2)
        r = rng.choice(reg_list)
        key = (l1["id"], l2["id"], r["id"])
        if key in lr_seen:
            continue
        lr_seen.add(key)
        add(
            "lineage_wiring",
            f"Compare activation or perturbation of transcriptional program '{r['program_name']}' in '{l1['title']}' versus '{l2['title']}': "
            f"identify conserved core HGNC markers versus lineage-specific or transcriptionally absent genes across the two cell types."
        )

    return seeds


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--module", choices=["regulons", "bridges", "context", "contrastive", "all"], default="all")
    ap.add_argument("--dry_run", action="store_true", help="Run 1 small batch per selected module for quality inspection")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--effort", type=str, default="medium")
    args = ap.parse_args()

    hgnc = load_hgnc_metadata()
    hgnc_upper = set(hgnc.keys())
    no_kd_genes, _ = load_no_kd_holdouts()
    collectri = load_collectri(hgnc_upper)
    corum_c2g, _ = load_corum_gene_index(hgnc_upper)
    hallmarks, reactome, _ = load_pathway_indexes(hgnc_upper)
    print(f"[Anchors] HGNC={len(hgnc_upper)} CollecTRI_TFs={len(collectri)} CORUM={len(corum_c2g)} Hallmarks={len(hallmarks)} Reactome={len(reactome)}", flush=True)

    out_dir = OUT_DIR / ("dryrun" if args.dry_run else "modules")
    out_dir.mkdir(parents=True, exist_ok=True)

    # 1. REGULONS
    reg_path = out_dir / "regulon_atlas_v5.jsonl"
    if args.module in ("regulons", "all"):
        specs = REGULON_SPECS[:5] if args.dry_run else REGULON_SPECS
        items = [(s[0], _build_regulon_anchor_text(s, collectri, hallmarks, reactome, no_kd_genes)) for s in specs]

        def val_reg(o: dict[str, Any], iid: str) -> tuple[bool, str]:
            if str(o.get("id", "")).strip() != iid:
                return False, "id_mismatch"
            for k in ("program_name", "upstream_genetic_triggers", "upstream_drug_triggers", "context_gating", "negative_boundary", "causal_reasoning_chain"):
                v = str(o.get(k, "")).strip()
                if len(v) < 25:
                    return False, f"short_{k}"
                if FORBIDDEN_DATASET_RE.search(v):
                    return False, f"dataset_mention_{k}"
            o["master_regulators"] = sanitize_hgnc_list(o.get("master_regulators"), hgnc_upper, 8)
            o["canonical_up_markers"] = sanitize_hgnc_list(o.get("canonical_up_markers"), hgnc_upper, 18)
            o["canonical_down_markers"] = sanitize_hgnc_list(o.get("canonical_down_markers"), hgnc_upper, 14)
            if len(o["canonical_up_markers"]) < 5:
                return False, "too_few_up_markers"
            return True, "ok"

        _run_batched_synthesis("Module1-Regulons", items, SYS_REGULON, reg_path, val_reg, batch_size=5, workers=args.workers, reasoning_effort=args.effort)

    # 2. BRIDGES
    br_path = out_dir / "process_complex_bridges_v5.jsonl"
    if args.module in ("bridges", "all"):
        specs = BRIDGE_SPECS[:5] if args.dry_run else BRIDGE_SPECS
        items = [(s[0], _build_bridge_anchor_text(s, corum_c2g, reactome, no_kd_genes)) for s in specs]

        def val_br(o: dict[str, Any], iid: str) -> tuple[bool, str]:
            if str(o.get("id", "")).strip() != iid:
                return False, "id_mismatch"
            for k in ("process_or_complex", "biochemical_failure", "sensor_and_tf_bridge", "subunit_compensation", "reasoning_pitfalls"):
                v = str(o.get(k, "")).strip()
                if len(v) < 20:
                    return False, f"short_{k}"
                if FORBIDDEN_DATASET_RE.search(v):
                    return False, f"dataset_mention_{k}"
            o["key_subunits_or_enzymes"] = [g for g in sanitize_hgnc_list(o.get("key_subunits_or_enzymes"), hgnc_upper, 12) if g not in no_kd_genes]
            o["canonical_up_genes"] = sanitize_hgnc_list(o.get("canonical_up_genes"), hgnc_upper, 14)
            o["canonical_down_genes"] = sanitize_hgnc_list(o.get("canonical_down_genes"), hgnc_upper, 12)
            if len(o["canonical_up_genes"]) + len(o["canonical_down_genes"]) < 4:
                return False, "too_few_genes"
            return True, "ok"

        _run_batched_synthesis("Module2-Bridges", items, SYS_BRIDGE, br_path, val_br, batch_size=5, workers=args.workers, reasoning_effort=args.effort)

    # 3. CONTEXT (Epistasis + Lineage + Drug Classes)
    ctx_path = out_dir / "context_epistasis_v5.jsonl"
    if args.module in ("context", "all"):
        ctx_items: list[tuple[str, str]] = []
        ep_src = EPISTASIS_SPECS[:2] if args.dry_run else EPISTASIS_SPECS
        ln_src = LINEAGE_SPECS[:2] if args.dry_run else LINEAGE_SPECS
        dc_src = DRUG_CLASS_SPECS[:2] if args.dry_run else DRUG_CLASS_SPECS
        for iid, desc in ep_src:
            ctx_items.append((iid, f"- ID: {iid} | category: epistasis\n  Topic: {desc}"))
        for iid, desc in ln_src:
            ctx_items.append((iid, f"- ID: {iid} | category: lineage\n  Topic: {desc}"))
        for iid, desc in dc_src:
            ctx_items.append((iid, f"- ID: {iid} | category: drug_class\n  Topic: {desc}"))

        def val_ctx(o: dict[str, Any], iid: str) -> tuple[bool, str]:
            if str(o.get("id", "")).strip() != iid:
                return False, "id_mismatch"
            for k in ("title", "mechanistic_core", "transcriptional_gating_rules", "cytotoxic_vs_selective_note", "reasoning_example"):
                v = str(o.get(k, "")).strip()
                if len(v) < 25:
                    return False, f"short_{k}"
                if FORBIDDEN_DATASET_RE.search(v):
                    return False, f"dataset_mention_{k}"
            o["signature_up_genes"] = sanitize_hgnc_list(o.get("signature_up_genes"), hgnc_upper, 14)
            o["signature_down_genes"] = sanitize_hgnc_list(o.get("signature_down_genes"), hgnc_upper, 14)
            return True, "ok"

        _run_batched_synthesis("Module3-Context", ctx_items, SYS_CONTEXT, ctx_path, val_ctx, batch_size=5, workers=args.workers, reasoning_effort=args.effort)

    # 4. CONTRASTIVE & COUNTERFACTUAL REASONING
    con_path = out_dir / "contrastive_reasoning_v5.jsonl"
    if args.module in ("contrastive", "all"):
        reg_rows = [json.loads(l) for l in reg_path.read_text().splitlines() if l.strip()] if reg_path.exists() else []
        br_rows = [json.loads(l) for l in br_path.read_text().splitlines() if l.strip()] if br_path.exists() else []
        ctx_rows = [json.loads(l) for l in ctx_path.read_text().splitlines() if l.strip()] if ctx_path.exists() else []
        seeds = build_contrastive_seeds(reg_rows, br_rows, ctx_rows)
        if args.dry_run:
            seeds = seeds[:6]

        def val_con(o: dict[str, Any], iid: str) -> tuple[bool, str]:
            if str(o.get("id", "")).strip() != iid:
                return False, "id_mismatch"
            for k in ("question", "think_trace", "concise_answer"):
                v = str(o.get(k, "")).strip()
                if len(v) < 40:
                    return False, f"short_{k}"
                if FORBIDDEN_DATASET_RE.search(v):
                    return False, f"dataset_mention_{k}"
            if len(str(o.get("think_trace", "")).split()) < 70:
                return False, "shallow_think_trace"
            o["key_genes_a"] = sanitize_hgnc_list(o.get("key_genes_a"), hgnc_upper, 12)
            o["key_genes_b"] = sanitize_hgnc_list(o.get("key_genes_b"), hgnc_upper, 12)
            return True, "ok"

        _run_batched_synthesis(
            "Module4-Contrastive",
            seeds,
            SYS_CONTRASTIVE,
            con_path,
            val_con,
            batch_size=10,
            workers=args.workers,
            reasoning_effort="low",
            max_tokens=14000,
        )


if __name__ == "__main__":
    main()
