import json
from pathlib import Path

BASE_DIR = Path(__file__).resolve().parent
compounds = json.loads((BASE_DIR / "compounds.json").read_text(encoding="utf-8"))

# Exact target library depths S from Table M.4 of cellgemma-report.pdf
DECODER_TARGET_DEPTHS = {
    "norman": 12441.0,
    "rpe1": 12142.0,
    "k562": 12142.0,
    "parse": 52998.0,
    "dong": 2856.0,
    "tahoe": 1543.0,
}

# Pre-registered biological readout gene modules (defined BEFORE running CellGemma)
GENE_MODULES = {
    "intrinsic_migration_cytoskeleton": {
        "label": "Axis 1: Intrinsic Migration & Cytoskeletal Guidance",
        "description": "Focal adhesion, FN-integrin signaling, actin polymerization, and microtubule growth-cone extension (Mukhatyar et al., Biomaterials 2011; Thesis Ch. 3 & Appendix D).",
        "genes": [
            "RAC1", "CDC42", "ACTB", "ACTG1", "ARPC2", "ARPC3", "CFL1", "VIM",
            "MAP1B", "STMN1", "TUBB3", "PTK2", "PXN", "VCL", "TLN1",
            "ITGAV", "ITGA5", "ITGB1", "MYH9", "RHOA", "PAK1", "ROCK1", "ROCK2",
        ],
    },
    "collective_migration_ecm_guidance": {
        "label": "Axis 2: Collective Migration, Chemotaxis & ECM Tunneling (Bands of Bungner)",
        "description": "Collective Schwann cell cord sorting (EphB2/N-cadherin), chemotactic guidance, and basement membrane/ECM remodeling required to bridge long nerve gaps.",
        "genes": [
            "CDH2", "CDH19", "EPHB2", "EFNB2", "CD44", "FN1", "LAMA2", "LAMB1",
            "LAMC1", "MMP2", "MMP9", "MMP14", "PLAU", "PLAUR", "SERPINE1",
            "CXCR4", "CXCL12", "SLIT2", "ROBO1", "NRP1", "ITGA6", "POSTN", "TNC",
        ],
    },
    "repair_schwann_neurotrophic": {
        "label": "Axis 3: Repair Schwann Cell & Neurotrophic Support",
        "description": "c-Jun repair master transcriptional program, neurotrophin secretion, axonal regeneration support, and Mukhatyar et al. (ABME 2014) Week 3 qRT-PCR repair markers.",
        "genes": [
            "JUN", "SOX2", "BDNF", "NGF", "GDNF", "NTF3", "NGFR", "SHH",
            "OLIG1", "VEGFA", "GAP43", "NRG1", "GFRA1", "STAT3", "ATF3", "ARTN", "NTRK2", "NTRK3",
        ],
    },
    "myelination_maturation": {
        "label": "Axis 4: Myelination & Functional Cable Maturation",
        "description": "Late-stage Schwann cell myelination master transcription factors, structural myelin proteins, and lipid biosynthesis governing conduction velocity (Thesis Ch. 4 & Appendix D Week 20).",
        "genes": [
            "EGR2", "SOX10", "POU3F1", "MPZ", "MBP", "PMP22", "MAG", "PRX",
            "PLP1", "MAL", "DRP2", "CNP", "DAG1", "SREBF1", "HMGCR", "NAB1", "NAB2", "S100B",
        ],
    },
    "proliferative_dediff_erbb": {
        "label": "Proliferative / Non-Myelinating ErbB Axis (Repressed on Aligned Fibers)",
        "description": "ErbB2/ErbB3 proliferation markers downregulated on aligned fibers in Mukhatyar et al. (ABME 2014) as Schwann cells transition toward myelination.",
        "genes": ["ERBB2", "ERBB3", "MKI67", "TOP2A", "CCND1", "CDK4", "MYC", "PCNA"],
    },
    "macrophage_phase1_proinflam": {
        "label": "Axis 5A: Phase-1 Wallerian Pro-Inflammatory & Macrophage Recruitment",
        "description": "Day 5 pro-inflammatory cytokine & chemokine cascade (Mukhatyar et al., ABME 2014; Mokarram et al., Biomaterials 2012 M1 axis).",
        "genes": [
            "CCL2", "CCL3", "CCL4", "CXCL8", "CXCL10", "TNF", "IL1A", "IL1B",
            "IL6", "NFKBIA", "PTGS2", "ICAM1", "STAT1", "GBP1", "IRF1", "ISG15",
        ],
    },
    "macrophage_phase2_m2_repair": {
        "label": "Axis 5B: Phase-2 M2 Pro-Repair Macrophage Polarization",
        "description": "IL-4-driven M2 pro-healing macrophage markers promoting Schwann cell migration and axon regeneration (Mokarram, Mukhatyar, Bellamkonda, Biomaterials 2012).",
        "genes": [
            "MRC1", "CD163", "TGFB1", "IL10", "FN1", "SPP1", "TGM2",
            "STAT6", "CCL18", "CCL22", "PPARG", "MERTK", "MS4A4A", "CD209",
        ],
    },
}

# Exact Week 3 qRT-PCR panel from Mukhatyar Thesis Ch. 4 (ABME 2014)
THESIS_QPCR_PANEL = ["BDNF", "NTF3", "FN1", "LAMA1", "LAMA2", "ERBB2", "ERBB3", "NGFR", "NRG1", "NGF", "IL1B", "TNF", "IL6"]

conditions = []

# ==============================================================================
# ARM 1: Virtual CRISPRa Neurotrophin, Migration-Driver & Combinatorial Screen
# Decoder: norman (single & pairwise CRISPRa), Baseline: Human Schwann Cells
# ==============================================================================
arm1_single = [
    # Neurotrophins
    ("NTF3", "neurotrophin", "Neurotrophin-3 (Thesis Appendix D exogenous delivery pick)"),
    ("BDNF", "neurotrophin", "Brain-derived neurotrophic factor (Ch. 4 qRT-PCR upregulated ~2x)"),
    ("NGF", "neurotrophin", "Nerve growth factor (Ch. 4 hypothesized TNF/IL1B downstream target)"),
    ("NTF4", "neurotrophin", "Neurotrophin-4/5 (TrkB ligand)"),
    # GDNF family & neuropoietic / trophic growth factors
    ("GDNF", "trophic_factor", "Glial cell line-derived neurotrophic factor"),
    ("NRTN", "trophic_factor", "Neurturin (GDNF family)"),
    ("ARTN", "trophic_factor", "Artemin (GDNF family, sensory/Schwann repair)"),
    ("CNTF", "trophic_factor", "Ciliary neurotrophic factor"),
    ("LIF", "trophic_factor", "Leukemia inhibitory factor"),
    ("NRG1", "trophic_factor", "Neuregulin-1 (Ch. 4 qRT-PCR; canonical Schwann cell ErbB2/3 ligand)"),
    ("FGF2", "trophic_factor", "Basic fibroblast growth factor (used in Schwann cell expansion)"),
    ("VEGFA", "trophic_factor", "Vascular endothelial growth factor A (angiogenic nerve bridge cue)"),
    ("IGF1", "trophic_factor", "Insulin-like growth factor 1"),
    ("HGF", "trophic_factor", "Hepatocyte growth factor (Schwann cell migration/repair)"),
    ("TGFB1", "trophic_factor", "Transforming growth factor beta-1 (Schwann migration & sorting)"),
    # Master Schwann-cell repair, migration & myelination regulators
    ("JUN", "master_regulator", "c-Jun (canonical master TF of repair Schwann cell phenotype)"),
    ("SOX2", "master_regulator", "SOX2 (EphB2-dependent collective Schwann cell migration sorting TF)"),
    ("STAT3", "master_regulator", "STAT3 (long-term survival & repair Schwann cell maintenance TF)"),
    ("EGR2", "master_regulator", "EGR2/Krox20 (canonical master TF of Schwann cell myelination)"),
    ("SOX10", "master_regulator", "SOX10 (lineage master regulator of Schwann cell myelination)"),
    ("EPHB2", "migration_driver", "EphB2 receptor (drives collective Schwann cell cord formation via N-cadherin)"),
    ("CDH2", "migration_driver", "N-cadherin (mediates collective Schwann cell migration & Bands of Bungner)"),
    # Negative controls (non-neural null calibration)
    ("ALB", "negative_control", "Albumin (hepatocyte negative control)"),
    ("HBB", "negative_control", "Hemoglobin beta (erythroid negative control)"),
    ("MYOD1", "negative_control", "MyoD1 (skeletal muscle lineage negative control)"),
]

for gene, subgroup, note in arm1_single:
    conditions.append({
        "id": f"arm1_crispra_{gene}",
        "arm": "arm1_crispra_screen",
        "subgroup": subgroup,
        "label": f"CRISPRa: {gene}",
        "dataset": "norman",
        "baseline": "schwann_cells",
        "perturbation_kind": "activation",
        "genes": [gene],
        "note": note,
    })

arm1_combos = [
    (["NTF3", "BDNF"], "combo_neurotrophin", "Dual neurotrophin: NT-3 (migration) + BDNF (myelination) - Thesis Appendix D p.155 hypothesis"),
    (["NTF3", "GDNF"], "combo_neurotrophin", "Dual trophic: NT-3 + GDNF"),
    (["NTF3", "NRG1"], "combo_neurotrophin", "Dual trophic: NT-3 + Neuregulin-1"),
    (["NTF3", "EGR2"], "combo_novel_pareto", "Novel migration+myelination pair: NT-3 + Krox20/EGR2"),
    (["NTF3", "SOX10"], "combo_novel_pareto", "Novel migration+myelination pair: NT-3 + SOX10"),
    (["NTF3", "JUN"], "combo_novel_pareto", "Novel migration+repair pair: NT-3 + c-Jun"),
    (["NTF3", "EPHB2"], "combo_novel_migration", "Novel dual migration pair: NT-3 + EphB2 collective cord sorting"),
    (["BDNF", "GDNF"], "combo_neurotrophin", "Dual neurotrophin comparator: BDNF + GDNF"),
]

for genes_pair, subgroup, note in arm1_combos:
    gstr = "_".join(genes_pair)
    conditions.append({
        "id": f"arm1_crispra_{gstr}",
        "arm": "arm1_crispra_screen",
        "subgroup": subgroup,
        "label": f"CRISPRa: {' + '.join(genes_pair)}",
        "dataset": "norman",
        "baseline": "schwann_cells",
        "perturbation_kind": "activation",
        "genes": genes_pair,
        "note": note,
    })

# ==============================================================================
# ARM 2: Virtual CRISPRi Receptor & FN-Integrin / Migration Dissection
# Decoder: rpe1 (adherent non-hematopoietic human CRISPRi), Baseline: Human Schwann Cells
# ==============================================================================
arm2_kd = [
    ("NTRK3", "neurotrophin_receptor", "TrkC (primary NT-3 high-affinity receptor - Thesis Ch. 5 p.134)"),
    ("NTRK2", "neurotrophin_receptor", "TrkB (BDNF/NT-4 receptor)"),
    ("NTRK1", "neurotrophin_receptor", "TrkA (NGF receptor)"),
    ("NGFR", "neurotrophin_receptor", "p75NTR (upregulated >4x on aligned fibers in Ch. 4 qRT-PCR)"),
    ("GFRA1", "neurotrophin_receptor", "GDNF receptor alpha-1"),
    ("ERBB2", "erbb_receptor", "ErbB2 (downregulated on aligned fibers in Ch. 4 qRT-PCR - myelination switch)"),
    ("ERBB3", "erbb_receptor", "ErbB3 (downregulated on aligned fibers in Ch. 4 qRT-PCR - myelination switch)"),
    ("FN1", "fn_integrin_axis", "Fibronectin (Ch. 3 Biomaterials 2011 serum FN depletion analog)"),
    ("ITGAV", "fn_integrin_axis", "Integrin alpha-v (Ch. 3 p.66 hypothesized Schwann FN migration receptor)"),
    ("ITGA5", "fn_integrin_axis", "Integrin alpha-5 (canonical alpha5-beta1 FN receptor comparator)"),
    ("ITGB1", "fn_integrin_axis", "Integrin beta-1 (shared FN/laminin/radial sorting integrin subunit)"),
    ("ITGA6", "laminin_integrin", "Integrin alpha-6 (laminin-binding non-FN comparator)"),
    ("PTK2", "fn_integrin_axis", "Focal adhesion kinase FAK (downstream FN-integrin mechanotransduction)"),
    ("EPHB2", "collective_migration_kd", "EphB2 knockdown (tests collective Schwann cord sorting dependency)"),
    ("RAC1", "cytoskeleton_kd", "RAC1 knockdown (tests actin-driven migration & radial sorting dependency)"),
    ("ALB", "negative_control", "Albumin negative control KD"),
    ("HBB", "negative_control", "Hemoglobin beta negative control KD"),
]

for gene, subgroup, note in arm2_kd:
    conditions.append({
        "id": f"arm2_crispri_{gene}",
        "arm": "arm2_crispri_dissection",
        "subgroup": subgroup,
        "label": f"CRISPRi: {gene}",
        "dataset": "rpe1",
        "baseline": "schwann_cells",
        "perturbation_kind": "knockdown",
        "genes": [gene],
        "note": note,
    })

# ==============================================================================
# ARM 3: In-Distribution Cytokine Calibration (Macrophages + Schwann Cells)
# Decoder: parse (PBMC/myeloid cytokine screen)
# Anchors Mokarram/Mukhatyar Biomaterials 2012 & Mukhatyar ABME 2014
# ==============================================================================
arm3_mac = [
    (["TNF"], "aligned_fiber_d5", "TNF-alpha (elevated across all segments on aligned fibers, ABME 2014)"),
    (["IL1A"], "aligned_fiber_d5", "IL-1alpha (elevated proximal & distal on aligned fibers, ABME 2014)"),
    (["IL1B"], "aligned_fiber_d5", "IL-1beta (present throughout conduit, hypothesized autocrine TNF target)"),
    (["IL6"], "aligned_fiber_d5", "IL-6 (elevated distal on aligned fibers, ABME 2014)"),
    (["TNF", "IL1A", "IL6"], "aligned_fiber_cocktail", "Aligned-fiber Day 5 elevated cytokine triad (ABME 2014)"),
    (["IL4"], "m2_repair_mokarram", "IL-4 M2 pro-repair macrophage cue (Mokarram, Mukhatyar, Biomaterials 2012)"),
    (["IFNG"], "m1_proinflam_mokarram", "IFN-gamma M1 macrophage cue (Mokarram, Mukhatyar, Biomaterials 2012)"),
    (["IL10"], "phase2_resolution", "IL-10 Phase-2 anti-inflammatory control (undetected at Day 5)"),
    (["IL2"], "negative_control", "IL-2 undetected control from Day 5 cytokine array"),
]

for genes_list, subgroup, note in arm3_mac:
    gstr = "_".join(genes_list)
    conditions.append({
        "id": f"arm3_mac_cyto_{gstr}",
        "arm": "arm3_cytokine_macrophage",
        "subgroup": subgroup,
        "label": f"Macrophage + {'+'.join(genes_list)}",
        "dataset": "parse",
        "baseline": "macrophages",
        "perturbation_kind": "cytokine",
        "genes": genes_list,
        "note": note,
    })

arm3_sc = [
    (["TNF"], "aligned_fiber_d5", "Schwann cell + TNF-alpha (tests autocrine IL1B/NGF/NGFR hypothesis, ABME 2014)"),
    (["IL1A"], "aligned_fiber_d5", "Schwann cell + IL-1alpha"),
    (["IL1B"], "aligned_fiber_d5", "Schwann cell + IL-1beta"),
    (["IL6"], "aligned_fiber_d5", "Schwann cell + IL-6"),
    (["TNF", "IL1A", "IL6"], "aligned_fiber_cocktail", "Schwann cell + Aligned-fiber Day 5 cytokine triad"),
]

for genes_list, subgroup, note in arm3_sc:
    gstr = "_".join(genes_list)
    conditions.append({
        "id": f"arm3_sc_cyto_{gstr}",
        "arm": "arm3_cytokine_schwann",
        "subgroup": subgroup,
        "label": f"Schwann + {'+'.join(genes_list)}",
        "dataset": "parse",
        "baseline": "schwann_cells",
        "perturbation_kind": "cytokine",
        "genes": genes_list,
        "note": note,
    })

# ==============================================================================
# ARM 4: Novel Small-Molecule Repurposing & Target-Drug Concordance Screen
# Decoder: tahoe (single-cell chemical screen), Baseline: Human Schwann Cells
# Unbiased prompt: Drug name + canonical SMILES + Concentration ONLY (no mechanism text!)
# ==============================================================================
for c in compounds:
    slug = c["name"].lower().replace(" ", "_").replace(",", "").replace("-", "_")
    conditions.append({
        "id": f"arm4_drug_{slug}",
        "arm": "arm4_small_molecule_screen",
        "subgroup": c["category"],
        "label": f"Drug: {c['name']} ({c['concentration']})",
        "dataset": "tahoe",
        "baseline": "schwann_cells",
        "perturbation_kind": "drug",
        "drug_name": c["name"],
        "smiles": c["smiles"],
        "concentration": c["concentration"],
        "cid": c["cid"],
        "note": c["description"],
    })

study = {
    "title": "In Silico CRISPRa/CRISPRi and Pharmacological Virtual Screening of Neurotrophins, Migration Pathways, and Cytokine Cascades in Peripheral Nerve Repair",
    "repeats_per_condition": 10,
    "temperature": 0.7,
    "max_new_tokens": 2048,
    "decoder_target_depths": DECODER_TARGET_DEPTHS,
    "gene_modules": GENE_MODULES,
    "thesis_qpcr_panel": THESIS_QPCR_PANEL,
    "n_conditions": len(conditions),
    "conditions": conditions,
}

out_path = BASE_DIR / "study_design.json"
out_path.write_text(json.dumps(study, indent=2), encoding="utf-8")

# Summary breakdown
from collections import Counter
arm_counts = Counter(c["arm"] for c in conditions)
print(f"Saved pre-registered study design to {out_path}")
print(f"Total conditions: {len(conditions)} (x {study['repeats_per_condition']} repeats = {len(conditions)*study['repeats_per_condition']} virtual cells)")
for arm, cnt in arm_counts.items():
    print(f"  {arm:30s}: {cnt} conditions")
