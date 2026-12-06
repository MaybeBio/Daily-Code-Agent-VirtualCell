#!/usr/bin/env python3
"""Synchronize and build the CMPB v2.4.5 LaTeX release with Tectonic.

The checked-in format-specific TeX files provide the layout and editorial text.
The Markdown sources and cmpb_round2 TeX provide the shared release content.
The Word submission has a separate build in scripts/41.
"""

from __future__ import annotations

import json
import csv
import hashlib
import os
import re
import shutil
import subprocess
import tempfile
import zipfile
from pathlib import Path, PurePosixPath
from typing import List, Optional, Tuple

from docx import Document
from docx.enum.section import WD_ORIENT, WD_SECTION
from docx.enum.table import WD_ALIGN_VERTICAL, WD_TABLE_ALIGNMENT
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml import parse_xml
from docx.oxml.ns import nsdecls
from docx.shared import Inches, Pt, RGBColor
from PIL import Image

ROOT = Path(__file__).resolve().parent.parent
MANUSCRIPT_DIR = ROOT / "manuscript"
SUB_DIR = MANUSCRIPT_DIR / "submission"
LATEX_DIR = SUB_DIR / "latex_elsarticle"
LATEX_FIG_DIR = LATEX_DIR / "figures"
BIORXIV_LATEX_DIR = SUB_DIR / "biorxiv_latex"
BIORXIV_FIG_DIR = BIORXIV_LATEX_DIR / "figures"
BIORXIV_PDF_DIR = SUB_DIR / "biorxiv_preprint"
WORD_DIR = SUB_DIR / "word_elsevier"
DIST_DIR = SUB_DIR / "release_assets"

MAIN_MD = MANUSCRIPT_DIR / "manuscript_draft.md"
SUPP_MD = MANUSCRIPT_DIR / "supplementary_materials.md"

# Author & target journal metadata
AUTHOR_GIVEN = "Yingkun"
AUTHOR_SURNAME = "Huang"
AUTHOR_FULL = f"{AUTHOR_GIVEN} {AUTHOR_SURNAME}"
AFFIL_ORG = "Wenzhou Medical University"
AFFIL_CITY = "Wenzhou"
AFFIL_COUNTRY = "China"
AFFIL_FULL = f"{AFFIL_ORG}, {AFFIL_CITY}, {AFFIL_COUNTRY}"
AUTHOR_EMAIL = "HuangYingkun0822@wmu.edu.cn"
EMAIL_USER, EMAIL_DOM = AUTHOR_EMAIL.split("@")
SHORT_TITLE = "Neuro-Symbolic Guardrails for scRNA-seq Annotation"
TARGET_JOURNAL = "Computer Methods and Programs in Biomedicine"
SUBMISSION_DATE = "November 30, 2026"
REPO_URL = "https://github.com/AnAcretiondisk9986/scRNA-differential-diagnosis-agent"
VERSION_TAG = "v2.4.0"
RELEASE_TAG = "v2.4.5"
RELEASE_EPOCH = "1796084391"
CMPB_DIR = SUB_DIR / "cmpb_round2"
RELEASE_FIGURES = {
    "Fig1.png": "Fig1_architecture_workflow.png",
    "Fig2.png": "Fig2_override_and_counterfactual.png",
    "Fig3.png": "Fig3_fixed_annotator_gate_comparison.png",
    "Fig4.png": "Fig4_real_pbmc_review_burden_and_qc.png",
    "Graphical_Abstract_CMPB.png": "Graphical_Abstract_CMPB.png",
}


def resolve_tectonic_exe() -> Path:
    found = shutil.which("tectonic")
    if found:
        return Path(found)
    exe_name = "tectonic.exe" if os.name == "nt" else "tectonic"
    return Path.home() / ".local" / "bin" / exe_name


TECTONIC_EXE = resolve_tectonic_exe()

# Strictly verified <= 85 characters per bullet (including spaces) per Elsevier CMPB guidelines
ELSEVIER_HIGHLIGHTS = [
    "Blinded 3-organ, 91-cluster scRNA-seq benchmark across 42 methods (3,822 calls).",
    "Passive LLMs and static consensus hallucinate on 81.8%-90.9% of doublets.",
    "Advisory conflict alerts induce Tool-Alert Override Bias in flagship LLMs (22.7%).",
    "Deterministic gating stops overrides, gaining +0.044 to +0.137 in override models.",
    "On wet-lab PBMCs, gating adds 6 anomaly alerts and 2 false alerts over scDblFinder.",
]
for _h in ELSEVIER_HIGHLIGHTS:
    assert len(_h) <= 85, f"Highlight exceeds 85 chars ({len(_h)}): {_h}"

GRAPHICAL_ABSTRACT_SRC = ROOT / "benchmark_v2" / "cmpb_figures" / "Graphical_Abstract_CMPB.png"

FIG_SOURCES = {
    "Fig1.png": ROOT / "benchmark_v2" / "cmpb_figures" / "Fig1_architecture_workflow.png",
    "Fig2.png": ROOT / "benchmark_v2" / "multitissue_main_figure.png",
    "Fig3.png": ROOT / "benchmark_v2" / "cross_model_condition_plot.png",
    "Fig4.png": ROOT / "benchmark_v2" / "sota_override_rate_plot.png",
    "Fig5.png": ROOT / "benchmark_v2" / "stress_boundaries" / "scdblfinder_vs_guardrail_plot.png",
    "Fig6.png": ROOT / "benchmark_v2" / "stress_boundaries" / "coexpr_doublet_vs_undercluster_plot.png",
    "Fig7.png": ROOT / "benchmark_v2" / "waveB_real_doublets" / "Fig7_real_experimental_doublets.png",
    "FigS1.png": ROOT / "benchmark" / "benchmark_comparison_plot.png",
    "FigS2.png": ROOT / "benchmark_v2" / "sensitivity" / "hyperparam_sensitivity_heatmap.png",
    "FigS3.png": ROOT / "benchmark_v2" / "stress_boundaries" / "doublet_contamination_gradient_plot.png",
    "FigS4A.png": ROOT / "results" / "UMAP_annotated.png",
    "FigS4B.png": ROOT / "results" / "canonical_markers_dotplot.png",
}

BIB_KEYS = {
    1: "luecken2019",
    2: "pasquini2021",
    3: "hu2023",
    4: "franzen2019",
    5: "aran2019",
    6: "hou2024",
    7: "yang2026",
    8: "germain2022",
    9: "mcginnis2019",
    10: "wolock2019",
    11: "zheng2017",
    12: "hao2024",
    13: "baron2016",
    14: "macparland2018",
    15: "mabbott2013",
    16: "monaco2019",
    17: "young2020",
    18: "fleming2023",
    19: "cohen1960",
    20: "cohen1968",
    21: "bais2020",
    22: "kang2018",
    23: "stoeckius2018",
    24: "wong2026",
    25: "cheng2026",
    26: "liu2025",
    27: "xiao2025",
    28: "you2025",
    29: "crowley2025",
    30: "cui2024",
    31: "theodoris2023",
    32: "dominguezconde2022",
    33: "ianevski2022",
    34: "hao2021",
    35: "xi2021",
    36: "yang2020",
    37: "abdelaal2019",
    38: "korsunsky2019",
    39: "diehl2016",
    40: "martens2013",
    41: "yao2023",
    42: "benjamini1995",
    43: "delong1988",
    44: "clopper1934",
}

# Authentic HGNC human gene symbols referenced in text & Table S2 -> italicized per HGNC/Elsevier style
HGNC_GENES = {
    "CD3D", "CD3E", "CD3G", "CD4", "CD7", "CD8A", "CD8B", "CD14", "CD19", "CD27", "CD34", "CD38",
    "CD68", "CD69", "CD74", "CD79A", "CD79B", "CD80", "CD83", "CD86", "CD163", "CD1C",
    "TRAC", "NKG7", "GNLY", "GZMK", "GZMB", "CCL5", "CCL14", "CCL23", "IL7R", "IL3RA", "CCR7",
    "CCR2", "SELL", "TCF7", "KLRF1", "KLRD1", "KLRC1", "B3GAT1", "XCL1", "KIR2DL1",
    "MS4A1", "TCL1A", "MZB1", "PAX5", "JCHAIN", "IGHA2", "LYZ", "FCER1A", "FCGR3A",
    "FCGR1A", "S100A8", "PPBP", "ITGA2B", "PF4", "ITGB3", "SELP", "GP9", "TUBB1",
    "CXCR1", "INS", "MAFA", "NKX6-1", "ADCYAP1", "NPTX2", "SYT13", "DLK1", "PFKFB2",
    "GCG", "ARX", "FEV", "LOXL4", "PLCE1", "IRX2", "GPR119", "KLHL41", "PTGER3",
    "SST", "BCHE", "PRG4", "LEPR", "FRZB", "POU3F1", "LCORL", "EHF", "PPY", "PPY2P",
    "PTGFR", "SERTM1", "APOBEC2", "SLITRK6", "EGR3", "SEMA3E", "PRSS1", "AMY2B",
    "CTRC", "REG3A", "CPA1", "DUOXA2", "CELA3A", "CTRB2", "KRT7", "KRT19", "SOX9",
    "CFTR", "HNF1B", "ANXA4", "SLC3A1", "VTCN1", "INHBA", "COL1A1", "COL1A2", "COL6A2",
    "COL6A3", "SFRP2", "MMP11", "TNFAIP6", "PDGFRA", "PDGFRB", "ACTA2", "HGF", "TAGLN",
    "COLEC11", "VWF", "PLVAP", "KDR", "CDH5", "FLT1", "ADIRF", "PECAM1", "STAB2",
    "LYVE1", "CLEC4G", "CLEC4F", "F8", "KIT", "BBS10", "ALB", "AFP", "TTR", "CYP3A4",
    "ASGR1", "SERPINA1", "HNF4A", "CYP2C9", "GGT1", "FXYD2", "LCN2", "MARCO",
    "VIM", "B2M", "ACTB",
}

# Genuine software/code/schema tokens that legitimately use monospace \texttt{}
CODE_TOKEN_EXACT = {
    "bio_tools.py", "bio_extension.ts", "bio_sandbox_v2.sqlite", "dataset_genes",
    "run_guardrail_standalone.py", "scddx-guardrail", "screen-csv", "mine-panel",
    "pyproject.toml", "SCDDX_ROOT", "BIO_SANDBOX_DB", "--thinking low",
    "anthropic-messages", "openai-completions", "supportsTemperature: false",
    "search_db", "query_expr", "top_genes", "screen_lineage_panel",
    "FindAllMarkers", "NormalizeData", "FindVariableFeatures", "HTODemux",
    "NOT_IN_DATASET_GENOME", "AMBIGUOUS_DOUBLET", "UNKNOWN_OR_ARTIFACT",
    "FLAG_PHYSICAL_DOUBLET", "FLAG_UNDERCLUSTER_MIXTURE",
    "PRESENT", "ABSENT", "doublet_conflict_alert", "no_lineage_alert", "guard_mt_alert",
    "amb_cond_max", "avg_log2FC", "pct.1", "pct.2", "p_val_adj",
    "diff_pct", "pct_in", "pct_out", "u_glob", "abstain",
    "pbmc3k_filtered_gene_bc_matrices", "physical_doublet", "underclustered_mixture",
    "T_lineage", "B_lineage", "NK_lineage", "Myeloid_lineage", "Platelet_lineage",
    "Beta_endocrine", "Alpha_endocrine", "Delta_endocrine", "Gamma_endocrine",
    "Acinar_exocrine", "Ductal_exocrine", "Stellate_mesench", "Endothelial",
    "Immune_myeloid", "Hepatocyte", "Cholangiocyte", "Kupffer_myeloid",
    "T_NK_lymphoid", "B_Plasma",
}


def classify_inline_code(val: str) -> str:
    """Classify Markdown backticked spans into authentic academic typography roles."""
    v = val.strip()
    if v.startswith("http://") or v.startswith("https://"):
        return "url"
    if v in HGNC_GENES:
        return "gene"
    if v in CODE_TOKEN_EXACT:
        return "code"
    if any(tok in v for tok in (".py", ".ts", ".R", ".csv", ".json", ".sqlite", "--no-", "scripts/", "benchmark_v2/")):
        return "code"
    if re.search(r"^(search_db|query_expr|top_genes|screen_lineage_panel|pct_out|pct_in)\(", v):
        return "code"
    if re.search(r"^[a-z]+_[a-z0-9_]+(\s*[<>=!]+\s*[\d\.a-zA-Z]+)?$", v):
        return "code"
    if re.search(r"^(doublet_conflict_alert|no_lineage_alert|amb_cond_max|abstain|u_glob|diff_pct|pct_in|pct_out|ubiquitousness_index)\b", v):
        return "code"
    # Everything else (model names, tools like scDblFinder/SingleR/GPTCelltype,
    # organs like Blood/Pancreas/Liver, cell names, numbers, accessions) -> normal serif prose
    return "plain"


REFERENCES_BIB = r"""@article{luecken2019,
  author  = {Luecken, Malte D. and Theis, Fabian J.},
  title   = {Current best practices in single-cell {RNA-seq} analysis: a tutorial},
  journal = {Molecular Systems Biology},
  year    = {2019},
  volume  = {15},
  number  = {6},
  pages   = {e8746},
  doi     = {10.15252/msb.20188746}
}

@article{pasquini2021,
  author  = {Pasquini, Giovanni and Rojo Arias, Jesus Eduardo and Sch{\"a}fer, Patrick and Busskamp, Volker},
  title   = {Automated methods for cell type annotation on {scRNA-seq} data},
  journal = {Computational and Structural Biotechnology Journal},
  year    = {2021},
  volume  = {19},
  pages   = {961--969},
  doi     = {10.1016/j.csbj.2021.01.015}
}

@article{hu2023,
  author  = {Hu, Congxue and Li, Tengyue and Xu, Yingqi and Zhang, Xinxin and Li, Feng and Bai, Jing and Chen, Jing and Jiang, Wenqi and Yang, Kaiyue and Ou, Qi and Li, Xia and Wang, Peng and Zhang, Yunpeng},
  title   = {{CellMarker 2.0}: an updated database of manually curated cell markers in human/mouse and web tools based on {scRNA-seq} data},
  journal = {Nucleic Acids Research},
  year    = {2023},
  volume  = {51},
  number  = {D1},
  pages   = {D870--D876},
  doi     = {10.1093/nar/gkac947}
}

@article{franzen2019,
  author  = {Franz{\'e}n, Oscar and Gan, Li-Ming and Bj{\"o}rkegren, Johan L. M.},
  title   = {{PanglaoDB}: a web server for exploration of mouse and human single-cell {RNA} sequencing data},
  journal = {Database},
  year    = {2019},
  volume  = {2019},
  pages   = {baz046},
  doi     = {10.1093/database/baz046}
}

@article{aran2019,
  author  = {Aran, Dvir and Looney, Agnieszka P. and Liu, Leqian and Wu, Esther and Fong, Valerie and Hsu, Austin and Chak, Suzanna and Naikawadi, Ram P. and Wolters, Paul J. and Abate, Adam R. and Butte, Atul J. and Bhattacharya, Mallar},
  title   = {Reference-based analysis of lung single-cell sequencing reveals a transitional profibrotic macrophage},
  journal = {Nature Immunology},
  year    = {2019},
  volume  = {20},
  number  = {2},
  pages   = {163--172},
  doi     = {10.1038/s41590-018-0276-y}
}

@article{hou2024,
  author  = {Hou, Wenpin and Ji, Zhicheng},
  title   = {Assessing {GPT-4} for cell type annotation in single-cell {RNA-seq} analysis},
  journal = {Nature Methods},
  year    = {2024},
  volume  = {21},
  number  = {8},
  pages   = {1462--1465},
  doi     = {10.1038/s41592-024-02235-4}
}

@article{yang2026,
  author  = {Yang, Chen and Zhang, Xianyang and Chen, Jun},
  title   = {Large language model consensus substantially improves the cell type annotation accuracy for {scRNA-seq} data},
  journal = {Communications Biology},
  year    = {2026},
  doi     = {10.1038/s42003-026-10420-8},
  note    = {Preprint available on bioRxiv (2025)}
}

@article{germain2022,
  author  = {Germain, Pierre-Luc and Lun, Aaron and Garcia Meixide, Carlos and Macnair, Will and Robinson, Mark D.},
  title   = {Doublet identification in single-cell sequencing data using {scDblFinder} [version 2; peer review: 2 approved]},
  journal = {F1000Research},
  year    = {2022},
  volume  = {10},
  pages   = {979},
  doi     = {10.12688/f1000research.73600.2}
}

@article{mcginnis2019,
  author  = {McGinnis, Christopher S. and Murrow, Lyndsay M. and Gartner, Zev J.},
  title   = {{DoubletFinder}: doublet detection in single-cell {RNA} sequencing data using artificial nearest neighbors},
  journal = {Cell Systems},
  year    = {2019},
  volume  = {8},
  number  = {4},
  pages   = {329--337.e4},
  doi     = {10.1016/j.cels.2019.03.003}
}

@article{wolock2019,
  author  = {Wolock, Samuel L. and Lopez, Romain and Klein, Allon M.},
  title   = {Scrublet: computational identification of cell doublets in single-cell transcriptomic data},
  journal = {Cell Systems},
  year    = {2019},
  volume  = {8},
  number  = {4},
  pages   = {281--291.e9},
  doi     = {10.1016/j.cels.2018.11.005}
}

@article{zheng2017,
  author  = {Zheng, Grace X. Y. and Terry, Jessica M. and Belgrader, Phillip and Ryvkin, Paul and Bent, Zachary W. and Wilson, Ryan and Ziraldo, Solongo B. and Wheeler, Tobias D. and McDermott, Geoff P. and Zhu, Junjie and Gregory, Mark T. and Shuga, Joe and Montesclaros, Luz and Underwood, Jason G. and Masquelier, Donald A. and Nishimura, Stefanie Y. and Schnall-Levin, Michael and Wyatt, Paul W. and Hindson, Christopher M. and Bharadwaj, Rajiv and Wong, Alexander and Ness, Kevin D. and Beppu, Lan W. and Deeg, H. Joachim and McFarland, Christopher and Loeb, Keith R. and Valente, William J. and Ericson, Nolan G. and Stevens, Emily A. and Radich, Jerald P. and Mikkelsen, Tarjei S. and Hindson, Benjamin J. and Bielas, Jason H.},
  title   = {Massively parallel digital transcriptional profiling of single cells},
  journal = {Nature Communications},
  year    = {2017},
  volume  = {8},
  pages   = {14049},
  doi     = {10.1038/ncomms14049}
}

@article{hao2024,
  author  = {Hao, Yuhan and Stuart, Tim and Kowalski, Madeline H. and Choudhary, Saket and Hoffman, Paul and Hartman, Austin and Srivastava, Avi and Molla, Gesmira and Madad, Shaista and Fernandez-Granda, Carlos and Satija, Rahul},
  title   = {Dictionary learning for integrative, multimodal and scalable single-cell analysis},
  journal = {Nature Biotechnology},
  year    = {2024},
  volume  = {42},
  pages   = {293--304},
  doi     = {10.1038/s41587-023-01767-y}
}

@article{baron2016,
  author  = {Baron, Maayan and Veres, Adrian and Wolock, Samuel L. and Faust, Aubrey L. and Gaujoux, Renaud and Vetere, Amedeo and Ryu, Jennifer Hyoje and Wagner, Bridget K. and Shen-Orr, Shai S. and Klein, Allon M. and Melton, Douglas A. and Yanai, Itai},
  title   = {A single-cell transcriptomic map of the human and mouse pancreas reveals inter- and intra-cell population structure},
  journal = {Cell Systems},
  year    = {2016},
  volume  = {3},
  number  = {4},
  pages   = {346--360.e4},
  doi     = {10.1016/j.cels.2016.08.011}
}

@article{macparland2018,
  author  = {MacParland, Sonya A. and Liu, Jeff C. and Ma, Xue-Zhong and Innes, Brendan T. and Bartczak, Agata M. and Gage, Blair K. and Manuel, Justin and Khuu, Nicholas and Echeverri, Juan and Linares, Ivan and Gupta, Rahul and Cheng, Michael L. and Liu, Lewis Y. and Camat, Damra and Chung, Sai W. and Seliga, Rebecca K. and Shao, Zigong and Lee, Elizabeth and Ogawa, Shinichiro and Ogawa, Mina and Wilson, Michael D. and Fish, Jason E. and Selzner, Markus and Ghanekar, Anand and Grant, David and Greig, Paul and Sapisochin, Gonzalo and Selzner, Nazia and Winegarden, Neil and Adeyi, Oyedele and Keller, Gordon and Bader, Gary D. and McGilvray, Ian D.},
  title   = {Single cell {RNA} sequencing of human liver reveals distinct intrahepatic macrophage populations},
  journal = {Nature Communications},
  year    = {2018},
  volume  = {9},
  pages   = {4383},
  doi     = {10.1038/s41467-018-06318-7}
}

@article{mabbott2013,
  author  = {Mabbott, Neil A. and Baillie, J. Kenneth and Brown, Helen and Freeman, Tom C. and Hume, David A.},
  title   = {An expression atlas of human primary cells: inference of gene function from coexpression networks},
  journal = {BMC Genomics},
  year    = {2013},
  volume  = {14},
  pages   = {632},
  doi     = {10.1186/1471-2164-14-632}
}

@article{monaco2019,
  author  = {Monaco, Gianni and Lee, Bernett and Xu, Weili and Mustafah, Seri and Hwang, You Yi and Carr{\'e}, Christophe and Burdin, Nicolas and Visan, Lucian and Ceccarelli, Michele and Poidinger, Michael and Zippelius, Alfred and Pedro de Magalh{\~a}es, Jo{\~a}o and Larbi, Anis},
  title   = {{RNA-Seq} signatures normalized by {mRNA} abundance allow absolute deconvolution of human immune cell types},
  journal = {Cell Reports},
  year    = {2019},
  volume  = {26},
  number  = {6},
  pages   = {1627--1640.e7},
  doi     = {10.1016/j.celrep.2019.01.041}
}

@article{young2020,
  author  = {Young, Matthew D. and Behjati, Sam},
  title   = {{SoupX} removes ambient {RNA} contamination from droplet-based single-cell {RNA} sequencing data},
  journal = {GigaScience},
  year    = {2020},
  volume  = {9},
  number  = {12},
  pages   = {giaa151},
  doi     = {10.1093/gigascience/giaa151}
}

@article{fleming2023,
  author  = {Fleming, Stephen J. and Chaffin, Mark D. and Arduini, Alessandro and Akkad, Amer-Denis and Banks, Eric and Marioni, John C. and Philippakis, Anthony A. and Ellinor, Patrick T. and Babadi, Mehrtash},
  title   = {Unsupervised removal of systematic background noise from droplet-based single-cell experiments using {CellBender}},
  journal = {Nature Methods},
  year    = {2023},
  volume  = {20},
  pages   = {1323--1335},
  doi     = {10.1038/s41592-023-01943-7}
}

@article{cohen1960,
  author  = {Cohen, Jacob},
  title   = {A coefficient of agreement for nominal scales},
  journal = {Educational and Psychological Measurement},
  year    = {1960},
  volume  = {20},
  number  = {1},
  pages   = {37--46},
  doi     = {10.1177/001316446002000104}
}

@article{cohen1968,
  author  = {Cohen, Jacob},
  title   = {Weighted kappa: nominal scale agreement with provision for scaled disagreement or partial credit},
  journal = {Psychological Bulletin},
  year    = {1968},
  volume  = {70},
  number  = {4},
  pages   = {213--220},
  doi     = {10.1037/h0026256}
}

@article{bais2020,
  author  = {Bais, Abha S. and Kostka, Dennis},
  title   = {scds: computational annotation of doublets in single-cell {RNA} sequencing data},
  journal = {Bioinformatics},
  year    = {2020},
  volume  = {36},
  number  = {4},
  pages   = {1150--1158},
  doi     = {10.1093/bioinformatics/btz698}
}

@article{kang2018,
  author  = {Kang, Hyun Min and Subramaniam, Meena and Targ, Sasha and Nguyen, Michelle and Maliskova, Lenka and McCarthy, Elizabeth and Wan, Eunice and Wong, Simon and Byrnes, Lauren and Lanata, Cristina M. and Gate, Rachel E. and Mostafavi, Sara and Marson, Alexander and Zaitlen, Noah and Criswell, Lindsey A. and Ye, Chun Jimmie},
  title   = {Multiplexed droplet single-cell {RNA}-sequencing using natural genetic variation},
  journal = {Nature Biotechnology},
  year    = {2018},
  volume  = {36},
  number  = {1},
  pages   = {89--94},
  doi     = {10.1038/nbt.4042}
}

@article{stoeckius2018,
  author  = {Stoeckius, Marlon and Zheng, Shiwei and Houck-Loomis, Brian and Hao, Stephanie and Yeung, Bertrand Z. and Mauck, William M. and Smibert, Peter and Satija, Rahul},
  title   = {Cell Hashing with barcoded antibodies enables multiplexing and doublet detection for single cell genomics},
  journal = {Genome Biology},
  year    = {2018},
  volume  = {19},
  pages   = {224},
  doi     = {10.1186/s13059-018-1603-1}
}

@article{wong2026,
  author  = {Wong, Ka-Chun},
  title   = {{CEP-IP}: An explainable framework for cell subpopulation identification in single-cell transcriptomics},
  journal = {Computer Methods and Programs in Biomedicine},
  year    = {2026},
  volume  = {282},
  pages   = {109372},
  doi     = {10.1016/j.cmpb.2026.109372}
}

@article{cheng2026,
  author  = {Cheng, Chao and Fang, S. and Zuo, Q. and Sun, J. and Hu, X. and Liu, X. and Jin, M.},
  title   = {{AICellType}: a large language model-based platform for accurate cell type annotation},
  journal = {Briefings in Bioinformatics},
  year    = {2026},
  volume  = {27},
  number  = {2},
  pages   = {bbag151},
  doi     = {10.1093/bib/bbag151}
}

@article{liu2025,
  author  = {Liu, J. and Xu, S. and Wu, Y. and Zhang, J.},
  title   = {Single-cell omics arena: evaluation of large language models for automatic cell-type annotations on single-cell omics data via {RNA-seq} bridging},
  journal = {Briefings in Bioinformatics},
  year    = {2025},
  volume  = {26},
  number  = {6},
  pages   = {bbaf622},
  doi     = {10.1093/bib/bbaf622}
}

@article{xiao2025,
  author  = {Xiao, T. and Hua, D. and Wang, Y. and Lu, X. and Zhang, C.},
  title   = {Benchmarking large language models for cell typing in single-cell {RNA-Seq}},
  journal = {Briefings in Bioinformatics},
  year    = {2025},
  volume  = {26},
  number  = {6},
  pages   = {bbaf677},
  doi     = {10.1093/bib/bbaf677}
}

@article{you2025,
  author  = {You, Y. and Zhang, L.},
  title   = {{AnnoAgent}: a language agent for single-cell automatic annotation},
  journal = {Briefings in Bioinformatics},
  year    = {2025},
  volume  = {26},
  number  = {Suppl 1},
  pages   = {i25--i26},
  doi     = {10.1093/bib/bbaf631.036}
}

@article{crowley2025,
  author  = {Crowley, George G. and Quake, Stephen R.},
  title   = {Benchmarking cell type and gene set annotation by large language models with {AnnDictionary}},
  journal = {Nature Communications},
  year    = {2025},
  doi     = {10.1038/s41467-025-64511-x}
}

@article{cui2024,
  author  = {Cui, Haotian and Wang, Chloe and Maan, Hassaan and Pang, Kuan and Luo, Fengning and Duan, Nan and Wang, Bo},
  title   = {{scGPT}: toward building a foundation model for single-cell multi-omics using generative {AI}},
  journal = {Nature Methods},
  year    = {2024},
  volume  = {21},
  number  = {8},
  pages   = {1470--1480},
  doi     = {10.1038/s41592-024-02201-0}
}

@article{theodoris2023,
  author  = {Theodoris, Christina V. and Xiao, Ling and Chopra, Anant and Chaffin, Mark D. and Al Sayed, Zeina R. and Hill, Matthew C. and Mantineo, Helene and Brydon, Elizabeth M. and Zeng, Zexian and Liu, X. Shirley and Ellinor, Patrick T.},
  title   = {Transfer learning enables predictions in network biology},
  journal = {Nature},
  year    = {2023},
  volume  = {618},
  pages   = {616--624},
  doi     = {10.1038/s41586-023-06139-9}
}

@article{dominguezconde2022,
  author  = {Dom{\'\i}nguez Conde, C. and Xu, C. and Jarvis, L. B. and Rainbow, D. B. and Wells, S. B. and Gomes, T. and Howlett, S. K. and Suchanek, O. and Polanski, K. and King, H. W. and Mamanova, L. and Huang, N. and Szabo, P. A. and Richardson, L. and Bolt, L. and Fasouli, E. S. and Mahbubani, K. T. and Prete, M. and Tuck, L. and Richoz, N. and Tuong, Z. K. and Campos, L. and Mousa, H. S. and Needham, E. J. and Pritchard, S. and Li, T. and Elmentaite, R. and Park, J. and Rahmani, E. and Chen, D. and Menon, D. K. and Bayraktar, O. A. and James, L. K. and Meyer, K. B. and Yosef, N. and Clatworthy, M. R. and Sims, P. A. and Farber, D. L. and Saeb-Parsy, K. and Jones, J. L. and Teichmann, S. A.},
  title   = {Cross-tissue immune cell analysis reveals tissue-specific features in humans},
  journal = {Science},
  year    = {2022},
  volume  = {376},
  number  = {6594},
  pages   = {eabl5197},
  doi     = {10.1126/science.abl5197}
}

@article{ianevski2022,
  author  = {Ianevski, Aleksandr and Giri, Anil K. and Aittokallio, Tero},
  title   = {Fully-automated and ultra-fast cell-type identification using specific marker combinations from single-cell transcriptomic data},
  journal = {Nature Communications},
  year    = {2022},
  volume  = {13},
  pages   = {1246},
  doi     = {10.1038/s41467-022-28803-w}
}

@article{hao2021,
  author  = {Hao, Yuhan and Hao, Stephanie and Andersen-Nissen, Erica and Mauck, William M. and Zheng, Shiwei and Butler, Andrew and Lee, Maddie J. and Wilk, Aaron J. and Darby, Charlotte and Zager, Michael and Hoffman, Paul and Stoeckius, Marlon and Papalexi, Efthymia and Mimitou, Eleni P. and Jain, Jaison and Srivastava, Avi and Stuart, Tim and Fleming, Lamar M. and Yeung, Bertrand and Rogers, Angela J. and McElrath, Juliana M. and Blish, Catherine A. and Gottardo, Raphael and Smibert, Peter and Satija, Rahul},
  title   = {Integrated analysis of multimodal single-cell data},
  journal = {Cell},
  year    = {2021},
  volume  = {184},
  number  = {13},
  pages   = {3573--3587.e29},
  doi     = {10.1016/j.cell.2021.04.048}
}

@article{xi2021,
  author  = {Xi, Nan Miles and Li, Jingyi Jessica},
  title   = {Benchmarking computational doublet-detection methods for single-cell {RNA} sequencing data},
  journal = {Cell Systems},
  year    = {2021},
  volume  = {12},
  number  = {2},
  pages   = {176--194.e6},
  doi     = {10.1016/j.cels.2020.11.008}
}

@article{yang2020,
  author  = {Yang, Shiyi and Corbett, Sean E. and Koga, Yusuke and Wang, Zhe and Johnson, W. Evan and Yajima, Masanao and Campbell, Joshua D.},
  title   = {Decontamination of ambient {RNA} in single-cell {RNA-seq} with {DecontX}},
  journal = {Genome Biology},
  year    = {2020},
  volume  = {21},
  pages   = {57},
  doi     = {10.1186/s13059-020-1950-6}
}

@article{abdelaal2019,
  author  = {Abdelaal, Tamim and Michielsen, Lieke and Cats, Davy and Hoogduin, Dylan and Mei, Hailiang and Reinders, Marcel J. T. and Mahfouz, Ahmed},
  title   = {A comparison of automatic cell identification methods for single-cell {RNA} sequencing data},
  journal = {Genome Biology},
  year    = {2019},
  volume  = {20},
  pages   = {194},
  doi     = {10.1186/s13059-019-1795-z}
}

@article{korsunsky2019,
  author  = {Korsunsky, Ilya and Millard, Nghia and Fan, Jean and Slowikowski, Kamil and Zhang, Fan and Wei, Kevin and Baglaenko, Yuriy and Brenner, Michael and Loh, Po-ru and Raychaudhuri, Soumya},
  title   = {Fast, sensitive and accurate integration of single-cell data with {Harmony}},
  journal = {Nature Methods},
  year    = {2019},
  volume  = {16},
  number  = {12},
  pages   = {1289--1296},
  doi     = {10.1038/s41592-019-0619-0}
}

@article{diehl2016,
  author  = {Diehl, Alexander D. and Meehan, Terrence F. and Bradford, Yvonne M. and Brush, Matthew H. and Dahdul, Wasila M. and Dougall, David S. and He, Yongqun and Osumi-Sutherland, David and Ruttenberg, Alan and Sarntivijai, Sirarat and Van Slyke, Ceri E. and Vasilevsky, Nicole A. and Haendel, Melissa A. and Blake, Judith A. and Mungall, Christopher J.},
  title   = {The {Cell Ontology} 2016: enhanced content, modularization, and ontology interoperability},
  journal = {Journal of Biomedical Semantics},
  year    = {2016},
  volume  = {7},
  pages   = {44},
  doi     = {10.1186/s13326-016-0088-7}
}

@article{martens2013,
  author  = {Martens, Joost H. A. and Stunnenberg, Hendrik G.},
  title   = {{BLUEPRINT}: mapping human blood cell epigenomes},
  journal = {Haematologica},
  year    = {2013},
  volume  = {98},
  number  = {10},
  pages   = {1487--1489},
  doi     = {10.3324/haematol.2013.094243}
}

@inproceedings{yao2023,
  author    = {Yao, Shunyu and Zhao, Jeffrey and Yu, Dian and Du, Nan and Shafran, Izhak and Narasimhan, Karthik and Cao, Yuan},
  title     = {{ReAct}: Synergizing reasoning and acting in language models},
  booktitle = {International Conference on Learning Representations (ICLR)},
  year      = {2023},
  doi       = {10.48550/arXiv.2210.03629}
}

@article{benjamini1995,
  author  = {Benjamini, Yoav and Hochberg, Yosef},
  title   = {Controlling the false discovery rate: a practical and powerful approach to multiple testing},
  journal = {Journal of the Royal Statistical Society: Series B (Methodological)},
  year    = {1995},
  volume  = {57},
  number  = {1},
  pages   = {289--300},
  doi     = {10.1111/j.2517-6161.1995.tb02031.x}
}

@article{delong1988,
  author  = {DeLong, Elizabeth R. and DeLong, David M. and Clarke-Pearson, Daniel L.},
  title   = {Comparing the areas under two or more correlated receiver operating characteristic curves: a nonparametric approach},
  journal = {Biometrics},
  year    = {1988},
  volume  = {44},
  number  = {3},
  pages   = {837--845},
  doi     = {10.2307/2531595}
}

@article{clopper1934,
  author  = {Clopper, C. J. and Pearson, E. S.},
  title   = {The use of confidence or fiducial limits illustrated in the case of the binomial},
  journal = {Biometrika},
  year    = {1934},
  volume  = {26},
  number  = {4},
  pages   = {404--413},
  doi     = {10.1093/biomet/26.4.404}
}
"""

COVER_LETTER_MD = rf"""{SUBMISSION_DATE}

Editor-in-Chief
*{TARGET_JOURNAL}* (Elsevier)

**Manuscript Title:** Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation

Dear Editor-in-Chief,

I am pleased to submit my original research manuscript, *"Neuro-Symbolic Guardrails Reduce Doublet Hallucination and Tool-Alert Override in Single-Cell RNA-seq Annotation"*, for consideration as a Full-Length Original Research Article in *{TARGET_JOURNAL}*.

Automated cell-type annotation in single-cell RNA sequencing (scRNA-seq) is rapidly shifting toward large language models (LLMs) such as GPTCelltype and multi-model consensus frameworks. However, existing evaluations predominantly test clean, unperturbed clusters and overlook whether passive LLMs or tool-using agents can abstain safely on heterotypic doublets, technical marker dropout, and dying-cell artifacts under strict blinding. In this work, I present an installable, zero-dependency pure-Python neuro-symbolic guardrail software framework (`scddx-guardrail` v2.4.0) and evaluate it across a globally blinded 3-organ human scRNA-seq stress-test benchmark ($N = 91$ clusters across Blood, Pancreas, and a held-out Liver cohort under frozen panel-mining rules; 21,801 cells across 10 donors) spanning 42 method configurations (24 LLM arms across 6 fast and flagship models + 18 external/composite baselines; 2,184 evaluations comprising 1,986 live LLM executions with 0 API/JSON parse errors and 198 rule-generated Stage-1 abstentions; 3,822 scored predictions), alongside multi-detector benchmarking (`scDblFinder`, `Scrublet`, `scds`), donor-stratified validation across all 10 individual donors, and a primary descriptive zero-retuning external cluster-gating assessment across **28,814 real wet-lab PBMCs** (`GSE96583` Demuxlet and `GSE108313` Cell Hashing).

This study contributes four methodological and software advances closely aligned with the scope of *{TARGET_JOURNAL}*:

1. **Failure of Passive Scaling and 6-Model Static Consensus on Doublets:** Both single-turn passive LLMs (0.670–0.753) and 6-model static consensus (0.736 majority vote, distinct from multi-round `mLLMCelltype` deliberation) hallucinate single-cell labels on 81.8%–90.9% of in-silico heterotypic doublets, while entropy gating (0.670) induces 23.3% (14/60) false abstentions on valid clusters.
2. **Characterization of Two Unrecognized Agentic Failure Modes:** Trace analysis and causal ablation uncover *Genome-Annotation Missingness Misattribution* (conflating missing reference-genome rows such as `TRAC` in hg19 with biological absence) and cross-tier *Tool-Alert Override Bias*, wherein even flagship models (`Claude Opus 5.5`: 22.7% [95% CI 7.8%–45.4%]; `Claude Haiku 5.5`: 40.9%; `DeepSeek V4.1 Flash`: 63.6%) rationalize away explicit deterministic doublet warnings.
3. **Portable Zero-Dependency Neuro-Symbolic Software with Fixed-Output Counterfactual Attribution:** Dynamically mining mutually exclusive tissue lineage panels from CellMarker 2.0 and PanglaoDB ($u_{{\text{{glob}}}} \le 0.10$, $\ge 3\times$ exclusivity, zero hand-curated marker-gene lists) in a sub-second pure-Python package (`184.9 ms`/cluster mean screening, `2.97 MB` peak heap; portable `bio_tools.py` v2.2.1 bit-for-bit identical to frozen v2.2 across all 91 cases) eliminates alert overrides across all six backbones (0/31 hallucinations; 100.0% doublet/noise recall; pooled 0.912–0.967; held-out Liver 0.952–1.000; 7.1–12.1 percentage points above `scDblFinder`+Passive; 54-comparison blocked-permutation FDR $q \le 0.0024$ vs. classical and consensus baselines). Fixed-output counterfactual analysis confirms pure hard-gating gains of $+0.044$ to $+0.137$ in override-prone models versus $-0.011$ in zero-override models.
4. **Incremental External Value Over Droplet QC & Exploratory Tool #5 Triage:** Across all 30 routine unsupervised `res = 0.80` wet-lab PBMC clusters (experimental labels used exclusively for post hoc evaluation stratification), Stage-1 gating detects 3/3 $\ge 50\%$ doublet clusters, 2/2 HTO-negative/MT artifacts, and 0/4 moderate 25%–50% doublet clusters (8/11 [72.7%] singlet-dominated specificity). Directly relative to cluster-aggregated `scDblFinder` (0.30), Stage 1 adds 0 extra $\ge 50\%$ doublet clusters while flagging 6 extra non-singlet anomalies/mixtures (+2 artifacts, +2 mixed, +2 intermediate) alongside 2 extra singlet-dominated false alerts (+8 review clusters), transparently quantifying the anomaly-versus-review-cost trade-off. Tool #5 remains strictly an exploratory manual-review indicator (not validated for automated deletion).

I confirm that this manuscript is original, has not been published previously, and is not under consideration elsewhere. The manuscript is submitted to *{TARGET_JOURNAL}* under the subscription (non-APC) publication track. This study exclusively analyzes de-identified, publicly available human scRNA-seq cohorts (10x Genomics PBMC 3k, NCBI GEO GSE84133, EMBL-EBI E-HCAD-9, NCBI GEO GSE96583, NCBI GEO GSE108313), requiring no new institutional review board approval. The author declares no competing financial or personal interests. All source code, the installable `scddx-guardrail` v2.4.0 package, standalone CLI (`run_guardrail_standalone.py`), SHA-256 provenance manifests, raw LLM audit traces, and reproducible scripts are openly archived under the MIT License at {REPO_URL}/releases/tag/{VERSION_TAG} (release `{VERSION_TAG}`).

**Suggested Reviewer Expertise Areas (no conflicts of interest):**
* Single-cell transcriptomics cell-type annotation software and automated benchmarking
* Statistical doublet detection and single-cell quality control methodology
* Neuro-symbolic biomedical AI agents and LLM safety/abstention in bioinformatics

Thank you for your time and consideration. I look forward to your editorial evaluation.

Sincerely,

**{AUTHOR_FULL}**  
{AFFIL_FULL}  
Email: {AUTHOR_EMAIL}
"""

# ---------------------------------------------------------------------------
# Markdown Block Parser & Recursive Inline AST
# ---------------------------------------------------------------------------

def parse_markdown_blocks(text: str) -> List[dict]:
    lines = text.splitlines()
    blocks: List[dict] = []
    i = 0
    n = len(lines)
    while i < n:
        stripped = lines[i].strip()
        if not stripped:
            i += 1
            continue
        if stripped == "---":
            blocks.append({"type": "hr"})
            i += 1
            continue
        m_h = re.match(r"^(#{1,4})\s+(.*)$", stripped)
        if m_h:
            blocks.append({"type": "heading", "level": len(m_h.group(1)), "text": m_h.group(2).strip()})
            i += 1
            continue
        if stripped.startswith("$$") and stripped.endswith("$$") and len(stripped) > 4:
            blocks.append({"type": "math", "text": stripped[2:-2].strip()})
            i += 1
            continue
        if stripped.startswith("$$"):
            math_lines = [stripped[2:]]
            i += 1
            while i < n and not lines[i].strip().endswith("$$"):
                math_lines.append(lines[i])
                i += 1
            if i < n:
                math_lines.append(lines[i].strip()[:-2])
                i += 1
            blocks.append({"type": "math", "text": "\n".join(math_lines).strip()})
            continue
        if stripped.startswith("|") and i + 1 < n and re.match(r"^\|[\s:\-\|]+\|$", lines[i + 1].strip()):
            header = [c.strip() for c in stripped.strip("|").split("|")]
            align_cells = [c.strip() for c in lines[i + 1].strip().strip("|").split("|")]
            aligns = []
            for ac in align_cells:
                if ac.endswith(":") and ac.startswith(":"):
                    aligns.append("center")
                elif ac.endswith(":"):
                    aligns.append("right")
                else:
                    aligns.append("left")
            rows = []
            i += 2
            while i < n and lines[i].strip().startswith("|"):
                rows.append([c.strip() for c in lines[i].strip().strip("|").split("|")])
                i += 1
            blocks.append({"type": "table", "header": header, "aligns": aligns, "rows": rows})
            continue
        if re.match(r"^[\*\-]\s+", stripped):
            items = []
            while i < n and re.match(r"^\s*[\*\-]\s+", lines[i]):
                item_text = re.sub(r"^\s*[\*\-]\s+", "", lines[i]).strip()
                i += 1
                while i < n and lines[i].startswith("  ") and not re.match(r"^\s*[\*\-]\s+", lines[i]) and not lines[i].strip().startswith("$$"):
                    item_text += " " + lines[i].strip()
                    i += 1
                items.append(item_text)
            blocks.append({"type": "ul", "items": items})
            continue
        if re.match(r"^\d+\.\s+", stripped):
            items = []
            while i < n:
                s = lines[i].strip()
                m_num = re.match(r"^(\d+)\.\s+(.*)$", s)
                if not m_num:
                    break
                num = int(m_num.group(1))
                segments: List[dict] = [{"type": "text", "text": m_num.group(2).strip()}]
                i += 1
                while i < n and (lines[i].startswith("   ") or lines[i].startswith("  ")):
                    sub = lines[i].strip()
                    if sub.startswith("$$") and sub.endswith("$$") and len(sub) > 4:
                        segments.append({"type": "math", "text": sub[2:-2].strip()})
                        i += 1
                    elif sub.startswith("$$"):
                        math_lines = [sub[2:]]
                        i += 1
                        while i < n and not lines[i].strip().endswith("$$"):
                            math_lines.append(lines[i].strip())
                            i += 1
                        if i < n:
                            math_lines.append(lines[i].strip()[:-2])
                            i += 1
                        segments.append({"type": "math", "text": "\n".join(math_lines).strip()})
                    elif sub:
                        if segments and segments[-1]["type"] == "text":
                            segments[-1]["text"] += " " + sub
                        else:
                            segments.append({"type": "text", "text": sub})
                        i += 1
                    else:
                        i += 1
                first_text = next((seg["text"] for seg in segments if seg["type"] == "text"), "")
                items.append({
                    "num": num,
                    "text": first_text,
                    "segments": segments,
                })
            blocks.append({"type": "ol", "items": items})
            continue
        para_lines = [stripped]
        i += 1
        while i < n:
            nxt = lines[i].strip()
            if (
                not nxt
                or nxt == "---"
                or nxt.startswith("#")
                or nxt.startswith("|")
                or nxt.startswith("$$")
                or re.match(r"^[\*\-]\s+", nxt)
                or re.match(r"^\d+\.\s+", nxt)
            ):
                break
            para_lines.append(nxt)
            i += 1
        blocks.append({"type": "para", "text": " ".join(para_lines)})
    return blocks


def parse_inline_ast(text: str) -> List[dict]:
    nodes: List[dict] = []
    i = 0
    n = len(text)
    buf: List[str] = []

    def flush():
        if buf:
            nodes.append({"type": "text", "val": "".join(buf)})
            buf.clear()

    while i < n:
        ch = text[i]
        if ch == "\\" and i + 1 < n and text[i + 1] in ("*", "_", "`", "$"):
            buf.append(text[i + 1])
            i += 2
            continue
        if ch == "$" and (i == 0 or text[i - 1] != "\\"):
            end = text.find("$", i + 1)
            if end != -1:
                flush()
                nodes.append({"type": "math", "val": text[i + 1:end]})
                i = end + 1
                continue
        if ch == "`":
            end = text.find("`", i + 1)
            if end != -1:
                flush()
                nodes.append({"type": "code", "val": text[i + 1:end]})
                i = end + 1
                continue
        if text.startswith("**", i):
            end = text.find("**", i + 2)
            if end != -1 and end > i + 2:
                flush()
                nodes.append({"type": "bold", "children": parse_inline_ast(text[i + 2:end])})
                i = end + 2
                continue
        if ch == "*" and not text.startswith("**", i) and i + 1 < n and text[i + 1] not in (" ", "\t", "*"):
            j = i + 1
            in_m = False
            in_c = False
            found = -1
            while j < n:
                cj = text[j]
                if cj == "\\" and not in_m and not in_c and j + 1 < n and text[j + 1] in ("*", "_", "`", "$"):
                    j += 2
                    continue
                if cj == "`" and not in_m:
                    in_c = not in_c
                elif cj == "$" and not in_c:
                    in_m = not in_m
                elif cj == "*" and not in_m and not in_c:
                    if text.startswith("**", j):
                        j += 2
                        continue
                    if text[j - 1] not in (" ", "\t"):
                        found = j
                        break
                j += 1
            if found != -1:
                flush()
                nodes.append({"type": "italic", "children": parse_inline_ast(text[i + 1:found])})
                i = found + 1
                continue
        buf.append(ch)
        i += 1
    flush()
    return nodes


def _flatten_ast_text(nodes: List[dict]) -> str:
    s = []
    for nd in nodes:
        if nd["type"] in ("text", "code", "math"):
            s.append(nd["val"])
        else:
            s.append(_flatten_ast_text(nd["children"]))
    return "".join(s)


def strip_ai_emphasis_bold(nodes: List[dict], allow_lead_in: bool = True) -> List[dict]:
    """
    Strip mid-sentence LLM emphasis bolding (e.g., '**100% (6/6)**' or '**0.981**')
    while preserving genuine structural bold labels at paragraph/list starts
    (e.g., '**Background:**', '**Fast Tier:**', '**Declaration of Competing Interest:**').
    """
    out: List[dict] = []
    for idx, nd in enumerate(nodes):
        if nd["type"] == "bold":
            flat = _flatten_ast_text(nd["children"]).strip()
            is_structural_lead = (
                allow_lead_in
                and idx == 0
                and (
                    flat.endswith(":")
                    or flat in ("Physical Doublets", "Under-Clustered Mixtures")
                )
            )
            is_decl_label = flat in ("Declaration of Competing Interest:", "Funding:")
            if is_structural_lead or is_decl_label:
                out.append(nd)
            else:
                out.extend(strip_ai_emphasis_bold(nd["children"], allow_lead_in=False))
        elif nd["type"] == "italic":
            out.append({"type": "italic", "children": strip_ai_emphasis_bold(nd["children"], allow_lead_in=False)})
        else:
            out.append(nd)
    return out


# ---------------------------------------------------------------------------
# Authentic LaTeX Inline Renderer
# ---------------------------------------------------------------------------

LATEX_UNICODE_MAP = [
    ("→", r"$\rightarrow$"),
    ("×", r"$\times$"),
    ("≤", r"$\le$"),
    ("≥", r"$\ge$"),
    ("±", r"$\pm$"),
    ("≈", r"$\approx$"),
    ("κ", r"$\kappa$"),
    ("Δ", r"$\Delta$"),
    ("ρ", r"$\rho$"),
    ("α", r"$\alpha$"),
    ("β", r"$\beta$"),
    ("γ", r"$\gamma$"),
    ("δ", r"$\delta$"),
    ("ε", r"$\varepsilon$"),
    ("–", "--"),
    ("—", "---"),
    ("−", "$-$"),
    ("ä", r'{\"a}'),
    ("ö", r'{\"o}'),
    ("é", r"{\'e}"),
    ("ã", r"{\~a}"),
]


def escape_latex_plain(s: str, in_code: bool = False) -> str:
    repl = [
        ("\\", r"\textbackslash{}"),
        ("{", r"\{"),
        ("}", r"\}"),
        ("%", r"\%"),
        ("&", r"\&"),
        ("#", r"\#"),
        ("_", r"\_"),
        ("^", r"\^{}"),
        ("~", r"\textasciitilde{}"),
        ("$", r"\$"),
    ]
    out = s
    for k, v in repl:
        out = out.replace(k, v)
    if in_code:
        out = out.replace("->", r"$\rightarrow$")
        out = out.replace("<=", r"$\le$")
        out = out.replace(">=", r"$\ge$")
        # Allow clean linebreaks after underscores in long identifiers
        out = out.replace(r"\_", r"\_\allowbreak{}")
    for u, rep in LATEX_UNICODE_MAP:
        out = out.replace(u, rep)
    if not in_code:
        # Convert paired straight quotes "..." into proper LaTeX typographic quotes ``...''
        out = re.sub(r'"([^"\n]+)"', r"``\1''", out)
    return out


def _escape_and_cite(s: str, allow_citations: bool = True) -> str:
    if not allow_citations:
        return escape_latex_plain(s)
    cites = []
    def _stash(m: re.Match) -> str:
        inner = m.group(1)
        nums = [int(x.strip()) for x in inner.split(",")]
        if all(k in BIB_KEYS for k in nums):
            idx = len(cites)
            cites.append(r"\cite{" + ",".join(BIB_KEYS[k] for k in nums) + "}")
            return f"@@CITE{idx}@@"
        return m.group(0)
    tmp = re.sub(r"\[(\d{1,2}(?:,\s*\d{1,2})*)\]", _stash, s)
    urls = []
    def _stash_url(m: re.Match) -> str:
        idx = len(urls)
        urls.append(r"\url{" + m.group(0) + "}")
        return f"@@URL{idx}@@"
    tmp = re.sub(r"https?://[^\s\)\],;]+", _stash_url, tmp)
    escaped = escape_latex_plain(tmp)
    for idx, c in enumerate(cites):
        escaped = escaped.replace(f"@@CITE{idx}@@", c)
    for idx, u in enumerate(urls):
        escaped = escaped.replace(f"@@URL{idx}@@", u)
    return escaped


def render_inline_latex(nodes: List[dict], allow_citations: bool = True, in_table: bool = False) -> str:
    out = []
    for nd in nodes:
        t = nd["type"]
        if t == "text":
            out.append(_escape_and_cite(nd["val"], allow_citations=allow_citations))
        elif t == "math":
            m_clean = nd["val"].replace("–", "--").replace("—", "---")
            out.append("$" + m_clean + "$")
        elif t == "code":
            val = nd["val"]
            role = classify_inline_code(val)
            if role == "url":
                out.append(r"\url{" + val + "}")
            elif role == "gene":
                out.append(r"\textit{" + escape_latex_plain(val) + "}")
            elif role == "code":
                sz = r" " if in_table else r"\small "
                out.append(r"{\ttfamily" + sz + escape_latex_plain(val, in_code=True) + "}")
            else:
                out.append(escape_latex_plain(val))
        elif t == "bold":
            out.append(r"\textbf{" + render_inline_latex(nd["children"], allow_citations, in_table) + "}")
        elif t == "italic":
            out.append(r"\textit{" + render_inline_latex(nd["children"], allow_citations, in_table) + "}")
    return "".join(out)


def md_inline_to_latex(text: str, allow_citations: bool = True, de_ai: bool = True, allow_lead_in: bool = True, in_table: bool = False) -> str:
    ast = parse_inline_ast(text)
    if de_ai and not in_table:
        ast = strip_ai_emphasis_bold(ast, allow_lead_in=allow_lead_in)
    return render_inline_latex(ast, allow_citations=allow_citations, in_table=in_table)


# ---------------------------------------------------------------------------
# Extract Captions
# ---------------------------------------------------------------------------

def extract_figure_captions(blocks: List[dict], is_supp: bool = False) -> List[dict]:
    figs = []
    in_fig_sec = False
    for b in blocks:
        if b["type"] == "heading" and ("Figure Captions" in b["text"] or "Supplementary Figures" in b["text"]):
            in_fig_sec = True
            continue
        if in_fig_sec and b["type"] == "heading":
            break
        if in_fig_sec and b["type"] == "ul":
            for item in b["items"]:
                if not is_supp:
                    m = re.match(r"\*\*Figure\s+(\d+)\.\*\*\s*(.*)", item)
                    if m:
                        num = int(m.group(1))
                        cap = re.sub(r"\s*Source file:\s*`[^`]+`\.", "", m.group(2)).strip()
                        figs.append({"num": num, "label": f"Figure {num}", "caption": cap, "files": [f"Fig{num}.png"]})
                else:
                    m = re.match(r"\*\*Figure\s+S(\d+)\.\*\*\s*(.*)", item)
                    if m:
                        num = int(m.group(1))
                        cap = re.sub(r"\s*Source file:\s*`[^`]+`\.", "", m.group(2)).strip()
                        cap = re.sub(r"\s*\(`results/[^`]+`\)", "", cap).strip()
                        files = [f"FigS{num}.png"] if num != 4 else ["FigS4A.png", "FigS4B.png"]
                        figs.append({"num": num, "label": f"Figure S{num}", "caption": cap, "files": files})
    return figs


# ---------------------------------------------------------------------------
# Shared LaTeX Table & Body Generators
# ---------------------------------------------------------------------------

def format_display_math_latex(
    expr: str,
    is_twocol: bool = False,
    numbered: bool = True,
    indent: str = "",
) -> List[str]:
    """Render a display equation cleanly, wrapping wide formulas across two lines in two-column mode."""
    env = "equation" if numbered else "equation*"
    body_lines: List[str] = [expr]
    if is_twocol:
        if r"\qquad" in expr:
            parts = [p.strip() for p in re.split(r",?\s*\\qquad\s*", expr) if p.strip()]
            if len(parts) == 2 and "=" in parts[0] and "=" in parts[1]:
                l0, r0 = parts[0].split("=", 1)
                l1, r1 = parts[1].split("=", 1)
                body_lines = [
                    r"\begin{aligned}",
                    f"{l0.strip()} &= {r0.strip()}, \\\\",
                    f"{l1.strip()} &= {r1.strip()}",
                    r"\end{aligned}",
                ]
        elif r"\text{amb\_cond\_max}" in expr and "=" in expr:
            lhs, rhs = expr.split("=", 1)
            body_lines = [
                r"\begin{aligned}",
                f"&{lhs.strip()} \\\\",
                f"&\\;= {rhs.strip()}",
                r"\end{aligned}",
            ]
    out = [indent + r"\begin{" + env + "}"]
    for bl in body_lines:
        out.append(indent + bl)
    out.append(indent + r"\end{" + env + "}")
    return out


def _is_table_note_block(blocks: List[dict], idx: int) -> bool:
    if idx >= len(blocks) or blocks[idx]["type"] != "para":
        return False
    t = blocks[idx]["text"].strip()
    return t.startswith("*") and not t.startswith("**") and t.endswith("*")


def table_to_latex(
    header: List[str],
    aligns: List[str],
    rows: List[List[str]],
    caption_md: str,
    label: str,
    landscape: bool = False,
    twocol_star: bool = False,
    table_tag: Optional[str] = None,
    note_md: Optional[str] = None,
) -> str:
    ncols = len(header)
    col_spec = "".join("r" if a == "right" else ("c" if a == "center" else "l") for a in aligns)
    env = "table*" if twocol_star else "table"
    lines = []
    if landscape and not twocol_star:
        lines.append(r"\begin{landscape}")
    lines.append(r"\begin{" + env + r"}[tbhp]")
    lines.append(r"\centering")
    if table_tag is not None:
        lines.append(r"\renewcommand{\thetable}{" + table_tag + "}")
    lines.append(r"\caption{" + md_inline_to_latex(caption_md, allow_citations=False, de_ai=False, in_table=True) + "}")
    lines.append(r"\label{" + label + "}")
    lines.append(r"\footnotesize")
    lines.append(r"\setlength{\tabcolsep}{4pt}" if ncols <= 6 else r"\setlength{\tabcolsep}{3.5pt}")
    lines.append(r"\sbox0{%")
    lines.append(r"\begin{tabular}{" + col_spec + "}")
    lines.append(r"\toprule")
    hdr_tex = " & ".join(r"\textbf{" + md_inline_to_latex(h, allow_citations=False, de_ai=False, in_table=True) + "}" for h in header)
    lines.append(hdr_tex + r" \\")
    lines.append(r"\midrule")
    for idx, row in enumerate(rows):
        padded = row + [""] * (ncols - len(row))
        if any("4. Guardrail" in c for c in padded) and idx > 0 and not any("4. Guardrail" in c for c in rows[idx - 1]):
            lines.append(r"\midrule")
        if padded and (
            "**Total**" in padded[0]
            or padded[0].startswith("**Total ")
            or ("**Pooled Total**" in padded[0] and (idx == 0 or "**Pooled Total**" not in rows[idx - 1][0]))
        ):
            lines.append(r"\midrule")
        row_tex = " & ".join(md_inline_to_latex(c, allow_citations=False, de_ai=False, in_table=True) for c in padded[:ncols])
        lines.append(row_tex + r" \\")
    lines.append(r"\bottomrule")
    lines.append(r"\end{tabular}%")
    lines.append(r"}%")
    lines.append(r"\ifdim\wd0>\linewidth\resizebox{\linewidth}{!}{\usebox0}\else\usebox0\fi")
    if note_md:
        note_sz = r"\scriptsize" if landscape else r"\footnotesize"
        lines.append(r"\par\vspace{4pt}")
        lines.append(r"\begin{minipage}{\linewidth}" + note_sz + r"\raggedright")
        lines.append(md_inline_to_latex(note_md, allow_citations=False, de_ai=False, in_table=True))
        lines.append(r"\end{minipage}")
    lines.append(r"\end{" + env + "}")
    if landscape and not twocol_star:
        lines.append(r"\end{landscape}")
    return "\n".join(lines)


def split_main_blocks(main_blocks: List[dict]):
    title = main_blocks[0]["text"]
    abstract_paras = []
    keywords_str = ""
    body_blocks = []
    mode = "front"
    for b in main_blocks[1:]:
        if b["type"] == "heading":
            h = b["text"]
            if h == "Structured Abstract":
                mode = "abstract"
                continue
            elif h == "Highlights":
                mode = "highlights"
                continue
            elif h == "Figure Captions":
                mode = "skip_figs"
                continue
            elif h == "References":
                mode = "skip_refs"
                continue
            else:
                mode = "body"
        if mode == "abstract":
            if b["type"] == "para":
                if b["text"].startswith("**Keywords:**"):
                    keywords_str = b["text"].replace("**Keywords:**", "").strip()
                else:
                    abstract_paras.append(b["text"])
        elif mode == "body":
            if b["type"] != "hr":
                body_blocks.append(b)
    kw_items = [k.strip() for k in keywords_str.split(";") if k.strip()]
    return title, abstract_paras, kw_items, body_blocks


def render_body_latex(body_blocks: List[dict], main_figs: List[dict], style: str = "elsarticle_preprint") -> List[str]:
    """
    style in {"elsarticle_preprint", "elsarticle_twocol", "biorxiv"}
    For two-column styles ("elsarticle_twocol", "biorxiv"), figures are interleaved
    as full-width figure* floats near their Results sections for authentic journal flow.
    """
    is_twocol = style in ("elsarticle_twocol", "biorxiv")
    unnumbered_sec = (style == "biorxiv")
    figs_by_num = {fg["num"]: fg for fg in main_figs}
    emitted_figs = set()

    def _emit_fig(num: int) -> List[str]:
        if num in emitted_figs or num not in figs_by_num:
            return []
        emitted_figs.add(num)
        fg = figs_by_num[num]
        env = "figure*" if is_twocol else "figure"
        max_h = r"0.44\textheight" if is_twocol else r"0.72\textheight"
        return [
            r"\begin{" + env + r"}[tbhp]",
            r"\centering",
            r"\includegraphics[width=\textwidth,height=" + max_h + r",keepaspectratio]{figures/" + fg["files"][0] + "}",
            r"\caption{" + md_inline_to_latex(fg["caption"], allow_citations=False, de_ai=False) + "}",
            r"\label{fig:fig" + str(fg["num"]) + "}",
            r"\end{" + env + "}",
            "",
        ]

    # Where to float figures cleanly in two-column layouts
    fig_triggers = {
        "2.4": [1],
        "3.2": [2, 3],
        "3.3": [4],
        "3.4": [5],
        "3.5": [6],
        "3.7": [7],
    }

    UNNUMBERED_END_SECTIONS = (
        "Data and Code Availability",
        "CRediT Authorship Contribution Statement",
        "Declaration of Competing Interest",
        "Declaration of Generative AI and AI-Assisted Technologies in the Writing Process",
        "Ethics Statement",
        "Funding",
        "Declarations",
    )

    tex: List[str] = []
    i = 0
    table_num = 0
    pending_figs: List[int] = []

    while i < len(body_blocks):
        b = body_blocks[i]
        if b["type"] == "heading":
            # Flush any pending figures at end of previous subsection
            if is_twocol and pending_figs:
                for fn in pending_figs:
                    tex.extend(_emit_fig(fn))
                pending_figs.clear()

            raw_h = b["text"]
            m_sec = re.match(r"^(\d+(?:\.\d+)?)\.?\s+(.*)$", raw_h)
            sec_num = m_sec.group(1) if m_sec else ""
            htext = m_sec.group(2) if m_sec else raw_h

            if is_twocol and sec_num in fig_triggers:
                pending_figs.extend(fig_triggers[sec_num])

            if b["level"] == 2:
                if unnumbered_sec or htext in UNNUMBERED_END_SECTIONS:
                    tex.append(r"\section*{" + md_inline_to_latex(htext, allow_citations=False, de_ai=False) + "}")
                else:
                    tex.append(r"\section{" + md_inline_to_latex(htext, allow_citations=False, de_ai=False) + "}")
            elif b["level"] == 3:
                if unnumbered_sec:
                    tex.append(r"\subsection*{" + md_inline_to_latex(htext, allow_citations=False, de_ai=False) + "}")
                else:
                    tex.append(r"\subsection{" + md_inline_to_latex(htext, allow_citations=False, de_ai=False) + "}")
            else:
                tex.append(r"\subsubsection*{" + md_inline_to_latex(htext, allow_citations=False, de_ai=False) + "}")
            tex.append("")
            i += 1
            continue

        if b["type"] == "para" and b["text"].startswith("**Table ") and i + 1 < len(body_blocks) and body_blocks[i + 1]["type"] == "table":
            table_num += 1
            cap = re.sub(r"^\*\*Table\s+\d+\.\s*", "", b["text"])
            cap = re.sub(r"\*\*$", "", cap).strip()
            tb = body_blocks[i + 1]
            note_md = body_blocks[i + 2]["text"].strip() if _is_table_note_block(body_blocks, i + 2) else None
            tex.append(
                table_to_latex(
                    tb["header"],
                    tb["aligns"],
                    tb["rows"],
                    cap,
                    f"tab:table{table_num}",
                    landscape=(not is_twocol and len(tb["header"]) >= 11),
                    twocol_star=is_twocol,
                    note_md=note_md,
                )
            )
            tex.append("")
            i += 3 if note_md else 2
            continue

        if b["type"] == "para":
            tex.append(md_inline_to_latex(b["text"], allow_citations=True, de_ai=True, allow_lead_in=True))
            tex.append("")
        elif b["type"] == "math":
            tex.extend(format_display_math_latex(b["text"], is_twocol=is_twocol, numbered=True))
            tex.append("")
        elif b["type"] == "ul":
            tex.append(r"\begin{itemize}")
            for it in b["items"]:
                tex.append(r"  \item " + md_inline_to_latex(it, allow_citations=True, de_ai=True, allow_lead_in=True))
            tex.append(r"\end{itemize}")
            tex.append("")
        elif b["type"] == "ol":
            tex.append(r"\begin{enumerate}")
            for it in b["items"]:
                segs = it.get("segments") or [{"type": "text", "text": it["text"]}]
                emitted_item = False
                for seg in segs:
                    if seg["type"] == "text":
                        if not emitted_item:
                            tex.append(r"  \item " + md_inline_to_latex(seg["text"], allow_citations=True, de_ai=True, allow_lead_in=True))
                            emitted_item = True
                        else:
                            tex.append("  " + md_inline_to_latex(seg["text"], allow_citations=True, de_ai=True, allow_lead_in=False))
                    elif seg["type"] == "math":
                        if not emitted_item:
                            tex.append(r"  \item ")
                            emitted_item = True
                        tex.extend(format_display_math_latex(seg["text"], is_twocol=is_twocol, numbered=True, indent="  "))
            tex.append(r"\end{enumerate}")
            tex.append("")
        i += 1

    if is_twocol and pending_figs:
        for fn in pending_figs:
            tex.extend(_emit_fig(fn))
        pending_figs.clear()

    if not is_twocol:
        tex.append(r"\clearpage")
        tex.append(r"\section*{Figures}")
        tex.append("")
        for fg in main_figs:
            tex.extend(_emit_fig(fg["num"]))
            tex.append(r"\clearpage")

    assert len(emitted_figs) == len(main_figs), f"Missing figures in {style}: emitted={sorted(emitted_figs)}"
    return tex


# ---------------------------------------------------------------------------
# 1. BUILD OFFICIAL ELSEVIER `elsarticle` PACKAGE (PREPRINT + 5p TWOCOL + SUPP)
# ---------------------------------------------------------------------------

def build_elsarticle_package(main_blocks: List[dict], supp_blocks: List[dict], main_figs: List[dict], supp_figs: List[dict]):
    LATEX_FIG_DIR.mkdir(parents=True, exist_ok=True)
    for stale_fig in ("FigS3A.png", "FigS3B.png"):
        (LATEX_FIG_DIR / stale_fig).unlink(missing_ok=True)
    for dst_name, src_path in FIG_SOURCES.items():
        assert src_path.exists(), f"Missing figure: {src_path}"
        shutil.copy2(src_path, LATEX_FIG_DIR / dst_name)
    assert GRAPHICAL_ABSTRACT_SRC.exists(), f"Missing graphical abstract: {GRAPHICAL_ABSTRACT_SRC}"
    shutil.copy2(GRAPHICAL_ABSTRACT_SRC, LATEX_FIG_DIR / "Graphical_Abstract_CMPB.png")

    (LATEX_DIR / "references.bib").write_text(REFERENCES_BIB.strip() + "\n", encoding="utf-8")
    title, abstract_paras, kw_items, body_blocks = split_main_blocks(main_blocks)

    def _make_elsarticle(twocol: bool) -> str:
        doc_opt = "final,5p,times,twocolumn,number,sort&compress" if twocol else "preprint,12pt,number,sort&compress"
        tex = [
            r"\documentclass[" + doc_opt + r"]{elsarticle}",
            "",
            r"\usepackage{amsmath,amssymb}",
            r"\usepackage{graphicx}",
            r"\usepackage{booktabs}",
            r"\usepackage{array}",
            r"\usepackage{pdflscape}",
            r"\usepackage{float}",
            r"\usepackage{caption}",
            r"\usepackage{xurl}",
            r"\usepackage{microtype}",
            r"\usepackage{iftex}",
            r"\ifPDFTeX\else",
            r"  \usepackage{fontspec}",
            r"  \setmainfont{texgyretermes}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic]",
            r"  \setsansfont{texgyreheros}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic,Scale=0.92]",
            r"  \setmonofont{texgyrecursor}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic,Scale=0.86]",
            r"\fi",
            r"\usepackage[hidelinks]{hyperref}",
        ]
        if not twocol:
            tex.append(r"\usepackage{lineno}")
        tex.extend([
            r"\emergencystretch=2.5em",
            "",
            r"\journal{" + TARGET_JOURNAL + "}",
            "",
            r"\begin{document}",
            "",
            r"\begin{frontmatter}",
            "",
            r"\title{" + md_inline_to_latex(title, allow_citations=False, de_ai=False) + "}",
            "",
            r"\author[1]{" + AUTHOR_FULL + r"\corref{cor1}}",
            r"\ead{" + AUTHOR_EMAIL + "}",
            r"\cortext[cor1]{Corresponding author.}",
            r"\affiliation[1]{organization={" + AFFIL_ORG + "}, city={" + AFFIL_CITY + "}, country={" + AFFIL_COUNTRY + "}}",
            "",
            r"\begin{abstract}",
        ])
        for ap in abstract_paras:
            tex.append(md_inline_to_latex(ap, allow_citations=False, de_ai=True, allow_lead_in=True))
            tex.append("")
        tex.append(r"\end{abstract}")
        tex.append("")
        if not twocol:
            tex.append(r"\begin{highlights}")
            for hl in ELSEVIER_HIGHLIGHTS:
                tex.append(r"\item " + escape_latex_plain(hl))
            tex.append(r"\end{highlights}")
            tex.append("")
        tex.append(r"\begin{keyword}")
        tex.append(r" \sep ".join(escape_latex_plain(k) for k in kw_items))
        tex.append(r"\end{keyword}")
        tex.append("")
        tex.append(r"\end{frontmatter}")
        tex.append("")
        if not twocol:
            tex.append(r"\linenumbers")
            tex.append("")
        tex.extend(render_body_latex(body_blocks, main_figs, style="elsarticle_twocol" if twocol else "elsarticle_preprint"))
        tex.extend([
            r"\bibliographystyle{elsarticle-num}",
            r"\bibliography{references}",
            "",
            r"\end{document}",
        ])
        return "\n".join(tex) + "\n"

    preprint_tex = _make_elsarticle(twocol=False)
    twocol_tex = _make_elsarticle(twocol=True)
    (LATEX_DIR / "manuscript_elsarticle.tex").write_text(preprint_tex, encoding="utf-8")
    (LATEX_DIR / "manuscript_elsarticle_twocol.tex").write_text(twocol_tex, encoding="utf-8")

    # Build Supplementary LaTeX
    stex = [
        r"\documentclass[preprint,11pt]{elsarticle}",
        r"\usepackage{amsmath,amssymb,graphicx,booktabs,array,pdflscape,float,caption,xurl,microtype}",
        r"\usepackage{iftex}",
        r"\ifPDFTeX\else",
        r"  \usepackage{fontspec}",
        r"  \setmainfont{texgyretermes}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic]",
        r"  \setsansfont{texgyreheros}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic,Scale=0.92]",
        r"  \setmonofont{texgyrecursor}[Extension=.otf,UprightFont=*-regular,BoldFont=*-bold,ItalicFont=*-italic,BoldItalicFont=*-bolditalic,Scale=0.86]",
        r"\fi",
        r"\usepackage[hidelinks]{hyperref}",
        r"\emergencystretch=2.5em",
        r"\renewcommand{\thetable}{S\arabic{table}}",
        r"\renewcommand{\thefigure}{S\arabic{figure}}",
        r"\journal{" + TARGET_JOURNAL + "}",
        r"\begin{document}",
        r"\begin{frontmatter}",
        r"\title{Supplementary Materials: " + md_inline_to_latex(title, allow_citations=False, de_ai=False) + "}",
        r"\author[1]{" + AUTHOR_FULL + r"\corref{cor1}}",
        r"\ead{" + AUTHOR_EMAIL + "}",
        r"\cortext[cor1]{Corresponding author.}",
        r"\affiliation[1]{organization={" + AFFIL_ORG + "}, city={" + AFFIL_CITY + "}, country={" + AFFIL_COUNTRY + "}}",
        r"\end{frontmatter}",
        "",
    ]

    i = 0
    skip_sfigs = False
    cur_sub_table_num = 0
    cur_sub_idx = 0
    while i < len(supp_blocks):
        b = supp_blocks[i]
        if i <= 2 and (b.get("level") == 1 or "Neuro-Symbolic" in b.get("text", "")):
            i += 1
            continue
        if b["type"] == "hr":
            i += 1
            continue
        if b["type"] == "heading":
            ht = b["text"]
            if ht == "Supplementary Figures":
                skip_sfigs = True
                i += 1
                continue
            skip_sfigs = False
            if b["level"] == 2:
                stex.append(r"\section*{" + md_inline_to_latex(ht, allow_citations=False, de_ai=False) + "}")
            elif b["level"] == 3:
                m_ts = re.match(r"^Table\s+S(\d+)\.", ht)
                if m_ts and i + 1 < len(supp_blocks) and supp_blocks[i + 1]["type"] == "table":
                    s_num = int(m_ts.group(1))
                    cap = re.sub(r"^Table\s+S\d+\.\s*", "", ht).strip()
                    tb = supp_blocks[i + 1]
                    note_md = supp_blocks[i + 2]["text"].strip() if _is_table_note_block(supp_blocks, i + 2) else None
                    if s_num == 11:
                        stex.append(r"\clearpage")
                    stex.append(
                        table_to_latex(
                            tb["header"],
                            tb["aligns"],
                            tb["rows"],
                            cap,
                            f"tab:S{s_num}",
                            landscape=ht.startswith(("Table S3", "Table S6", "Table S7", "Table S8", "Table S9", "Table S10")),
                            twocol_star=False,
                            table_tag=f"S{s_num}",
                            note_md=note_md,
                        )
                    )
                    stex.append("")
                    i += 3 if note_md else 2
                    continue
                else:
                    if m_ts:
                        cur_sub_table_num = int(m_ts.group(1))
                        cur_sub_idx = 0
                        stex.append(r"\clearpage")
                    stex.append(r"\subsection*{" + md_inline_to_latex(ht, allow_citations=False, de_ai=False) + "}")
            elif b["level"] == 4:
                if i + 1 < len(supp_blocks) and supp_blocks[i + 1]["type"] == "table":
                    tb = supp_blocks[i + 1]
                    note_md = supp_blocks[i + 2]["text"].strip() if _is_table_note_block(supp_blocks, i + 2) else None
                    if cur_sub_table_num == 10 and cur_sub_idx > 0:
                        stex.append(r"\clearpage")
                    letter = chr(ord("A") + cur_sub_idx)
                    cur_sub_idx += 1
                    tag = f"S{cur_sub_table_num}{letter}" if cur_sub_table_num else f"Ssub{cur_sub_idx}"
                    stex.append(
                        table_to_latex(
                            tb["header"],
                            tb["aligns"],
                            tb["rows"],
                            ht,
                            f"tab:{tag}",
                            landscape=(len(tb["header"]) >= 9),
                            twocol_star=False,
                            table_tag=tag,
                            note_md=note_md,
                        )
                    )
                    stex.append("")
                    i += 3 if note_md else 2
                    continue
                else:
                    stex.append(r"\subsubsection*{" + md_inline_to_latex(ht, allow_citations=False, de_ai=False) + "}")
            stex.append("")
            i += 1
            continue
        if skip_sfigs:
            i += 1
            continue
        if b["type"] == "para":
            stex.append(md_inline_to_latex(b["text"], allow_citations=False, de_ai=True, allow_lead_in=True))
            stex.append("")
        elif b["type"] == "math":
            stex.extend(format_display_math_latex(b["text"], is_twocol=False, numbered=False))
            stex.append("")
        elif b["type"] == "ul":
            stex.append(r"\begin{itemize}")
            for it in b["items"]:
                stex.append(r"  \item " + md_inline_to_latex(it, allow_citations=False, de_ai=True, allow_lead_in=True))
            stex.append(r"\end{itemize}")
            stex.append("")
        elif b["type"] == "ol":
            stex.append(r"\begin{enumerate}")
            for it in b["items"]:
                segs = it.get("segments") or [{"type": "text", "text": it["text"]}]
                emitted_item = False
                for seg in segs:
                    if seg["type"] == "text":
                        if not emitted_item:
                            stex.append(r"  \item " + md_inline_to_latex(seg["text"], allow_citations=False, de_ai=True, allow_lead_in=True))
                            emitted_item = True
                        else:
                            stex.append("  " + md_inline_to_latex(seg["text"], allow_citations=False, de_ai=True, allow_lead_in=False))
                    elif seg["type"] == "math":
                        if not emitted_item:
                            stex.append(r"  \item ")
                            emitted_item = True
                        stex.extend(format_display_math_latex(seg["text"], is_twocol=False, numbered=False, indent="  "))
            stex.append(r"\end{enumerate}")
            stex.append("")
        i += 1

    stex.append(r"\clearpage")
    stex.append(r"\section*{Supplementary Figures}")
    for fg in supp_figs:
        stex.append(r"\begin{figure}[tbhp]")
        stex.append(r"\centering")
        if len(fg["files"]) == 1:
            stex.append(r"\includegraphics[width=\textwidth,height=0.72\textheight,keepaspectratio]{figures/" + fg["files"][0] + "}")
        else:
            stex.append(r"\includegraphics[width=0.48\textwidth]{figures/" + fg["files"][0] + r"}\hfill")
            stex.append(r"\includegraphics[width=0.48\textwidth]{figures/" + fg["files"][1] + "}")
        stex.append(r"\caption{" + md_inline_to_latex(fg["caption"], allow_citations=False, de_ai=False) + "}")
        stex.append(r"\label{fig:S" + str(fg["num"]) + "}")
        stex.append(r"\end{figure}")
        stex.append(r"\clearpage")
        stex.append("")
    stex.append(r"\end{document}")

    supp_tex = "\n".join(stex) + "\n"
    (LATEX_DIR / "supplementary_elsarticle.tex").write_text(supp_tex, encoding="utf-8")

    readme_compile = f"""# Elsevier LaTeX (`elsarticle`) Compilation Guide — *{TARGET_JOURNAL}*

**Author:** {AUTHOR_FULL} ({AFFIL_FULL}, `{AUTHOR_EMAIL}`)

## Included Files
- `manuscript_elsarticle.tex`: Official Elsevier review submission (`preprint,12pt,number,sort&compress` with line numbers & Highlights).
- `manuscript_elsarticle_twocol.tex`: Official Elsevier published two-column journal proof (`final,5p,times,twocolumn`).
- `supplementary_elsarticle.tex`: Supplementary Methods S1–S4, Tables S1–S11 (including S10A–S10D), and Figures S1–S4.
- `references.bib`: {len(BIB_KEYS)} verified DOI BibTeX entries (`elsarticle-num`).
- `figures/`: 300-DPI PNGs (`Fig1.png`–`Fig7.png`, `FigS1.png`–`FigS3.png`, `FigS4A.png`, `FigS4B.png`, `Graphical_Abstract_CMPB.png`).
- Pre-compiled PDFs generated locally via Tectonic (XeTeX + BibTeX): `manuscript_elsarticle.pdf`, `manuscript_elsarticle_twocol.pdf`, `supplementary_elsarticle.pdf`.

## Compile Locally or on Overleaf
- **Overleaf**: Upload `elsarticle_latex_submission_{VERSION_TAG}.zip` -> select `manuscript_elsarticle.tex` (or `manuscript_elsarticle_twocol.tex`) -> compile with `pdfLaTeX` or `XeLaTeX`.
- **Local TeX Live / MiKTeX**:
  ```bash
  pdflatex manuscript_elsarticle.tex && bibtex manuscript_elsarticle && pdflatex manuscript_elsarticle.tex && pdflatex manuscript_elsarticle.tex
  ```
"""
    (LATEX_DIR / "README_COMPILE.md").write_text(readme_compile, encoding="utf-8")
    return preprint_tex, twocol_tex, supp_tex


# ---------------------------------------------------------------------------
# 2. BUILD OFFICIAL HENRIQUESLAB `bioRxiv` TWO-COLUMN LATEX PACKAGE
# ---------------------------------------------------------------------------

def build_biorxiv_latex_package(main_blocks: List[dict], main_figs: List[dict]):
    BIORXIV_FIG_DIR.mkdir(parents=True, exist_ok=True)
    for stale_fig in ("FigS3A.png", "FigS3B.png"):
        (BIORXIV_FIG_DIR / stale_fig).unlink(missing_ok=True)
    for dst_name, src_path in FIG_SOURCES.items():
        shutil.copy2(src_path, BIORXIV_FIG_DIR / dst_name)
    (BIORXIV_LATEX_DIR / "references.bib").write_text(REFERENCES_BIB.strip() + "\n", encoding="utf-8")

    title, abstract_paras, kw_items, body_blocks = split_main_blocks(main_blocks)

    tex = [
        r"\documentclass[times, twoside]{zHenriquesLab-StyleBioRxiv}",
        "",
        r"\usepackage{booktabs}",
        r"\usepackage{array}",
        r"\usepackage{xurl}",
        r"\usepackage{microtype}",
        r"\emergencystretch=2.5em",
        r"\hypersetup{colorlinks=true,linkcolor=black,citecolor=black,urlcolor=color1}",
        "",
        r"\leadauthor{" + AUTHOR_SURNAME + "}",
        "",
        r"\begin{document}",
        "",
        r"\title{" + md_inline_to_latex(title, allow_citations=False, de_ai=False) + "}",
        r"\shorttitle{" + SHORT_TITLE + "}",
        "",
        r"\author[1,*]{" + AUTHOR_FULL + "}",
        r"\affil[1]{" + AFFIL_FULL + "}",
        "",
        r"\maketitle",
        "",
        r"\begin{abstract}",
    ]
    for ap in abstract_paras:
        tex.append(md_inline_to_latex(ap, allow_citations=False, de_ai=True, allow_lead_in=True))
        tex.append("")
    tex.extend([
        r"\end{abstract}",
        "",
        r"\begin{keywords}",
        " | ".join(escape_latex_plain(k) for k in kw_items),
        r"\end{keywords}",
        "",
        r"\begin{corrauthor}",
        EMAIL_USER + r"\at " + EMAIL_DOM,
        r"\end{corrauthor}",
        "",
    ])
    tex.extend(render_body_latex(body_blocks, main_figs, style="biorxiv"))
    tex.extend([
        r"\section*{Bibliography}",
        r"\bibliography{references}",
        "",
        r"\end{document}",
    ])

    biorxiv_tex = "\n".join(tex) + "\n"
    (BIORXIV_LATEX_DIR / "manuscript_biorxiv.tex").write_text(biorxiv_tex, encoding="utf-8")

    readme = f"""# Official HenriquesLab bioRxiv Two-Column LaTeX Template

Built directly on the widely adopted **HenriquesLab bioRxiv LaTeX template** (`zHenriquesLab-StyleBioRxiv.cls` & `zHenriquesLab-StyleBib.bst`, GPL-3.0, see `LICENSE`).

- **Main source**: `manuscript_biorxiv.tex`
- **Bibliography**: `references.bib` ({len(BIB_KEYS)} verified DOI entries)
- **Figures**: `figures/Fig1.png`–`Fig7.png`
- **Author**: {AUTHOR_FULL}, {AFFIL_FULL} (`{AUTHOR_EMAIL}`)
- **Compatibility**: Verified with both `Tectonic` (`XeTeX`) and `pdfLaTeX` (Overleaf).
"""
    (BIORXIV_LATEX_DIR / "README_COMPILE.md").write_text(readme, encoding="utf-8")
    return biorxiv_tex


# ---------------------------------------------------------------------------
# 3. COMPILE ALL REAL LATEX DOCUMENTS WITH TECTONIC
# ---------------------------------------------------------------------------

def compile_tex_tectonic(tex_path: Path, out_dir: Path, final_pdf_path: Path):
    assert TECTONIC_EXE.exists(), f"Tectonic not found at {TECTONIC_EXE}"
    out_dir.mkdir(parents=True, exist_ok=True)
    cmd = [str(TECTONIC_EXE), "-X", "compile", str(tex_path), "--outdir", str(out_dir)]
    res = subprocess.run(cmd, capture_output=True, text=True, timeout=180)
    built_pdf = out_dir / (tex_path.stem + ".pdf")
    if res.returncode != 0 or not built_pdf.exists():
        raise RuntimeError(f"Tectonic failed on {tex_path.name} (rc={res.returncode}):\n{res.stdout[-1500:]}\n{res.stderr[-1500:]}")
    if built_pdf.resolve() != final_pdf_path.resolve():
        final_pdf_path.parent.mkdir(parents=True, exist_ok=True)
        shutil.copy2(built_pdf, final_pdf_path)
    return res.stdout + "\n" + res.stderr


# ---------------------------------------------------------------------------
# 4. BUILD CLEAN ELSEVIER WORD (.docx) PACKAGE (WITH REAL AUTHOR & DE-AI STYLE)
# ---------------------------------------------------------------------------

def _add_math_runs_docx(para, expr: str, bold: bool, font_size: float):
    s = expr.strip()
    s = s.replace(r"\!", "").replace(r"\;", " ").replace(r"\,", " ")
    s = s.replace(r"\Big(", "(").replace(r"\Big)", ")")
    s = s.replace(r"\left(", "(").replace(r"\right)", ")")
    s = s.replace(r"\mathcal{C}", "C").replace(r"\mathcal{G}", "G").replace(r"\mathbb{I}", "I")
    s = s.replace(r"\setminus", " \\ ").replace(r"\{", "{").replace(r"\}", "}")
    s = s.replace(r"\%", "%").replace(r"\_", "@@US@@")
    s = s.replace(r"\le", "≤").replace(r"\ge", "≥").replace(r"\ne", "≠")
    s = s.replace(r"\times", "×").replace(r"\approx", "≈").replace(r"\in", "∈")
    s = s.replace(r"\Delta", "Δ").replace(r"\kappa", "κ").replace(r"\rho", "ρ")
    s = s.replace(r"\tau", "τ").replace(r"\varepsilon", "ε").replace(r"\mid", "|")
    s = s.replace(r"\alpha", "α").replace(r"\beta", "β").replace(r"\gamma", "γ").replace(r"\delta", "δ")
    s = s.replace(r"\dagger", "†").replace(r"\ast", "*")
    s = s.replace(r"\max", "max").replace(r"\sum", "Σ")
    while r"\frac{" in s:
        idx = s.find(r"\frac{")
        def _grp(st: str, st_i: int) -> Tuple[str, int]:
            depth = 0
            for j in range(st_i, len(st)):
                if st[j] == "{":
                    depth += 1
                elif st[j] == "}":
                    depth -= 1
                    if depth == 0:
                        return st[st_i + 1:j], j + 1
            return st[st_i + 1:], len(st)
        num, nxt = _grp(s, idx + 5)
        den, end = _grp(s, nxt)
        s = s[:idx] + f"[{num}] / [{den}]" + s[end:]
    s = re.sub(r"\\(?:text|mathrm)\{([^}]*)\}", r"\1", s)
    s = s.replace(r"\log", "log")
    tok_re = re.compile(r"(_\{[^}]+\}|\^\{[^}]+\}|_[A-Za-z0-9]+|\^[A-Za-z0-9\+\-\*†]+)")
    pos = 0
    for m in tok_re.finditer(s):
        if m.start() > pos:
            r = para.add_run(s[pos:m.start()].replace("@@US@@", "_"))
            r.font.name = "Times New Roman"
            r.font.size = Pt(font_size)
            r.bold = bold
        tok = m.group(0)
        is_sub = tok.startswith("_")
        inner = (tok[2:-1] if tok[1] == "{" else tok[1:]).replace("@@US@@", "_")
        inner = inner.replace("-", "−") if not is_sub else inner
        r = para.add_run(inner)
        r.font.name = "Times New Roman"
        r.font.size = Pt(font_size)
        r.bold = bold
        if is_sub:
            r.font.subscript = True
        else:
            r.font.superscript = True
        pos = m.end()
    if pos < len(s):
        r = para.add_run(s[pos:].replace("@@US@@", "_"))
        r.font.name = "Times New Roman"
        r.font.size = Pt(font_size)
        r.bold = bold


def render_inline_docx(para, nodes: List[dict], bold: bool = False, italic: bool = False, font_size: float = 11.5):
    for nd in nodes:
        t = nd["type"]
        if t == "text":
            if nd["val"]:
                r = para.add_run(nd["val"])
                r.bold = bold
                r.italic = italic
                r.font.name = "Times New Roman"
                r.font.size = Pt(font_size)
        elif t == "math":
            _add_math_runs_docx(para, nd["val"], bold, font_size)
        elif t == "code":
            val = nd["val"]
            role = classify_inline_code(val)
            r = para.add_run(val)
            if role == "gene":
                r.font.name = "Times New Roman"
                r.font.size = Pt(font_size)
                r.bold = bold
                r.italic = True
            elif role == "code":
                r.font.name = "Courier New"
                r.font.size = Pt(max(font_size - 1.2, 7.5))
                r.bold = bold
                r.italic = italic
            else:
                r.font.name = "Times New Roman"
                r.font.size = Pt(font_size)
                r.bold = bold
                r.italic = italic
        elif t == "bold":
            render_inline_docx(para, nd["children"], bold=True, italic=italic, font_size=font_size)
        elif t == "italic":
            render_inline_docx(para, nd["children"], bold=bold, italic=True, font_size=font_size)


def add_rich_runs_docx(para, text: str, base_bold: bool = False, base_italic: bool = False, font_size: float = 11.5, de_ai: bool = True, allow_lead_in: bool = True):
    ast = parse_inline_ast(text)
    if de_ai:
        ast = strip_ai_emphasis_bold(ast, allow_lead_in=allow_lead_in)
    render_inline_docx(para, ast, bold=base_bold, italic=base_italic, font_size=font_size)


def set_page_margins(section, top=0.9, bottom=0.9, left=0.9, right=0.9, landscape=False):
    if landscape:
        section.orientation = WD_ORIENT.LANDSCAPE
        section.page_width = Inches(11.0)
        section.page_height = Inches(8.5)
    else:
        section.orientation = WD_ORIENT.PORTRAIT
        section.page_width = Inches(8.5)
        section.page_height = Inches(11.0)
    section.top_margin = Inches(top)
    section.bottom_margin = Inches(bottom)
    section.left_margin = Inches(left)
    section.right_margin = Inches(right)


def _append_field(para, field_name: str):
    run = para.add_run()
    run.font.name = "Times New Roman"
    run.font.size = Pt(9)
    for xml_str in (
        r'<w:fldChar %s w:fldCharType="begin"/>' % nsdecls("w"),
        r'<w:instrText %s xml:space="preserve"> %s </w:instrText>' % (nsdecls("w"), field_name),
        r'<w:fldChar %s w:fldCharType="separate"/>' % nsdecls("w"),
        r'<w:fldChar %s w:fldCharType="end"/>' % nsdecls("w"),
    ):
        run._r.append(parse_xml(xml_str))


def add_header_footer(section, header_text: str):
    section.different_first_page_header_footer = False
    hp = section.header.paragraphs[0]
    hp.alignment = WD_ALIGN_PARAGRAPH.RIGHT
    r = hp.add_run(header_text)
    r.font.name = "Times New Roman"
    r.font.size = Pt(9)
    r.font.italic = True
    r.font.color.rgb = RGBColor(0x44, 0x44, 0x44)

    fp = section.footer.paragraphs[0]
    fp.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r1 = fp.add_run("Page ")
    r1.font.name = "Times New Roman"
    r1.font.size = Pt(9)
    _append_field(fp, "PAGE")
    r2 = fp.add_run(" of ")
    r2.font.name = "Times New Roman"
    r2.font.size = Pt(9)
    _append_field(fp, "NUMPAGES")


def style_three_line_table(table, aligns: List[str]):
    table.alignment = WD_TABLE_ALIGNMENT.CENTER
    tblPr = table._tbl.tblPr
    tblPr.append(parse_xml(
        f'<w:tblBorders {nsdecls("w")}>'
        '  <w:top w:val="single" w:sz="10" w:space="0" w:color="000000"/>'
        '  <w:bottom w:val="single" w:sz="10" w:space="0" w:color="000000"/>'
        '  <w:left w:val="none"/>'
        '  <w:right w:val="none"/>'
        '  <w:insideH w:val="none"/>'
        '  <w:insideV w:val="none"/>'
        '</w:tblBorders>'
    ))
    for r_idx, row in enumerate(table.rows):
        trPr = row._tr.get_or_add_trPr()
        trPr.append(parse_xml(f'<w:cantSplit {nsdecls("w")}/>'))
        if r_idx == 0:
            trPr.append(parse_xml(f'<w:tblHeader {nsdecls("w")}/>'))
        for c_idx, cell in enumerate(row.cells):
            cell.vertical_alignment = WD_ALIGN_VERTICAL.CENTER
            tcPr = cell._tc.get_or_add_tcPr()
            tcPr.append(parse_xml(
                f'<w:tcMar {nsdecls("w")}>'
                '  <w:top w:w="50" w:type="dxa"/>'
                '  <w:bottom w:w="50" w:type="dxa"/>'
                '  <w:left w:w="70" w:type="dxa"/>'
                '  <w:right w:w="70" w:type="dxa"/>'
                '</w:tcMar>'
            ))
            if r_idx == 0:
                tcPr.append(parse_xml(
                    f'<w:tcBorders {nsdecls("w")}>'
                    '  <w:bottom w:val="single" w:sz="6" w:space="0" w:color="000000"/>'
                    '</w:tcBorders>'
                ))
            align = aligns[c_idx] if c_idx < len(aligns) else "left"
            for p in cell.paragraphs:
                p.paragraph_format.space_before = Pt(1)
                p.paragraph_format.space_after = Pt(1)
                p.paragraph_format.line_spacing = 1.05
                p.alignment = WD_ALIGN_PARAGRAPH.RIGHT if align == "right" else (WD_ALIGN_PARAGRAPH.CENTER if align == "center" else WD_ALIGN_PARAGRAPH.LEFT)


def add_docx_table(doc: Document, header: List[str], aligns: List[str], rows: List[List[str]], caption: str, wide_landscape: bool = False, header_text: str = ""):
    if wide_landscape:
        sec = doc.add_section(WD_SECTION.NEW_PAGE)
        set_page_margins(sec, top=0.65, bottom=0.65, left=0.65, right=0.65, landscape=True)
        add_header_footer(sec, header_text)
    cap_p = doc.add_paragraph()
    cap_p.paragraph_format.space_before = Pt(8)
    cap_p.paragraph_format.space_after = Pt(4)
    cap_p.paragraph_format.keep_with_next = True
    add_rich_runs_docx(cap_p, caption, base_bold=True, font_size=10.0, de_ai=False)

    ncols = len(header)
    tbl = doc.add_table(rows=1 + len(rows), cols=ncols)
    font_sz = 7.5 if ncols >= 12 else (8.0 if ncols >= 9 else 8.8)
    for c_idx, h in enumerate(header):
        add_rich_runs_docx(tbl.rows[0].cells[c_idx].paragraphs[0], h, base_bold=True, font_size=font_sz, de_ai=False)
    for r_idx, row in enumerate(rows):
        padded = row + [""] * (ncols - len(row))
        for c_idx in range(ncols):
            add_rich_runs_docx(tbl.rows[r_idx + 1].cells[c_idx].paragraphs[0], padded[c_idx], base_bold=False, font_size=font_sz, de_ai=False)
    style_three_line_table(tbl, aligns)

    if wide_landscape:
        sec2 = doc.add_section(WD_SECTION.NEW_PAGE)
        set_page_margins(sec2, top=0.9, bottom=0.9, left=0.9, right=0.9, landscape=False)
        add_header_footer(sec2, header_text)


def add_docx_figure(doc: Document, files: List[str], label: str, caption: str):
    if len(files) == 1:
        img_path = LATEX_FIG_DIR / files[0]
        with Image.open(img_path) as im:
            w_px, h_px = im.size
        width_in = w_px * min(6.4 / w_px, 7.2 / h_px)
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.keep_with_next = True
        p_img.add_run().add_picture(str(img_path), width=Inches(width_in))
    else:
        p_img = doc.add_paragraph()
        p_img.alignment = WD_ALIGN_PARAGRAPH.CENTER
        p_img.paragraph_format.keep_with_next = True
        for f in files:
            p_img.add_run().add_picture(str(LATEX_FIG_DIR / f), width=Inches(3.15))
            p_img.add_run("  ")
    p_cap = doc.add_paragraph()
    p_cap.paragraph_format.space_before = Pt(3)
    p_cap.paragraph_format.space_after = Pt(12)
    p_cap.paragraph_format.line_spacing = 1.15
    add_rich_runs_docx(p_cap, f"**{label}.** {caption}", font_size=10.0, de_ai=False)


def init_academic_docx(header_text: str) -> Document:
    doc = Document()
    set_page_margins(doc.sections[0], top=0.9, bottom=0.9, left=0.9, right=0.9, landscape=False)
    add_header_footer(doc.sections[0], header_text)
    normal = doc.styles["Normal"]
    normal.font.name = "Times New Roman"
    normal.font.size = Pt(12.0)
    normal.paragraph_format.line_spacing = 1.5
    normal.paragraph_format.space_after = Pt(6)
    return doc


def add_heading_docx(doc: Document, text: str, level: int):
    p = doc.add_paragraph()
    p.paragraph_format.keep_with_next = True
    sz = {1: 14.5, 2: 12.5, 3: 11.5}.get(level, 11.0)
    p.paragraph_format.space_before = Pt(12 if level <= 2 else 8)
    p.paragraph_format.space_after = Pt(5 if level <= 2 else 3)
    add_rich_runs_docx(p, text, base_bold=True, base_italic=(level >= 4), font_size=sz, de_ai=False)
    return p


def compute_manuscript_counts(main_md_text: str, supp_md_text: str, main_figs: List[dict], supp_figs: List[dict]) -> dict:
    """Dynamically calculate verified CMPB word/table/figure/reference counts and enforce limits."""
    m_abs = re.search(r"## Structured Abstract\n+(.*?)\n+\*\*Keywords:", main_md_text, re.S)
    assert m_abs, "Missing Structured Abstract block in manuscript_draft.md"
    abs_txt = m_abs.group(1)
    for req_hdr in ("**Background and Objective:**", "**Methods:**", "**Results:**", "**Conclusions:**"):
        assert req_hdr in abs_txt, f"CMPB Structured Abstract missing required heading: {req_hdr}"
    abs_words_all = len(re.findall(r"\S+", abs_txt))
    abs_words_body = len(re.findall(r"\S+", re.sub(r"\*\*[^*]+:\*\*", "", abs_txt)))
    assert abs_words_all <= 350, f"CMPB Abstract exceeds 350-word limit: {abs_words_all}"

    m_hl = re.search(r"## Highlights\n+(.*?)\n+---", main_md_text, re.S)
    assert m_hl, "Missing Highlights block in manuscript_draft.md"
    md_hls = [ln[2:].strip() for ln in m_hl.group(1).splitlines() if ln.startswith("* ")]
    assert 3 <= len(md_hls) <= 5, f"CMPB requires 3-5 Highlights, found {len(md_hls)}"
    for h in md_hls:
        assert len(h) <= 85, f"Markdown highlight exceeds 85 chars ({len(h)}): {h}"

    m_body = re.search(r"## 1\. Introduction\n+(.*?)\n+## References", main_md_text, re.S)
    assert m_body, "Missing main body in manuscript_draft.md"
    body_lines = [ln for ln in m_body.group(1).splitlines() if not ln.strip().startswith("|")]
    body_no_tbl = "\n".join(body_lines)
    body_no_cap = re.sub(r"### Figure Captions.*?(?=\n## 4\. Discussion)", "", body_no_tbl, flags=re.S)
    body_words_excl_tbl_cap = len(re.findall(r"\S+", body_no_cap))
    body_words_excl_tbl = len(re.findall(r"\S+", body_no_tbl))

    main_table_count = len(re.findall(r"^\*\*Table\s+\d+\.", main_md_text, re.M))
    supp_table_count = len(re.findall(r"^###\s+Table\s+S\d+\.", supp_md_text, re.M))
    ref_part = main_md_text.split("## References", 1)[1]
    ref_nums = [int(x) for x in re.findall(r"^(\d+)\.\s", ref_part, re.M)]
    assert ref_nums == list(range(1, len(BIB_KEYS) + 1)), f"Reference list mismatch: {len(ref_nums)} vs {len(BIB_KEYS)}"

    return {
        "abstract_words_incl_headings": abs_words_all,
        "abstract_words_excl_headings": abs_words_body,
        "body_words_excl_tables_captions_refs": body_words_excl_tbl_cap,
        "body_words_excl_tables_refs": body_words_excl_tbl,
        "main_tables": main_table_count,
        "main_figures": len(main_figs),
        "supp_tables": supp_table_count,
        "supp_figures": len(supp_figs),
        "references": len(ref_nums),
        "highlights_lengths_md": [len(h) for h in md_hls],
    }


def build_word_package(main_blocks: List[dict], supp_blocks: List[dict], main_figs: List[dict], supp_figs: List[dict], counts: dict):
    WORD_DIR.mkdir(parents=True, exist_ok=True)
    # Remove legacy journal-specific filenames if present
    for pat in ("*_CBM.*", "*_Elsevier.docx"):
        for obsolete in WORD_DIR.glob(pat):
            obsolete.unlink(missing_ok=True)

    assert GRAPHICAL_ABSTRACT_SRC.exists(), f"Missing graphical abstract: {GRAPHICAL_ABSTRACT_SRC}"
    shutil.copy2(GRAPHICAL_ABSTRACT_SRC, WORD_DIR / "Graphical_Abstract_CMPB.png")

    title = main_blocks[0]["text"]
    run_hdr = f"{AUTHOR_SURNAME} — {SHORT_TITLE}"

    # Title_Page.docx
    tp = init_academic_docx(f"Title Page — {TARGET_JOURNAL}")
    add_heading_docx(tp, title, level=1)
    for line in [
        f"**Short Title:** {SHORT_TITLE}",
        f"**Author:** {AUTHOR_FULL}¹*",
        f"**Affiliation:** ¹{AFFIL_FULL}",
        f"**Corresponding Author:** {AUTHOR_FULL}, {AFFIL_FULL}. Email: {AUTHOR_EMAIL}",
    ]:
        p = tp.add_paragraph()
        add_rich_runs_docx(p, line, font_size=11.5, de_ai=False)

    add_heading_docx(tp, "Manuscript Metadata", level=2)
    counts_str = (
        f"**Counts:** Structured Abstract {counts['abstract_words_incl_headings']} words "
        f"({counts['abstract_words_excl_headings']} excl. headings; CMPB limit 350); "
        f"Main Text {counts['body_words_excl_tables_captions_refs']:,} words excl. tables, captions, and references "
        f"({counts['body_words_excl_tables_refs']:,} incl. figure captions); "
        f"{counts['main_tables']} Main Tables; {counts['main_figures']} Main Figures + Graphical Abstract; "
        f"{counts['supp_tables']} Supplementary Tables; {counts['supp_figures']} Supplementary Figures; "
        f"{counts['references']} References"
    )
    for ml in [
        f"**Target Journal:** *{TARGET_JOURNAL}* (Elsevier; Subscription Track)",
        "**Article Type:** Full-Length Original Research Article",
        counts_str,
        f"**Code and Data Archive:** {REPO_URL} (MIT License, release {VERSION_TAG}; installable package `scddx-guardrail`)",
    ]:
        p = tp.add_paragraph()
        add_rich_runs_docx(p, ml, font_size=11.5, de_ai=False)

    add_heading_docx(tp, "CRediT Authorship Contribution Statement", level=2)
    pc = tp.add_paragraph()
    add_rich_runs_docx(pc, f"**{AUTHOR_FULL}:** Conceptualization, Methodology, Software, Validation, Formal analysis, Investigation, Data curation, Writing – original draft, Writing – review & editing, Visualization.", font_size=11.5, de_ai=False)

    add_heading_docx(tp, "Declarations and Ethics Statement", level=2)
    for dl in [
        "**Declaration of Competing Interest:** The author declares that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper.",
        "**Funding:** This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        "**Ethics Statement:** This study exclusively analyzes de-identified, publicly available human single-cell RNA-seq datasets (10x Genomics PBMC 3k, NCBI GEO GSE84133, EMBL-EBI E-HCAD-9, NCBI GEO GSE96583, NCBI GEO GSE108313) previously approved under the original institutional review boards; no new human subjects or patient-identifiable data were collected.",
        "**Declaration of Generative AI and AI-Assisted Technologies in the Writing Process:** During the preparation of this work, the author used generative AI-assisted tools strictly for language polishing and formatting review. After using these tools, the author reviewed and edited the content as needed and takes full responsibility for the content of the published article. Independently of manuscript preparation, the six commercial large language models evaluated in this study served strictly as experimental subjects benchmarked under blinded protocols.",
    ]:
        p = tp.add_paragraph()
        add_rich_runs_docx(p, dl, font_size=11.5, de_ai=False)
    tp.save(str(WORD_DIR / "Title_Page.docx"))

    # Highlights.docx
    hl_doc = init_academic_docx(f"Highlights — {TARGET_JOURNAL}")
    add_heading_docx(hl_doc, "Highlights", level=1)
    for item in ELSEVIER_HIGHLIGHTS:
        p = hl_doc.add_paragraph(style="List Bullet")
        add_rich_runs_docx(p, item, font_size=12.0, de_ai=False)
    hl_doc.save(str(WORD_DIR / "Highlights.docx"))

    # Cover_Letter_CMPB.docx & .md
    (WORD_DIR / "Cover_Letter_CMPB.md").write_text(COVER_LETTER_MD.strip() + "\n", encoding="utf-8")
    cl_doc = init_academic_docx(f"Cover Letter — {TARGET_JOURNAL}")
    for blk in parse_markdown_blocks(COVER_LETTER_MD):
        if blk["type"] == "para":
            p = cl_doc.add_paragraph()
            p.paragraph_format.line_spacing = 1.15
            add_rich_runs_docx(p, blk["text"], font_size=11.5, de_ai=False)
        elif blk["type"] == "ol":
            for it in blk["items"]:
                p = cl_doc.add_paragraph()
                p.paragraph_format.left_indent = Inches(0.3)
                p.paragraph_format.line_spacing = 1.15
                add_rich_runs_docx(p, f"**{it['num']}.** {it['text']}", font_size=11.0, de_ai=True, allow_lead_in=True)
        elif blk["type"] == "ul":
            for it in blk["items"]:
                p = cl_doc.add_paragraph(style="List Bullet")
                p.paragraph_format.line_spacing = 1.15
                add_rich_runs_docx(p, it, font_size=11.0, de_ai=False)
    cl_doc.save(str(WORD_DIR / "Cover_Letter_CMPB.docx"))

    # Standalone CMPB Compliance Statements (Declaration of Interest, Ethics, Generative AI)
    def _save_statement_docx(filename: str, heading: str, body_paras: List[str], bullets: Optional[List[str]] = None):
        sdoc_st = init_academic_docx(f"{heading} — {TARGET_JOURNAL}")
        add_heading_docx(sdoc_st, heading, level=1)
        meta_lines = [
            f"**Manuscript Title:** {title}",
            f"**Journal:** *{TARGET_JOURNAL}* (Elsevier)",
            f"**Author:** {AUTHOR_FULL}",
            f"**Affiliation:** {AFFIL_FULL}",
            f"**Corresponding Author Email:** {AUTHOR_EMAIL}",
        ]
        p_meta = sdoc_st.add_paragraph()
        p_meta.paragraph_format.line_spacing = 1.15
        add_rich_runs_docx(p_meta, "\n".join(meta_lines), font_size=11.0, de_ai=False)
        for bp in body_paras:
            p = sdoc_st.add_paragraph()
            p.paragraph_format.line_spacing = 1.25
            add_rich_runs_docx(p, bp, font_size=11.5, de_ai=False)
        if bullets:
            for bl in bullets:
                p = sdoc_st.add_paragraph(style="List Bullet")
                p.paragraph_format.line_spacing = 1.15
                add_rich_runs_docx(p, bl, font_size=11.0, de_ai=False)
        p_sig = sdoc_st.add_paragraph()
        p_sig.paragraph_format.space_before = Pt(12)
        add_rich_runs_docx(
            p_sig,
            f"**Signed:**\n{AUTHOR_FULL}\n{AFFIL_FULL}\nDate: {SUBMISSION_DATE}",
            font_size=11.0,
            de_ai=False,
        )
        sdoc_st.save(str(WORD_DIR / filename))

    _save_statement_docx(
        "Declaration_of_Interest_Statement.docx",
        "Declaration of Competing Interest",
        [
            "**Declarations of interest:** none.",
            "The author declares that they have no known competing financial interests or personal relationships that could have appeared to influence the work reported in this paper. This research did not receive any specific grant from funding agencies in the public, commercial, or not-for-profit sectors.",
        ],
    )
    _save_statement_docx(
        "Ethics_Statement.docx",
        "Ethics Statement",
        [
            "This study exclusively performs secondary computational analysis of publicly available, de-identified human single-cell RNA sequencing (scRNA-seq) datasets and curated public gene-marker databases:",
        ],
        bullets=[
            "10x Genomics Human PBMC 3k dataset (`pbmc3k_filtered_gene_bc_matrices`);",
            "Baron et al. (2016) human pancreatic islet scRNA-seq cohort (NCBI GEO accession `GSE84133`, `GSM2230757`–`GSM2230760`);",
            "MacParland et al. (2018) human liver scRNA-seq cohort (EMBL-EBI Single Cell Expression Atlas accession `E-HCAD-9`);",
            "Kang et al. (2018) Demuxlet human PBMC cohort (NCBI GEO accession `GSE96583`, `GSM2560248`);",
            "Stoeckius et al. (2018) Cell Hashing human PBMC cohort (NCBI GEO accession `GSE108313`, `GSM2895282` and `GSM2895283`);",
            "Publicly accessible reference marker databases CellMarker 2.0 and PanglaoDB.",
        ],
    )
    # Add concluding ethics paragraph before signature in Ethics_Statement.docx
    eth_doc = Document(str(WORD_DIR / "Ethics_Statement.docx"))
    sig_para = eth_doc.paragraphs[-1]
    p_eth_end = sig_para.insert_paragraph_before()
    p_eth_end.paragraph_format.line_spacing = 1.25
    add_rich_runs_docx(
        p_eth_end,
        "All original human cohorts were collected and released under institutional review board (IRB) approvals and informed consent procedures documented in their respective original publications. No new human participants, biological specimens, clinical interventions, animal experiments, or personally identifiable data were collected or generated in this study. Accordingly, separate institutional ethics committee approval and additional informed consent were not required. All analyses complied with public data access policies and the ethical principles of the Declaration of Helsinki.",
        font_size=11.5,
        de_ai=False,
    )
    eth_doc.save(str(WORD_DIR / "Ethics_Statement.docx"))

    _save_statement_docx(
        "Generative_AI_Declaration.docx",
        "Declaration of Generative AI and AI-Assisted Technologies in the Writing Process",
        [
            "During the preparation of this work, the author used generative AI-assisted tools strictly for language polishing and formatting review. After using these tools, the author reviewed and edited the content as needed and takes full responsibility for the content of the published article.",
            "Independently of manuscript preparation, the six commercial large language models evaluated in this study (DeepSeek V4.1 Flash, Claude Haiku 5.5, GLM 5.3 Flash, GPT-6.2 Sol, GPT-6.2 Astra, and Claude Opus 5.5) served strictly as experimental subjects benchmarked under blinded protocols.",
        ],
    )

    # Manuscript_CMPB.docx
    mdoc = init_academic_docx(run_hdr)
    add_heading_docx(mdoc, title, level=1)
    p_by = mdoc.add_paragraph()
    p_by.paragraph_format.space_after = Pt(10)
    add_rich_runs_docx(p_by, f"{AUTHOR_FULL}¹*  |  ¹{AFFIL_FULL}  |  *Correspondence: {AUTHOR_EMAIL}", font_size=10.5, de_ai=False)

    eq_counter = 0
    in_skip_figs = False
    in_refs = False
    i = 1
    while i < len(main_blocks):
        b = main_blocks[i]
        if b["type"] == "hr":
            i += 1
            continue
        if b["type"] == "heading":
            ht = b["text"]
            if ht == "Highlights":
                add_heading_docx(mdoc, "Highlights", level=2)
                for h_item in ELSEVIER_HIGHLIGHTS:
                    p = mdoc.add_paragraph(style="List Bullet")
                    p.paragraph_format.line_spacing = 1.25
                    add_rich_runs_docx(p, h_item, font_size=11.5, de_ai=False)
                i += 1
                while i < len(main_blocks) and main_blocks[i]["type"] in ("ul", "hr"):
                    i += 1
                continue
            if ht == "Figure Captions":
                in_skip_figs = True
                i += 1
                continue
            in_skip_figs = False
            in_refs = (ht == "References")
            add_heading_docx(mdoc, ht, level=b["level"])
            i += 1
            continue
        if in_skip_figs:
            i += 1
            continue
        if b["type"] == "para" and b["text"].startswith("**Table ") and i + 1 < len(main_blocks) and main_blocks[i + 1]["type"] == "table":
            tb = main_blocks[i + 1]
            add_docx_table(mdoc, tb["header"], tb["aligns"], tb["rows"], b["text"], wide_landscape=(len(tb["header"]) >= 11), header_text=run_hdr)
            i += 2
            continue
        if b["type"] == "para":
            p = mdoc.add_paragraph()
            add_rich_runs_docx(p, b["text"], font_size=12.0, de_ai=True, allow_lead_in=True)
        elif b["type"] == "math":
            eq_counter += 1
            p = mdoc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            _add_math_runs_docx(p, b["text"], bold=False, font_size=11.5)
            r_eq = p.add_run(f"    ({eq_counter})")
            r_eq.font.name = "Times New Roman"
            r_eq.font.size = Pt(11.0)
        elif b["type"] == "ul":
            for it in b["items"]:
                p = mdoc.add_paragraph(style="List Bullet")
                add_rich_runs_docx(p, it, font_size=12.0, de_ai=True, allow_lead_in=True)
        elif b["type"] == "ol":
            for it in b["items"]:
                p = mdoc.add_paragraph()
                if in_refs:
                    p.paragraph_format.left_indent = Inches(0.35)
                    p.paragraph_format.first_line_indent = Inches(-0.35)
                    p.paragraph_format.line_spacing = 1.15
                    p.paragraph_format.space_after = Pt(4)
                    add_rich_runs_docx(p, f"{it['num']}. {it['text']}", font_size=10.5, de_ai=False)
                else:
                    segs = it.get("segments") or [{"type": "text", "text": it["text"]}]
                    p.paragraph_format.left_indent = Inches(0.3)
                    emitted_first = False
                    for seg in segs:
                        if seg["type"] == "text":
                            if not emitted_first:
                                add_rich_runs_docx(p, f"{it['num']}. {seg['text']}", font_size=12.0, de_ai=True, allow_lead_in=True)
                                emitted_first = True
                            else:
                                pp = mdoc.add_paragraph()
                                pp.paragraph_format.left_indent = Inches(0.3)
                                add_rich_runs_docx(pp, seg["text"], font_size=12.0, de_ai=True, allow_lead_in=False)
                        elif seg["type"] == "math":
                            if not emitted_first:
                                add_rich_runs_docx(p, f"{it['num']}.", font_size=12.0, de_ai=False)
                                emitted_first = True
                            eq_counter += 1
                            pm = mdoc.add_paragraph()
                            pm.alignment = WD_ALIGN_PARAGRAPH.CENTER
                            _add_math_runs_docx(pm, seg["text"], bold=False, font_size=11.5)
                            r_eq = pm.add_run(f"    ({eq_counter})")
                            r_eq.font.name = "Times New Roman"
                            r_eq.font.size = Pt(11.0)
        i += 1

    mdoc.add_page_break()
    add_heading_docx(mdoc, "Figures", level=2)
    for idx, fg in enumerate(main_figs):
        if idx > 0:
            mdoc.add_page_break()
        add_docx_figure(mdoc, fg["files"], fg["label"], fg["caption"])
    mdoc.save(str(WORD_DIR / "Manuscript_CMPB.docx"))

    # Supplementary_Materials_CMPB.docx
    shdr = f"Supplementary Materials — {AUTHOR_SURNAME}"
    sdoc = init_academic_docx(shdr)
    add_heading_docx(sdoc, "Supplementary Materials", level=1)
    p_st = sdoc.add_paragraph()
    add_rich_runs_docx(p_st, f"**{title}**\n{AUTHOR_FULL} ({AFFIL_FULL}; {AUTHOR_EMAIL})", font_size=11.5, de_ai=False)

    i = 0
    skip_sfigs = False
    while i < len(supp_blocks):
        b = supp_blocks[i]
        if i <= 2 and (b.get("level") == 1 or "Neuro-Symbolic" in b.get("text", "")):
            i += 1
            continue
        if b["type"] == "hr":
            i += 1
            continue
        if b["type"] == "heading":
            ht = b["text"]
            if ht == "Supplementary Figures":
                skip_sfigs = True
                i += 1
                continue
            skip_sfigs = False
            if b["level"] in (3, 4) and i + 1 < len(supp_blocks) and supp_blocks[i + 1]["type"] == "table":
                tb = supp_blocks[i + 1]
                is_wide = ht.startswith(("Table S3", "Table S6", "Table S7", "Table S8", "Table S9", "Table S10")) or len(tb["header"]) >= 9
                add_docx_table(sdoc, tb["header"], tb["aligns"], tb["rows"], f"**{ht}**", wide_landscape=is_wide, header_text=shdr)
                i += 2
                continue
            add_heading_docx(sdoc, ht, level=b["level"])
            i += 1
            continue
        if skip_sfigs:
            i += 1
            continue
        if b["type"] == "para":
            p = sdoc.add_paragraph()
            add_rich_runs_docx(p, b["text"], font_size=11.5, de_ai=True, allow_lead_in=True)
        elif b["type"] == "math":
            p = sdoc.add_paragraph()
            p.alignment = WD_ALIGN_PARAGRAPH.CENTER
            _add_math_runs_docx(p, b["text"], bold=False, font_size=11.0)
        elif b["type"] == "ul":
            for it in b["items"]:
                p = sdoc.add_paragraph(style="List Bullet")
                add_rich_runs_docx(p, it, font_size=11.5, de_ai=True, allow_lead_in=True)
        elif b["type"] == "ol":
            for it in b["items"]:
                segs = it.get("segments") or [{"type": "text", "text": it["text"]}]
                p = sdoc.add_paragraph()
                p.paragraph_format.left_indent = Inches(0.3)
                emitted_first = False
                for seg in segs:
                    if seg["type"] == "text":
                        if not emitted_first:
                            add_rich_runs_docx(p, f"{it['num']}. {seg['text']}", font_size=11.5, de_ai=True, allow_lead_in=True)
                            emitted_first = True
                        else:
                            pp = sdoc.add_paragraph()
                            pp.paragraph_format.left_indent = Inches(0.3)
                            add_rich_runs_docx(pp, seg["text"], font_size=11.5, de_ai=True, allow_lead_in=False)
                    elif seg["type"] == "math":
                        if not emitted_first:
                            add_rich_runs_docx(p, f"{it['num']}.", font_size=11.5, de_ai=False)
                            emitted_first = True
                        pm = sdoc.add_paragraph()
                        pm.alignment = WD_ALIGN_PARAGRAPH.CENTER
                        _add_math_runs_docx(pm, seg["text"], bold=False, font_size=11.0)
        i += 1

    sdoc.add_page_break()
    add_heading_docx(sdoc, "Supplementary Figures", level=2)
    for idx, fg in enumerate(supp_figs):
        if idx > 0:
            sdoc.add_page_break()
        add_docx_figure(sdoc, fg["files"], fg["label"], fg["caption"])
    sdoc.save(str(WORD_DIR / "Supplementary_Materials_CMPB.docx"))


# ---------------------------------------------------------------------------
# 5. VALIDATE, PACKAGE ZIPS, WRITE CHECKLIST
# ---------------------------------------------------------------------------

def validate_latex(tex_str: str, name: str, bib_str: str, base_dir: Path):
    errors = []
    cleaned = re.sub(r"\\[{}]", "", tex_str)
    if cleaned.count("{") != cleaned.count("}"):
        errors.append(f"{name}: unbalanced braces")
    begins = re.findall(r"\\begin\{([^}]+)\}", tex_str)
    ends = re.findall(r"\\end\{([^}]+)\}", tex_str)
    if sorted(begins) != sorted(ends):
        errors.append(f"{name}: mismatched environments")
    if "**" in tex_str:
        errors.append(f"{name}: stray '**'")
    if r"\textbackslash" in tex_str:
        errors.append(f"{name}: visible '\\textbackslash' escape residue")
    for lno, ln in enumerate(tex_str.splitlines(), 1):
        if re.search(r"\\textit\{\\textbackslash|\{\\textbackslash", ln):
            errors.append(f"{name}: TeX escape leak on L{lno}")
        if re.search(r"[.)]\*\s*$", ln):
            errors.append(f"{name}: dangling trailing markdown '*' on L{lno}")
    bib_keys_defined = set(re.findall(r"@\w+\{([^,]+),", bib_str))
    for grp in re.findall(r"\\cite\{([^}]+)\}", tex_str):
        for k in grp.split(","):
            if k.strip() not in bib_keys_defined:
                errors.append(f"{name}: undefined cite '{k.strip()}'")
    for fig in re.findall(r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}", tex_str):
        if not (base_dir / fig).exists():
            errors.append(f"{name}: missing figure '{fig}'")
    non_ascii = [idx + 1 for idx, ln in enumerate(tex_str.splitlines()) if any(ord(ch) > 127 for ch in ln)]
    if non_ascii:
        errors.append(f"{name}: non-ASCII on {len(non_ascii)} lines (first L{non_ascii[0]})")
    return errors


def build_zips_and_checklist(counts: dict):
    DIST_DIR.mkdir(parents=True, exist_ok=True)
    # Remove stale pre-v2.4.0 archives so release_assets stays clean
    for old_zip in DIST_DIR.glob("*.zip"):
        old_zip.unlink()

    # 1. Elsevier Overleaf / Editorial Manager ZIP (exclude compiled PDFs from source zip to keep lean)
    els_zip = DIST_DIR / f"elsarticle_latex_submission_{VERSION_TAG}.zip"
    with zipfile.ZipFile(els_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(LATEX_DIR.rglob("*")):
            if f.is_file() and f.suffix.lower() != ".pdf":
                zf.write(f, arcname=f.relative_to(LATEX_DIR))

    # 2. Official HenriquesLab bioRxiv Overleaf ZIP
    bio_zip = DIST_DIR / f"biorxiv_henriqueslab_latex_{VERSION_TAG}.zip"
    with zipfile.ZipFile(bio_zip, "w", compression=zipfile.ZIP_DEFLATED) as zf:
        for f in sorted(BIORXIV_LATEX_DIR.rglob("*")):
            if f.is_file() and f.suffix.lower() != ".pdf":
                zf.write(f, arcname=f.relative_to(BIORXIV_LATEX_DIR))

    checklist = f"""# Submission Package Guide ({VERSION_TAG} — *{TARGET_JOURNAL}*)

**Author:** {AUTHOR_FULL}  
**Affiliation:** {AFFIL_FULL}  
**Correspondence:** {AUTHOR_EMAIL}  
**Counts:** Abstract {counts['abstract_words_incl_headings']} words (CMPB limit 350); Main Body {counts['body_words_excl_tables_captions_refs']:,} words (excl. tables/captions/refs); {counts['main_tables']} Main Tables; {counts['main_figures']} Main Figures + Graphical Abstract; {counts['supp_tables']} Supplementary Tables; {counts['supp_figures']} Supplementary Figures; {counts['references']} Verified DOI References

All PDFs in this submission package are compiled directly from genuine LaTeX sources via **Tectonic (XeTeX + BibTeX)** using official publisher/community document classes (no HTML-to-PDF conversion).

## 1. Official bioRxiv Two-Column Preprint (HenriquesLab Template)
- **Compiled PDF**: `biorxiv_preprint/bioRxiv_Preprint_Manuscript.pdf` (built from `zHenriquesLab-StyleBioRxiv.cls` + `zHenriquesLab-StyleBib.bst`)
- **Compiled Supplementary PDF**: `biorxiv_preprint/bioRxiv_Supplementary_Materials.pdf`
- **LaTeX Source Folder**: `biorxiv_latex/` (`manuscript_biorxiv.tex`, `zHenriquesLab-StyleBioRxiv.cls`, `zHenriquesLab-StyleBib.bst`, `references.bib`, `figures/`)

## 2. Official Elsevier `elsarticle` Package (*{TARGET_JOURNAL}*)
- **Review Submission PDF** (single-column + line numbers + Highlights): `latex_elsarticle/manuscript_elsarticle.pdf` (`manuscript_elsarticle.tex`)
- **Two-Column Journal Proof PDF** (`final,5p,times,twocolumn`): `latex_elsarticle/manuscript_elsarticle_twocol.pdf` (`manuscript_elsarticle_twocol.tex`)
- **Supplementary Materials PDF**: `latex_elsarticle/supplementary_elsarticle.pdf` (`supplementary_elsarticle.tex`)
- **BibTeX**: `latex_elsarticle/references.bib` ({counts['references']} verified DOI entries)
- **Graphical Abstract**: `latex_elsarticle/figures/Graphical_Abstract_CMPB.png`

## 3. Elsevier CMPB Word (`.docx`) & Compliance Package
- `word_elsevier/Title_Page.docx`
- `word_elsevier/Highlights.docx` (5 bullets, all <= 85 characters, zero cryptic abbreviations)
- `word_elsevier/Graphical_Abstract_CMPB.png`
- `word_elsevier/Manuscript_CMPB.docx`
- `word_elsevier/Supplementary_Materials_CMPB.docx`
- `word_elsevier/Cover_Letter_CMPB.docx` & `Cover_Letter_CMPB.md`
- `word_elsevier/Declaration_of_Interest_Statement.docx`
- `word_elsevier/Ethics_Statement.docx`
- `word_elsevier/Generative_AI_Declaration.docx`

## 4. Clean Release Archives (`{VERSION_TAG}`)
- `release_assets/elsarticle_latex_submission_{VERSION_TAG}.zip`
- `release_assets/biorxiv_henriqueslab_latex_{VERSION_TAG}.zip`
"""
    (SUB_DIR / "SUBMISSION_CHECKLIST.md").write_text(checklist, encoding="utf-8")


def unique_position(lines: list[str], predicate, name: str) -> int:
    matches = [index for index, line in enumerate(lines) if predicate(line)]
    if len(matches) != 1:
        raise ValueError(f"Expected one {name}, found {len(matches)}")
    return matches[0]


def paragraph(text: str, prefix: str) -> str:
    lines = text.splitlines()
    return lines[unique_position(lines, lambda line: line.startswith(prefix), prefix)]


def replace_paragraph(text: str, prefix: str, updated: str) -> str:
    return text.replace(paragraph(text, prefix), updated, 1)


def md_table(text: str, caption: str) -> list[list[str]]:
    section = text.split(paragraph(text, caption), 1)[1].lstrip()
    table = parse_markdown_blocks(section)[0]
    if table["type"] != "table":
        raise ValueError(f"Missing Markdown rows after {caption}")
    return table["rows"]


def tex_table_rows(tex: str, label: str) -> tuple[int, int, list[list[str]]]:
    lines = tex.splitlines(keepends=True)
    start = unique_position(lines, lambda line: line.strip() == rf"\label{{{label}}}", label)
    first = lines.index("\\midrule\n", start) + 1
    last = lines.index("\\bottomrule\n", first)
    rows = [re.split(r"(?<!\\)&", line.strip()[:-2]) for line in lines[first:last]
            if line.rstrip().endswith(r"\\")]
    return first, last, [[cell.strip() for cell in row] for row in rows]


def table_cell(cell: str) -> str:
    cell = re.sub(r"\\textbf\{([^{}]+)\}", r"\1", cell)
    cell = cell.replace(r"\%", "%").replace("nFeat<300", "nFeat < 300")
    return cell.replace("**", "").replace("`", "").replace("–", "--")


def confirm_rows(name: str, actual: list[list[str]], expected: list[list[str]]) -> None:
    if len(actual) != len(expected):
        raise ValueError(f"{name} needs {len(expected)} rows, found {len(actual)}")
    for index, (found, wanted) in enumerate(zip(actual, expected), 1):
        if [table_cell(cell) for cell in found] != [table_cell(cell) for cell in wanted]:
            raise ValueError(f"{name}, row {index}, differs from the CMPB release source")


def sync_tex_table(target: str, source: str, label: str) -> str:
    target_start, target_end, _ = tex_table_rows(target, label)
    source_start, source_end, _ = tex_table_rows(source, label)
    lines = target.splitlines(keepends=True)
    lines[target_start:target_end] = source.splitlines(keepends=True)[source_start:source_end]
    return "".join(lines)


def sync_figure_files(target: str, source: str) -> str:
    figures = r"(\\begin\{figure\}.*?\\label\{([^}]+)\}.*?\\end\{figure\})"
    graphics = r"(\\includegraphics(?:\[[^\]]*\])?\{)([^}]+)(\})"
    paths = {label: re.search(graphics, block)[2] for block, label in re.findall(figures, source, re.S)}

    def update_figure(match):
        block, label = match.groups()
        return re.sub(graphics, lambda graphic: graphic[1] + paths[label] + graphic[3], block)

    return re.sub(figures, update_figure, target, flags=re.S)


def sync_release_tex(main_markdown: str, supp_markdown: str) -> dict[Path, str]:
    source = (CMPB_DIR / "manuscript.tex").read_text(encoding="utf-8")
    supplement = (CMPB_DIR / "supplement.tex").read_text(encoding="utf-8")
    _, abstract_md, _, _ = split_main_blocks(parse_markdown_blocks(main_markdown))
    abstract = [md_inline_to_latex(line, allow_citations=False, de_ai=False) for line in abstract_md]
    if abstract != re.findall(r"^\\textbf\{(?:Background and Objective|Methods|Results|Conclusions):\}.*$",
                              source, re.M):
        raise ValueError("The Markdown abstract differs from CMPB P1")

    gate_rows = md_table(main_markdown, "**CMPB Table 2.")
    confirm_rows("CMPB Table 2", gate_rows, tex_table_rows(source, "tab:swap")[2])
    table_sections = {
        "S3": "### Table S3.",
        "S4B": "#### Table S4B.",
        "S9A": "### Table S9A.",
        "S10D": "#### Table S10D.",
        "S11A": "#### Table S11A.",
        "S11B": "#### Table S11B.",
    }
    for name, caption in table_sections.items():
        markdown_rows = md_table(supp_markdown, caption)
        tex_rows = tex_table_rows(supplement, f"tab:{name}")[2]
        confirm_rows(name, markdown_rows, tex_rows)

    availability = paragraph(main_markdown, "All benchmark and external validation datasets")
    archive = re.search(r"`(https://[^`]+/tree/([^`]+))`", availability)
    if not archive or archive[2] != RELEASE_TAG or archive[1] not in source:
        raise ValueError("The Markdown availability statement must cite the CMPB source tag")

    correction_prefix = "Restoring the builder's parent cells"
    correction = paragraph(source, correction_prefix)
    correction_markdown = re.sub(r"MT\\_(\d+)", r"`MT_\1`", correction)
    correction_markdown = correction_markdown.replace(r"\%", "%").replace("--", "–").replace("Stage~1", "Stage 1")
    if correction_markdown != paragraph(main_markdown, correction_prefix):
        raise ValueError("The Markdown parent-cell correction differs from CMPB")
    passive_prefix = "With passive predictions fixed, the proposed gate"
    passive = paragraph(source, passive_prefix)
    if passive.replace("--", "–") != paragraph(main_markdown, passive_prefix):
        raise ValueError("The Markdown fixed-passive comparison differs from CMPB")
    paired_note = paragraph(supplement, "Each $q$-value adjusts")
    if paired_note.split(" Full results,")[0] != paragraph(supp_markdown, "Each $q$-value adjusts").split(" Full results,")[0]:
        raise ValueError("The Markdown S11B note differs from CMPB")

    targets = {}
    for path in (LATEX_DIR / "manuscript_elsarticle.tex", LATEX_DIR / "manuscript_elsarticle_twocol.tex",
                 BIORXIV_LATEX_DIR / "manuscript_biorxiv.tex"):
        tex = path.read_text(encoding="utf-8")
        if rf"\url{{{archive[1]}}}" not in tex:
            raise ValueError(f"{path.name} does not cite the CMPB source tag")
        for line in abstract:
            tex = replace_paragraph(tex, line.split("}", 1)[0] + "}", line)
        tex = replace_paragraph(tex, correction_prefix, correction)
        if path.parent == LATEX_DIR:
            tex = sync_tex_table(tex, source, "tab:swap")
            tex = replace_paragraph(tex, passive_prefix, passive + " Sensitivity across simulated doublet fractions and panel parameters appears in Supplementary Figs.~S2--S3.")
        else:
            validate_biorxiv_gate_table(tex, gate_rows)
            tex = sync_biorxiv_prose(tex, source, passive)
        targets[path] = tex

    path = LATEX_DIR / "supplementary_elsarticle.tex"
    formatted_supplement = path.read_text(encoding="utf-8")
    for name in table_sections:
        formatted_supplement = sync_tex_table(formatted_supplement, supplement, f"tab:{name}")
    formatted_supplement = replace_paragraph(formatted_supplement, "Each $q$-value adjusts", paired_note)
    seed_note = md_inline_to_latex(paragraph(supp_markdown, "The archived full-tissue"), allow_citations=False)
    seed_prefix = "The archived full-tissue"
    if seed_prefix not in formatted_supplement:
        seed_prefix = "Full-tissue scDblFinder calls were left"
    formatted_supplement = replace_paragraph(formatted_supplement, seed_prefix, seed_note)
    targets[path] = sync_figure_files(formatted_supplement, supplement)
    return targets


def validate_biorxiv_gate_table(tex: str, gate_rows: list[list[str]]) -> None:
    _, _, rows = tex_table_rows(tex, "tab:table1")
    shared = [row for row in rows if not row[0].startswith("3-MAD QC + scDblFinder (0.50)")]
    cells = [[table_cell(row[column]).split()[0] for column in (2, 3, 4, 5, 7)] for row in shared]
    confirm_rows("bioRxiv Table 1 common fields", cells, [row[1:] for row in gate_rows])

    csv_dir = ROOT / "benchmark_v2" / "cmpb_revision"
    gate_labels = (
        "No Gate (Annotator Alone)", "Conv. QC (MT>=10% or nFeat<300)", "Conv. QC (3-MAD MT/Ribo/lowFeat >=50%)",
        "scDblFinder(C, 0.50)", "scDblFinder(C, 0.30)", "Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.50)",
        "Conv. QC(3-MAD MT/Ribo) + scDblFinder(C, 0.30)", "Stage-1 Guardrail (v2.2 Frozen)",
        "Conv. QC(3-MAD MT/Ribo) + scDbl(0.30) + Stage-1",
    )
    with (csv_dir / "benchmark91_gate_standalone_summary.csv").open(encoding="utf-8-sig", newline="") as stream:
        flags = {row["gate_label"]: row for row in csv.DictReader(stream)}
    with (csv_dir / "fixed_annotator_gate_summary_by_annotator.csv").open(encoding="utf-8-sig", newline="") as stream:
        scores = {(row["gate_label"], row["fixed_annotator"]): row for row in csv.DictReader(stream)}
    for table_row, label in zip(rows, gate_labels, strict=True):
        gate = flags[label]
        expected_counts = [gate[key] for key in ("total_flagged_of91", "doublet_caught_of22", "noise_caught_of9", "valid_false_abs_of60")]
        expected_percents = [gate[key] for key in ("review_burden_pct", "doublet_recall_pct", "noise_recall_pct")]
        expected_percents.append(f"{int(expected_counts[-1]) / 60:.1%}".removesuffix("%"))
        for cell, count, percent in zip(table_row[1:5], expected_counts, expected_percents, strict=True):
            actual = re.fullmatch(r"(\d+) \(([\d.]+)%\)", table_cell(cell))
            if not actual or actual[1] != count or float(actual[2]) != float(percent):
                raise ValueError(f"bioRxiv Table 1 standalone value differs from the archived {label} row")
        for annotator, mean_col in (("Fixed_Arm1_Passive", 5), ("Fixed_Arm3_Stage2Agent", 7)):
            score = scores[label, annotator]
            expected = [f"{float(score[field]):.3f}" for field in ("score_mean", "score_min", "score_max")]
            expected.extend(score[field] for field in ("valid_exact_min", "valid_exact_max"))
            actual = re.findall(r"\d+(?:\.\d+)?", table_cell(table_row[mean_col]) + " " + table_row[mean_col + 1])
            if actual != expected:
                raise ValueError(f"bioRxiv Table 1 fixed-annotator value differs from the archived {label} row")


def sync_biorxiv_prose(tex: str, source: str, passive: str) -> str:
    advisory = paragraph(source, "With the advisory annotator fixed").replace(r"\ref{tab:swap}", r"\ref{tab:table1}")
    comparison_prefix = r"Holding \textbf{Fixed Stage-2 Agent (Arm 3)}"
    if comparison_prefix not in tex:
        comparison_prefix = "With the advisory annotator fixed"
    sensitivity = r" Sensitivity across simulated doublet fractions and panel parameters appears in Supplementary Figs.~S2--S3."
    tex = replace_paragraph(tex, comparison_prefix, advisory + " " + passive + sensitivity)
    review = paragraph(source, "At resolution 0.80, Stage 1 and scDblFinder").replace(
        r"Table~\ref{tab:review}", r"Table~\ref{tab:table3}; Fig.~\ref{fig:fig4}A")
    review_prefix = "At resolution 0.80, Stage 1 and scDblFinder"
    if review_prefix in tex:
        tex = replace_paragraph(tex, review_prefix, review)
    else:
        evidence = paragraph(tex, "Stratum-by-stratum accounting")
        tex = tex.replace(evidence, review + "\n\n" + evidence, 1)
    resolution = paragraph(source, "At resolution 0.50, Stage 1 and scDblFinder")
    resolution_prefix = "At resolution 0.50, Stage 1 and scDblFinder"
    if resolution_prefix in tex:
        tex = replace_paragraph(tex, resolution_prefix, resolution)
    else:
        evidence = paragraph(tex, "Stratum-by-stratum accounting")
        tex = tex.replace(evidence, evidence + "\n\n" + resolution, 1)
    discussion_prefix = "Second, "
    discussion = paragraph(source, "The fixed-output comparisons separate routing")
    tex = replace_paragraph(tex, discussion_prefix, discussion_prefix + discussion[0].lower() + discussion[1:])
    conclusions_prefix = "Decoupling deterministic database-mined Stage-1 gating"
    if conclusions_prefix not in tex:
        conclusions_prefix = "Deterministic routing prevents LLM overrides"
    tex = replace_paragraph(tex, conclusions_prefix, paragraph(source, "Deterministic routing prevents LLM overrides"))
    tex = tex.replace(r"Supplementary Tables S9A, S11 and Figs.~S4--S5", r"Supplementary Tables S9A, S11 and Figs.~S2--S3")
    tex = tex.replace(r"Supplementary Tables S1B, S3, S8 and Figs.~S1--S3", r"Supplementary Tables S1B, S3, S8 and Fig.~S1")
    tex = tex.replace(r"Table S9B, and Fig.~S6", r"Table S9B, and Fig.~S4").replace(r"Table S9B, Fig.~S6", r"Table S9B, Fig.~S4")
    tex = tex.replace("HTO-negative high-UMI non-PBMC clusters", "HTO-negative-enriched, high-UMI clusters")
    tex = tex.replace("HTO-Neg Non-PBMC", "HTO-Negative-Enriched").replace("excluding non-PBMC clusters", "excluding C3 and C5")
    tex = tex.replace(r"(unhashed HEK293T non-PBMC spike-ins \cite{stoeckius2018})", r"(compatible with unlabelled spike-ins \cite{stoeckius2018})")
    tex = tex.replace(r"consistent with unhashed HEK293T spike-in cells \cite{stoeckius2018}, \textit{not} high-MT dying cells", r"compatible with unlabelled spike-ins \cite{stoeckius2018}")
    tex = tex.replace(r"\textit{HTO-negative, high-UMI non-PBMC clusters}", r"\textit{HTO-negative-enriched, high-UMI clusters}")
    tex = tex.replace(r"no\_\allowbreak{}lineage\_\allowbreak{}alert", r"no\_\allowbreak{}specific\_\allowbreak{}lineage\_\allowbreak{}alert")
    tex = tex.replace("Excluding non-PBMC C3/C5", "Excluding the HTO-negative-enriched C3 and C5")
    tex = tex.replace(" Adding Stage 1 to the 3-MAD plus scDblFinder(C, 0.30) baseline raised review "
                      "from 6/30 to 13/30 clusters and from 721 to 4,463 profiles.\n", "\n")
    return tex


def release_path(path: Path, root: Path = SUB_DIR) -> Path:
    if (not path.is_relative_to(root) or not path.resolve().is_relative_to(root)
            or any(part.is_symlink() or getattr(part, "is_junction", lambda: False)()
                   for part in (*path.parents, path) if part.is_relative_to(ROOT))):
        raise ValueError(f"Submission path leaves the repository: {path}")
    return path


def release_archive(path: Path, files: dict[str, bytes]) -> None:
    with zipfile.ZipFile(path, "w", compression=zipfile.ZIP_DEFLATED) as archive:
        for name, content in sorted(files.items()):
            archive.writestr(zipfile.ZipInfo(name), content, compress_type=zipfile.ZIP_DEFLATED)
    with zipfile.ZipFile(path) as archive:
        if archive.testzip() or archive.namelist() != sorted(files) or any(
            archive.read(name) != content for name, content in files.items()
        ):
            raise ValueError(f"Archive verification failed for {path.name}")


def build_release(targets: dict[Path, str]) -> dict:
    import fitz

    figures = r"\\includegraphics(?:\[[^\]]*\])?\{([^}]+)\}"
    archive_names = {LATEX_DIR: f"elsarticle_latex_submission_{RELEASE_TAG}.zip",
                     BIORXIV_LATEX_DIR: f"biorxiv_henriqueslab_latex_{RELEASE_TAG}.zip"}
    assets = {
        LATEX_DIR: {"references.bib", "Highlights.txt", "figures/Graphical_Abstract_CMPB.png"},
        BIORXIV_LATEX_DIR: {"references.bib", "LICENSE", "zHenriquesLab-StyleBioRxiv.cls", "zHenriquesLab-StyleBib.bst"},
    }
    outputs = {}
    for path, tex in targets.items():
        referenced_figures = set(re.findall(figures, tex))
        for name in referenced_figures:
            rel = PurePosixPath(name)
            if rel.parent != PurePosixPath("figures") or rel.suffix != ".png":
                raise ValueError(f"Invalid figure path in {path.name}: {name}")
            release_path(path.parent / name)
        bib = release_path(path.parent / "references.bib").read_text(encoding="utf-8")
        errors = validate_latex(tex, path.name, bib, path.parent)
        if errors:
            raise ValueError("\n".join(errors))
        assets[path.parent].update(referenced_figures)
        outputs[release_path(path)] = text_bytes(path, tex)

    readme = LATEX_DIR / "README_COMPILE.md"
    guide = release_path(readme).read_text(encoding="utf-8")
    guide = re.sub(r"(Compilation Guide[^\n]*\()v\d+\.\d+\.\d+(\))", rf"\g<1>{RELEASE_TAG}\2", guide)
    guide = re.sub(r"elsarticle_latex_submission_v\d+\.\d+\.\d+\.zip", archive_names[LATEX_DIR], guide)
    guide = replace_paragraph(guide, "- `figures/`:",
                              "- `figures/`: Main figures `Fig1.png`–`Fig4.png`, supplementary figures "
                              "`FigS1.png` and `FigS4.png`–`FigS6.png`, and `Graphical_Abstract_CMPB.png`. "
                              "The supplement captions number these four figures S1–S4.")
    guide = replace_paragraph(guide, "- `manuscript_elsarticle_twocol.tex`:",
                              "- `manuscript_elsarticle_twocol.tex`: Elsevier two-column proof (`final,5p,times,twocolumn`).")
    guide = re.sub(r"^- Pre-compiled PDFs[^\n]*\n", "", guide, flags=re.M)
    compile_note = "Tectonic compiled the manuscript and supplementary sources from this ZIP."
    if compile_note not in guide:
        guide = guide.replace("## Compile Locally or on Overleaf\n", f"## Compile Locally or on Overleaf\n\n{compile_note}\n\n", 1)
    if f"({RELEASE_TAG})" not in guide.splitlines()[0] or archive_names[LATEX_DIR] not in guide:
        raise ValueError("The Elsevier compilation guide does not identify the current archive")
    outputs[readme] = text_bytes(readme, guide)

    preprint_supplement = "supplementary_elsarticle.tex"
    bio_readme = BIORXIV_LATEX_DIR / "README_COMPILE.md"
    bio_guide = release_path(bio_readme).read_text(encoding="utf-8")
    bio_guide = re.sub(r"(LaTeX Template \()v\d+\.\d+\.\d+(\))", rf"\g<1>{RELEASE_TAG}\2", bio_guide)
    bio_guide = replace_paragraph(bio_guide, "- **Main source**:",
                                  "- **Main source**: `manuscript_biorxiv.tex` (Tables 1–4, Figures 1–4). "
                                  f"The `{archive_names[BIORXIV_LATEX_DIR]}` archive also includes "
                                  "`supplementary_elsarticle.tex`, which uses the Elsevier `elsarticle` class.")
    bio_guide = replace_paragraph(bio_guide, "- **Figures**:",
                                  "- **Figures**: `figures/Fig1.png`–`Fig4.png` (main), and `FigS1.png`, "
                                  "`FigS4.png`–`FigS6.png` (supplementary figures S1–S4).")
    bio_guide = replace_paragraph(bio_guide, "- **Compatibility**:",
                                  "- **Compatibility**: Tectonic compiled both sources from this ZIP.")
    outputs[bio_readme] = text_bytes(bio_readme, bio_guide)
    assets[BIORXIV_LATEX_DIR].update(re.findall(figures, targets[LATEX_DIR / preprint_supplement]))

    for path in (DIST_DIR, BIORXIV_PDF_DIR):
        release_path(path)
    report = {"version": RELEASE_TAG, "compile_logs": {}, "archives": {}}
    with tempfile.TemporaryDirectory(prefix=".submission-", dir=SUB_DIR) as temp:
        staging = Path(temp)
        for directory, names in assets.items():
            for name in names:
                asset = directory / name
                figure_source = RELEASE_FIGURES.get(asset.name) if asset.parent.name == "figures" else None
                if figure_source:
                    revised = release_path(ROOT / "benchmark_v2" / "cmpb_figures" / figure_source, ROOT)
                    outputs[release_path(asset)] = revised.read_bytes()
                    continue
                asset = release_path(asset, ROOT)
                staged = staging / directory.name / name
                staged.parent.mkdir(parents=True, exist_ok=True)
                shutil.copyfile(asset, staged)
        for path, content in outputs.items():
            staged = staging / path.relative_to(SUB_DIR)
            staged.parent.mkdir(parents=True, exist_ok=True)
            staged.write_bytes(content)
        (staging / BIORXIV_LATEX_DIR.name / preprint_supplement).write_bytes(outputs[LATEX_DIR / preprint_supplement])
        for path in targets:
            directory = staging / path.parent.name
            result = subprocess.run(
                [str(TECTONIC_EXE), "-X", "compile", "--untrusted", "--keep-logs", path.name],
                cwd=directory, env={**os.environ, "SOURCE_DATE_EPOCH": RELEASE_EPOCH},
                capture_output=True, text=True, encoding="utf-8", errors="replace", timeout=180,
            )
            log = result.stdout + result.stderr
            if result.returncode != 0:
                raise RuntimeError(f"Tectonic failed on {path.name} (exit {result.returncode})\n{log}")
            pdf = directory / path.with_suffix(".pdf").name
            with fitz.open(pdf) as document:
                pages = len(document)
                extracted = "\n".join(page.get_text() for page in document)
                if re.search(r"\[\?\]|\(\?\)|\?\?|\*\*|\\(?:text|kappa)\{", extracted):
                    raise ValueError(f"Unresolved reference or markup in {path.name}")
            details = pdf.with_suffix(".log").read_text(encoding="utf-8", errors="replace")
            if re.search(r"(?:LaTeX|(?:Package|Class) \S+) Warning:.*(?:undefined|multiply defined)", details):
                raise ValueError(f"Unresolved reference in {path.name}\n{details}")
            report["compile_logs"][path.name] = {"exit_code": result.returncode, "pages": pages, "log": log}
            if path.parent == BIORXIV_LATEX_DIR:
                output = BIORXIV_PDF_DIR / "bioRxiv_Preprint_Manuscript.pdf"
            else:
                output = path.with_suffix(".pdf")
            outputs[release_path(output)] = pdf.read_bytes()

        outputs[release_path(BIORXIV_PDF_DIR / "bioRxiv_Supplementary_Materials.pdf")] = outputs[
            LATEX_DIR / "supplementary_elsarticle.pdf"]
        for directory, name in archive_names.items():
            filenames = assets[directory] | {"README_COMPILE.md"} | {path.name for path in targets if path.parent == directory}
            if directory == BIORXIV_LATEX_DIR:
                filenames.add(preprint_supplement)
            entries = {entry: (staging / directory.name / entry).read_bytes() for entry in filenames}
            archive = staging / name
            release_archive(archive, entries)
            outputs[release_path(DIST_DIR / name)] = archive.read_bytes()
            report["archives"][name] = {
                "bytes": archive.stat().st_size,
                "sha256": hashlib.sha256(outputs[DIST_DIR / name]).hexdigest(),
                "entries": sorted(entries),
            }

        for path, content in outputs.items():
            release_path(path).parent.mkdir(parents=True, exist_ok=True)
            if path.exists() and path.read_bytes() == content:
                continue
            temporary = staging / "output"
            temporary.write_bytes(content)
            os.replace(temporary, path)
    return report


def text_bytes(path: Path, text: str) -> bytes:
    if b"\r\n" in path.read_bytes():
        text = text.replace("\n", "\r\n")
    return text.encode("utf-8")


def main():
    targets = sync_release_tex(MAIN_MD.read_text(encoding="utf-8"), SUPP_MD.read_text(encoding="utf-8"))
    print(json.dumps(build_release(targets), indent=2))


if __name__ == "__main__":
    main()
