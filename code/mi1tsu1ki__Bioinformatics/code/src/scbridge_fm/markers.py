"""Curated canonical human single-cell marker gene knowledge base and deterministic scoring.

Covers Human Pancreas, Human Immune (PBMC / Bone Marrow), and Human Lung lineages
for quantitative Marker Hit Rate@K validation and offline GPTCelltype fallback.
"""

from __future__ import annotations

from typing import Iterable

# Normalized lowercase canonical cell-type keys -> authoritative human gene symbols
CANONICAL_MARKERS: dict[str, list[str]] = {
    # --- Human Pancreas ---
    "alpha": ["GCG", "TTR", "IRX2", "TM4SF4", "LOXL4", "GC", "CHGB", "PCSK2", "CRYBA2", "FAP"],
    "beta": ["INS", "IAPP", "MAFA", "PDX1", "NKX6-1", "ADCYAP1", "PCSK1", "SLC30A8", "G6PC2", "ERO1B", "HADH"],
    "delta": ["SST", "HHEX", "RBP4", "LEPR", "PRG4", "BCHE", "SEC11C", "RGS2", "PCSK1", "SERPINA1"],
    "gamma": ["PPY", "ETV1", "THSD7A", "AQP3", "SERTM1", "CARTPT", "ARX", "SCGB2A1", "CHGA", "ID2"],
    "pp": ["PPY", "ETV1", "THSD7A", "AQP3", "SERTM1", "CARTPT", "ARX", "SCGB2A1"],
    "epsilon": ["GHRL", "MBOAT4", "PHGR1", "ACSL1", "FRZB", "ANXA13", "SPTSSB", "VTN", "BHMT"],
    "acinar": ["PRSS1", "PRSS2", "CPA1", "CPA2", "CPB1", "REG1A", "REG1B", "CELA3A", "CELA3B", "PNLIP", "CTRB1", "CTRB2", "CTRL", "AMY2A"],
    "ductal": ["KRT19", "KRT7", "CFTR", "SPP1", "SOX9", "MMP7", "TSPAN8", "ANXA4", "TACSTD2", "PROM1", "LCN2", "MUC1"],
    "endothelial": ["PECAM1", "PLVAP", "VWF", "CDH5", "KDR", "ENG", "CLDN5", "RAMP2", "ESAM", "FLT1", "ACKR1", "GNG11"],
    "activated_stellate": ["COL1A1", "COL1A2", "COL3A1", "FN1", "POSTN", "TIMP1", "ACTA2", "SPARC", "LOXL2", "THY1", "PDGFRB"],
    "quiescent_stellate": ["RGS5", "PDGFRB", "NOTCH3", "NDUFA4L2", "ACTA2", "MYL9", "TAGLN", "ADIRF", "BGN", "FRZB", "C11orf96"],
    "stellate": ["RGS5", "COL1A1", "COL1A2", "PDGFRB", "ACTA2", "SPARC", "TIMP1", "FN1", "TAGLN"],
    "psc": ["COL1A1", "COL1A2", "COL3A1", "SPARC", "FN1", "TIMP1", "ACTA2", "RGS5", "PDGFRB", "POSTN", "BGN", "COL6A3"],
    "macrophage": ["CD68", "CD163", "C1QA", "C1QB", "C1QC", "LYZ", "CSF1R", "AIF1", "HLA-DRA", "MS4A6A", "TYROBP", "FCER1G", "APOE"],
    "mast": ["TPSAB1", "TPSB2", "CPA3", "KIT", "MS4A2", "HPGDS", "HDC", "GATA2", "RGS13", "FCER1A"],
    "schwann": ["SOX10", "S100B", "NGFR", "PLP1", "MPZ", "CDH19", "CRYAB", "SCN7A", "GPM6B", "ERBB3"],
    "t_cell": ["CD3D", "CD3E", "CD3G", "TRAC", "IL7R", "CD2", "LCK", "CCL5", "NKG7", "CD8A", "CD4"],
    # --- Human Immune / PBMC / Bone Marrow ---
    "cd4+ t cells": ["CD3D", "CD3E", "CD4", "IL7R", "LTB", "MAL", "CCR7", "TCF7", "LEF1", "LDHB", "TRAC"],
    "cd8+ t cells": ["CD3D", "CD3E", "CD8A", "CD8B", "CCL5", "NKG7", "GZMK", "GZMA", "CST7", "PRF1", "TRAC"],
    "nk cells": ["GNLY", "NKG7", "KLRD1", "KLRF1", "NCAM1", "PRF1", "GZMB", "TYROBP", "FCGR3A", "FGFBP2", "SPON2"],
    "nkt cells": ["NKG7", "CD3D", "CD3E", "CCL5", "GNLY", "KLRB1", "GZMA", "CST7", "KLRD1", "TRAC"],
    "cd20+ b cells": ["MS4A1", "CD79A", "CD79B", "CD19", "HLA-DRA", "BANK1", "CD37", "TCL1A", "PAX5", "IGKC"],
    "b cells": ["MS4A1", "CD79A", "CD79B", "CD19", "HLA-DRA", "BANK1", "CD37", "TCL1A", "IGKC"],
    "plasma cells": ["MZB1", "JCHAIN", "SDC1", "IGHG1", "IGKC", "XBP1", "SSR4", "DERL3", "PRDM1", "CD38"],
    "cd14+ monocytes": ["CD14", "LYZ", "S100A8", "S100A9", "S100A12", "VCAN", "FCN1", "CTSS", "CST3", "AIF1", "TYROBP"],
    "cd16+ monocytes": ["FCGR3A", "MS4A7", "LST1", "AIF1", "IFITM3", "LYZ", "COTL1", "C1QA", "RHOC", "CST3"],
    "monocyte-derived dendritic cells": ["FCER1A", "CD1C", "CLEC10A", "HLA-DQA1", "HLA-DPB1", "HLA-DRA", "CST3", "CLEC9A", "CD1E"],
    "plasmacytoid dendritic cells": ["LILRA4", "IL3RA", "CLEC4C", "GZMB", "IRF7", "IRF8", "TCF4", "PLD4", "JCHAIN", "SERPINF1"],
    "erythroid cells": ["HBB", "HBA1", "HBA2", "HBD", "ALAS2", "GYPA", "CA1", "AHSP", "SLC4A1", "HEMGN"],
    "erythroid progenitors": ["GATA1", "KLF1", "TFRC", "GYPA", "HBB", "HBA1", "CA1", "CNRIP1", "APOC1", "BLVRB"],
    "megakaryocyte progenitors": ["PPBP", "PF4", "GP9", "ITGA2B", "TUBB1", "GNG11", "NRGN", "CLU", "MPL", "CAVIN2"],
    "hspcs": ["CD34", "SPINK2", "AVP", "CRHBP", "HLF", "PROM1", "MYB", "SOX4", "KIT", "NPM1"],
    "monocyte progenitors": ["MPO", "ELANE", "AZU1", "PRTN3", "LYZ", "CTSG", "SRGN", "CST7", "RNASE2"],
    # --- Human Lung ---
    "type 1": ["AGER", "HOPX", "PDPN", "CLIC5", "CAV1", "RTKN2", "EMP2", "SPOCK2", "GPRC5A"],
    "type 2": ["SFTPC", "SFTPB", "SFTPA1", "SFTPA2", "SFTPD", "NAPSA", "SLC34A2", "ABCA3", "LAMP3", "PGC"],
    "ciliated": ["FOXJ1", "CAPS", "TPPP3", "PIFO", "RSPH1", "TUBA1A", "SNTN", "C20orf85", "DNAH5", "CCDC78"],
    "secretory": ["SCGB1A1", "SCGB3A1", "SCGB3A2", "SLPI", "WFDC2", "MUC5B", "BPIFB1", "LCN2", "CYP2F1"],
    "basal 1": ["KRT5", "KRT15", "TP63", "S100A2", "NGFR", "DLK2", "BCAM", "DST", "SERPINB3"],
    "basal 2": ["KRT5", "KRT15", "TP63", "S100A2", "KRT17", "SERPINB4", "AQP3", "SFN"],
    "fibroblast": ["DCN", "LUM", "COL1A1", "COL1A2", "COL3A1", "PDGFRA", "MFAP4", "C1S", "FBLN1", "VIM"],
    "lymphatic": ["PROX1", "CCL21", "LYVE1", "PDPN", "MMRN1", "TFF3", "CLDN5", "PECAM1"],
    "dendritic cell": ["HLA-DRA", "HLA-DPB1", "CD1C", "FCER1A", "CLEC10A", "IRF8", "LAMP3", "CCR7", "CST3"],
    "neutrophils": ["S100A8", "S100A9", "CSF3R", "FCGR3B", "CXCR2", "G0S2", "NAMPT", "PROK2", "MNDA"],
    "monocytes": ["CD14", "LYZ", "S100A8", "S100A9", "VCAN", "FCN1", "FCGR3A", "MS4A7", "LST1"],
    # --- Pan-Cancer Myeloid Subtypes ---
    "mono_cd14": ["S100A8", "S100A9", "S100A12", "FCN1", "VCAN", "CD14", "LYZ", "CSF3R"],
    "mono_cd16": ["FCGR3A", "LST1", "MS4A7", "LILRB2", "TCF7L2", "CDKN1C", "AIF1", "IFITM3"],
    "macro_c1qc": ["C1QA", "C1QB", "C1QC", "APOE", "TREM2", "SELENOP", "HLA-DRA", "CD68"],
    "macro_spp1": ["SPP1", "FN1", "MARCO", "FABP5", "VEGFA", "CSTB", "CD68", "GPNMB"],
    "macro_lyve1": ["LYVE1", "SELENOP", "MRC1", "FOLR2", "F13A1", "RNASE1", "STAB1", "CD163"],
    "macro_nlrp3": ["NLRP3", "IL1B", "CXCL8", "CCL3", "CCL4", "NFKBIA", "EREG", "PTGS2"],
    "macro_inhba": ["INHBA", "IL1RN", "CCL4", "CXCL3", "SPP1", "MMP9", "CD68"],
    "cdc1_clec9a": ["CLEC9A", "XCR1", "CADM1", "IRF8", "BATF3", "CLNK", "CPNE3", "WDFY4"],
    "cdc2_cd1c": ["CD1C", "FCER1A", "CLEC10A", "HLA-DQA1", "HLA-DPB1", "CD1E", "CST3"],
    "cdc3_lamp3": ["LAMP3", "CCR7", "FSCN1", "BIRC3", "CCL19", "CCL22", "IDO1", "CD83"],
    "pdc_lilra4": ["LILRA4", "IL3RA", "CLEC4C", "GZMB", "IRF7", "IRF8", "TCF4", "JCHAIN"],
    # --- Human Brain / CNS (MS) ---
    "astrocyte": ["AQP4", "GFAP", "SLC1A2", "SLC1A3", "ALDH1L1", "SOX9", "GJA1", "CLU"],
    "oligodendrocyte a": ["MBP", "PLP1", "MOG", "MOBP", "MAG", "CNP", "CLDN11", "ST18"],
    "oligodendrocyte c": ["MBP", "PLP1", "MOG", "MOBP", "OPALIN", "MAG", "CNP"],
    "oligodendrocyte precursor cell": ["PDGFRA", "CSPG4", "VCAN", "OLIG1", "OLIG2", "SOX10", "PCDH15"],
    "microglial cell": ["C1QA", "C1QB", "P2RY12", "CX3CR1", "CSF1R", "TYROBP", "AIF1", "CD74", "PTPRC"],
    "vip-expressing interneuron": ["VIP", "GAD1", "GAD2", "CALB2", "PROX1", "ADARB2", "TAC3"],
    "pvalb-expressing interneuron": ["PVALB", "GAD1", "GAD2", "TAC1", "ERBB4", "SLIT2"],
    "sst-expressing interneuron": ["SST", "GAD1", "GAD2", "GRIK1", "NPY", "CORT"],
}

# Human-readable Chinese descriptions for biological reporting
CELLTYPE_DESCRIPTIONS_ZH: dict[str, str] = {
    "alpha": "胰岛 α 细胞（分泌胰高血糖素 GCG，调控血糖升高）",
    "beta": "胰岛 β 细胞（分泌胰岛素 INS，维持血糖稳态的核心内分泌细胞）",
    "delta": "胰岛 δ 细胞（分泌生长抑素 SST，负向调节 α/β 细胞激素释放）",
    "gamma": "胰岛 γ/PP 细胞（分泌胰多肽 PPY，参与胃肠动力与食欲调节）",
    "epsilon": "胰岛 ε 细胞（极稀有内分泌细胞，分泌饥饿素 GHRL）",
    "acinar": "胰腺腺泡细胞（外分泌消化酶 PRSS1/CPA1/PNLIP 的主力细胞）",
    "ductal": "胰腺导管上皮细胞（KRT19/CFTR 阳性，负责碳酸氢盐分泌与酶运输）",
    "endothelial": "血管内皮细胞（PECAM1/VWF/CLDN5 阳性，构成微血管壁）",
    "activated_stellate": "活化星状细胞（COL1A1/FN1/POSTN 高表达，参与细胞外基质重塑）",
    "quiescent_stellate": "静息星状细胞/周细胞（RGS5/PDGFRB 阳性，维持微血管稳定）",
    "macrophage": "巨噬细胞（CD68/C1QA/LYZ 阳性，承担组织免疫监视与吞噬）",
    "mast": "肥大细胞（TPSAB1/CPA3/KIT 阳性，介导炎症与过敏微环境信号）",
    "schwann": "施万细胞（SOX10/S100B/PLP1 阳性，包绕神经纤维的胶质细胞）",
    "t_cell": "T 淋巴细胞（CD3D/CD3E/TRAC 阳性，介导适应性细胞免疫）",
    "plasmacytoid dendritic cells": "浆细胞样树突状细胞 pDC（LILRA4/IL3RA/IRF7 阳性，强效分泌 I 型干扰素）",
    "pdc_lilra4": "浆细胞样树突状细胞 pDC（LILRA4/CLEC4C/IRF7 阳性，先天抗病毒免疫核心亚群）",
    "macro_c1qc": "C1QC+ 补体巨噬细胞（C1QA/C1QB/C1QC/APOE 阳性，肿瘤微环境免疫吞噬与补体调控）",
    "macro_spp1": "SPP1+ 促血管生成巨噬细胞（SPP1/FN1/VEGFA/GPNMB 阳性，参与肿瘤基质重塑）",
    "macro_lyve1": "LYVE1+ 组织驻留巨噬细胞（LYVE1/MRC1/FOLR2/SELENOP 阳性，维持血管周微环境稳态）",
    "macro_nlrp3": "NLRP3+ 炎症小体巨噬细胞（NLRP3/IL1B/CXCL8/CCL3 阳性，介导强烈促炎反应）",
    "mono_cd14": "CD14+ 经典单核细胞（S100A8/S100A9/FCN1/VCAN 阳性，外周促炎浸润主力）",
    "mono_cd16": "CD16+ 非经典巡逻单核细胞（FCGR3A/LST1/MS4A7/IFITM3 阳性，血管内皮巡逻与抗病毒应答）",
    "cdc1_clec9a": "CLEC9A+ 经典 I 型树突状细胞 cDC1（CLEC9A/XCR1/BATF3 阳性，擅长交叉抗原提呈）",
    "cdc2_cd1c": "CD1C+ 经典 II 型树突状细胞 cDC2（CD1C/FCER1A/CLEC10A 阳性，激活 CD4+ T 细胞应答）",
    "cdc3_lamp3": "LAMP3+ 成熟迁移型树突状细胞 cDC3（LAMP3/CCR7/FSCN1/IDO1 阳性，免疫调节与淋巴结迁移）",
    "oligodendrocyte a": "中枢少突胶质细胞 A 亚群（MBP/PLP1/MOG/MOBP 阳性，负责神经轴突髓鞘形成与维护）",
    "oligodendrocyte c": "中枢成熟少突胶质细胞 C 亚群（MBP/PLP1/MOG/MOBP/OPALIN 阳性，核心髓鞘鞘膜形成细胞）",
    "astrocyte": "星形胶质细胞（AQP4/GFAP/SLC1A2 阳性，维持血脑屏障与突触谷氨酸稳态）",
    "microglial cell": "中枢小胶质细胞（P2RY12/CX3CR1/CSF1R/C1QA 阳性，脑内常驻固有免疫细胞）",
    "oligodendrocyte precursor cell": "少突胶质前体细胞 OPC（PDGFRA/CSPG4/OLIG1/OLIG2 阳性，脱髓鞘修复再生来源）",
    "vip-expressing interneuron": "VIP+ 抑制性中间神经元（VIP/GAD1/GAD2/CALB2 阳性，皮层微环路去抑制调控）",
    "pvalb-expressing interneuron": "PVALB+ 快放电中间神经元（PVALB/GAD1/GAD2/ERBB4 阳性，精准调控皮层 γ 振荡）",
    "sst-expressing interneuron": "SST+ 生长抑素中间神经元（SST/GAD1/GAD2/NPY 阳性，树突抑制性微环路调控）",
    "type 1": "肺泡 I 型上皮细胞 AT1（AGER/HOPX/PDPN/CLIC5 阳性，构成肺泡气血交换屏障）",
    "type 2": "肺泡 II 型上皮细胞 AT2（SFTPC/SFTPB/SFTPA1/ABCA3 阳性，分泌肺表面活性物质）",
    "ciliated": "气道纤毛上皮细胞（FOXJ1/CAPS/TPPP3/DNAH5 阳性，负责气道黏液纤毛清除）",
    "secretory": "气道分泌棒状细胞（SCGB1A1/SCGB3A1/SLPI/MUC5B 阳性，维持气道黏膜免疫屏障）",
    "fibroblast": "组织成纤维细胞（DCN/LUM/COL1A1/PDGFRA 阳性，合成细胞外基质并支撑组织结构）",
}


def normalize_celltype_key(name: str) -> str:
    return name.strip().lower().replace("-", " ").replace("  ", " ")


def get_canonical_markers(cell_type: str) -> list[str]:
    key = normalize_celltype_key(cell_type)
    if key in CANONICAL_MARKERS:
        return CANONICAL_MARKERS[key]
    # Fuzzy substring fallback
    for k, genes in CANONICAL_MARKERS.items():
        if k in key or key in k:
            return genes
    return []


def compute_marker_hit_rate(
    attributed_genes: Iterable[str],
    cell_type: str,
    top_k: int = 10,
) -> dict[str, object]:
    """Check how many top-K attributed genes hit the canonical marker set."""
    k = max(int(top_k), 1)
    top_genes = [g.upper() for g in list(attributed_genes)[:k]]
    canonical = [g.upper() for g in get_canonical_markers(cell_type)]
    canonical_set = set(canonical)
    hits = [g for g in top_genes if g in canonical_set]
    denom = min(k, max(len(canonical_set), 1)) if canonical_set else k
    return {
        "cell_type": cell_type,
        "top_k": k,
        "canonical_count": len(canonical_set),
        "hit_count": len(hits),
        "hits": hits,
        "hit_any": len(hits) > 0,
        "hit_rate": round(len(hits) / denom, 4) if canonical_set else 0.0,
        "precision_at_k": round(len(hits) / max(len(top_genes), 1), 4),
    }


def _normalize_tissue_tag(tissue_hint: str | None) -> str | None:
    if not tissue_hint:
        return None
    t = tissue_hint.strip().lower()
    if any(k in t for k in ("pancreas", "胰")):
        return "pancreas"
    if any(k in t for k in ("immune", "pbmc", "myeloid", "bone", "免疫", "髓系")):
        return "immune"
    if any(k in t for k in ("brain", "cns", "ms", "神经", "脑")):
        return "brain"
    if any(k in t for k in ("lung", "肺")):
        return "lung"
    return None


CELLTYPE_TISSUE_MAP: dict[str, set[str]] = {
    # Human Pancreas
    "alpha": {"pancreas"},
    "beta": {"pancreas"},
    "delta": {"pancreas"},
    "gamma": {"pancreas"},
    "pp": {"pancreas"},
    "epsilon": {"pancreas"},
    "acinar": {"pancreas"},
    "ductal": {"pancreas"},
    "activated_stellate": {"pancreas"},
    "quiescent_stellate": {"pancreas"},
    "stellate": {"pancreas"},
    "psc": {"pancreas"},
    # Shared lineages
    "endothelial": {"pancreas", "immune", "lung", "brain"},
    "macrophage": {"pancreas", "immune", "lung"},
    "mast": {"pancreas", "immune", "lung"},
    "schwann": {"pancreas", "brain"},
    "t_cell": {"pancreas", "immune", "lung"},
    "fibroblast": {"pancreas", "lung"},
    # Human Immune / PBMC / Bone Marrow / Myeloid
    "cd4+ t cells": {"immune"},
    "cd8+ t cells": {"immune"},
    "nk cells": {"immune"},
    "nkt cells": {"immune"},
    "cd20+ b cells": {"immune"},
    "b cells": {"immune"},
    "plasma cells": {"immune"},
    "cd14+ monocytes": {"immune"},
    "cd16+ monocytes": {"immune"},
    "monocyte-derived dendritic cells": {"immune"},
    "plasmacytoid dendritic cells": {"immune"},
    "erythroid cells": {"immune"},
    "erythroid progenitors": {"immune"},
    "megakaryocyte progenitors": {"immune"},
    "hspcs": {"immune"},
    "monocyte progenitors": {"immune"},
    "dendritic cell": {"immune", "lung"},
    "neutrophils": {"immune", "lung"},
    "monocytes": {"immune", "lung"},
    "mono_cd14": {"immune"},
    "mono_cd16": {"immune"},
    "macro_c1qc": {"immune"},
    "macro_spp1": {"immune"},
    "macro_lyve1": {"immune"},
    "macro_nlrp3": {"immune"},
    "macro_inhba": {"immune"},
    "cdc1_clec9a": {"immune"},
    "cdc2_cd1c": {"immune"},
    "cdc3_lamp3": {"immune"},
    "pdc_lilra4": {"immune"},
    # Human Lung
    "type 1": {"lung"},
    "type 2": {"lung"},
    "ciliated": {"lung"},
    "secretory": {"lung"},
    "basal 1": {"lung"},
    "basal 2": {"lung"},
    "lymphatic": {"lung"},
    # Human Brain / CNS (MS)
    "astrocyte": {"brain"},
    "oligodendrocyte a": {"brain"},
    "oligodendrocyte c": {"brain"},
    "oligodendrocyte precursor cell": {"brain"},
    "microglial cell": {"brain"},
    "vip-expressing interneuron": {"brain"},
    "pvalb-expressing interneuron": {"brain"},
    "sst-expressing interneuron": {"brain"},
}


def offline_match_celltype_from_genes(
    gene_list: Iterable[str],
    tissue_hint: str | None = None,
    top_n: int = 3,
) -> list[dict[str, object]]:
    """Deterministic offline GPTCelltype fallback using weighted overlap with canonical markers."""
    genes_upper = [g.strip().upper() for g in gene_list if g and g.strip()]
    rank_weights = {g: 1.0 / (1.0 + 0.15 * idx) for idx, g in enumerate(genes_upper)}
    tissue_tag = _normalize_tissue_tag(tissue_hint)

    scored: list[dict[str, object]] = []
    for ct, markers in CANONICAL_MARKERS.items():
        m_upper = [m.upper() for m in markers]
        matched = [g for g in genes_upper if g in set(m_upper)]
        if not matched:
            continue
        score = sum(rank_weights[g] for g in matched) / (len(m_upper) ** 0.5)
        # Small bonus for primary marker match (first 2 markers in canonical list)
        primary_hits = [g for g in matched if g in set(m_upper[:2])]
        score += 0.35 * len(primary_hits)
        # Tissue-context bonus to disambiguate shared markers across organs (e.g., SST in pancreas vs CNS)
        if tissue_tag is not None and tissue_tag in CELLTYPE_TISSUE_MAP.get(ct, set()):
            score += 0.25
        scored.append(
            {
                "cell_type": ct,
                "score": round(float(score), 4),
                "matched_markers": matched,
                "primary_hits": primary_hits,
                "description_zh": CELLTYPE_DESCRIPTIONS_ZH.get(
                    ct, f"{ct} 细胞群（基于经典标志基因匹配）"
                ),
            }
        )

    scored.sort(key=lambda x: x["score"], reverse=True)
    return scored[:top_n]
