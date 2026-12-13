"""全仓单一权威 Prompt 模板库（v2 干净版）。

设计原则：
1. 消除旧版 "output as many genes as you can (maximize coverage)" 与 Dir-F1 指标的矛盾：
   明确要求兼顾精度与召回（F1-oriented），按预期 |log2FC| 降序给出高置信、方向准确的蛋白编码基因。
2. 消除与 Top200 Prior 的冲突：Top200 先验已严格过滤为合法 HGNC 蛋白编码基因（不含 MALAT1/XIST），
   并明确告知模型先验仅表示单细胞可检出基线，切勿盲目照抄高频核糖体/管家基因。
3. 强制规范输出：所有推理放在思维链中，最终答案放在唯一一个 ```json ... ``` 代码块内，
   包含 `upregulated` 和 `downregulated` 两个互不相交、无重复的官方 HGNC 符号列表。
"""

from __future__ import annotations

from typing import Sequence

CELL_LINE_CONTEXT: dict[str, str] = {
    "HCT116": (
        "HCT116 (human colorectal carcinoma; near-diploid, MSI-high, "
        "TP53 wild-type, KRAS G13D, CTNNB1 mutant, PIK3CA H1047R, APC wild-type, BRAF wild-type)"
    ),
    "HEK293T": (
        "HEK293T (human embryonic kidney epithelial-like cell line transformed with Ad5 E1A/E1B and SV40 large T antigen; "
        "p53 and RB pathways functionally attenuated)"
    ),
    "K562": (
        "K562 (human chronic myelogenous leukemia / erythroleukemia; BCR-ABL1 fusion positive, "
        "TP53-null/frameshift, CDKN2A deleted; lacks intact p53 checkpoint)"
    ),
    "RPE1": (
        "hTERT-RPE1 (non-cancerous hTERT-immortalized human retinal pigment epithelial cell line; "
        "near-diploid, TP53 wild-type, RB1 wild-type, intact DNA-damage and cell-cycle checkpoints)"
    ),
    "HepG2": (
        "HepG2 (human hepatocellular carcinoma; TP53 wild-type, CTNNB1 exon-3 deletion / active Wnt signaling, "
        "NRAS Q61L, TERT promoter mutant; hepatocyte metabolic program)"
    ),
    "Jurkat": (
        "Jurkat (human acute T-cell lymphoblastic leukemia; PTEN-null / hyperactive PI3K-AKT, "
        "TP53 mutant, NOTCH1 activated, T-cell receptor signaling lineage)"
    ),
}

V2_SYSTEM_PROMPT = (
    "You are an expert in single-cell functional genomics, CRISPRi perturbation biology, "
    "gene regulatory networks, and cellular signaling pathways (GO, Reactome, KEGG).\n\n"
    "Given a CRISPRi single-gene knockdown target in a specific human cell line, reason mechanistically:\n"
    "1. Identify the target gene's molecular function, subcellular localization, and protein complex membership.\n"
    "2. Infer primary proximal transcriptional responses and cell-line-specific secondary/stress pathways.\n"
    "3. Predict high-confidence, direction-specific differentially expressed genes (DEGs) ranked by expected "
    "decreasing |log2FC|.\n\n"
    "Strict output constraints:\n"
    "- Include ONLY official human protein-coding HGNC gene symbols (uppercase).\n"
    "- Do NOT include the knocked-down target gene itself in either list.\n"
    "- Do NOT repeat any gene within a list, and NEVER place the same gene in both upregulated and downregulated.\n"
    "- Balance precision and recall: predict biologically grounded DEGs rather than dumping generic housekeeping/ribosomal lists.\n"
    "- End your response with a SINGLE fenced ```json``` block containing strictly:\n"
    '  {"upregulated": ["GENE1", ...], "downregulated": ["GENE2", ...]}'
)


def build_deg_user_prompt(
    cell_line: str,
    gene_target: str,
    *,
    prior_genes: Sequence[str] | None = None,
    include_cell_line_genotype: bool = True,
    assay_source: str = "single-cell CRISPRi Perturb-seq",
) -> str:
    cl = str(cell_line).strip()
    tg = str(gene_target).strip().upper()
    cl_desc = CELL_LINE_CONTEXT.get(cl, cl) if include_cell_line_genotype else cl

    lines = [
        "Task: Predict differentially expressed protein-coding genes (upregulated and downregulated) "
        f"after CRISPRi knockdown of `{tg}` in `{cl}` cells ({assay_source}).",
        "",
        f"Cell line context: {cl_desc}",
        f"Perturbed target gene (CRISPRi knockdown): {tg}",
    ]

    if prior_genes:
        clean_prior = [str(g).strip().upper() for g in prior_genes if str(g).strip()]
        lines.extend([
            "",
            f"Detectability context (top {len(clean_prior)} highly expressed protein-coding genes in unperturbed "
            f"{cl} control cells, ranked by control expression; use this only as background expression context—"
            "do NOT blindly output unperturbed housekeeping/ribosomal genes unless mechanistically justified):",
            ", ".join(clean_prior),
        ])

    lines.extend([
        "",
        "Instructions:",
        "- Reason step by step about the target's direct complex/pathway, downstream transcription factors, and "
        "expected directional gene expression shifts.",
        "- Exclude the target gene itself (`" + tg + "`).",
        "- Order genes in each list from highest to lowest expected |log2FC|.",
        "- Provide your final answer as ONE ```json``` code block with keys `upregulated` and `downregulated`.",
    ])
    return "\n".join(lines)


V3_DRUG_SYSTEM_PROMPT = (
    "You are an expert in molecular pharmacology, cancer systems biology, single-cell perturbation transcriptomics, "
    "and cellular signaling pathways (GO, Reactome, KEGG).\n\n"
    "Given a small-molecule drug treatment in a specific human cancer cell line, reason mechanistically:\n"
    "1. Identify the drug's molecular target(s), mechanism of action (MOA), and primary signaling/metabolic pathways.\n"
    "2. Account for the cell line's tissue of origin and key driver mutations (e.g., TP53, KRAS, BRAF, PIK3CA, RB1, PTEN).\n"
    "3. Predict high-confidence, direction-specific differentially expressed protein-coding genes (DEGs) ranked by expected "
    "decreasing |log2FC| relative to DMSO vehicle control.\n\n"
    "Strict output constraints:\n"
    "- Include ONLY official human protein-coding HGNC gene symbols (uppercase).\n"
    "- Do NOT repeat any gene within a list, and NEVER place the same gene in both upregulated and downregulated.\n"
    "- Balance precision and recall: predict biologically grounded DEGs rather than dumping generic housekeeping/ribosomal lists.\n"
    "- End your response with a SINGLE fenced ```json``` block containing strictly:\n"
    '  {"upregulated": ["GENE1", ...], "downregulated": ["GENE2", ...]}'
)


def build_drug_deg_user_prompt(
    cell_line: str,
    drug_name: str,
    *,
    organ: str = "",
    driver_mutations: Sequence[str] | None = None,
    drug_targets: str = "",
    moa_fine: str = "",
    moa_broad: str = "",
    prior_genes: Sequence[str] | None = None,
) -> str:
    cl = str(cell_line).strip()
    dr = str(drug_name).strip()
    drivers = [str(x).strip() for x in (driver_mutations or []) if str(x).strip()]
    cl_parts = [cl]
    if organ:
        cl_parts.append(f"organ={organ}")
    if drivers:
        cl_parts.append(f"key driver alterations: {', '.join(drivers[:12])}")
    cl_desc = " | ".join(cl_parts)

    moa_parts = []
    if drug_targets and str(drug_targets).lower() not in ("nan", "none", ""):
        moa_parts.append(f"annotated targets: {drug_targets}")
    if moa_fine and str(moa_fine).lower() not in ("nan", "none", "unclear", ""):
        moa_parts.append(f"MOA: {moa_fine}")
    elif moa_broad and str(moa_broad).lower() not in ("nan", "none", "unclear", ""):
        moa_parts.append(f"broad MOA: {moa_broad}")
    drug_desc = dr + (f" ({'; '.join(moa_parts)})" if moa_parts else "")

    lines = [
        "Task: Predict differentially expressed protein-coding genes (upregulated and downregulated) "
        f"after small-molecule drug treatment with `{dr}` in `{cl}` cells relative to DMSO control "
        "(Tahoe-100M single-cell drug perturbation atlas).",
        "",
        f"Cell line context: {cl_desc}",
        f"Small-molecule drug perturbation: {drug_desc}",
    ]

    if prior_genes:
        clean_prior = [str(g).strip().upper() for g in prior_genes if str(g).strip()]
        lines.extend([
            "",
            f"Detectability context (top {len(clean_prior)} highly expressed protein-coding genes in DMSO control "
            f"{cl} cells; use only as background expression context—do NOT blindly dump unperturbed housekeeping/ribosomal genes):",
            ", ".join(clean_prior),
        ])

    lines.extend([
        "",
        "Instructions:",
        "- Reason step by step about the drug's mechanism of action, interaction with the cell line's driver genotype, "
        "and primary/secondary transcriptional cascades.",
        "- Order genes in each list from highest to lowest expected |log2FC|.",
        "- Provide your final answer as ONE ```json``` code block with keys `upregulated` and `downregulated`.",
    ])
    return "\n".join(lines)


# 向下兼容旧接口名
TEACHER_SYSTEM_PROMPT = V2_SYSTEM_PROMPT
STUDENT_SYSTEM_PROMPT_SHORT = V2_SYSTEM_PROMPT
STUDENT_SYSTEM_PROMPT_DETAILED = V2_SYSTEM_PROMPT
