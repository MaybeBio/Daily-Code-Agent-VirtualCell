"""Update submission forms without inventing author-specific facts."""
from pathlib import Path
from shutil import copyfile

from docx import Document
from docx.shared import Pt
from docx.enum.text import WD_ALIGN_PARAGRAPH

OLD = Path(__file__).resolve().parent.parent.parent / "一返"
ROOT = Path(__file__).resolve().parent.parent
OLD_TITLE = "CC-VAE: a conditional single-cell variational inference workflow for cross-cancer integration"
TITLE = "Hierarchical disentangled CC-VAE for interpretable cross-cancer single-cell and spatial integration"


def replace_in_doc(doc, old, new):
    for p in doc.paragraphs:
        if old in p.text:
            p.text = p.text.replace(old, new)
    for table in doc.tables:
        for row in table.rows:
            for cell in row.cells:
                for p in cell.paragraphs:
                    if old in p.text:
                        p.text = p.text.replace(old, new)


# Authorship agreement: retain the verified no-change checkbox and replace only manuscript title.
doc = Document(OLD / "Authorship_Agreement_completed.docx")
replace_in_doc(doc, OLD_TITLE, TITLE)
doc.save(ROOT / "Authorship_Agreement_completed.docx")

# CRediT statement is unchanged because author roles were not modified.
doc = Document(OLD / "CRediT_author_statement_R1.docx")
doc.save(ROOT / "CRediT_author_statement_R2.docx")

# Potential-reviewer document retains author-supplied names but updates the manuscript title.
doc = Document(OLD / "Potential_Reviewers_R1.docx")
replace_in_doc(doc, OLD_TITLE, TITLE)
doc.save(ROOT / "Potential_Reviewers_R2.docx")

# Cover letter: update title, change summary, and code-availability wording.
doc = Document(OLD / "Cover_Letter_R1.docx")
replace_in_doc(doc, OLD_TITLE, TITLE)
changes = [
    "Replaced the former conditional-scVI configuration with a custom hierarchical disentangled CC-VAE using separate shared/cancer/sample encoders, a hierarchical prior, and bottlenecked residual ZINB decoding.",
    "Added an original-grid reproduction with only four ablations, scGPT, Geneformer, Seurat v5, scANVI, and scPoli, plus full scIB metrics and median-only plots.",
    "Added confounding, regime, and independent empirical negative-binomial simulation matrices with explicit non-identifiability at complete confounding.",
    "Added equal-budget donor-level development, untouched validation, five-seed grouped/transductive comparisons, and eight-method real-data baselines.",
    "Added eight-slide leave-one-slide-out spatial validation and retained negative transfer/coherence results.",
    "Added fixed-budget scalability to 200,000 cells and documented CRC count-integrity exclusion without rounding continuous values.",
    "Rewrote the manuscript and all 53 responses to present near-comparable rather than uniformly superior performance, with all trade-offs and limitations disclosed.",
]
idx = 0
for p in doc.paragraphs:
    text = p.text.strip()
    if idx < len(changes) and (text.startswith("Clarified ") or text.startswith("Added ") or text.startswith("Recomputed ") or text.startswith("Reformatted ")):
        p.text = changes[idx]
        idx += 1
    if text.startswith("No new raw sequencing data were generated."):
        p.text = ("No new raw sequencing data were generated. Input accessions, licenses, and count-integrity decisions are documented. "
                  "The original project page is https://github.com/minibelfast/Cross-Cancer-Variational-Autoencoder; the new HD-CC-VAE implementation is supplied in the revision reproducibility archive. "
                  "No claim is made that GitHub or BioCode has already been updated. Corresponding-author account actions and any resulting accession/reviewer link must be completed before submission.")
doc.save(ROOT / "Cover_Letter_R2.docx")


def simple_doc(title, lines, path, chinese=False):
    doc = Document()
    styles = doc.styles
    styles["Normal"].font.name = "SimSun" if chinese else "Times New Roman"
    styles["Normal"].font.size = Pt(11)
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.CENTER
    r = p.add_run(title); r.bold = True; r.font.size = Pt(16)
    for line in lines:
        p = doc.add_paragraph()
        p.paragraph_format.space_after = Pt(5)
        if line.startswith(("1.", "2.", "3.", "4.", "5.", "6.", "7.", "8.", "9.", "10.", "11.", "12.")):
            r = p.add_run(line); r.bold = True
        else:
            p.add_run(line)
    doc.save(path)


checklist = [
    "1. Cover letter", "Files: Cover_Letter_R2.docx", "EM item: Cover Letter",
    "2. Potential reviewers", "Files: Potential_Reviewers_R2.docx", "EM item: Potential Reviewers; author confirmation required",
    "3. Authorship agreement", "Files: Authorship_Agreement_completed.docx", "EM item: Authorship Agreement Form; no author/affiliation change selected",
    "4. CRediT author statement", "Files: CRediT_author_statement_R2.docx", "EM item: CRediT Author Statement",
    "5. Detailed response", "Files: Response_to_Reviewers_R2.docx", "EM item: Response to Reviewers; 53 items with actual marked-manuscript lines",
    "6. Main text", "Files: Manuscript_R2_marked.docx; Manuscript_R2_clean.docx", "EM item: Manuscript",
    "7. Main figures", "Files: Figure1–Figure5 high-resolution PNG and editable SVG", "EM item: Figure; one file per figure",
    "8. Main tables", "Files: Table1_Method_hyperparameters.docx; Table2_Real_five_seed.docx", "EM item: Table",
    "9. Supplementary methods", "Files: FileS1_Supplementary_Methods.docx", "EM item: Supplementary Material",
    "10. Supplementary figures", "Files: FigureS1–S7 and S9–S10 PNG/SVG; FigureS8a–d UMAP PNG/PDF; FigureS11a–h two-page spatial-domain PDFs with full cluster colour keys, map/key PNGs, and combined 16-page PDF", "EM item: Supplementary Figure",
    "11. Supplementary tables", "Files: TableS1–TableS9 XLSX", "EM item: Supplementary Table",
    "12. Reproducibility archive", "Files: GPB_D_26_00334_R2_reproducibility.zip", "EM item: Supplementary Material or journal-specified code item",
    "Actual EM upload must be performed by the corresponding author. No external submission was made by the analysis agent.",
]
simple_doc("Editorial Manager upload checklist — GPB-D-26-00334", checklist,
           ROOT / "Submission_Checklist_R2.docx")

actions = [
    "以下事项不能由计算分析代为完成。正式上传前请通讯作者逐项核对并更新文件。",
    "1. 全体作者机构邮箱、EM 共同作者确认与最终批准", "所有作者更新机构邮箱，完成 contribution 确认，并审阅新架构、阴性结果和全部 53 条回复。",
    "2. 全体作者 ORCID", "收集并认证 7 位作者真实 ORCID；不得使用占位编号。",
    "3. GitHub/BioCode 更新", "新 HD-CC-VAE 代码当前在可复现包中，未声称已上传公共仓库。由作者决定上传并取得真实回执后更新正文和信件。",
    "4. 数据库适用性", "本研究没有新 raw sequencing data；如期刊要求处理数据另行入库，由作者提交并提供真实回执。",
    "5. CrossCheck、语言证明、基金和联系方式", "取得正式报告；核对基金、Xitong Ling 电话/主页、Xiaoping Liu 主页及邀请状态；当前未虚构这些信息。",
    "6. CRC 计数排除", "确认正文和回复已明确六个 CRC 样本因缺少整数 UMI 计数而排除，不得改为取整后的伪计数。",
    "7. 结果表述", "确认稿件保留 donor transfer、discovery transductive、空间、稀有 F1/AP 和混合的不利结果，不改成全面领先。",
    "8. HEST 许可", "核对 INT21/INT23 Internal 许可是否允许统计结果和空间图展示；包内不包含原始 HEST 矩阵。",
    "9. 手动修改后的重新质检", "任何手动修改后重新渲染 Word、提取实际行号并检查引用、图表和回复信。",
    "10. 通讯作者 EM 上传", "按 Submission Checklist R2 顺序上传；实际提交由通讯作者完成。",
]
simple_doc("GPB 二返提交前作者必办事项", actions, ROOT / "提交前作者必办事项_二返.docx", chinese=True)
print("WROTE submission forms, cover letter, CRediT, and checklists")
