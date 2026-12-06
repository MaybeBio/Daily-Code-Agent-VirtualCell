"""Validate rendered revision-2 DOCX/PDF files and write pdf_validation.json."""
import json
import re
import zipfile
from pathlib import Path

import fitz
from docx import Document

ROOT = Path(__file__).resolve().parent.parent
OUT = ROOT / "final_docgen" / "pdf_validation.json"
errors = []
report = {"status": "pass", "errors": errors, "pdf": {}, "docx": {}}


def require(condition, message):
    if not condition:
        errors.append(message)


main_docs = ["Manuscript_R2_marked", "Manuscript_R2_clean", "Response_to_Reviewers_R2",
             "FileS1_Supplementary_Methods", "Table1_Method_hyperparameters", "Table2_Real_five_seed",
             "Cover_Letter_R2", "CRediT_author_statement_R2", "Potential_Reviewers_R2",
             "Authorship_Agreement_completed", "Submission_Checklist_R2"]
for stem in main_docs:
    docx_path = ROOT / f"{stem}.docx"
    pdf_path = ROOT / f"{stem}.pdf"
    require(docx_path.exists() and pdf_path.exists(), f"Missing rendered pair: {stem}")
    if not docx_path.exists():
        continue
    with zipfile.ZipFile(docx_path) as archive:
        xml = archive.read("word/document.xml").decode("utf-8")
        require(not re.search(r"<w:(?:ins|del)(?:\s|>)", xml), f"Tracked changes remain: {stem}")
        if stem.endswith("clean"):
            require('w:highlight w:val="yellow"' not in xml, "Clean manuscript contains highlighting")
        if stem.endswith("marked"):
            require('w:highlight w:val="yellow"' in xml, "Marked manuscript lacks highlighting")
            require("lnNumType" in xml, "Marked manuscript lacks continuous line numbering")
    text = "\n".join(p.text for p in Document(docx_path).paragraphs)
    require(not re.search(r"\b(?:TBD|NaN)\b|ARTICLE_STATISTICS|\{\{|\}\}", text),
            f"Unresolved token in {stem}")
    report["docx"][docx_path.name] = {"paragraphs": len(Document(docx_path).paragraphs), "characters": len(text)}
    if stem == "Response_to_Reviewers_R2":
        require(text.count("Response:") == 53, "Response document does not contain 53 responses")
        require("estimated line references" not in text.lower() and "using estimated line" not in text.lower(),
                "Response uses estimated-line fallback")
    if stem.startswith("Manuscript_R2"):
        require("Figure S8a–d" in text and "Figure S9" in text and "Figure S10" in text and "Figure S11" in text and "two, three, and four organs" in text,
                f"Missing new grid/UMAP content: {stem}")
    if pdf_path.exists():
        doc = fitz.open(pdf_path)
        require(len(doc) > 0 and all(len(page.get_text().strip()) > 0 for page in doc),
                f"Blank PDF page: {stem}")
        require(bool((doc.metadata.get("title") or "").strip()), f"Missing PDF title: {stem}")
        report["pdf"][pdf_path.name] = {"pages": len(doc), "metadata": doc.metadata,
                                        "text_characters": [len(page.get_text()) for page in doc]}
        doc.close()

for stem in ["Figure2_simulation_ablation", "FigureS7_scib_median_heatmap", "FigureS9_all_models_spatial",
             "FigureS10_resolution_stability", "FigureS11_spatial_domain_maps",
             "FigureS8a_UMAP_4Organs_FC2.0", "FigureS8b_UMAP_3Organs_FC2.0",
             "FigureS8c_UMAP_3Organs_FC1.5", "FigureS8d_UMAP_4Organs_FC1.5"]:
    path = ROOT / "figures" / f"{stem}.pdf"
    require(path.exists(), f"Missing figure PDF: {stem}")
    if not path.exists():
        continue
    doc = fitz.open(path)
    text = "\n".join(page.get_text() for page in doc)
    require(all(len(page.get_text().strip()) > 100 for page in doc), f"Blank/low-text figure page: {stem}")
    require(bool((doc.metadata.get("title") or "").strip()), f"Missing figure metadata: {stem}")
    if stem == "FigureS7_scib_median_heatmap":
        require(all(label in text for label in ["All 15 methods", "Uncorrected", "Harmony", "BBKNN",
                                                "Original CC-VAE", "HD-CC-VAE (full)"]),
                "Figure S7 does not contain all 15 labelled methods")
    if stem == "Figure2_simulation_ablation":
        require(all(label in text for label in ["2 Organs", "3 Organs", "4 Organs"]),
                "Figure 2 does not show all organ conditions")
    if stem == "FigureS11_spatial_domain_maps":
        require(len(doc) == 16 and "Cluster colour key" in text and "Leiden" in text,
                "Figure S11 must contain eight map and eight colour-key pages")
    if stem.startswith("FigureS8"):
        require(len(doc) == 3 and "UMAP" in text, f"Figure S8 must have three UMAP pages: {stem}")
    report["pdf"][path.name] = {"pages": len(doc), "metadata": doc.metadata,
                                "text_characters": [len(page.get_text()) for page in doc]}
    doc.close()

report["status"] = "pass" if not errors else "fail"
OUT.write_text(json.dumps(report, indent=2, ensure_ascii=False))
print(json.dumps({"status": report["status"], "errors": errors,
                  "pdf_files": len(report["pdf"]), "docx_files": len(report["docx"])}, indent=2))
raise SystemExit(1 if errors else 0)
