"""Validate and package revision-2 submission and reproducibility archives."""
import hashlib
import json
import re
import zipfile
from pathlib import Path

import fitz
import pandas as pd
from docx import Document
from openpyxl import load_workbook

ROOT = Path(__file__).resolve().parent.parent
AUDIT = ROOT / "audit"
AUDIT.mkdir(exist_ok=True)
errors = []


def require(condition, message):
    if not condition:
        errors.append(message)


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


main_docs = ["Manuscript_R2_marked", "Manuscript_R2_clean", "Response_to_Reviewers_R2",
             "FileS1_Supplementary_Methods", "Table1_Method_hyperparameters", "Table2_Real_five_seed",
             "Cover_Letter_R2", "CRediT_author_statement_R2", "Potential_Reviewers_R2",
             "Authorship_Agreement_completed", "Submission_Checklist_R2"]
for name in main_docs:
    for ext in [".docx", ".pdf"]:
        require((ROOT / f"{name}{ext}").exists(), f"Missing {name}{ext}")

figure_stems = ["Figure1_HD_CC_VAE_architecture", "Figure2_simulation_ablation", "Figure3_real_five_seed",
                "Figure4_real_ablation", "Figure5_spatial_leave_one_out",
                "FigureS1_donor_assignments", "FigureS2_spatial_target_details", "FigureS3_branch_probe_ablation",
                "FigureS4_confounding", "FigureS5_regimes", "FigureS6_empirical_NB", "FigureS7_scib_median_heatmap",
                "FigureS9_all_models_spatial", "FigureS10_resolution_stability"]
for stem in figure_stems:
    for ext in [".png", ".svg"]:
        require((ROOT / "figures" / f"{stem}{ext}").exists(), f"Missing figure {stem}{ext}")
umap_stems = ["FigureS8a_UMAP_4Organs_FC2.0", "FigureS8b_UMAP_3Organs_FC2.0",
              "FigureS8c_UMAP_3Organs_FC1.5", "FigureS8d_UMAP_4Organs_FC1.5"]
for stem in umap_stems:
    for ext in [".png", ".pdf"]:
        require((ROOT / "figures" / f"{stem}{ext}").exists(), f"Missing figure {stem}{ext}")
    pdf_path = ROOT / "figures" / f"{stem}.pdf"
    if pdf_path.exists():
        doc = fitz.open(pdf_path)
        require(len(doc) == 3 and all(len(page.get_text().strip()) > 400 for page in doc),
                f"Invalid three-page UMAP PDF: {stem}")
        require("UMAP" in (doc.metadata.get("title") or ""), f"UMAP PDF metadata missing: {stem}")
        doc.close()
umap_manifest_path = ROOT / "results" / "selected_condition_umaps" / "umap_manifest.json"
require(umap_manifest_path.exists(), "Missing UMAP provenance manifest")
if umap_manifest_path.exists():
    umap_manifest = json.loads(umap_manifest_path.read_text())
    require(len(umap_manifest["conditions"]) == 4, "UMAP manifest must contain four conditions")
    require(all(len(condition["models"]) == 15 for condition in umap_manifest["conditions"]),
            "Each UMAP condition must contain 15 methods")
    require(sum(len(condition["models"]) for condition in umap_manifest["conditions"]) == 60,
            "UMAP manifest must contain 60 condition-method outputs")
require((ROOT / "results" / "selected_condition_umaps" / "umap_coordinates.csv.gz").exists(),
        "Missing UMAP coordinate table")
umap_validation = json.loads((ROOT / "results" / "selected_condition_umaps" / "umap_validation.json").read_text())
require(umap_validation["status"] == "pass", "UMAP coordinate/output validation did not pass")
require(umap_validation["checks"].get("palette") == ["#1F77B4", "#FF7F0E", "#40A940", "#B40426"]
        and umap_validation["checks"].get("palette_verified_images") == 64
        and umap_validation["checks"].get("palette_all_four_present") is True,
        "UMAP palette validation did not pass")
spatial_map_stems = [f"FigureS11{letter}_spatial_domains_{slide}" for letter, slide in zip(
    "abcdefgh", ["INT21", "INT23", "NCBI600", "NCBI601", "NCBI642", "NCBI643", "TENX39", "TENX53"])]
for stem in spatial_map_stems:
    for ext in [".png", ".pdf"]:
        require((ROOT / "figures" / f"{stem}{ext}").exists(), f"Missing spatial-domain figure {stem}{ext}")
    key_png = ROOT / "figures" / f"{stem}_color_key.png"
    require(key_png.exists(), f"Missing spatial-domain colour key {key_png.name}")
    pdf_path = ROOT / "figures" / f"{stem}.pdf"
    if pdf_path.exists():
        doc = fitz.open(pdf_path)
        require(len(doc) == 2, f"Each spatial-domain PDF must contain map and colour-key pages: {stem}")
        doc.close()
combined_domains = ROOT / "figures" / "FigureS11_spatial_domain_maps.pdf"
require(combined_domains.exists(), "Missing combined Figure S11 PDF")
if combined_domains.exists():
    doc = fitz.open(combined_domains)
    require(len(doc) == 16 and all(len(page.get_text().strip()) > 500 for page in doc),
            "Combined Figure S11 must contain eight map and eight colour-key pages")
    doc.close()
domain_validation_path = ROOT / "results" / "spatial" / "domain_maps" / "validation.json"
require(domain_validation_path.exists(), "Missing spatial-domain validation")
if domain_validation_path.exists():
    domain_validation = json.loads(domain_validation_path.read_text())
    require(domain_validation["status"] == "pass" and domain_validation["domain_metric_rows"] == 144
            and domain_validation["model_spot_label_rows"] == 426402
            and domain_validation["figure_pages"] == 16 and domain_validation["colour_key_rows"] == 1996,
            "Spatial-domain metric/label/colour-key validation did not pass")
require((ROOT / "results" / "spatial" / "domain_maps" / "domain_color_key.csv").exists(),
        "Missing spatial-domain colour key table")
require(len(list((ROOT / "supplementary_tables").glob("TableS*.xlsx"))) == 9, "Expected nine supplementary workbooks")

# DOCX structural checks.
for path in ROOT.glob("*.docx"):
    with zipfile.ZipFile(path) as z:
        xml = z.read("word/document.xml").decode("utf-8")
        require(not re.search(r"<w:(?:ins|del)(?:\s|>)", xml), f"Tracked changes remain in {path.name}")
        if "clean" in path.name:
            require('w:highlight w:val="yellow"' not in xml, "Clean manuscript contains highlights")
        if "marked" in path.name:
            require('w:highlight w:val="yellow"' in xml, "Marked manuscript has no highlights")
        if path.name.startswith("Manuscript"):
            require("lnNumType" in xml, "Line-number structure missing")
    if path.name.startswith("Manuscript"):
        text = "\n".join(p.text for p in Document(path).paragraphs)
        require("H2 Hierarchical" not in text, "Literal H2 prefix remains")
        require("conditional single-cell variational inference workflow" not in text, "Old title remains")
response_text = "\n".join(p.text for p in Document(ROOT / "Response_to_Reviewers_R2.docx").paragraphs)
postcheck_text = (ROOT / "final_docgen" / "docx_postchecks.txt").read_text(encoding="utf-8")
require(postcheck_text.count("❌ 0 errors") == len(list(ROOT.glob("*.docx"))),
        "DOCX postcheck is incomplete or reports an error")
require(response_text.count("Response:") == 53, "Response document does not contain 53 responses")
lines = json.loads((ROOT / "final_docgen" / "manuscript_lines_actual.json").read_text())
expected_paragraphs = len(json.loads((ROOT / "final_docgen" / "manuscript_content.json").read_text())["paragraphs"])
require(len(lines) == expected_paragraphs, "Actual line map is incomplete")
require(all(v["start"] <= v["end"] for v in lines.values()), "Invalid actual line ranges")

# PDF and workbook checks.
for path in ROOT.glob("*.pdf"):
    doc = fitz.open(path)
    require(len(doc) > 0 and all(len(p.get_text().strip()) > 0 for p in doc), f"Blank/invalid PDF: {path.name}")
for path in (ROOT / "supplementary_tables").glob("*.xlsx"):
    wb = load_workbook(path, read_only=True)
    require("README" in wb.sheetnames and len(wb.sheetnames) >= 2, f"Workbook lacks content: {path.name}")
require(len(pd.read_csv(ROOT / "tables" / "scalability.csv")) == 10, "Scalability table incomplete")
require(json.loads((ROOT / "results" / "doc_inputs" / "analysis_completeness.json").read_text())["status"] == "pass",
        "Analysis completeness did not pass")
require(json.loads((ROOT / "final_docgen" / "pdf_validation.json").read_text())["status"] == "pass",
        "Rendered-output validation did not pass")

# Exact credential signatures, not numeric look-alikes.
secret_re = re.compile(rb"BEGIN OPENSSH PRIVATE KEY|digital_pathology@lxp|zcode_lxp_ed25519|password\s*=")
for base in [ROOT / "scripts", ROOT / "reproducibility", ROOT / "final_docgen"]:
    for path in base.rglob("*"):
        if (path.is_file() and path.name != "package_revision2.py" and "node_modules" not in path.parts
                and "__pycache__" not in path.parts and path.suffix != ".pyc" and path.stat().st_size < 5_000_000):
            try:
                data = path.read_bytes()
            except OSError:
                continue
            require(not secret_re.search(data), f"Credential signature in {path}")

if errors:
    for e in errors:
        print("ERROR:", e)
    raise SystemExit(1)

# Copy audit evidence.
for src, name in [(ROOT / "final_docgen" / "docx_postchecks.txt", "docx_postchecks.txt"),
                  (ROOT / "final_docgen" / "pdf_validation.json", "pdf_validation.json"),
                  (ROOT / "final_docgen" / "manuscript_lines_actual.json", "manuscript_lines_actual.json"),
                  (ROOT / "results" / "doc_inputs" / "analysis_completeness.json", "analysis_completeness.json")]:
    (AUDIT / name).write_bytes(src.read_bytes())


def make_archive(source_dir, output, prefix):
    files = sorted(p for p in source_dir.rglob("*") if p.is_file() and p.suffix != ".zip")
    manifest = {str(p.relative_to(source_dir)): {"sha256": sha(p), "bytes": p.stat().st_size} for p in files
                if p.name != "MANIFEST_SHA256.json"}
    manifest_path = source_dir / "MANIFEST_SHA256.json"
    manifest_path.write_text(json.dumps(manifest, indent=2))
    files = sorted(p for p in source_dir.rglob("*") if p.is_file())
    with zipfile.ZipFile(output, "w", zipfile.ZIP_DEFLATED, compresslevel=6) as z:
        for p in files:
            z.write(p, str(Path(prefix) / p.relative_to(source_dir)))
    with zipfile.ZipFile(output) as z:
        bad = z.testzip()
        require(bad is None, f"ZIP CRC failure: {bad}")
    return len(files)


# Reproducibility archive.
repro_zip = ROOT / "GPB_D_26_00334_R2_reproducibility.zip"
repro_count = make_archive(ROOT / "reproducibility", repro_zip, "GPB_D_26_00334_R2_reproducibility")

# Submission staging: explicit final files only.
stage = ROOT / "submission"
stage.mkdir(exist_ok=True)
for name in main_docs:
    for ext in [".docx", ".pdf"]:
        src = ROOT / f"{name}{ext}"
        (stage / src.name).write_bytes(src.read_bytes())
for name in ["提交前作者必办事项_二返.docx", "README_返修说明.md"]:
    (stage / name).write_bytes((ROOT / name).read_bytes())
for folder in ["figures", "supplementary_tables", "audit"]:
    dest = stage / folder; dest.mkdir(exist_ok=True)
    for p in (ROOT / folder).rglob("*"):
        if p.is_file():
            target = dest / p.relative_to(ROOT / folder); target.parent.mkdir(parents=True, exist_ok=True)
            target.write_bytes(p.read_bytes())
submission_zip = ROOT / "GPB_D_26_00334_R2_submission.zip"
submission_count = make_archive(stage, submission_zip, "GPB_D_26_00334_R2_submission")

root_manifest = {p.name: {"sha256": sha(p), "bytes": p.stat().st_size}
                 for p in [submission_zip, repro_zip, ROOT / "Manuscript_R2_marked.docx",
                           ROOT / "Manuscript_R2_clean.docx", ROOT / "Response_to_Reviewers_R2.docx"]}
(ROOT / "MANIFEST_SHA256.json").write_text(json.dumps(root_manifest, indent=2))
print(json.dumps({"status": "pass", "submission_files": submission_count,
                  "submission_MB": submission_zip.stat().st_size / 1e6,
                  "reproducibility_files": repro_count,
                  "reproducibility_MB": repro_zip.stat().st_size / 1e6}, indent=2))
