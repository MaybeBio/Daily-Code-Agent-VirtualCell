"""Generate the separate CRediT author statement using the original author roles."""
from pathlib import Path
from docx import Document
from docx.shared import Pt, Cm
from docx.enum.text import WD_ALIGN_PARAGRAPH
from docx.oxml.ns import qn
from docx.oxml import OxmlElement

OUT = Path(r"C:\Users\Red\ZCodeProject\GPB\一返")
ROLES = [
    ("Xuan-Yu Wang", "Conceptualization, Methodology, Software, Formal analysis, Writing – Original Draft, Visualization"),
    ("Yuxin Chen", "Investigation, Data Curation, Validation, Writing – Review & Editing"),
    ("Shiqi Wang", "Investigation, Data Curation, Validation, Writing – Review & Editing"),
    ("Zisong Wang", "Conceptualization, Resources, Supervision, Writing – Review & Editing"),
    ("Lihuan Luo", "Investigation, Data Curation, Project administration"),
    ("Xitong Ling", "Methodology, Software, Formal analysis, Writing – Review & Editing"),
    ("Xiaoping Liu", "Conceptualization, Supervision, Project administration, Funding acquisition, Writing – Review & Editing"),
]

doc = Document()
section = doc.sections[0]
section.top_margin = section.bottom_margin = Cm(2.54)
section.left_margin = Cm(3.0)
section.right_margin = Cm(2.5)
styles = doc.styles
styles["Normal"].font.name = "Times New Roman"
styles["Normal"]._element.rPr.rFonts.set(qn("w:eastAsia"), "SimSun")
styles["Normal"].font.size = Pt(12)
styles["Normal"].paragraph_format.line_spacing = 1.3
styles["Normal"].paragraph_format.space_after = Pt(6)

p = doc.add_paragraph()
p.alignment = WD_ALIGN_PARAGRAPH.CENTER
r = p.add_run("CRediT author statement")
r.bold = True
r.font.name = "Times New Roman"
r.font.size = Pt(14)

for name, role in ROLES:
    p = doc.add_paragraph()
    p.alignment = WD_ALIGN_PARAGRAPH.JUSTIFY
    r = p.add_run(name)
    r.bold = True
    p.add_run(f": {role};")

footer = section.footer.paragraphs[0]
footer.alignment = WD_ALIGN_PARAGRAPH.CENTER
run = footer.add_run()
fld = OxmlElement("w:fldSimple")
fld.set(qn("w:instr"), "PAGE")
run._r.addnext(fld)

doc.core_properties.title = "CRediT author statement — GPB-D-26-00334"
doc.core_properties.author = "The Authors"
path = OUT / "CRediT_author_statement_R1.docx"
doc.save(path)
print(path)
