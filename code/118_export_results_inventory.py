"""Export the comprehensive Chinese results inventory to a clean DOCX."""
from pathlib import Path
import re

from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn


ROOT = Path("manuscript/review4")
SRC = ROOT / "全部新增结果清单.md"
OUT = ROOT / "全部新增结果清单.docx"


def set_font(style, size=None, bold=None):
    style.font.name = "Times New Roman"
    style.font.color.rgb = RGBColor(0, 0, 0)
    fonts = style.element.get_or_add_rPr().rFonts
    fonts.set(qn("w:eastAsia"), "Microsoft YaHei")
    if size is not None:
        style.font.size = Pt(size)
    if bold is not None:
        style.font.bold = bold


def add_runs(paragraph, text):
    # Render inline code as plain text with a monospaced Latin font; Chinese stays readable.
    parts = re.split(r"(`[^`]+`|\*\*[^*]+\*\*)", text)
    for part in parts:
        if not part:
            continue
        if part.startswith("`") and part.endswith("`"):
            run = paragraph.add_run(part[1:-1])
            run.font.name = "Consolas"
            run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
        elif part.startswith("**") and part.endswith("**"):
            run = paragraph.add_run(part[2:-2])
            run.bold = True
        else:
            paragraph.add_run(part)


def add_table(document, lines):
    rows = [[cell.strip() for cell in line.strip().strip("|").split("|")] for line in lines]
    rows = [row for row in rows if not all(re.fullmatch(r":?-{3,}:?", cell) for cell in row)]
    table = document.add_table(rows=0, cols=len(rows[0]))
    table.autofit = True
    for i, values in enumerate(rows):
        cells = table.add_row().cells
        for j, value in enumerate(values):
            cells[j].text = value
            shade = OxmlElement("w:shd")
            shade.set(qn("w:fill"), "DFEAF2" if i == 0 else ("F4F6F8" if i % 2 == 0 else "FFFFFF"))
            cells[j]._tc.get_or_add_tcPr().append(shade)
            for paragraph in cells[j].paragraphs:
                paragraph.paragraph_format.space_before = Pt(2)
                paragraph.paragraph_format.space_after = Pt(2)
                paragraph.paragraph_format.line_spacing = 1.0
                for run in paragraph.runs:
                    run.font.name = "Times New Roman"
                    run._element.get_or_add_rPr().rFonts.set(qn("w:eastAsia"), "Microsoft YaHei")
                    run.font.size = Pt(8.5)
                    run.bold = i == 0
    header = OxmlElement("w:tblHeader")
    table.rows[0]._tr.get_or_add_trPr().append(header)
    return table


doc = Document()
section = doc.sections[0]
section.page_width = Inches(8.27)
section.page_height = Inches(11.69)
section.top_margin = section.bottom_margin = Inches(0.75)
section.left_margin = section.right_margin = Inches(0.78)

set_font(doc.styles["Normal"], 10.5)
doc.styles["Normal"].paragraph_format.line_spacing = 1.12
doc.styles["Normal"].paragraph_format.space_after = Pt(5)
for name, size in [("Title", 18), ("Heading 1", 14), ("Heading 2", 12)]:
    set_font(doc.styles[name], size, True)
    doc.styles[name].paragraph_format.keep_with_next = True
    doc.styles[name].paragraph_format.space_before = Pt(10)
    doc.styles[name].paragraph_format.space_after = Pt(4)

footer = section.footer.paragraphs[0]
footer.alignment = 2
field = OxmlElement("w:fldSimple")
field.set(qn("w:instr"), "PAGE")
footer._p.append(field)

lines = SRC.read_text(encoding="utf-8").splitlines()
i = 0
while i < len(lines):
    line = lines[i].strip()
    if not line:
        i += 1
        continue
    if line.startswith("|"):
        table_lines = []
        while i < len(lines) and lines[i].strip().startswith("|"):
            table_lines.append(lines[i].strip())
            i += 1
        add_table(doc, table_lines)
        continue
    elif line.startswith("# "):
        p = doc.add_paragraph(style="Title")
        add_runs(p, line[2:])
    elif line.startswith("## "):
        p = doc.add_paragraph(style="Heading 1")
        add_runs(p, line[3:])
    elif line.startswith("### "):
        p = doc.add_paragraph(style="Heading 2")
        add_runs(p, line[4:])
    elif line.startswith("- "):
        p = doc.add_paragraph(style="List Bullet")
        p.paragraph_format.left_indent = Inches(0.25)
        p.paragraph_format.first_line_indent = Inches(-0.16)
        add_runs(p, line[2:])
    else:
        p = doc.add_paragraph()
        add_runs(p, line)
    i += 1

doc.core_properties.title = "全部新增结果清单"
doc.core_properties.subject = "FSHB方向分化研究的阳性、阴性、受限和失败结果汇总"
doc.core_properties.author = ""
doc.save(OUT)

text = "\n".join(p.text for p in doc.paragraphs)
text += "\n" + "\n".join(cell.text for table in doc.tables for row in table.rows for cell in row.cells)
assert "Zhao2025中国四队列" in text
assert "P=1.564×10⁻²⁷" in text
assert "0.25272 log odds" in text
assert "不能声称人促性腺细胞特异增强子" in text
assert "所有条件F<10" in text
print(f"saved {OUT} ({len(doc.paragraphs)} paragraphs)")
