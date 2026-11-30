from pathlib import Path
import re,json,sys
from docx import Document
from docx.shared import Inches, Pt, RGBColor
from docx.image.image import Image

source = Path('manuscript/full_manuscript.md')
text_only='--text-only' in sys.argv
out = Path('manuscript/FSHB_text_only_v2.docx' if text_only else 'manuscript/FSHB_complete_manuscript.docx')
doc = Document()
sec = doc.sections[0]
sec.page_width = Inches(8.27)
sec.page_height = Inches(11.69)
sec.top_margin = sec.bottom_margin = Inches(0.85)
sec.left_margin = sec.right_margin = Inches(0.75)
for name in ['Normal','Title','Heading 1','Heading 2']:
    style = doc.styles[name]
    style.font.name = 'Times New Roman'
    style.font.color.rgb = RGBColor(0,0,0)
    style.paragraph_format.widow_control = True
doc.styles['Normal'].font.size = Pt(11)
doc.styles['Normal'].paragraph_format.line_spacing = 1.15
doc.styles['Normal'].paragraph_format.space_after = Pt(7)
doc.styles['Title'].font.size = Pt(18)
doc.styles['Title'].font.bold = True
doc.styles['Title'].paragraph_format.space_after = Pt(18)
for name, size in [('Heading 1',14),('Heading 2',12)]:
    doc.styles[name].font.size = Pt(size)
    doc.styles[name].font.bold = True
    doc.styles[name].paragraph_format.keep_with_next = True
    doc.styles[name].paragraph_format.space_before = Pt(12)
    doc.styles[name].paragraph_format.space_after = Pt(6)

figures={1:'Figure1_screen_coverage',2:'Figure2_discovery_and_direction',3:'Figure3_regional_sensitivity',4:'Figure4_replication_designs',5:'Figure5_human_single_cell',6:'Figure6_hyprcoloc_sensitivity',7:'Figure7_hormone_paths'}
alt=json.loads(Path('manuscript/figures/figure_alt_text.json').read_text(encoding='utf8'))
for block in source.read_text(encoding='utf-8').strip().split('\n\n'):
    text = block.strip()
    # All seven figures belong to the main manuscript, paired with their legends.
    match=re.match(r'^\*\*Figure (\d+)\.',text)
    if match and not text_only:
        n=int(match.group(1));picture=Path('manuscript/figures')/(figures[n]+'.png')
        im=Image.from_file(str(picture));width=min(6.75,7.2*im.px_width/im.px_height)
        shape=doc.add_picture(str(picture),width=Inches(width))
        shape._inline.docPr.set('descr',alt[str(n)])
        doc.paragraphs[-1].paragraph_format.keep_with_next=True
    if text.startswith('# '):
        doc.add_paragraph(text[2:], 'Title')
    elif text.startswith('### '):
        doc.add_paragraph(text[4:], 'Heading 2')
    elif text.startswith('## '):
        p=doc.add_paragraph(text[3:], 'Heading 1')
        if text=='## Figure legends':
            p.paragraph_format.page_break_before=True
            p.paragraph_format.keep_with_next=True
    else:
        # Reference records are separate paragraphs even in a Markdown block.
        entries = text.split('\n') if re.match(r'^\d+\. ', text) else [text.replace('\n',' ')]
        for entry in entries:
            p = doc.add_paragraph()
            if match:p.paragraph_format.keep_together=True
            for i, part in enumerate(re.split(r'\*\*(.*?)\*\*', entry)):
                run = p.add_run(part)
                run.bold = bool(i % 2)
doc.core_properties.title = doc.paragraphs[0].text
doc.core_properties.subject = 'Protein genetic associations across female reproductive disorders'
doc.core_properties.author = ''
doc.core_properties.keywords = 'FSHB; Mendelian randomization; female reproductive health'
doc.save(out)

check = Document(out)
expected = re.sub(r'\*\*|^#{1,3} ', '', source.read_text(encoding='utf-8'), flags=re.M)
actual = '\n'.join(p.text for p in check.paragraphs)
assert expected.split() == actual.split(), 'Word export altered source text'
assert any('From regulatory variation' in p.text for p in check.paragraphs)
assert len(check.inline_shapes) == (0 if text_only else 7), 'Unexpected main-text figure count'
print(f'EXPORTED {out.resolve()} ({len(actual.split())} words; {len(check.paragraphs)} paragraphs)')
