from pathlib import Path
import zipfile,hashlib,sys
from docx import Document
from docx.oxml.ns import qn
sys.stdout.reconfigure(encoding='utf8')
root=Path(sys.argv[1]) if len(sys.argv)>1 else Path('.')
d=Document(root/'manuscript/FSHB_revised_after_review_v2.docx')
assert len(d.inline_shapes)==7
h=[p for p in d.paragraphs if p.text=='Figure legends'][0]
assert h.paragraph_format.page_break_before and h.paragraph_format.keep_with_next
assert any('HyPrColoc cluster membership' in s._inline.docPr.get('descr','') for s in d.inline_shapes)
assert not any(br.get(qn('w:type'))=='page' for br in d.element.xpath('.//w:br'))
t=Document(root/'manuscript/FSHB_text_only_v2.docx')
assert len(t.inline_shapes)==0
assert ' '.join(p.text for p in t.paragraphs).split()==' '.join(p.text for p in d.paragraphs).split()
with zipfile.ZipFile(root/'manuscript/FSHB_main_figures_v2.zip') as z:
    assert len(z.namelist())==22 and len(set(z.namelist()))==22
assert len(list((root/'manuscript/figures').glob('Figure*.png')))==7
print('VERIFIED: 7 embedded figures; updated Figure 6; figure-heading pagination; no forced per-figure page breaks; text-only parity; 22 unique files in figure bundle.')
