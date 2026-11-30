"""Readable Chinese Word decision report, distinct from the manuscript."""
from pathlib import Path
import re,json,hashlib,zipfile
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.enum.text import WD_ALIGN_PARAGRAPH
P=Path('analysis_outputs/revision3_for_selection');src=P/'FSHB_analysis_results_for_selection_20261129.md';text=src.read_text(encoding='utf8');doc=Document();sec=doc.sections[0];sec.page_width=Inches(8.27);sec.page_height=Inches(11.69);sec.top_margin=sec.bottom_margin=Inches(.7);sec.left_margin=sec.right_margin=Inches(.65)
for name in ['Normal','Title','Heading 1','Heading 2','Heading 3']:
 st=doc.styles[name];st.font.name='Arial';st.element.rPr.rFonts.set(qn('w:eastAsia'),'Microsoft YaHei');st.font.color.rgb=RGBColor(0,0,0);st.paragraph_format.widow_control=True
doc.styles['Normal'].font.size=Pt(10);doc.styles['Normal'].paragraph_format.line_spacing=1.15;doc.styles['Normal'].paragraph_format.space_after=Pt(6);doc.styles['Title'].font.size=Pt(20)
for name,size in [('Heading 1',15),('Heading 2',12),('Heading 3',11)]:doc.styles[name].font.size=Pt(size);doc.styles[name].paragraph_format.keep_with_next=True
def inline(p,t):
 pos=0
 for m in re.finditer(r'\[([^\]]+)\]\((https?://[^)]+)\)',t):
  p.add_run(t[pos:m.start()]);h=OxmlElement('w:hyperlink');h.set(qn('r:id'),p.part.relate_to(m[2],'http://schemas.openxmlformats.org/officeDocument/2006/relationships/hyperlink',is_external=True));r=OxmlElement('w:r');prop=OxmlElement('w:rPr');col=OxmlElement('w:color');col.set(qn('w:val'),'0563C1');prop.append(col);r.append(prop);tx=OxmlElement('w:t');tx.text=m[1];r.append(tx);h.append(r);p._p.append(h);pos=m.end()
 p.add_run(t[pos:])
lines=text.splitlines();i=0;nt=0;ni=0
while i<len(lines):
 line=lines[i].strip()
 if not line:i+=1;continue
 if line.startswith('|'):
  block=[]
  while i<len(lines) and lines[i].strip().startswith('|'):block.append(lines[i].strip());i+=1
  rows=[[v.strip() for v in x.strip('|').split('|')] for x in block if not re.fullmatch(r'[\s|:\-]+',x)];ncol=len(rows[0]);tab=doc.add_table(rows=1,cols=ncol);tab.style='Table Grid';tab.autofit=False
  widths=([.33,.70,.80,1.70,1.65,1.73] if ncol==6 else [6.9/ncol]*ncol)
  for k,w in enumerate(widths):tab.columns[k].width=Inches(w)
  for j,row in enumerate(rows):
   cells=tab.rows[0].cells if j==0 else tab.add_row().cells
   for k,val in enumerate(row):
    cells[k].text=val
    for p in cells[k].paragraphs:
     p.paragraph_format.space_after=Pt(3);p.paragraph_format.line_spacing=1.0
     for r in p.runs:r.font.name='Arial';r.font.size=Pt(8.5);r._element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),'Microsoft YaHei');r.bold=j==0
    if j==0:
     sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'E7EFF6');cells[k]._tc.get_or_add_tcPr().append(sh)
   tr=tab.rows[j]._tr.get_or_add_trPr();ns=OxmlElement('w:cantSplit');tr.append(ns)
  rep=OxmlElement('w:tblHeader');tab.rows[0]._tr.get_or_add_trPr().append(rep);doc.add_paragraph();nt+=1;continue
 match=re.fullmatch(r'!\[([^\]]*)\]\(([^)]+)\)',line)
 if match:
  shape=doc.add_picture(str(P/match[2]),width=Inches(6.8));shape._inline.docPr.set('descr',match[1]);doc.paragraphs[-1].alignment=WD_ALIGN_PARAGRAPH.CENTER;ni+=1
 elif line.startswith('# '):doc.add_paragraph(line[2:],'Title')
 elif line.startswith('## '):doc.add_paragraph(line[3:],'Heading 1')
 elif line.startswith('### '):doc.add_paragraph(line[4:],'Heading 2')
 else:inline(doc.add_paragraph(),line)
 i+=1
foot=sec.footer.paragraphs[0];foot.alignment=WD_ALIGN_PARAGRAPH.CENTER;foot.add_run('分析结果待选稿 · ');field=OxmlElement('w:fldSimple');field.set(qn('w:instr'),'PAGE');foot._p.append(field)
out=P/'FSHB_analysis_results_for_selection_20261129.docx';doc.save(out);verify=Document(out);assert len(verify.inline_shapes)==6 and len(verify.tables)==nt
body='\n'.join(p.text for p in verify.paragraphs)+'\n'+'\n'.join(c.text for t in verify.tables for r in t.rows for c in r.cells)
for v in ['4.85e-18','4.90','4940','570','0.0262','0.7745']:assert v in body,v
assert '\ufffd' not in body
manifest=json.loads((P/'manifest.json').read_text(encoding='utf8'));manifest['docx_validation']={'tables':len(verify.tables),'embedded_figures':len(verify.inline_shapes),'paragraphs':len(verify.paragraphs),'numeric_sentinels_checked':6,'office_page_render':'not performed; structured DOCX and image objects checked'}
manifest['files']={str(f.relative_to(P)):hashlib.sha256(f.read_bytes()).hexdigest() for f in P.rglob('*') if f.is_file() and f.name!='manifest.json'};(P/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
zipout=P.parent/'FSHB_results_for_selection_20261129.zip'
with zipfile.ZipFile(zipout,'w',zipfile.ZIP_DEFLATED) as z:
 for f in P.rglob('*'):
  if f.is_file():z.write(f,str(f.relative_to(P)))
with zipfile.ZipFile(zipout) as z:assert z.testzip() is None
print(json.dumps({'report':str(out.resolve()),'zip':str(zipout.resolve()),'bytes':zipout.stat().st_size,'tables':nt,'figures':ni},ensure_ascii=False))
