from pathlib import Path
import re,json,hashlib,zipfile,sys
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.image.image import Image
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
sys.stdout.reconfigure(encoding='utf8')
P=Path('manuscript/stage1_positive_additions');source=P/'FSHB_stage1_positive_additions.md';text=source.read_text(encoding='utf8');assets=json.loads((P/'figures/figure_assets.json').read_text());alt=json.loads((P/'figures/figure_alt_text.json').read_text());doc=Document();sec=doc.sections[0];sec.page_width=Inches(8.27);sec.page_height=Inches(11.69);sec.top_margin=sec.bottom_margin=Inches(.8);sec.left_margin=sec.right_margin=Inches(.75)
for n in ['Normal','Title','Heading 1','Heading 2']:
 st=doc.styles[n];st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0);st.paragraph_format.widow_control=True
 rf=st.element.get_or_add_rPr().rFonts
 for attr in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:
  if rf is not None and qn('w:'+attr) in rf.attrib:del rf.attrib[qn('w:'+attr)]
doc.styles['Normal'].font.size=Pt(11);doc.styles['Normal'].paragraph_format.line_spacing=1.15;doc.styles['Normal'].paragraph_format.space_after=Pt(7);doc.styles['Title'].font.size=Pt(18);doc.styles['Title'].font.bold=True
for n,size in [('Heading 1',14),('Heading 2',12)]:doc.styles[n].font.size=Pt(size);doc.styles[n].font.bold=True;doc.styles[n].paragraph_format.keep_with_next=True;doc.styles[n].paragraph_format.space_before=Pt(12);doc.styles[n].paragraph_format.space_after=Pt(6)
h=sec.header.paragraphs[0];h.text='STAGE 1 AUTHOR REVIEW DRAFT';h.runs[0].font.size=Pt(8);h.runs[0].font.color.rgb=RGBColor(80,80,80)
for block in text.strip().split('\n\n'):
 b=block.strip();m=re.match(r'^\*\*Figure (\d+)\.',b)
 if m:
  k=m[1];file=P/'figures'/(assets[k]+'.png');im=Image.from_file(str(file));width=min(6.75,7.2*im.px_width/im.px_height);shape=doc.add_picture(str(file),width=Inches(width));shape._inline.docPr.set('descr',alt[k]);doc.paragraphs[-1].paragraph_format.keep_with_next=True
 if b.startswith('# '):doc.add_paragraph(b[2:],'Title')
 elif b.startswith('### '):doc.add_paragraph(b[4:],'Heading 2')
 elif b.startswith('## '):
  p=doc.add_paragraph(b[3:],'Heading 1')
  if b=='## Figure legends':p.paragraph_format.page_break_before=True
 else:
  entries=b.split('\n') if re.match(r'^\d+\. ',b) else [b.replace('\n',' ')]
  for e in entries:
   p=doc.add_paragraph()
   if m:p.paragraph_format.keep_together=True
   italic=e.startswith('*Stage 1') and e.endswith('*')
   if italic:e=e[1:-1]
   for i,part in enumerate(re.split(r'\*\*(.*?)\*\*',e)):
    r=p.add_run(part);r.bold=bool(i%2);r.italic=italic
foot=sec.footer.paragraphs[0];foot.alignment=2;el=OxmlElement('w:fldSimple');el.set(qn('w:instr'),'PAGE');foot._p.append(el)
doc.core_properties.title=doc.paragraphs[0].text;doc.core_properties.author='';doc.core_properties.subject='Stage 1 positive additions; complete negative and sensitivity integration pending';doc.core_properties.category='Internal author-review working draft'
# Remove inherited template rules, including the default blue title border.
for root in [doc.element,doc.styles.element]:
 for border in list(root.iter(qn('w:pBdr'))):border.getparent().remove(border)
out=P/'FSHB_stage1_positive_additions.docx';doc.save(out);d=Document(out);assert len(d.inline_shapes)==9
expected=re.sub(r'\*\*|^#{1,3} ','',text,flags=re.M).replace('*Stage 1 author-review working draft. Supported additions have been incorporated; integration of completed negative and sensitivity analyses remains pending for the next revision. This is an intermediate draft.*','Stage 1 author-review working draft. Supported additions have been incorporated; integration of completed negative and sensitivity analyses remains pending for the next revision. This is an intermediate draft.')
actual='\n'.join(p.text for p in d.paragraphs);assert expected.split()==actual.split(),'Text parity failed';assert 'From regulatory variation to the FSH axis' in actual
for v in ['90.67','4.85×10⁻¹⁸','570','0.279168','0.0146','4,940','14.18']:assert v in actual,v
assert len(re.findall(r'^\d+\. ',text.split('## References')[1].split('## Figure legends')[0],re.M))==32
refs={int(m[1]) for m in re.finditer(r'^(\d+)\. ',text.split('## References')[1].split('## Figure legends')[0],re.M)}
for m in re.finditer(r'\[(\d+(?:[,–-]\d+)*)\]',text.split('## References')[0]):
 for c in m[1].split(','):
  vals=range(int(c.split('–')[0]),int(c.split('–')[1])+1) if '–' in c else [int(c)];assert set(vals)<=refs
manifest=json.loads((P/'stage1_manifest.json').read_text(encoding='utf8'));manifest['docx_validation']={'word_count':len(actual.split()),'paragraph_count':len(d.paragraphs),'embedded_figures':len(d.inline_shapes),'references':32,'source_text_parity':True,'baseline_unchanged':hashlib.sha256(Path(manifest['baseline']).read_bytes()).hexdigest()==manifest['baseline_sha256']};(P/'stage1_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps(manifest['docx_validation'],ensure_ascii=False))
