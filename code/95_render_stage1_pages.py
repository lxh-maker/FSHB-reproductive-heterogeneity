from pathlib import Path
import pypdfium2 as pdfium,pdfplumber,json
P=Path('manuscript/stage1_positive_additions/qa');p=P/'FSHB_stage1.pdf';doc=pdfium.PdfDocument(str(p));pages=[]
with pdfplumber.open(p) as t:
 for i,pg in enumerate(doc):
  target=P/f'page-{i+1:02d}.png';pg.render(scale=1.35).to_pil().save(target);txt=t.pages[i].extract_text() or '';(P/f'page-{i+1:02d}.txt').write_text(txt,encoding='utf8');pages.append({'page':i+1,'chars':len(txt),'images':len(t.pages[i].images),'text_bottom':max((x['bottom'] for x in t.pages[i].chars),default=0),'height':t.pages[i].height})
(P/'page_inventory.json').write_text(json.dumps(pages,indent=2));print('RENDERED_PAGES',len(doc));print([(x['page'],x['chars'],x['images']) for x in pages])
