from pathlib import Path
import pypdfium2 as pdfium,pdfplumber,json
from PIL import Image,ImageDraw
P=Path('manuscript/review4/qa');inventory=[]
for pdf in P.glob('*/*.pdf'):
 d=pdfium.PdfDocument(str(pdf));pages=[]
 with pdfplumber.open(pdf) as parsed:
  for i,pg in enumerate(d):
   im=pg.render(scale=1.25).to_pil().convert('RGB');im.save(pdf.parent/f'page-{i+1:02d}.png');pages.append(im)
   p=parsed.pages[i];txt=p.extract_text() or '';(pdf.parent/f'page-{i+1:02d}.txt').write_text(txt,encoding='utf8')
   # Footer/page number is excluded from the body bounds check.
   chars=[c for c in p.chars if c['top']<p.height-35]
   inventory.append(dict(document=pdf.parent.name,page=i+1,characters=len(txt),images=len(p.images),min_x=min((c['x0'] for c in chars),default=0),max_x=max((c['x1'] for c in chars),default=0),max_bottom=max((c['bottom'] for c in chars),default=0),width=p.width,height=p.height))
 for j in range(0,len(pages),6):
  subset=pages[j:j+6];w=max(x.width for x in subset);h=max(x.height for x in subset);sheet=Image.new('RGB',(2*w,3*(h+20)),(225,225,225));draw=ImageDraw.Draw(sheet)
  for k,im in enumerate(subset):
   x=(k%2)*w;y=(k//2)*(h+20);draw.text((x+8,y+3),pdf.parent.name+' page '+str(j+k+1),fill='black');sheet.paste(im,(x,y+20))
  sheet.save(pdf.parent/f'contact-{j//6+1:02d}.png')
(P/'page_inventory.json').write_text(json.dumps(inventory,indent=2));print(json.dumps({x:sum(1 for r in inventory if r['document']==x) for x in sorted({r['document'] for r in inventory})}));print('BODY_OUTSIDE_PAGE',[x for x in inventory if x['min_x']<20 or x['max_x']>x['width']-20 or x['max_bottom']>x['height']-35])
