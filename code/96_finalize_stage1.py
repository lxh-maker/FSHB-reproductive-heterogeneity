from pathlib import Path
import json,hashlib,zipfile,shutil,re
from docx import Document
P=Path('manuscript/stage1_positive_additions');m=json.loads((P/'stage1_manifest.json').read_text(encoding='utf8'));d=Document(P/'FSHB_stage1_positive_additions.docx');text='\n'.join(p.text for p in d.paragraphs)
assert len(d.inline_shapes)==9 and 'Stage 1 author-review working draft' in text
assert hashlib.sha256(Path(m['baseline']).read_bytes()).hexdigest()==m['baseline_sha256']
leg=[int(re.match(r'Figure (\d+)\.',p.text)[1]) for p in d.paragraphs if re.match(r'Figure (\d+)\.',p.text)];assert leg==list(range(1,10))
assert all((P/'qa'/f'page-{i:02d}.png').exists() for i in range(1,27))
m['visual_QA']={'renderer':'Native Microsoft Word ExportAsFixedFormat; bundled pypdfium2 PNG rendering','packaged_renderer_fallback_reason':'No LibreOffice soffice.exe on Windows PATH','pages':26,'pages_visually_reviewed':list(range(1,27)),'final_changes':'Removed inherited title border; improved SEM label size; moved PheWAS and single-cell legends away from observations','known_stage2_pending':'See stage2_pending_analyses.md; legacy HyPrColoc settings remain in this intermediate draft'}
m['files']={str(f.relative_to(P)):hashlib.sha256(f.read_bytes()).hexdigest() for f in P.rglob('*') if f.is_file() and 'qa' not in f.relative_to(P).parts and f.name!='stage1_manifest.json'};(P/'stage1_manifest.json').write_text(json.dumps(m,ensure_ascii=False,indent=2),encoding='utf8')
for f in ['FSHB_stage1_positive_additions.docx','FSHB_stage1_positive_additions.md']:shutil.copy2(P/f,Path('manuscript')/f)
out=Path('manuscript/第一批修订稿及图表.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
 for f in P.rglob('*'):
  if f.is_file() and 'qa' not in f.relative_to(P).parts:z.write(f,str(f.relative_to(P)))
 for n in [91,92,93,94,95,96]:
  for f in Path('scripts').glob(str(n)+'_*'):z.write(f,'scripts/'+f.name)
with zipfile.ZipFile(out) as z:assert z.testzip() is None
with zipfile.ZipFile('analysis_outputs/阴性结果.zip') as z:assert z.testzip() is None
print(json.dumps({'stage1_docx':str((P/'FSHB_stage1_positive_additions.docx').resolve()),'package_bytes':out.stat().st_size,'pages':26,'figures':9,'references':32,'baseline_preserved':True},ensure_ascii=False))
