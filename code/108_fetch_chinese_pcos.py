from pathlib import Path
import requests,time,json,hashlib,gzip
O=Path('analysis_cache/independent_direction');O.mkdir(exist_ok=True)
url='https://download.cncb.ac.cn/OMIX/OMIX010148/OMIX010148-02.gz'
p=O/'OMIX010148-02_PCOS_CHN.gz'
if not p.exists():
 session=requests.Session();session.trust_env=False
 r=session.get(url,stream=True,timeout=(20,45));r.raise_for_status();tmp=p.with_suffix('.part');n=0;last=time.monotonic()
 with tmp.open('wb') as f:
  for b in r.iter_content(1024*1024):
   f.write(b);n+=len(b)
   if time.monotonic()-last>15:print('CHINESE_PCOS_DOWNLOAD_BYTES',n,flush=True);last=time.monotonic()
 tmp.replace(p)
with gzip.open(p,'rt') as f:
 print('CHINESE_HEADER',repr(f.readline()),flush=True)
 print('CHINESE_FIRST_ROW',repr(f.readline()),flush=True)
(O/'Chinese_PCOS_download_provenance.json').write_text(json.dumps({'url':url,'source_DOI':'10.1038/s41588-025-02393-x','file_title':'PCOS_CHN','file_id':'OMIX010148-02','bytes':p.stat().st_size,'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'independence_scope':'Chinese-only source, separate from mixed-ancestry PCOS_MIX file; verify source cohorts before counting'}))
