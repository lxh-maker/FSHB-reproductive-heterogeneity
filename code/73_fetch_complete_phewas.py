"""PheWeb default variant response is truncated at P<.05; fill all endpoints explicitly."""
from pathlib import Path
import requests,json,concurrent.futures as cf,time,sys,math
sys.stdout.reconfigure(encoding='utf8');p=Path('analysis_cache/upgrade_v3');dest=p/'phewas_endpoints';dest.mkdir(exist_ok=True)
tasks=[]
for rs in ['rs11031005','rs11031006']:
 x=json.loads((p/('finngen_'+rs+'.json')).read_text(encoding='utf8'));vid=x['variant']['varid'].replace(':','-')
 for z in x['results']:
  v=z.get('pval');valid=isinstance(v,(int,float)) and math.isfinite(v)
  if not valid:tasks.append((rs,vid,z['phenocode']))
def job(z):
 rs,vid,ph=z;q=dest/(rs+'_'+ph+'.json')
 if q.exists():return
 for i in range(3):
  try:
   r=requests.get(f'https://r12.finngen.fi/api/variant/{vid}/{ph}',timeout=40);r.raise_for_status();d=r.json()
   if not 'results' in d:raise ValueError(d)
   q.write_text(json.dumps(d));return
  except Exception as e:
   if i==2:print('ENDPOINT_ERROR',rs,ph,repr(e),flush=True);return
   time.sleep(1)
with cf.ThreadPoolExecutor(max_workers=10) as ex:
 for i,r in enumerate(ex.map(job,tasks),1):
  if i%300==0 or i==len(tasks):print('FULL_PHEWAS',i,'/',len(tasks),flush=True)
for rs in ['rs11031005','rs11031006']:
 x=json.loads((p/('finngen_'+rs+'.json')).read_text(encoding='utf8'))
 for z in x['results']:
  q=dest/(rs+'_'+z['phenocode']+'.json')
  if q.exists():z.update(json.loads(q.read_text())['results'])
 (p/('finngen_'+rs+'_complete.json')).write_text(json.dumps(x))
