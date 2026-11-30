"""Archive primary resources for the next revision; no inferred results."""
from pathlib import Path
import concurrent.futures as cf, requests, json, hashlib, argparse, sys
sys.stdout.reconfigure(encoding='utf8')
OUT=Path('analysis_cache/upgrade_v3'); OUT.mkdir(exist_ok=True)
def get(url,p):
 p=Path(p)
 if p.exists() and p.stat().st_size>0:return p
 r=requests.get(url,timeout=90);r.raise_for_status();p.write_bytes(r.content)
 print('SAVED',p.name,len(r.content),flush=True);return p
def resources():
 jobs={
 'bjc_metadata.json':'https://www.ebi.ac.uk/europepmc/webservices/rest/search?query=DOI:10.1038/s41416-025-03143-w&format=json&resultType=core',
 'pituitary_zhang.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC8957708/fullTextXML',
 'finngen_variant.html':'https://r12.finngen.fi/variant/11-30204981-G-A',
 'finngen_home.html':'https://r12.finngen.fi/',
 'atac_geo.txt':'https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178451&targ=self&form=text&view=full',
 'gwas_endo_directory.html':'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90454001-GCST90455000/GCST90454213/',
 'genomicsem_description.txt':'https://raw.githubusercontent.com/GenomicSEM/GenomicSEM/master/DESCRIPTION',
 }
 def job(kv):
  k,u=kv
  try:get(u,OUT/k)
  except Exception as e:print('ERROR',k,repr(e),flush=True)
 with cf.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(job,jobs.items()))
 p=OUT/'bjc_metadata.json'
 if p.exists():
  d=json.loads(p.read_text());x=d['resultList']['result'][0]
  if x.get('pmcid'):get('https://www.ebi.ac.uk/europepmc/webservices/rest/'+x['pmcid']+'/fullTextXML',OUT/'bjc_fulltext.xml')
def atac():
 d=json.loads(Path('analysis_cache/hca_human_pituitary.json').read_text());files={}
 def walk(z):
  if isinstance(z,dict):
   n=z.get('name','')
   if 'size' in z and 'sha256' in z and ('filtered_peak_bc_matrix' in n or 'singlecell.csv' in n) and not '5391768' in n:files[n]=z
   for v in z.values():walk(v)
  elif isinstance(z,list):
   for v in z:walk(v)
 walk(d);(OUT/'atac_manifest.json').write_text(json.dumps(list(files.values()),indent=2))
 dest=OUT/'atac';dest.mkdir(exist_ok=True)
 def job(z):
  p=dest/z['name']
  try:
   if not p.exists() or p.stat().st_size!=z['size']:
    with requests.get('https://humancellatlas.s3.amazonaws.com/file/'+z['sha256']+'.sha256',stream=True,timeout=(30,120)) as r:
     r.raise_for_status()
     with p.open('wb') as f:
      for b in r.iter_content(1024*1024):f.write(b)
   assert hashlib.sha256(p.read_bytes()).hexdigest()==z['sha256'],p
   print('VERIFIED_ATAC',p.name,p.stat().st_size,flush=True)
  except Exception as e:print('ATAC_ERROR',p.name,repr(e),flush=True)
 with cf.ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(job,files.values()))
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('task',choices=['resources','atac']);a=ap.parse_args();globals()[a.task]()
