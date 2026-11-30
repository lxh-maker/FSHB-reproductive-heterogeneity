"""Resume public, genome-wide GWAS inputs required by multivariate LDSC."""
from pathlib import Path
import concurrent.futures as cf,subprocess,argparse,sys,json,requests,time
sys.stdout.reconfigure(encoding='utf8')
ap=argparse.ArgumentParser();ap.add_argument('--out',required=True);a=ap.parse_args()
out=Path(a.out);out.mkdir(parents=True,exist_ok=True)
accessions=['GCST90454204','GCST90454205','GCST90454213','GCST90454214','GCST90454215','GCST90454219','GCST90454220','GCST90454221']
def job(acc):
 url=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90454001-GCST90455000/{acc}/{acc}.tsv.gz'
 p=out/(acc+'.tsv.gz'); marker=p.with_suffix('.verified')
 if marker.exists() and p.exists():print('EXISTS',acc,flush=True);return
 probe=requests.get(url,headers={'Range':'bytes=0-0'},timeout=45);probe.raise_for_status()
 size=int(probe.headers['Content-Range'].split('/')[-1]);parts=out/(acc+'_parts');parts.mkdir(exist_ok=True)
 step=4*1024*1024
 def chunk(start):
  end=min(size-1,start+step-1);dest=parts/f'{start:012d}.part'
  if dest.exists() and dest.stat().st_size==end-start+1:return
  for attempt in range(4):
   try:
    r=requests.get(url,headers={'Range':f'bytes={start}-{end}'},timeout=90);r.raise_for_status()
    assert r.status_code==206 and len(r.content)==end-start+1,(r.status_code,len(r.content),end-start+1)
    dest.write_bytes(r.content);return
   except Exception:
    if attempt==3:raise
    time.sleep(2)
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  fs=[ex.submit(chunk,start) for start in range(0,size,step)]
  for i,f in enumerate(cf.as_completed(fs),1):
   f.result()
   if i%20==0 or i==len(fs):print('CHUNKS',acc,i,'/',len(fs),flush=True)
 with p.open('wb') as dst:
  for start in range(0,size,step):dst.write((parts/f'{start:012d}.part').read_bytes())
 import gzip,hashlib
 n=0
 with gzip.open(p,'rb') as f:
  while b:=f.read(8*1024*1024):n+=len(b)
 marker.write_text(json.dumps({'url':url,'bytes':p.stat().st_size,'uncompressed_bytes':n,'sha256':hashlib.file_digest(p.open('rb'),'sha256').hexdigest()}))
 print('VERIFIED_GWAS',acc,p.stat().st_size,n,flush=True)
with cf.ThreadPoolExecutor(max_workers=4) as ex:list(ex.map(job,accessions))
