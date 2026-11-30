from pathlib import Path
import requests,concurrent.futures as cf,argparse,time,hashlib
ap=argparse.ArgumentParser();ap.add_argument('--url',required=True);ap.add_argument('--out',required=True);ap.add_argument('--sha256');a=ap.parse_args();out=Path(a.out);parts=out.parent/(out.name+'_chunks');parts.mkdir(exist_ok=True)
r=requests.get(a.url,headers={'Range':'bytes=0-0'},timeout=45);r.raise_for_status();size=int(r.headers['Content-Range'].split('/')[-1]);step=4*1024*1024
def f(start):
 end=min(size-1,start+step-1);p=parts/f'{start:012d}.part'
 if p.exists() and p.stat().st_size==end-start+1:return
 for i in range(4):
  try:
   r=requests.get(a.url,headers={'Range':f'bytes={start}-{end}'},timeout=80);r.raise_for_status();assert r.status_code==206 and len(r.content)==end-start+1;p.write_bytes(r.content);return
  except Exception:
   if i==3:raise
   time.sleep(1)
with cf.ThreadPoolExecutor(max_workers=5) as ex:
 for i,x in enumerate(ex.map(f,range(0,size,step)),1):
  if i%10==0:print('RANGE',i,'/',(size+step-1)//step,flush=True)
with out.open('wb') as d:
 for s in range(0,size,step):d.write((parts/f'{s:012d}.part').read_bytes())
sha=hashlib.file_digest(out.open('rb'),'sha256').hexdigest();assert not a.sha256 or sha==a.sha256;print('VERIFIED',out.name,size,sha,flush=True)
