from pathlib import Path
import requests,hashlib,json,time,tarfile
O=Path('analysis_cache/independent_direction');O.mkdir(exist_ok=True)
url='https://www.repository.cam.ac.uk/bitstreams/41a557b6-b852-410f-a70c-897ff3796b58/download'
target=O/'PCOS_summary_data_24012019.tar.gz'
if not target.exists():
 r=requests.get(url,stream=True,timeout=(20,45));r.raise_for_status()
 tmp=target.with_suffix('.part');n=0;last=time.monotonic()
 with tmp.open('wb') as f:
  for b in r.iter_content(1024*1024):
   f.write(b);n+=len(b)
   if time.monotonic()-last>15:print('PCOS_DOWNLOAD_BYTES',n,flush=True);last=time.monotonic()
 tmp.replace(target)
with tarfile.open(target,'r:gz') as z:
 rows=[dict(name=x.name,size=x.size) for x in z.getmembers()];print(json.dumps(rows),flush=True)
 (O/'Cambridge_archive_inventory.json').write_text(json.dumps(rows,indent=2))
 for m in z.getmembers():
  if not m.isfile():continue
  if 'readme' in m.name.lower():
   data=z.extractfile(m).read();(O/Path(m.name).name).write_bytes(data);print(data.decode('utf8',errors='replace'),flush=True)
(O/'Cambridge_download_provenance.json').write_text(json.dumps({'url':url,'dataset_DOI':'10.17863/CAM.36024','filename':target.name,'bytes':target.stat().st_size,'sha256':hashlib.sha256(target.read_bytes()).hexdigest(),'source':'Original Cambridge repository. Full data exclude 23andMe; top-10000 file includes 23andMe. Sample sizes must be read separately.'},indent=2))
