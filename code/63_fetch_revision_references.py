"""Archive primary publication metadata and full text for the targeted revision."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import requests,json,sys
sys.stdout.reconfigure(encoding='utf8')
root=Path('analysis_cache/literature_revision');root.mkdir(exist_ok=True)
queries={
 'cycle':'DOI:10.1038/s41591-026-04326-5',
 'endometriosis_proteomic':'PMCID:PMC13246116',
 'pituitary_zhang':'EXT_ID:35263594 AND SRC:MED',
 'pituitary_yan':'EXT_ID:38167466 AND SRC:MED',
 'pituitary_asuzu':'EXT_ID:36001971 AND SRC:MED',
 'fibroid':'EXT_ID:40050615 AND SRC:MED',
 'lemur':'DOI:10.1038/s41586-025-09113-9',
 'infertility':'DOI:10.1038/s41588-025-02156-8'}
def fetch(item):
 key,q=item;p=root/(key+'_metadata.json')
 if p.exists():d=json.loads(p.read_text(encoding='utf8'))
 else:
  r=requests.get('https://www.ebi.ac.uk/europepmc/webservices/rest/search',params={'query':q,'format':'json','resultType':'core'},timeout=35);r.raise_for_status();d=r.json();p.write_text(json.dumps(d,ensure_ascii=False,indent=2),encoding='utf8')
 results=d['resultList']['result'];assert results,(key,'No metadata')
 x=results[0]
 print(key,json.dumps({k:x.get(k) for k in ['id','pmcid','doi','title','authorString','journalInfo','pageInfo']},ensure_ascii=False),flush=True)
 if key in ['cycle','endometriosis_proteomic'] and x.get('pmcid'):
  pp=root/(key+'_fulltext.xml')
  if not pp.exists():
   try:
    rr=requests.get(f'https://www.ebi.ac.uk/europepmc/webservices/rest/{x["pmcid"]}/fullTextXML',timeout=35);rr.raise_for_status();pp.write_bytes(rr.content)
   except requests.RequestException as e:print('FULLTEXT_UNAVAILABLE',key,type(e).__name__,flush=True)
 return key
with ThreadPoolExecutor(max_workers=4) as ex:
 for x in ex.map(fetch,queries.items()):pass
