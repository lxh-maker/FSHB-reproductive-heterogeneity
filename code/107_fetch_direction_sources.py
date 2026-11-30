from pathlib import Path
import requests,json,concurrent.futures
O=Path('analysis_cache/independent_direction');O.mkdir(exist_ok=True)
urls={
 'Day2015_original.pdf':'https://www.erasmusmc-verloskunde.nl/uploads/artikelen/PP_art_9_Day.pdf',
 'Day2015_fulltext.xml':'https://www.ebi.ac.uk/europepmc/webservices/rest/PMC4598835/fullTextXML',
 'Day2018_original.html':'https://journals.plos.org/plosgenetics/article?id=10.1371/journal.pgen.1007813',
 'PCOS2025_OMIX.html':'https://ngdc.cncb.ac.cn/omix/release/OMIX010148',
 'PCOS2025_original.html':'https://www.nature.com/articles/s41588-025-02393-x'}
def one(item):
 name,url=item
 if (O/name).exists():return {'file':name,'cached':True}
 try:
  r=requests.get(url,timeout=(15,35));r.raise_for_status();(O/name).write_bytes(r.content);return {'file':name,'url':r.url,'bytes':len(r.content),'status':r.status_code}
 except Exception as e:return {'file':name,'url':url,'error':str(e)[:300]}
with concurrent.futures.ThreadPoolExecutor(max_workers=4) as ex:res=list(ex.map(one,urls.items()))
(O/'source_fetch_results.json').write_text(json.dumps(res,indent=2));print(json.dumps(res,ensure_ascii=False))
