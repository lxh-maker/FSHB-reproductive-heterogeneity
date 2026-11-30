from pathlib import Path
import importlib.util,sys,concurrent.futures as cf,pandas as pd,requests,json
sys.stdout.reconfigure(encoding='utf8');out=Path('analysis_cache/upgrade_v3');out.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('sp','scripts/00_sparse_tabix_fetch.py');sp=importlib.util.module_from_spec(spec);sys.modules['sp']=sp;spec.loader.exec_module(sp)
def fetch(acc):
 p=out/('mvmr_'+acc+'.csv')
 if p.exists():return
 t=pd.read_csv('analysis_cache/strengthening/all_hormone_candidates.csv');t=t[t.hormone.isin(['FSH','LH','Testosterone'])].drop_duplicates('rsid')
 ix=sp.TabixIndex(Path('analysis_cache/hormone_indexes')/(acc+'.h.tsv.gz.tbi'))
 wanted={(str(z.chromosome),int(z.base_pair_location)):z.rsid for z in t.itertuples()}
 ranges=sp.merge_ranges([(a>>16,(b>>16)+65535) for (c,p) in wanted for a,b in ix.chunks(c,p)])
 url=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90483001-GCST90484000/{acc}/harmonised/{acc}.h.tsv.gz';result={}
 with cf.ThreadPoolExecutor(max_workers=6) as ex:
  fs=[ex.submit(sp.fetch_batch,url,[r]) for r in ranges]
  for i,f in enumerate(cf.as_completed(fs),1):
   for data in f.result():
    for line in sp.decompress_complete_bgzf_blocks(data).decode(errors='replace').splitlines():
     cols=line.split('\t')
     if len(cols)<15 or not cols[1].isdigit():continue
     key=(cols[0],int(cols[1]))
     if key in wanted and wanted[key] in cols[8:10]:result[cols[8]]=cols[:15]
   if i%20==0 or i==len(fs):print(acc,i,len(fs),len(result),flush=True)
 pd.DataFrame(list(result.values()),columns=sp.GWAS_COLUMNS).to_csv(p,index=False)
def regulatory():
 genes=['FSHB','LHB','CGA','GNRHR','NR5A1','POU1F1','PROP1','GH1','PRL','TSHB','POMC','TBX19','SOX2','S100B','SOX10','PECAM1','PTPRC','COL1A1','PDGFRB','FSHR','GATA2','GATA3','SMAD2','SMAD3','SMAD4']
 def get(g):
  p=out/('gene_'+g+'.json')
  if not p.exists():
   r=requests.get('https://rest.ensembl.org/lookup/symbol/homo_sapiens/'+g,params={'content-type':'application/json'},timeout=45);r.raise_for_status();p.write_text(json.dumps(r.json()))
  print('GENE',g,flush=True)
 with cf.ThreadPoolExecutor(max_workers=5) as ex:list(ex.map(get,genes))
if __name__=='__main__':
 if len(sys.argv)>1 and sys.argv[1]=='regulatory':regulatory()
 else:
  with cf.ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(fetch,['GCST90483475','GCST90483478','GCST90483486']))
