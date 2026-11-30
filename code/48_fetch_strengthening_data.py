"""Fetch public human pituitary counts and complete sparse hormone GWAS rows."""
from pathlib import Path
import argparse, concurrent.futures as cf, gzip, hashlib, importlib.util, json, subprocess
import pandas as pd

ROOT = Path('analysis_cache')
OUT = ROOT / 'strengthening'
OUT.mkdir(exist_ok=True)
spec = importlib.util.spec_from_file_location('sparse_reader', 'scripts/00_sparse_tabix_fetch.py')
import sys
sparse_reader = importlib.util.module_from_spec(spec)
sys.modules[spec.name] = sparse_reader
spec.loader.exec_module(sparse_reader)

def fetch_rows(accession, targets, index, output):
    if output.exists():
        return pd.read_csv(output)
    n = int(accession[4:]); lo = (n-1)//1000*1000+1
    url = f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST{lo:08d}-GCST{lo+999:08d}/{accession}/harmonised/{accession}.h.tsv.gz'
    ix = sparse_reader.TabixIndex(index)
    wanted = {(str(z.chromosome),int(z.base_pair_location)):z.rsid for z in targets.itertuples()}
    ranges = sparse_reader.merge_ranges([(a>>16,(b>>16)+65535) for (c,p) in wanted for a,b in ix.chunks(c,p)])
    result = {}
    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        fs = [ex.submit(sparse_reader.fetch_batch,url,[r]) for r in ranges]
        for i,f in enumerate(cf.as_completed(fs),1):
            for data in f.result():
                for line in sparse_reader.decompress_complete_bgzf_blocks(data).decode(errors='replace').splitlines():
                    cols = line.split('\t')
                    if len(cols)<15 or not cols[1].isdigit(): continue
                    key=(cols[0],int(cols[1]))
                    if key in wanted and wanted[key] in cols[8:10]: result[cols[8]]=cols[:15]
            if i%10==0 or i==len(fs): print(accession, i,'/',len(fs),'ranges',len(result),'matches',flush=True)
    frame = pd.DataFrame(list(result.values()),columns=sparse_reader.GWAS_COLUMNS)
    frame.to_csv(output,index=False)
    return frame

def hormones():
    payload=json.loads((ROOT/'gwas_v2_GCST90483486.json').read_text())
    rows=[]
    for z in payload.get('_embedded',{}).get('associations',[]):
        if not z.get('locations') or not z.get('snp_allele'): continue
        c,p=z['locations'][0].split(':')
        if c not in map(str,range(1,23)): continue
        rows.append(dict(chromosome=c,base_pair_location=int(p),rsid=z['snp_allele'][0]['rs_id']))
    rows.append(dict(chromosome='11',base_pair_location=30204981,rsid='rs11031006'))
    target=pd.DataFrame(rows).drop_duplicates('rsid')
    t=fetch_rows('GCST90483486',target,ROOT/'hormone_indexes/GCST90483486.h.tsv.gz.tbi',OUT/'testosterone_all_candidates.csv')
    t['p_value']=pd.to_numeric(t.p_value,errors='coerce')
    t=t[t.p_value<=5e-8]
    t=t[~((t.chromosome.astype(str)=='11') & pd.to_numeric(t.base_pair_location).between(29204981,31204981))]
    target=t[['chromosome','base_pair_location','rsid']]
    for a in ['GCST90454204','GCST90454213','GCST90454215','GCST90454221']:
        fetch_rows(a,target,ROOT/f'outcome_indexes/{a}.h.tsv.gz.tbi',OUT/f'testosterone_{a}.csv')

def pituitary():
    meta=json.loads((ROOT/'hca_human_pituitary.json').read_text())
    found={}
    def walk(x):
        if isinstance(x,dict):
            if str(x.get('name','')).endswith('filtered_feature_bc_matrix.h5.gz') and x['name'].startswith(tuple(f'GSM{i}' for i in range(5391769,5391775))): found[x['name']]=x
            for v in x.values(): walk(v)
        elif isinstance(x,list):
            for v in x: walk(v)
    walk(meta)
    (OUT/'human_pituitary_manifest.json').write_text(json.dumps(list(found.values()),indent=2))
    dest=OUT/'human_pituitary'; dest.mkdir(exist_ok=True)
    def get(z):
        p=dest/z['name']; url='https://humancellatlas.s3.amazonaws.com/file/'+z['sha256']+'.sha256'
        if not p.exists() or p.stat().st_size!=z['size']:
            subprocess.run(['curl.exe','-L','--fail','--retry','3','--max-time','600',url,'--output',str(p)],check=True,stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL)
        if hashlib.sha256(p.read_bytes()).hexdigest()!=z['sha256']: raise ValueError('Checksum mismatch '+str(p))
        h5=p.with_suffix('')
        if not h5.exists():
            with gzip.open(p,'rb') as src,h5.open('wb') as dst:
                import shutil
                shutil.copyfileobj(src,dst)
        print('VERIFIED',p.name,flush=True)
    with cf.ThreadPoolExecutor(max_workers=6) as ex:
        list(ex.map(get,found.values()))

ap=argparse.ArgumentParser(); ap.add_argument('task',choices=['hormones','pituitary']); args=ap.parse_args()
{'hormones':hormones,'pituitary':pituitary}[args.task]()
