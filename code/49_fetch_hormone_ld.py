"""Build an ancestry-specific genotype reference for candidate hormone instruments."""
from pathlib import Path
import concurrent.futures as cf
import importlib.util, sys, subprocess
import pandas as pd
import numpy as np

spec=importlib.util.spec_from_file_location('sparse_reader','scripts/00_sparse_tabix_fetch.py')
s=importlib.util.module_from_spec(spec); sys.modules[spec.name]=s; spec.loader.exec_module(s)
root=Path('analysis_cache/strengthening'); dest=root/'ld'; dest.mkdir(exist_ok=True)
old=pd.read_csv('analysis_cache/results/hormone_mr_instruments.csv')
t=pd.read_csv(root/'testosterone_all_candidates.csv')
t=t.assign(hormone='Testosterone').rename(columns={'beta':'beta_hormone','standard_error':'se_hormone','p_value':'p_hormone'})
cols=['hormone','rsid','chromosome','base_pair_location','effect_allele','other_allele','beta_hormone','se_hormone','p_hormone']
instruments=pd.concat([old[cols],t[cols]],ignore_index=True)
instruments['chromosome']=instruments.chromosome.astype(str)
instruments=instruments[instruments.p_hormone<=5e-8]
instruments=instruments[~((instruments.chromosome=='11') & instruments.base_pair_location.between(29204981,31204981))]
instruments=instruments[(instruments.beta_hormone/instruments.se_hormone)**2>=10]
instruments.to_csv(root/'all_hormone_candidates.csv',index=False)
targets=instruments.drop_duplicates('rsid')
panel_path=dest/'integrated_call_samples_v3.20130502.ALL.panel'
if not panel_path.exists():
    panel_path=Path('C:/tmp/codex_ld/integrated_call_samples_v3.20130502.ALL.panel')
panel=pd.read_csv(panel_path,sep='\t')
eur=panel.loc[panel.super_pop=='EUR','sample'].tolist()
assert len(eur)==503
base='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/'

def chromosome(item):
    chrom,group=item
    out=dest/f'chr{chrom}_genotypes.csv.gz'
    if out.exists(): return pd.read_csv(out,index_col=0)
    url=base+f'1kGP_high_coverage_Illumina.chr{chrom}.filtered.SNV_INDEL_SV_phased_panel.vcf.gz'
    ixpath=dest/f'chr{chrom}.vcf.gz.tbi'
    if not ixpath.exists():
        subprocess.run(['curl.exe','-L','--fail','--retry','2','--max-time','120',url+'.tbi','--output',str(ixpath)],stdout=subprocess.DEVNULL,stderr=subprocess.DEVNULL,check=True)
    ix=s.TabixIndex(ixpath)
    header=s.decompress_complete_bgzf_blocks(s.fetch_batch(url,[(0,131071)])[0]).decode()
    h=next(x for x in header.splitlines() if x.startswith('#CHROM')).split('\t')
    lookup={name:i for i,name in enumerate(h)}; sample_i=[lookup[e] for e in eur]
    wanted={int(z.base_pair_location):z for z in group.itertuples()}
    ranges=s.merge_ranges([(a>>16,(b>>16)+65535) for p in wanted for a,b in ix.chunks('chr'+chrom,p)])
    rows={}
    with cf.ThreadPoolExecutor(max_workers=3) as ex:
        for payload in ex.map(lambda r:s.fetch_batch(url,[r])[0],ranges):
            for line in s.decompress_complete_bgzf_blocks(payload).decode().splitlines():
                f=line.split('\t')
                if len(f)<10 or not f[1].isdigit() or int(f[1]) not in wanted: continue
                z=wanted[int(f[1])]
                if {f[3],f[4]}!={z.effect_allele,z.other_allele}:continue
                idx=f[8].split(':').index('GT')
                gt=[f[i].split(':')[idx].replace('|','/') for i in sample_i]
                counts=np.array([sum(int(a) for a in g.split('/')) if '.' not in g else np.nan for g in gt],float)
                if z.effect_allele==f[3]:counts=2-counts
                if np.isfinite(counts).mean()<.95 or np.nanstd(counts)==0:continue
                rows[z.rsid]=counts
    frame=pd.DataFrame.from_dict(rows,orient='index',columns=eur)
    frame.to_csv(out,compression='gzip')
    print('LD chromosome',chrom,'matched',len(frame),'/',len(group),flush=True)
    return frame

with cf.ThreadPoolExecutor(max_workers=4) as ex:
    frames=list(ex.map(chromosome,targets.groupby('chromosome')))
g=pd.concat(frames)
g.to_csv(dest/'hormone_EUR503_genotypes.csv.gz',compression='gzip')
audit=targets[['rsid','chromosome','base_pair_location']].copy(); audit['reference_available']=audit.rsid.isin(g.index)
audit.to_csv(dest/'reference_coverage.csv',index=False)
print('REFERENCE_TOTAL',len(g),'/',len(targets),flush=True)
