"""Public ancestry regions and continental LD reference, with allele/rsID matching."""
from pathlib import Path
import sys,importlib.util,concurrent.futures as cf,pandas as pd,numpy as np,requests,gzip
P=Path('analysis_cache/upgrade_v3');O=P/'ancestry';O.mkdir(exist_ok=True)
spec=importlib.util.spec_from_file_location('sp','scripts/00_sparse_tabix_fetch.py');sp=importlib.util.module_from_spec(spec);sys.modules['sp']=sp;spec.loader.exec_module(sp)
def region(a):
 out=O/(a+'_FSHB_100kb.tsv.gz')
 if out.exists():return
 u=f'https://ftp.ebi.ac.uk/pub/databases/gwas/summary_statistics/GCST90461001-GCST90462000/{a}/harmonised/{a}.h.tsv.gz';ix=sp.TabixIndex(Path('analysis_cache/external_gwas')/(a+'.h.tsv.gz.tbi'))
 header=sp.decompress_complete_bgzf_blocks(sp.fetch_batch(u,[(0,131071)])[0]).decode().splitlines()[0].split('\t')
 ranges=sp.merge_ranges([(b>>16,(e>>16)+65535) for p in range(30104981,30335262,8000) for b,e in ix.chunks('11',p)]);rows=set()
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for data in ex.map(lambda r:sp.fetch_batch(u,[r])[0],ranges):
   for line in sp.decompress_complete_bgzf_blocks(data).decode(errors='replace').splitlines():
    z=line.split('\t')
    if len(z)==len(header) and z[0]=='11' and z[1].isdigit() and 30104981<=int(z[1])<=30335261:rows.add(line)
 with gzip.open(out,'wt') as f:f.write('\t'.join(header)+'\n'+'\n'.join(rows)+'\n')
 print('ANCESTRY_REGION',a,len(rows),flush=True)
def ld():
 import json
 detail=pd.read_csv('analysis_cache/fshb_coloc_details/GCST90454213_gene_100kb_coloc_snps.tsv.gz',sep='\t');posmap={int(z.GENPOS):z.rsid for z in detail.itertuples()}
 target=set(detail.rsid)
 for f in P.glob('bbj_region_*.json'):
  if f.name.endswith('Endometriosis.json') or f.name.endswith('UF.json'):target.update(json.loads(f.read_text())['data']['rsid'])
 u='https://ftp.1000genomes.ebi.ac.uk/vol1/ftp/data_collections/1000G_2504_high_coverage/working/20220422_3202_phased_SNV_INDEL_SV/1kGP_high_coverage_Illumina.chr11.filtered.SNV_INDEL_SV_phased_panel.vcf.gz';ip=Path('analysis_cache/strengthening/ld/chr11.vcf.gz.tbi');ix=sp.TabixIndex(ip)
 header=sp.decompress_complete_bgzf_blocks(sp.fetch_batch(u,[(0,131071)])[0]).decode();h=next(l for l in header.splitlines() if l.startswith('#CHROM')).split('\t');lookup={n:i for i,n in enumerate(h)}
 panel=pd.read_csv('analysis_cache/strengthening/ld/integrated_call_samples_v3.20130502.ALL.panel',sep='\t');panel=panel[panel.super_pop.isin(['EUR','AFR','EAS','SAS'])];samples=panel['sample'].tolist();cols=[lookup[n] for n in samples]
 ranges=sp.merge_ranges([(a>>16,(b>>16)+65535) for pos in range(30090000,30350001,8000) for a,b in ix.chunks('chr11',pos)]);rows={};variants=[]
 def parse(r):
  data=sp.fetch_batch(u,[r])[0];found=[]
  for line in sp.decompress_complete_bgzf_blocks(data).decode(errors='replace').splitlines():
   z=line.split('\t')
   if len(z)<10 or z[0]!='chr11' or not z[1].isdigit() or not 30090000<=int(z[1])<=30350000:continue
   hits={posmap[int(z[1])]} if int(z[1]) in posmap else set()
   if not hits or len(z[3])!=1 or len(z[4])!=1:continue
   gt=[]
   for i in cols:
    gg=z[i].split(':')[0].replace('/','|').split('|');gt.append(sum(map(int,gg)) if len(gg)==2 and all(v in ['0','1'] for v in gg) else np.nan)
   for rs in hits:found.append((rs,gt,dict(rsid=rs,position38=int(z[1]),ref=z[3],alt=z[4])))
  return found
 with cf.ThreadPoolExecutor(max_workers=4) as ex:
  for rr in ex.map(parse,ranges):
   for rs,gt,z in rr:rows[rs]=gt;variants.append(z)
 pd.DataFrame.from_dict(rows,orient='index',columns=samples).to_csv(O/'FSHB_1000G_four_ancestry_genotypes.csv.gz');pd.DataFrame(variants).drop_duplicates('rsid').to_csv(O/'FSHB_1000G_variant_alleles.csv',index=False);panel.to_csv(O/'FSHB_1000G_sample_panel.csv',index=False);print('LD_GENOTYPES',len(rows),len(samples),flush=True)
with cf.ThreadPoolExecutor(max_workers=3) as ex:list(ex.map(region,['GCST90461959','GCST90461960']))
ld()
