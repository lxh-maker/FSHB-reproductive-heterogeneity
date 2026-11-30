from pathlib import Path
import sys
sys.stdout.reconfigure(encoding='utf8')
from html.parser import HTMLParser
import pandas as pd,json

root=Path('analysis_cache/reviewer_revision');root.mkdir(exist_ok=True)
class Parse(HTMLParser):
    def __init__(self):super().__init__();self.links=[];self.data=[]
    def handle_data(self,d):self.data.append(d)
    def handle_starttag(self,t,attrs):
        if t=='a':
            h=dict(attrs).get('href','')
            if 'MOESM' in h or '41591_2025' in h:self.links.append(h)
p=Parse();raw=(root/'outcome_atlas.pdf').read_text(encoding='utf8');p.feed(raw)
(root/'outcome_atlas_source.html').write_text(raw,encoding='utf8')
(root/'outcome_atlas_page.txt').write_text(' '.join(p.data),encoding='utf8')
(root/'outcome_atlas_supplement_links.json').write_text(json.dumps(p.links,indent=2),encoding='utf8')
print('LINKS',p.links)
text=' '.join(p.data)
for token in ['UK Biobank','Estonian','meta-analysis','HUNT','Replication','FinnGen R']:
    start=0
    for _ in range(3):
        i=text.find(token,start)
        if i<0:break
        print(token,text[max(0,i-120):i+450]);start=i+len(token)

files=sorted(Path('analysis_cache/fshb_coloc_details').glob('*_gene_100kb_coloc_snps.tsv.gz'))
targets=pd.read_csv('manuscript/tables/S3_FSHB_all_33_outcomes.csv')
print('S3COLS',targets.columns.tolist())
# Common allele orientation follows the protein ALLELE1 in each supplied regional file.
mat=None;ses=None;names=['FSHB'];a=[]
for f in files:
    acc=f.name.split('_')[0];d=pd.read_csv(f,sep='\t').drop_duplicates('rsid').set_index('rsid')
    d=d[d.index.str.startswith('rs') & (d.ALLELE0.str.len()==1) & (d.ALLELE1.str.len()==1)]
    if mat is None:
        mat=d[['BETA']].rename(columns={'BETA':'FSHB'});ses=d[['SE']].rename(columns={'SE':'FSHB'})
        alleles=d[['ALLELE0','ALLELE1']]
    z=d.join(alleles,rsuffix='_master')
    same=(z.ALLELE0==z.ALLELE0_master)&(z.ALLELE1==z.ALLELE1_master)
    flip=(z.ALLELE1==z.ALLELE0_master)&(z.ALLELE0==z.ALLELE1_master)
    zz=z[same|flip].copy();zz['beta_aligned']=zz.beta_o.where(same,-zz.beta_o)
    mat=mat.join(zz.beta_aligned.rename(acc),how='inner');ses=ses.join(zz.standard_error.rename(acc),how='inner')
mat=mat.dropna();ses=ses.loc[mat.index,mat.columns]
valid=(ses>0).all(axis=1);mat=mat[valid];ses=ses[valid]
mat.to_csv(root/'multitrait_betas.csv');ses.to_csv(root/'multitrait_ses.csv')
alleles.loc[mat.index].to_csv(root/'multitrait_alleles.csv')
print('MULTITRAIT',mat.shape,mat.columns.tolist())
