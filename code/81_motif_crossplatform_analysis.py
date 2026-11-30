from pathlib import Path
import json,numpy as np,pandas as pd
from scipy.stats import norm
import matplotlib.pyplot as plt
P=Path('analysis_cache/upgrade_v3');O=P/'results';O.mkdir(exist_ok=True)
seq=json.loads((P/'sequence_11_30204700_30205200.json').read_text())['seq'].upper();motifs=['MA1540.1','MA1964.2','MA0795.1','MA1153.2','MA0036.4','MA0037.3'];rng=np.random.default_rng(20261129);tab=[];alpha='ACGT';comp=str.maketrans('ACGT','TGCA')
for mat in motifs:
 d=json.loads((P/('motif_'+mat+'.json')).read_text());pf=np.array([d['pfm'][b] for b in alpha]);pr=(pf+.8)/(pf.sum(axis=0)+3.2);w=np.log2(pr/.25);L=w.shape[1];rnd=rng.integers(0,4,size=(200000,L));null=w[rnd,np.arange(L)].sum(axis=1)
 def best(s,i):
  candidates=[]
  for start in range(i-L+1,i+1):
   v=s[start:start+L]
   for vv,strand in [(v,'+'),(v.translate(comp)[::-1],'-')]:candidates.append((sum(w[alpha.index(c),j] for j,c in enumerate(vv)),start,strand,vv))
  return max(candidates)
 for rs,pos,ref,alt in [('rs11031005',30204809,'T','C'),('rs11031006',30204981,'G','A')]:
  i=pos-30204700;assert seq[i]==ref;b=best(seq,i);a=best(seq[:i]+alt+seq[i+1:],i)
  tab.append(dict(rsid=rs,motif=mat,TF=d['name'],motif_species=';'.join(s['name'] for s in d['species']),GRCh38=pos,ref=ref,alt=alt,reference_best_score_bits=b[0],alternate_best_score_bits=a[0],delta_bits=a[0]-b[0],reference_site=30204700+b[1],alternate_site=30204700+a[1],reference_strand=b[2],alternate_strand=a[2],reference_word=b[3],alternate_word=a[3],reference_single_site_background_tail=(1+(null>=b[0]).sum())/(len(null)+1),alternate_single_site_background_tail=(1+(null>=a[0]).sum())/(len(null)+1),interpretation='sequence prediction; tails uncorrected for scanning; not allele-specific chromatin or TF occupancy'))
pd.DataFrame(tab).to_csv(O/'FSHB_motif_allele_predictions.csv',index=False)
# Published cross-platform evidence, distinct measurements, no beta pooling.
rows=[('UKB-PPP','Olink','FSHB',34557,5.9e-91,'A','G','published Supplementary Table 5',None,None),('KARMA','Olink','FSHB',598,5.2e-5,'not in source table','not in source table','published Supplementary Table 5',None,None),('deCODE','SomaScan','FSHB',35559,.73,'not in source table','not in source table','published Supplementary Table 5',None,None),('Fenland','SomaScan','FSHB',10708,.75,'not in source table','not in source table','published Supplementary Table 5',None,None),('Fenland','SomaScan','FSH complex',10708,6.8e-31,'not in source table','not in source table','published Supplementary Table 5',None,None),('INTERVAL','SomaScan','FSH complex',3301,5.2e-6,'not in source table','not in source table','published Supplementary Table 5',None,None),('KORA','SomaScan','FSH complex',1000,1.4e-8,'not in source table','not in source table','published Supplementary Table 5',None,None)]
z=pd.DataFrame(rows,columns=['cohort','platform','measurement','N_cohort','p_pqtl','effect_allele','other_allele','evidence_source','beta','se']);z['variant']='rs11031006 (or high-LD proxy where source permits)';z['source_DOI']='10.1038/s41416-025-03143-w';z['note']='Cohort N is published cohort size, not necessarily assay-specific N; pQTL beta and orientation unavailable unless independently extracted; no cross-assay beta pooling';z.to_csv(O/'cross_platform_published_evidence.csv',index=False)
fig,ax=plt.subplots(figsize=(8,4),constrained_layout=True);yy=np.arange(len(z));ax.scatter(-np.log10(z.p_pqtl),yy,c=np.where(z.measurement=='FSH complex','#009E73',np.where(z.platform=='Olink','#D55E00','#0072B2')),s=55);ax.set_yticks(yy,z.cohort+' | '+z.platform+' | '+z.measurement);ax.axvline(-np.log10(5e-8),color='gray',ls='--');ax.set_xlabel('-log10(pQTL P), published evidence');ax.invert_yaxis()
for e in ['png','pdf','svg']:fig.savefig(O/('cross_platform.'+e),dpi=400)
print(pd.DataFrame(tab)[['rsid','TF','motif_species','delta_bits']].to_string(index=False))
