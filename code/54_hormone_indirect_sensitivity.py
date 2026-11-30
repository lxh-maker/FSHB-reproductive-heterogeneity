"""Exploratory product-of-coefficients sensitivity without mediated fractions."""
from pathlib import Path
import numpy as np,pandas as pd
from scipy.stats import norm
root=Path('analysis_cache/strengthening');out=root/'results'
a=pd.read_csv('analysis_cache/results/fshb_hormone_mediation_stage1.csv')
b=pd.read_csv(out/'hormone_ld_mr_results.csv')
d=b.merge(a[['hormone','fshb_to_hormone_beta','fshb_to_hormone_se']],on='hormone')
records=[]
for row in d.itertuples():
    for rho in [-.5,0,.5]:
        aa=row.fshb_to_hormone_beta; sa=row.fshb_to_hormone_se; bb=row.beta; sb=row.se
        effect=aa*bb
        se=np.sqrt(bb**2*sa**2+aa**2*sb**2+2*aa*bb*rho*sa*sb)
        records.append(dict(hormone=row.hormone,outcome=row.outcome,nsnp=row.nsnp,rho=rho,
            indirect_coefficient=effect,se=se,lower=effect-1.96*se,upper=effect+1.96*se,p=2*norm.sf(abs(effect/se)),
            interpretation='Exploratory endocrine pathway product; mediation not identified'))
z=pd.DataFrame(records)
for rho,ss in z.groupby('rho'):
    idx=np.argsort(ss.p.to_numpy());p=ss.p.to_numpy()[idx];q=np.minimum.accumulate((p*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    z.loc[ss.index[idx],'fdr_within_rho']=q
z.to_csv(out/'hormone_indirect_covariance_sensitivity.csv',index=False)
print(z[z.rho==0][['hormone','outcome','indirect_coefficient','p','fdr_within_rho']].to_string(index=False))
