"""Main manuscript figures from audited tables; Okabe–Ito colors and vector copies."""
from pathlib import Path
import textwrap,json,shutil
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import FixedLocator,FuncFormatter,NullLocator
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

out=Path('manuscript/figures');out.mkdir(exist_ok=True)
rev=Path('analysis_cache/reviewer_revision')
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
blue='#0072B2';orange='#D55E00';green='#009E73';gray='#666666'
def save(fig,name):
    for ext in ['png','pdf','svg']:fig.savefig(out/f'{name}.{ext}',dpi=600 if ext=='png' else None,bbox_inches='tight',facecolor='white')
    plt.close(fig)
def short(x):
    return str(x).replace('Ovarian cyst including follicular corpus luteum and other cysts','Ovarian cyst').replace('Amenorrhea including primary secondary and unspecified','Amenorrhea').replace('Oligomenorrhea including primary secondary and unspecified','Oligomenorrhea').replace('Excessive frequent and irregular menstruation','Menstrual bleeding abnormalities').replace('Polycystic ovarian syndrome','PMOS (historical PCOS)').replace('Leiomyoma of uterus','Uterine leiomyoma').replace('Liver disorders in pregnancy childbirth and puerperium','Liver disorders in pregnancy').replace('Diabetes mellitus arising in pregnancy','Gestational diabetes').replace('Dysplasia of cervix uteri','Cervical dysplasia').replace('Polyp of female genital tract','Genital tract polyps')

coverage=pd.read_csv('manuscript/tables/S1_outcomes_and_coverage.csv')
sig=pd.read_csv('manuscript/tables/S2_global_fdr_associations.csv')
allf=pd.read_csv('manuscript/tables/S3_FSHB_all_33_outcomes.csv')
fig,ax=plt.subplots(1,2,figsize=(7.2,3.8),layout='constrained')
ax[0].barh(['Source diagnoses','Included outcomes','Outcomes with\ndiscoveries'],[42,33,16],color=[gray,blue,green]);ax[0].invert_yaxis();ax[0].set_xlim(0,48);ax[0].set_xlabel('Number of diagnoses');ax[0].tick_params(labelsize=11)
for i,n in enumerate([42,33,16]):ax[0].text(n+.7,i,str(n),va='center')
ax[0].set_title('A  Outcome coverage',loc='left')
z=sig.groupby('target_symbol').size().sort_values(ascending=False)
ax[1].barh(['FSHB','RSPO3','TFPI','FGF5','Other 18\nproteins'],[8,4,3,2,18],color=[orange,blue,blue,blue,gray]);ax[1].invert_yaxis();ax[1].set_xlabel('Significant pairs');ax[1].set_title('B  35 global-FDR pairs',loc='left');ax[1].tick_params(labelsize=11)
fig.suptitle('1,624 protein targets; 53,498 tests across 33 outcomes',fontsize=11)
save(fig,'Figure1_screen_coverage')

fig,ax=plt.subplots(2,1,figsize=(8.5,8.5),layout='constrained',gridspec_kw={'height_ratios':[1.5,1]})
ss=sig.copy();ss['outcome']=ss.outcome_trait.map(short)
proteins=sig.target_symbol.drop_duplicates().tolist();diseases=ss.outcome.drop_duplicates().tolist()
xx={v:i for i,v in enumerate(proteins)};yy={v:i for i,v in enumerate(diseases)}
ax[0].scatter(ss.target_symbol.map(xx),ss.outcome.map(yy),s=15+8*np.minimum(-np.log10(ss.mr_fdr_global),10),c=np.where(ss.mr_or>1,orange,blue),edgecolors='black',linewidths=.3)
ax[0].set_xticks(range(len(proteins)),proteins,rotation=90,fontsize=9);ax[0].set_yticks(range(len(diseases)),[textwrap.fill(v,29) for v in diseases],fontsize=9);ax[0].invert_yaxis();ax[0].set_title('A  Global-FDR discoveries',loc='left')
f=allf[allf.mr_fdr_global<.05].sort_values('mr_or');y=np.arange(len(f));colors=np.where(f.mr_fdr_global<.05,orange,gray)
for i,r in enumerate(f.itertuples()):ax[1].plot([r.mr_or_lower,r.mr_or_upper],[i,i],color=colors[i],lw=1)
ax[1].scatter(f.mr_or,y,c=colors,s=18);ax[1].set_xscale('log');ax[1].axvline(1,color=gray,ls='--',lw=.8);ax[1].set_yticks(y,[textwrap.fill(short(v),34) for v in f.outcome_trait],fontsize=10);ax[1].set_xlabel('FSHB-oriented locus ratio OR (95% CI)');ax[1].set_title('B  Eight FSHB discoveries; all 33 estimates in Table S3',loc='left',fontsize=10)
ax[1].xaxis.set_major_locator(FixedLocator([.25,.5,1,2,4]));ax[1].xaxis.set_major_formatter(FuncFormatter(lambda v,p:f'{v:g}'));ax[1].xaxis.set_minor_locator(NullLocator())
save(fig,'Figure2_discovery_and_direction')

rr=pd.read_csv(rev/'ld_regularization_summary.csv');pp=pd.read_csv(rev/'ld_regularization_pips.csv.gz')
fig,ax=plt.subplots(2,1,figsize=(7.5,7),layout='constrained')
names=['Uterine leiomyoma','Endometriosis','Ovarian cyst','Menstrual bleeding abnormalities']
ranges=rr.groupby('trait').pp_h4_strict.agg(['min','max','mean']).reindex(names)
ax[0].errorbar(range(4),ranges['mean'],yerr=np.vstack([ranges['mean']-ranges['min'],ranges['max']-ranges['mean']]),fmt='o',color=blue,capsize=4,label='Range over five LD repairs')
for i,row in enumerate(ranges.itertuples()):ax[0].text(i,.28,f'{row.min:.6f}\nto {row.max:.6f}',ha='center',va='top',fontsize=9)
ax[0].set_xticks(range(4),['Leiomyoma','Endometriosis','Ovarian cyst','Menstrual\nbleeding']);ax[0].set_xlim(-.4,3.4);ax[0].set_ylim(0,1.03);ax[0].axhline(.8,color=gray,ls='--');ax[0].set_ylabel('Strict multi-signal PP.H4');ax[0].legend(fontsize=9,loc='lower left');ax[0].set_title('A  LD sensitivity: explicit minimum–maximum',loc='left')
z=pp[(pp.accession=='GCST90454213') & (pp.component=='protein') & pp.rsid.isin(['rs11031005','rs11031006'])]
for i,(rs,g) in enumerate(z.groupby('rsid')):
    ax[1].scatter(np.arange(len(g))+.08*i,g.pip,label=rs,s=35)
ax[1].set_xticks(range(5),['Minimum\nridge','Ridge\n0.025','Ridge\n0.05','Ridge\n0.10','nearPD']);ax[1].set_ylabel('Protein posterior inclusion probability');ax[1].set_ylim(0,1);ax[1].legend(fontsize=9);ax[1].set_title('B  Both protein credible variants retained',loc='left')
save(fig,'Figure3_regional_sensitivity')

protein=pd.read_csv('analysis_cache/results/fshb_ukb_ppp_independent_replication.csv').query("rsid=='rs11031006'").iloc[0]
fg=pd.read_csv('analysis_cache/project/data/results/finngen_r12_fshb_sentinel_replication.csv')
anc=pd.read_csv('analysis_cache/results/fshb_cross_ancestry_fibroid_validation.csv')
fig,ax=plt.subplots(3,1,figsize=(7.5,8.5),layout='constrained')
for i,(b,se) in enumerate([(protein.discovery_beta,protein.discovery_se),(protein.replication_beta,protein.replication_se)]):ax[0].errorbar(b,i,xerr=1.96*se,fmt='o',color=blue,capsize=3)
ax[0].set_yticks([0,1],['UKB PPP discovery','Nonoverlapping replication']);ax[0].axvline(0,color=gray,ls='--');ax[0].set_xlabel('Olink FSHB beta per rs11031006-A');ax[0].set_title('A  Independent participants, same biobank and assay',loc='left',fontsize=10)
for i,r in enumerate(fg.itertuples()):ax[1].errorbar(r.beta_log_odds_per_alt,i,xerr=1.96*r.se,fmt='o',color=blue,capsize=3)
ax[1].set_yticks(range(len(fg)),[textwrap.fill(short(x),26) for x in fg.trait]);ax[1].axvline(0,color=gray,ls='--');ax[1].set_xlabel('Disease log odds per rs11031006-A');ax[1].set_title('B  FinnGen R12: partially overlapping later-release comparison',loc='left',fontsize=10)
for i,r in enumerate(anc.itertuples()):ax[2].errorbar(r.outcome_beta,i,xerr=1.96*r.outcome_se,fmt='o',color=orange,capsize=3)
ax[2].set_yticks(range(len(anc)),['Asian fibroid GWAS','African fibroid GWAS']);ax[2].axvline(0,color=gray,ls='--');ax[2].set_xlabel('Fibroid log odds per rs11031006-A');ax[2].set_title('C  Cross-ancestry outcome lookup',loc='left',fontsize=10)
save(fig,'Figure4_replication_designs')

don=pd.read_csv('analysis_cache/strengthening/results/single_cell_donor_contrasts.csv')
fig,ax=plt.subplots(3,1,figsize=(7,8.5),layout='constrained')
for a,(name,genes) in zip(ax,[('Human pituitary',['FSHB','LHB','CGA','GNRHR','NR5A1']),('Human ovary',['FSHR','CYP19A1','INHA','LHCGR']),('Independent human ovary',['FSHR','CYP19A1','INHA','LHCGR'])]):
    for i,gene in enumerate(genes):
        z=don[(don.dataset==name)&(don.gene==gene)];a.scatter(np.linspace(i-.13,i+.13,len(z)),z.difference,c=[blue if s=='Normal' else orange for s in z.disease_status],s=25);a.plot([i-.2,i+.2],[z.difference.mean()]*2,color='black')
    a.set_xticks(range(len(genes)),genes);a.axhline(0,color=gray,ls='--');a.set_title(name,loc='left');a.set_ylabel('Within-donor expression contrast',fontsize=9);a.text(.99,.96,'Viewer normalized layer' if name=='Human pituitary' else 'log1p(CP10k)',ha='right',va='top',transform=a.transAxes,fontsize=8)
ax[0].legend(handles=[Line2D([0],[0],marker='o',ls='',color=blue,label='Normal'),Line2D([0],[0],marker='o',ls='',color=orange,label='Adjacent to disease')],fontsize=8,loc='upper center')
save(fig,'Figure5_human_single_cell')

archive=rev/'previous_figures';archive.mkdir(exist_ok=True)
for ext in ['png','pdf','svg']:
    old=out/f'Figure6_evidence_model.{ext}'
    if old.exists():shutil.move(str(old),str(archive/old.name))
hy=pd.read_csv(rev/'multitrait_hyprcoloc_clusters.csv').query('iteration==1').set_index('config')
scores=pd.read_csv(rev/'hyprcoloc_two_variant_contributions.csv')
configs=['default_independence','prior_c_0.01','prior_c_0.005','threshold_0.9','uniform_priors','overlap_rho_0.2','overlap_rho_0.5']
labels=['Independence, prior 0.02','Sharing prior 0.01','Sharing prior 0.005','Threshold 0.90','Uniform priors','Assumed disease rho 0.20','Assumed disease rho 0.50']
traits=['FSHB','Leiomyoma','PMOS_historical_PCOS','Endometriosis','Genital_prolapse','Ovarian_cyst','Amenorrhea','Oligomenorrhea','Menstrual_bleeding']
matrix=np.zeros((len(configs),len(traits)))
for i,c in enumerate(configs):
    members=str(hy.loc[c,'traits']).split(', ')
    for j,t in enumerate(traits):
        if t in members:matrix[i,j]=1 if hy.loc[c,'posterior_prob']>=.8 else 2
fig=plt.figure(figsize=(8.6,8.0),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1.05])
a=fig.add_subplot(gs[0,:]);b=fig.add_subplot(gs[1,0]);cax=fig.add_subplot(gs[1,1])
a.imshow(matrix,cmap=ListedColormap(['#e6e6e6',blue,orange]),vmin=0,vmax=2,aspect='auto',interpolation='none')
a.set_yticks(range(7),labels,fontsize=9);a.set_xticks(range(9),['FSHB','Leiomyoma','PMOS','Endometriosis','Prolapse','Ovarian\ncyst','Amenorrhea','Oligomenorrhea','Menstrual\nbleeding'],rotation=35,ha='right',fontsize=9)
a.set_title('A  Membership of the first returned cluster',loc='left',fontsize=11,pad=34)
a.legend(handles=[Patch(facecolor=blue,label='In cluster, PP >=0.80'),Patch(facecolor=orange,label='In cluster, PP <0.80'),Patch(facecolor='#e6e6e6',label='Not retained')],fontsize=8,ncol=3,loc='lower center',bbox_to_anchor=(.5,1.0),frameon=False)
a.set_xticks(np.arange(-.5,9,1),minor=True);a.set_yticks(np.arange(-.5,7,1),minor=True);a.grid(which='minor',color='white',linewidth=.7);a.tick_params(which='minor',bottom=False,left=False)
posterior=hy.loc[configs,'posterior_prob'].to_numpy();b.barh(range(7),posterior,color=np.where(posterior>=.8,blue,orange));b.invert_yaxis();b.set_yticks(range(7),['Prior 0.02','Prior 0.01','Prior 0.005','Threshold 0.90','Uniform','rho 0.20*','rho 0.50*'],fontsize=9);b.set_xlim(0,1.14);b.axvline(.8,color=gray,ls='--',lw=1)
for i,p in enumerate(posterior):b.text(p+.015,i,f'{p:.4f}',va='center',fontsize=9)
b.set_xlabel('Cluster posterior probability');b.set_title('B  Posterior sensitivity',loc='left',fontsize=11)
v=scores.pivot(index='config',columns='rsid',values='posterior_contribution').loc[configs];left=np.zeros(7)
for snp,color in [('rs11031005',blue),('rs11031006',orange)]:
    vals=v[snp].to_numpy();cax.barh(range(7),vals,left=left,color=color,label=snp)
    for i,p in enumerate(vals):cax.text(left[i]+p/2,i,f'{100*p:.1f}%',ha='center',va='center',fontsize=9,color='white')
    left+=vals
cax.invert_yaxis();cax.set_yticks(range(7),[]);cax.set_xlim(0,1);cax.set_xlabel('Within-cluster variant contribution');cax.set_title('C  Candidate-variant contribution',loc='left',fontsize=11,pad=30);cax.legend(fontsize=9,loc='lower center',bbox_to_anchor=(.5,1.0),ncol=2,frameon=False)
fig.supxlabel('* Assumed full disease overlap; rho is not an estimated covariance.',fontsize=9)
save(fig,'Figure6_hyprcoloc_sensitivity')

h=pd.read_csv('analysis_cache/strengthening/results/hormone_ld_mr_results.csv')
fig,ax=plt.subplots(2,2,figsize=(8,6.7),sharex=True,layout='constrained')
for a,(label,z) in zip(ax.ravel(),h.groupby('outcome',sort=False)):
    z=z.set_index('hormone').reindex(['FSH','LH','Estradiol','Testosterone']);y=np.arange(4)
    a.errorbar(z.beta,y,xerr=1.96*z.se,fmt='o',color=blue,capsize=3);a.axvline(0,color=gray,ls='--');a.set_yticks(y,[f'{v} (n={int(z.loc[v,"nsnp"])})' for v in z.index],fontsize=8);a.set_title(textwrap.fill(label,30),fontsize=10);a.set_xlabel('Log odds per hormone GWAS unit',fontsize=9)
save(fig,'Figure7_hormone_paths')

alt={1:'Outcome coverage and numbers of recurrent protein associations after the common 33-outcome screen.',2:'Global-FDR protein discoveries and eight significant FSHB-oriented locus ratio estimates; all 33 results remain in Table S3.',3:'Explicit minimum–maximum strict colocalization probabilities across five LD repairs and the PIPs of the two protein credible variants.',4:'Protein replication, partially overlapping FinnGen follow-up and cross-ancestry sentinel outcome lookups are displayed separately.',5:'Individual donor expression contrasts in human pituitary and two ovarian datasets; absolute scales differ by dataset.',6:'HyPrColoc cluster membership, posterior probability and two-variant posterior contribution across seven prior, threshold and assumed-correlation settings.',7:'Sixteen hormone-to-outcome random-effects estimates, with 95 percent confidence intervals and instrument counts.'}
(out/'figure_alt_text.json').write_text(json.dumps(alt,indent=2),encoding='utf8')
print('CREATED 7 figures in PNG, PDF and SVG')
