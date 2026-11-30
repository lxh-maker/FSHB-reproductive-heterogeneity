"""Five focused main figures; complete secondary evidence retained in supplements."""
from pathlib import Path
import json,shutil,textwrap
import numpy as np,pandas as pd
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from matplotlib.colors import ListedColormap
P=Path('manuscript/review4');F=P/'figures';S=P/'supplementary/figures';T=P/'tables'
for d in [F,S,T]:d.mkdir(parents=True,exist_ok=True)
G=Path('analysis_cache/review4');U=Path('analysis_cache/upgrade_v3');R=U/'results';V=Path('analysis_cache/reviewer_revision')
blue='#0072B2';orange='#D55E00';green='#009E73';gray='#777777';purple='#CC79A7'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.titlesize':11,'axes.labelsize':10,'xtick.labelsize':9,'ytick.labelsize':10,'axes.spines.top':False,'axes.spines.right':False,'pdf.fonttype':42,'svg.fonttype':'none'})
def save(fig,name,folder=F):
 for e in ['png','pdf','svg']:fig.savefig(folder/f'{name}.{e}',dpi=450 if e=='png' else None,bbox_inches='tight',facecolor='white')
 plt.close(fig)
def label(s):
 return str(s).replace('Ovarian cyst including follicular corpus luteum and other cysts','Ovarian cyst').replace('Amenorrhea including primary secondary and unspecified','Amenorrhea').replace('Oligomenorrhea including primary secondary and unspecified','Oligomenorrhea').replace('Excessive frequent and irregular menstruation','Menstrual bleeding').replace('Polycystic ovarian syndrome','PMOS (historical PCOS)').replace('Leiomyoma of uterus','Leiomyoma').replace('Genital prolapse','Prolapse').replace('Liver disorders in pregnancy childbirth and puerperium','Liver disorders in pregnancy').replace('Diabetes mellitus arising in pregnancy','Gestational diabetes').replace('Dysplasia of cervix uteri','Cervical dysplasia').replace('Polyp of female genital tract','Genital tract polyps')
names={'Leiomyoma':'Leiomyoma','PCOS':'PMOS /\nhistorical PCOS','Endometriosis':'Endometriosis','Prolapse':'Prolapse','OvarianCyst':'Ovarian cyst','Bleeding':'Menstrual bleeding','Amenorrhea':'Amenorrhea','Oligomenorrhea':'Oligomenorrhea'}
sig=pd.read_csv('manuscript/tables/S2_global_fdr_associations.csv');allf=pd.read_csv('manuscript/tables/S3_FSHB_all_33_outcomes.csv')
assert allf.effect_allele_exposure.eq('A').all()
allf['effect_allele']='A';allf['other_allele']='G';allf['disease_beta_A']=np.log(allf.mr_or)*allf.beta_exposure
allf['disease_SE']=np.log(allf.mr_or_upper/allf.mr_or_lower)/3.92*abs(allf.beta_exposure)
allf['disease_OR_A']=np.exp(allf.disease_beta_A);allf['disease_OR_A_lower']=np.exp(allf.disease_beta_A-1.96*allf.disease_SE);allf['disease_OR_A_upper']=np.exp(allf.disease_beta_A+1.96*allf.disease_SE)
allf['derivation']='Back-transformed from audited first-order Wald ratio and its interval; original ratio retained.'
allf.to_csv(T/'FSHB_all33_per_A_with_original_ratios.csv',index=False)
fig=plt.figure(figsize=(7.5,8.1),layout='constrained');gs=fig.add_gridspec(3,1,height_ratios=[.30,1.3,1])
a=fig.add_subplot(gs[0]);a.axis('off');a.text(0,1,'A  Common screening framework',fontsize=11,weight='bold',va='top');a.text(.5,.35,'42 source diagnoses → 33 eligible outcomes\n1,624 protein targets · 53,498 tests → 35 discoveries',ha='center',va='center',fontsize=11)
a=fig.add_subplot(gs[1]);ss=sig.copy();ss['disease']=ss.outcome_trait.map(label);prot=ss.target_symbol.drop_duplicates().tolist();dis=ss.disease.drop_duplicates().tolist()
a.scatter(ss.target_symbol.map({x:i for i,x in enumerate(prot)}),ss.disease.map({x:i for i,x in enumerate(dis)}),s=15+6*np.minimum(-np.log10(ss.mr_fdr_global),10),c=np.where(ss.mr_or>1,orange,blue),edgecolors='black',linewidths=.3)
a.set_xticks(range(len(prot)),prot,rotation=90,fontsize=9);a.set_yticks(range(len(dis)),[textwrap.fill(x,26) for x in dis],fontsize=9);a.invert_yaxis();a.set_title('B  22 proteins across 16 outcomes',loc='left');a.text(1,.99,'Ratio >0',color=orange,ha='right',va='top',transform=a.transAxes,fontsize=9);a.text(1,.91,'Ratio <0',color=blue,ha='right',va='top',transform=a.transAxes,fontsize=9)
a=fig.add_subplot(gs[2]);ff=allf.query('mr_fdr_global<0.05').sort_values('disease_beta_A')
for i,r in enumerate(ff.itertuples()):a.errorbar(r.disease_OR_A,i,xerr=np.array([[r.disease_OR_A-r.disease_OR_A_lower],[r.disease_OR_A_upper-r.disease_OR_A]]),fmt='o',color=blue if r.disease_OR_A<1 else orange,capsize=2)
a.set_yticks(range(len(ff)),[label(x) for x in ff.outcome_trait],fontsize=10);a.axvline(1,color=gray,ls='--',lw=.8);a.set_xlabel('Disease OR per rs11031006-A (95% CI)');a.set_title('C  Opposing directions at the FSHB locus',loc='left');save(fig,'Figure1_screen_and_directions')

rr=pd.read_csv(V/'ld_regularization_summary.csv');pp=pd.read_csv(V/'ld_regularization_pips.csv.gz');traits=['Uterine leiomyoma','Endometriosis','Ovarian cyst','Menstrual bleeding abnormalities'];ranges=rr.groupby('trait').pp_h4_strict.agg(['min','max','mean']).reindex(traits)
fig,axes=plt.subplots(2,1,figsize=(7.3,6.5),layout='constrained',gridspec_kw={'height_ratios':[1,1]});a=axes[0]
a.errorbar(range(4),ranges['mean'],yerr=np.vstack([ranges['mean']-ranges['min'],ranges['max']-ranges['mean']]),fmt='o',capsize=5,color=blue)
for i,r in enumerate(ranges.itertuples()):a.text(i,.22,f'{r.min:.6f}–\n{r.max:.6f}',ha='center',fontsize=9,va='top')
a.set_xticks(range(4),['Leiomyoma','Endometriosis','Ovarian cyst','Menstrual\nbleeding']);a.axhline(.8,color=gray,ls='--');a.set_ylim(0,1.06);a.set_xlim(-.4,3.4);a.set_ylabel('Strict multi-signal PP.H4');a.set_title('A  Evidence hierarchy across five LD repairs',loc='left')
a=axes[1];zz=pp.query("accession=='GCST90454213' and component=='protein'");z=zz[zz.rsid.isin(['rs11031005','rs11031006'])]
for i,(rs,g) in enumerate(z.groupby('rsid')):a.scatter(np.arange(len(g))+.1*(i-.5),g.pip,label=rs,s=40,color=[blue,orange][i])
a.set_xticks(range(5),['Minimum\nridge','Ridge\n0.025','Ridge\n0.05','Ridge\n0.10','nearPD']);a.set_ylim(.35,.65);a.set_ylabel('Protein PIP');a.set_title('B  Two protein credible variants remain unresolved',loc='left');a.legend(loc='upper left',fontsize=10);a.text(.98,.08,'Protein CS: 2 variants\nEndometriosis CS: 14; ovarian cyst CS: 17',ha='right',va='bottom',transform=a.transAxes,fontsize=9);save(fig,'Figure2_regional_evidence')

param=pd.read_csv(G/'SEM_all_model_parameters.csv').query("model=='six_trait'");load=param.query("op=='=~'");qs=pd.read_csv(G/'SEM_model_QSNP_C_A.csv');joint=pd.read_csv(G/'SEM_joint_paths_C_A.csv');bound=pd.read_csv(G/'SEM_boundary_QSNP_C_A.csv')
fig=plt.figure(figsize=(7.5,7.4),layout='constrained');gs=fig.add_gridspec(2,2,height_ratios=[1,1.15]);a=fig.add_subplot(gs[0,0]);yy=np.arange(len(load));a.errorbar(load.STD_Genotype,yy,xerr=1.96*load.STD_Genotype_SE.astype(float),fmt='o',color=blue,capsize=3);a.set_yticks(yy,[names[x] for x in load.rhs],fontsize=9);a.invert_yaxis();a.axvline(0,color=gray,ls='--');a.set_xlabel('Standardized factor loading');a.set_title('A  Six-diagnosis measurement model',loc='left',fontsize=10);a.text(.98,.07,'CFI 0.996; SRMR 0.042\nNo negative residual variance',ha='right',va='bottom',transform=a.transAxes,fontsize=8)
a=fig.add_subplot(gs[0,1]);sel=qs.query("model=='six_trait'")
a.bar([0,1],-np.log10(sel.Q_SNP_pval),color=[blue,orange]);a.set_xticks([0,1],['rs11031005-C','rs11031006-A'],rotation=12,fontsize=9);a.set_ylabel('−log10 Q_SNP P');a.set_title('B  Departure from factor-only effects',loc='left',fontsize=10)
for i,r in enumerate(sel.itertuples()):a.text(i,5,f'Q={r.Q_SNP:.2f}\n5 df',ha='center',color='white',fontsize=10)
a=fig.add_subplot(gs[1,0]);loo=qs[qs.SNP.eq('rs11031006')&qs.model.str.startswith('omit_')].copy();loo['shown_p']=loo.Q_SNP_pval
for i,r in enumerate(loo.itertuples()):
 isbound=r.model=='omit_Leiomyoma';pv=bound.query("SNP=='rs11031006'").iloc[0].Q_SNP_pval if isbound else r.Q_SNP_pval
 a.scatter(-np.log10(pv),i,color=orange if isbound else blue,s=35,marker='D' if isbound else 'o')
a.set_yticks(range(len(loo)),[names[x.replace('omit_','')]+(' *' if x=='omit_Leiomyoma' else '') for x in loo.model],fontsize=9);a.set_ylim(6.4,-.5);a.axvline(-np.log10(.05),color=gray,ls='--',lw=.8);a.axvline(-np.log10(.05/12),color=gray,ls=':',lw=.8);a.set_xlabel('−log10 Q_SNP P after omission');a.set_title('C  Leave one diagnosis out',loc='left',fontsize=10);a.text(.98,.02,'* Boundary fit; not a clean replication',ha='right',va='bottom',transform=a.transAxes,fontsize=8)
a=fig.add_subplot(gs[1,1]);j=joint.query("SNP=='rs11031006'");lab=['Common factor','PCOS direct path','Ovarian cyst\ndirect path']
for i,r in enumerate(j.itertuples()):a.errorbar(r.est,i,xerr=1.96*r.SE,fmt='o',color=blue,capsize=3)
a.set_yticks(range(3),lab,fontsize=9);a.set_ylim(3.1,-.4);a.axvline(0,color=gray,ls='--');a.set_xlabel('Coefficient per rs11031006-A');a.set_title('D  Exploratory selected paths',loc='left',fontsize=10);a.text(.98,.02,'Post-hoc model; effective-N scale\nNot identified endocrine mechanisms',ha='right',va='bottom',transform=a.transAxes,fontsize=8);save(fig,'Figure3_GenomicSEM')

protein=pd.read_csv('analysis_cache/results/fshb_ukb_ppp_independent_replication.csv').query("rsid=='rs11031006'").iloc[0];karma=pd.read_csv(R/'KARMA_FSHB_sentinel_replication.csv').query("SNPID=='rs11031006'").iloc[0]
axisdir=Path('analysis_cache/direction_axis_v5');allA=pd.read_csv(axisdir/'all_33_diseases_per_rs11031006_A.csv');pcos_ext=pd.read_csv(axisdir/'PCOS_external_evidence_per_A.csv');tier2=pd.read_csv(axisdir/'tier2_amenorrhea_oligomenorrhea_anovulation.csv');tri=pd.read_csv(axisdir/'tier3_quantitative_triangulation.csv')
bbj=pd.read_csv(R/'BBJ_independent_sentinel_validation.csv').query("rsid=='rs11031006'")
fig=plt.figure(figsize=(7.5,9.6),layout='constrained');gs=fig.add_gridspec(3,2,height_ratios=[.72,2.65,1.15]);a=fig.add_subplot(gs[0,0]);b=fig.add_subplot(gs[0,1])
for i,(v,se) in enumerate([(protein.discovery_beta,protein.discovery_se),(protein.replication_beta,protein.replication_se)]):a.errorbar(v,i,xerr=1.96*se,fmt='o',color=blue,capsize=3)
a.set_yticks([0,1],['UKB discovery','UKB nonoverlapping\nreplication'],fontsize=9);a.set_ylim(-.6,1.6);a.axvline(0,color=gray,ls='--');a.set_xlabel('FSHB beta (UKB scale)');a.set_title('A1  Same-biobank protein comparison',loc='left',fontsize=10)
b.errorbar(karma.BETA,0,xerr=1.96*karma.SE,fmt='o',color=blue,capsize=3);b.set_yticks([0],['KARMA\n570 women'],fontsize=9);b.set_ylim(-.7,.7);b.axvline(0,color=gray,ls='--');b.set_xlabel('FSHB beta (KARMA scale)');b.set_title('A2  External Olink protein support',loc='left',fontsize=10);b.text(.03,.06,'P=5.17×10⁻⁵; F=16.64',transform=b.transAxes,fontsize=9)

# Mirror forest: all disease estimates are on the same rs11031006-A log-odds scale.
a=fig.add_subplot(gs[1,:]);rows=[]
for trait,lab in [('Endometriosis','Endometriosis · discovery'),('Leiomyoma','Leiomyoma · discovery'),('OvarianCyst','Ovarian cyst · discovery'),('PCOS','PCOS · discovery'),('Amenorrhea','Amenorrhea · discovery'),('Oligomenorrhea','Oligomenorrhea · discovery'),('Anovulation','Anovulatory infertility · discovery')]:
 r=allA[allA.short.eq(trait)].iloc[0];rows.append((lab,r.disease_beta_A,r.disease_SE,'discovery'))
for source,trait in [('Day2015 deduplicated combined','PCOS · Day2015'),('Zhao2025 Chinese-only meta-analysis','PCOS · Chinese 2025'),('Korean2020','PCOS · Korean 2020')]:
 r=pcos_ext[pcos_ext.study.eq(source)].iloc[0];v=np.log(r.OR);se=(np.log(r.CI_upper)-np.log(r.CI_lower))/(2*1.96);rows.append((trait,v,se,'independent'))
for code,lab in [('Endometriosis','Endometriosis · BBJ'),('UF','Leiomyoma · BBJ')]:
 r=bbj[bbj.phenocode.eq(code)].iloc[0];rows.append((lab,r.beta,r.sebeta,'independent'))
for code,lab in [('N14_AMENORRHEAPRIM','Amenorrhea · FinnGen R12'),('N14_OLIGOMEN','Oligomenorrhea · FinnGen R12'),('N14_FIANOV','Anovulation · FinnGen R12')]:
 r=tier2[tier2.phenocode.eq(code)].iloc[0];rows.append((lab,r.beta,r.sebeta,'later-release'))
cols={'independent':blue,'discovery':green,'later-release':gray};marks={'independent':'D','discovery':'o','later-release':'s'}
for i,(lab,v,se,kind) in enumerate(rows):a.errorbar(v,i,xerr=1.96*se,fmt=marks[kind],color=cols[kind],capsize=2.5,markersize=5)
a.set_yticks(range(len(rows)),[x[0] for x in rows],fontsize=8.2);a.set_ylim(len(rows)-.3,-.7);a.axvline(0,color='black',lw=.8);a.axvspan(-.75,0,color='#eef5fb',alpha=.55);a.axvspan(0,.75,color='#f5f2e9',alpha=.55);a.set_xlim(-.6,.62);a.set_xlabel('Disease log odds per rs11031006-A (95% CI)');a.set_title('B  Symmetric disease evidence: protection ← 0 → risk',loc='left',fontsize=10)
from matplotlib.lines import Line2D
a.legend(handles=[Line2D([0],[0],marker=marks[k],color='none',markerfacecolor=cols[k],markeredgecolor=cols[k],label={'independent':'Independent external','discovery':'EstBB–FinnGen discovery','later-release':'Later-release/partly overlapping'}[k]) for k in ['independent','discovery','later-release']],loc='lower right',fontsize=8,frameon=False)

# Quantitative traits are kept on a separate standardized-effect panel and never
# converted to disease ORs.
a=fig.add_subplot(gs[2,:]);q=tri[tri.beta.notna()].copy();q=q[q.trait.isin(['FSH','LH','LH/FSH ratio','Menstrual cycle length'])]
qlab=[f'{r.trait} · {r.source}' for r in q.itertuples()]
for i,r in enumerate(q.itertuples()):
 xe=1.96*r.SE if pd.notna(r.SE) else 0;a.errorbar(r.beta,i,xerr=xe,fmt='o',color=gray if 'cycle' in r.trait.lower() else orange,capsize=2.5)
a.set_yticks(range(len(q)),qlab,fontsize=8.5);a.set_ylim(len(q)-.25,-.6);a.axvline(0,color='black',lw=.8);a.set_xlabel('Published standardized quantitative-trait effect per rs11031006-A');a.set_title('C  Endocrine and menstrual-cycle triangulation (not disease replication)',loc='left',fontsize=10);save(fig,'Figure4_external_support')

don=pd.read_csv('analysis_cache/strengthening/results/single_cell_donor_contrasts.csv');hm=pd.read_csv('analysis_cache/strengthening/results/hormone_ld_mr_results.csv')
fig=plt.figure(figsize=(7.5,7.9),layout='constrained');gs=fig.add_gridspec(3,2,height_ratios=[.7,1,1.7]);a=fig.add_subplot(gs[0,:]);a.axis('off');a.set_title('A  Evidence model and unresolved endocrine steps',loc='left',fontsize=11)
texts=['FSHB locus\nTwo credible variants','Pituitary–ovarian axis\nHuman localization','Reproductive diagnoses\nShared + divergent effects']
for i,t in enumerate(texts):
 x=.025+i*.33;a.add_patch(FancyBboxPatch((x,.25),.28,.55,boxstyle='round,pad=.012',ec=gray,fc='#f2f5f7',transform=a.transAxes));a.text(x+.14,.525,t,ha='center',va='center',transform=a.transAxes,fontsize=9)
 if i<2:a.annotate('',xy=(x+.315,.525),xytext=(x+.293,.525),xycoords='axes fraction',arrowprops={'arrowstyle':'->','linestyle':'--','color':gray})
a.text(.5,.02,'Dashed links are biological hypotheses; circulating-protein mediation is unresolved.',ha='center',va='bottom',transform=a.transAxes,fontsize=9)
for ax,dataset,gene,title in [(fig.add_subplot(gs[1,0]),'Human pituitary','FSHB','B  Pituitary FSHB'),(fig.add_subplot(gs[1,1]),'Independent human ovary','FSHR','C  Ovarian FSHR')]:
 d=don[(don.dataset==dataset)&(don.gene==gene)];ax.scatter(range(1,len(d)+1),d.difference,c=[blue if x=='Normal' else orange for x in d.disease_status],s=28);ax.axhline(0,color=gray,ls='--');ax.set_xticks(range(1,len(d)+1));ax.set_xlabel('Donor');ax.set_ylabel('Within-donor contrast');ax.set_title(title,loc='left');ax.text(.98,.97,('Viewer scale; 9 donors' if dataset=='Human pituitary' else 'log1p(CP10k); 8 donors'),ha='right',va='top',transform=ax.transAxes,fontsize=8)
a=fig.add_subplot(gs[2,:]);outcomes=['Uterine leiomyoma','Endometriosis','Ovarian cyst','Menstrual bleeding abnormalities'];colors={'FSH':blue,'LH':orange,'Estradiol':gray,'Testosterone':green}
for j,(h,col) in enumerate(colors.items()):
 d=hm[hm.hormone.eq(h)].set_index('outcome').loc[outcomes];y=np.arange(4)+(j-1.5)*.15;a.errorbar(d.beta,y,xerr=1.96*d.se,fmt='o',color=col,capsize=2,markersize=4,label=f'{h} (n={int(d.nsnp.iloc[0])})')
a.set_yticks(range(4),['Leiomyoma','Endometriosis','Ovarian cyst','Menstrual bleeding']);a.set_ylim(4.1,-.6);a.axvline(0,color=gray,ls='--');a.set_xlabel('Hormone-to-disease log odds (source hormone scale; 95% CI)');a.set_title('D  Endocrine pathways remain exploratory',loc='left',pad=31);a.legend(ncol=4,fontsize=8,loc='lower center',bbox_to_anchor=(.5,1.01),frameon=False);a.text(.01,.02,'MVMR conditional F<10 for every hormone; no mediated proportions.',transform=a.transAxes,fontsize=8);save(fig,'Figure5_axis_evidence')

# Secondary displays keep all tested results and uncertainty visible.
for key,name in [('3','S1_LD_repair_sensitivity'),('7','S3_significant_PheWAS'),('8','S4_all_cell_markers'),('9','S5_hormone_sensitivity_overview')]:
 asset=json.loads(Path('manuscript/stage1_positive_additions/figures/figure_assets.json').read_text())[key]
 for e in ['png','pdf','svg']:shutil.copy2(Path('manuscript/stage1_positive_additions/figures')/(asset+'.'+e),S/(name+'.'+e))
# Dedicated ATAC and motif context: no marker-specific enhancer claim.
ad=pd.read_csv(R/'ATAC_donor_specificity_tests.csv');mot=pd.read_csv(R/'FSHB_motif_allele_predictions.csv').query("TF=='NR5A1'")
fig,ax=plt.subplots(1,2,figsize=(7.3,3.8),layout='constrained');sel=ad[ad.target.isin(['enhancer_union','FSHB_promoter'])]
ax[0].bar(range(2),sel.n_donors,color=blue);ax[0].set_xticks(range(2),['Promoter','Enhancer']);ax[0].set_ylim(0,6);ax[0].set_ylabel('Evaluable donors (of 6)');ax[0].set_title('A  Limited donor-level evidence',loc='left',fontsize=10)
for i,r in enumerate(sel.itertuples()):ax[0].text(i,r.n_donors+.15,f'P={r.p_one_sided:g}',ha='center',fontsize=10)
ms=mot[mot.rsid.eq('rs11031006')].iloc[0];ax[1].bar([0,1],[ms.reference_best_score_bits,ms.alternate_best_score_bits],color=[gray,orange]);ax[1].set_xticks([0,1],['G (reference)','A (display allele)']);ax[1].set_ylabel('NR5A1 PWM score (bits)');ax[1].set_title('B  Sequence prediction only',loc='left',fontsize=10);ax[1].text(.5,.97,'Δ=+4.90 bits',ha='center',va='top',transform=ax[1].transAxes,fontsize=10);save(fig,'S6_accessibility_and_motif',S)
# Full phenome distribution includes nonsignificant and nonreproductive results.
ph=pd.read_csv(R/'finngen_r12_full_phewas.csv');fig,ax=plt.subplots(2,1,figsize=(7.5,6.0),layout='constrained')
for a,(rs,d) in zip(ax,ph.groupby('rsid')):
 d=d.sort_values('phenocode');a.scatter(range(len(d)),-np.log10(d.pval.clip(lower=1e-300)),s=7,c=np.where(d.female_reproductive,orange,blue),alpha=.65);a.axhline(-np.log10(.05/4940),color=gray,ls='--');a.set_ylabel('−log10 P');a.set_title(rs+(' C' if rs=='rs11031005' else ' A'),loc='left');a.set_xlabel('All 2,470 phenotypes (code order)')
save(fig,'S7_complete_PheWAS',S)
assets={str(i):x for i,x in enumerate(['Figure1_screen_and_directions','Figure2_regional_evidence','Figure3_GenomicSEM','Figure4_external_support','Figure5_axis_evidence'],1)}
alt={'1':'A common screen of 53,498 tests prioritizes 35 protein-outcome pairs. Eight FSHB associations have opposing disease odds ratios per rs11031006-A.','2':'Strict multi-signal colocalization is stable across five LD repairs for endometriosis and ovarian cyst, while leiomyoma and bleeding are prior sensitive. The protein credible set contains two unresolved variants.','3':'Six-diagnosis factor loadings, two linked SNP heterogeneity tests, leave-one-diagnosis-out sensitivity with a flagged boundary fit, and exploratory selected direct paths, all SNP effects aligned to C or A.','4':'Separate-scale UKB and external KARMA protein estimates, a mirror forest aligned to rs11031006-A showing protection for proliferative diagnoses and risk for PCOS-spectrum diagnoses across discovery and external sources, and a separate standardized-effect panel for FSH, LH, LH-to-FSH ratio, and cycle length.','5':'A hypothesis-level FSHB-axis model, donor-level pituitary FSHB and ovarian FSHR localization, and all sixteen univariable hormone estimates. Multivariable instruments are weak and endocrine mediation is unresolved.'}
(F/'figure_assets.json').write_text(json.dumps(assets,indent=2));(F/'figure_alt_text.json').write_text(json.dumps(alt,indent=2));print('MAIN_FIGURES',len(assets),'SECONDARY',len(list(S.glob('*.png'))))
