"""Stage 1 author-review draft: add supported findings without overwriting V2.

The completed negative/uncertainty integration is explicitly pending, not erased.
"""
from pathlib import Path
import re,json,shutil,hashlib,textwrap
import pandas as pd,numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
P=Path('analysis_cache/upgrade_v3');R=P/'results';G=P/'genomicsem';O=Path('manuscript/stage1_positive_additions');O.mkdir(exist_ok=True);F=O/'figures';F.mkdir(exist_ok=True);T=O/'tables';T.mkdir(exist_ok=True)
src=Path('manuscript/full_manuscript.md');s=src.read_text(encoding='utf8');baseline_hash=hashlib.sha256(src.read_bytes()).hexdigest();changes=[]
def replace(old,new):
 global s
 assert s.count(old)==1,(old[:100],s.count(old));s=s.replace(old,new)
def before(anchor,new):replace(anchor,new+'\n\n'+anchor)
def after(anchor,new):replace(anchor,anchor+'\n\n'+new)
abstract='''**Background:** Shared reproductive susceptibility and opposing disease associations at FSHB require separation of common liability from disease-specific locus effects.

**Methods:** UKB-PPP cis-pQTLs and public GWAS summaries yielded 53,498 locus-ratio tests for 1,624 protein targets across 33 outcomes. Follow-up combined regional colocalization, multi-signal fine-mapping, exploratory Genomic SEM, independent protein and disease comparisons, a complete-denominator PheWAS, human cellular localization and hormone analyses.

**Results:** Global FDR identified 35 pairs involving 22 proteins and 16 outcomes. FSHB recurred across eight diagnoses with opposing directions. Multi-signal colocalization remained stringent for endometriosis and ovarian cyst, with a two-variant protein credible set. A six-diagnosis Genomic SEM sensitivity model fitted well (CFI=0.996; SRMR=0.042), but rs11031006 showed heterogeneity beyond the common factor (Q_SNP=90.67, 5 df; P=4.85×10⁻¹⁸). An exploratory model retaining direct paths to PMOS/historical PCOS and ovarian cyst showed opposing residual effects. The FSHB-lowering allele replicated in independent KARMA participants (n=570; P=5.17×10⁻⁵); BBJ-only endometriosis and leiomyoma associations survived FDR correction. Across 4,940 FinnGen variant–phenotype tests, each candidate variant had 21 Bonferroni-significant reproductive associations. Human expression localized complementary components of the FSH axis, while pituitary peak overlap and NR5A1 sequence scores supplied regulatory context.

**Conclusions:** The findings extend an established locus from recurrent associations to an exploratory decomposition of shared and disease-specific effects. External comparisons and regulatory annotation support the locus interpretation without identifying circulating FSHB as the disease mediator.'''
start=s.index('**Background:**');end=s.index('**Keywords:**');s=s[:start]+abstract+'\n\n'+s[end:];changes.append('Abstract: add six-trait SEM, KARMA, BBJ and denominator-based PheWAS')
after('We consequently integrated replication, directionality checks, cross-ancestry evidence, cellular expression and hormone pathway analyses to evaluate the biological interpretation of this pattern.', 'We additionally asked whether the FSHB locus deviated from a genome-wide common reproductive liability pattern, and whether independent protein and disease datasets supported the observed directions. These extensions were exploratory follow-up analyses of the prioritized locus, rather than a new preregistered discovery experiment.') if 'We consequently integrated replication, directionality checks, cross-ancestry evidence, cellular expression and hormone pathway analyses to evaluate the biological interpretation of this pattern.' in s else None
# The above sentence is part of the final introductory paragraph, not a separate heading.
sem_methods='''### Genome-wide covariance and exploratory disease-specific locus effects

We used multivariable LD-score regression and Genomic SEM [28] to distinguish shared genome-wide susceptibility from locus effects departing from that pattern. Full summaries for the eight FSHB-associated diagnoses were restricted to two-cohort SNPs represented in European HapMap3 LD-score weights, with MAF≥0.01, unique rs identifiers, nonambiguous alleles and MHC exclusion. The eight files retained approximately 1.1365 million variants each. No INFO field was available in the released disease files. Sample size was the sum of cohort-specific effective sample sizes, 4/(1/n_case+1/n_control), from EstBB and FinnGen; 200 jackknife blocks supplied the genetic covariance matrix S, its 36×36 sampling covariance matrix V and cross-trait intercepts I. Intercepts describe sampling-error covariance and were not converted into literal shared-participant counts.

An exploratory sensitivity model retained six diagnoses with SNP-heritability estimate/SE≥2: leiomyoma, historical PCOS, endometriosis, prolapse, ovarian cyst and menstrual bleeding abnormalities. This restriction was chosen after inspecting power and was not preregistered. We fitted a common factor by diagonally weighted least squares and evaluated SNP heterogeneity for rs11031005 and rs11031006 with the measurement model fixed across SNPs. SNP effects and covariance estimates were placed on a consistent effective-case–control standardized scale without assuming population disease prevalence. These coefficients are neither log odds ratios nor circulating protein effects.

We examined one disease-specific direct SNP path at a time across the six diagnoses, adjusting the 12 SNP–direct-path tests by BH-FDR. An exploratory follow-up model jointly allowed direct paths to PCOS and ovarian cyst. It was identified by fixing the other direct paths to zero; simultaneous unrestricted paths to every diagnosis were not estimated. Models were assessed by chi-square, CFI, SRMR, warnings and changes due to covariance smoothing. Both variants represent the same highly correlated locus, not independent replications.'''
before('### Multi-trait regional sharing',sem_methods);changes.append('Methods and results: genome-wide six-diagnosis sensitivity and direct paths')
rep_methods='''For an external protein comparison, we extracted original FSHB cis-pQTL statistics from the independent female KARMA Olink study, archived at Zenodo record 8387905 [29]. The rs11031006 effect was aligned to allele A; cohort size and per-variant sample size were distinguished. Replication tested a nominated variant and was not required to meet a new genome-wide discovery threshold. Coefficients from different protein normalization schemes were not pooled.

For an external disease comparison separated from EstBB and FinnGen, we retrieved BBJ-only statistics from PheWeb.jp [30]. Two candidate variants and four available diagnoses formed an eight-test BH-FDR family. Reported sentinel coefficients were oriented to alternate C or A. BBJ-only endometriosis and leiomyoma comparisons were distinguished from broader Asian meta-analyses that also include BBJ; these sources were not counted as mutually independent replications. PheWeb.jp coefficients and standard errors are rounded, so their displayed precision was preserved.'''
after('This comparison was independent at the participant level but used the same biobank and assay platform.',rep_methods);changes.append('Methods and results: independently extracted KARMA and BBJ sentinel comparisons')
phe_methods='''We performed a denominator-based PheWAS in FinnGen R12 [32] for rs11031005 and rs11031006. The variant endpoint listed 2,470 phenotypes but initially supplied numerical results only for nominally associated records; individual phenotype queries recovered all remaining results. The analysis therefore included 4,940 valid P values without treating the nominally selected subset as the testing denominator. We used a global Bonferroni threshold of 0.05/4,940 and global BH-FDR. Phenotype descriptions and obstetric endpoint codes supplied an explicit reproductive-annotation rule. Alternate-allele coefficients were retained, and nested diagnoses and the two linked variants were not treated as independent replications.'''
after('### Phenome annotation and tissue expression',phe_methods);changes.append('Methods and results: all-returned-phenotype testing denominator')
reg_methods='''### Human pituitary accessibility and variant motif annotation

We retrieved filtered snATAC peak matrices for six unique postmortem human pituitary donors in GSE178451 from the source multiomic study [16]. Candidate variants were intersected with each donor's called-peak intervals on GRCh38. This analysis assessed whether the candidate region was represented in human pituitary accessibility data; peak overlap alone did not assign enhancer function or cell-type specificity. The paired HF1 RNA–ATAC library was from an already represented donor and was not counted as a seventh biological replicate.

We obtained the GRCh38 sequence surrounding both variants and scanned both strands with JASPAR profiles [31], recording the maximum position-weight-matrix score among sites overlapping each substitution. PFMs used a 0.8 pseudocount per base and uniform 0.25 background. The human NR5A1 matrix MA1540.1 was used for the nominated SF1 site. Reference and alternate scores were compared in bits; their difference was a sequence prediction rather than measured binding affinity or allele-specific chromatin accessibility.'''
before('### Exploratory hormone pathway analysis',reg_methods);changes.append('Methods and results: donor peak overlap and NR5A1 sequence prediction')
sem_results='''### Common liability does not fully explain the FSHB direction split

In the six-diagnosis sensitivity model, the common-factor measurement structure fitted well (chi-square=10.81, 9 df, P=0.289; CFI=0.996; SRMR=0.0418). Nevertheless, both candidate variants departed from a common-factor-only SNP effect pattern. For rs11031006, Q_SNP was 90.67 on five degrees of freedom (P=4.85×10⁻¹⁸); rs11031005 gave Q_SNP=90.65 (P=4.91×10⁻¹⁸). The fitted SNP models had no errors or warnings and no smoothing-related Z change.

One-direct-path models identified PCOS and ovarian cyst departures after 12-test correction (FDR=2.26×10⁻¹⁷ and 1.32×10⁻⁴). The subsequent joint direct-path model fitted well for rs11031006 (chi-square=13.16, 17 df, P=0.726): its common-factor coefficient was 0.04191 (SE 0.00291), the PCOS direct coefficient was −0.11905 (SE 0.01406; P=2.58×10⁻¹⁷), and the ovarian-cyst coefficient was 0.01971 (SE 0.00575; P=6.03×10⁻⁴). These estimates use the G allele of rs11031006, which increases the Olink FSHB signal; rs11031005 was oriented to T and gave similar results. They describe an exploratory statistical decomposition, not endocrine mediation. The opposing residual directions therefore provide evidence that the observed pattern is not exhausted by a single shared susceptibility component in this six-diagnosis model (Figure [[SEM_FIG]]).'''
before('### Prior-sensitive multi-trait colocalization suggests local sharing',sem_results)
# Add a figure call to the pre-existing local-sharing paragraph, without changing its historical settings in this first pass.
replace('They are not eight independent confirmations, a fitted common-factor model or evidence that circulating FSHB is the shared mediator.', 'They are not eight independent confirmations or evidence that circulating FSHB is the shared mediator; the separate Genomic SEM analysis addresses genome-wide factor structure (Figure 6).')
after('This provides participant independent replication of the protein instrument on the same platform.', 'The independent KARMA female cohort also supported the nominated protein association [29]. Among 570 participants with rs11031006 statistics, allele A had a FSHB coefficient of −0.279168 (SE 0.0684347; P=5.17×10⁻⁵; F=16.64), concordant with UKB-PPP. The total KARMA cohort contained 598 women; this was distinct from per-variant availability. rs11031005 C had beta −0.296519 (P=6.43×10⁻⁵), while the study\'s linked FSHB lead rs11031002 had beta −0.299608 (P=2.44×10⁻⁵). These are external same-platform comparisons of correlated cis variants, not separate causal confirmations or coefficients suitable for direct cross-study pooling.')
before('The provenance audit matched all 33 primary case/control totals exactly to source Supplementary Table 1.', 'In BBJ-only data [30], rs11031006 A was associated with endometriosis (1,786 cases and 80,975 controls; beta −0.31, SE 0.11; P=0.0065) and uterine fibroid (14,475 cases and 65,733 controls; beta −0.20, SE 0.045; P=9.3×10⁻⁶). Both directions agreed with the discovery locus pattern and survived the eight-test FDR correction (q=0.0146 and 4.0×10⁻⁵). This separates these disease comparisons from the original EstBB–FinnGen outcomes, while BBJ\'s contribution to other Asian follow-up meta-analyses prevents counting those overlapping sources as additional independent cohorts.')
replace('### Curated phenotype associations concentrate in reproductive traits','### A complete testing denominator identifies reproductive phenotype associations')
after('### A complete testing denominator identifies reproductive phenotype associations','The complete FinnGen scan provided 2,470 valid phenotype results for each candidate variant, totaling 4,940 tests. At the global Bonferroni threshold of 1.012×10⁻⁵, each variant had 21 significant reproductive phenotype associations, comprising 21 unique endpoints across the two linked variants. These included endometriosis and its subtypes, ovarian cyst, leiomyoma, menstrual bleeding diagnoses and historical PCOS. Alternate-allele effect profiles were nearly identical across variants (Spearman rho=0.99992). This similarity and the nested phenotype definitions indicate a shared locus profile rather than 42 independent clinical confirmations (Figure [[PHE_FIG]]).')
before('### Hormone results nominate pathways without establishing mediation','### Human pituitary peaks and NR5A1 scores locate regulatory context\n\nBoth candidate variants fell within the same called ATAC peak in three of the six donor-specific human pituitary matrices: HFA1, HFA2 and HMA1 [16]. The corresponding GRCh38 intervals were chr11:30,203,793–30,205,744, chr11:30,203,716–30,205,068 and chr11:30,203,694–30,204,988. These observations place the candidate sequence within accessible human pituitary regions represented in more than one donor; they are not a demonstration of gonadotroph-specific accessibility.\n\nAt the nominated NR5A1 site, rs11031006 G>A changed TTCAGGGTCAA to TTCAAGGTCAA. The maximum overlapping human NR5A1 PWM score rose from 9.28 to 14.18 bits, a difference of 4.90 bits [31]. This computational direction is consistent with the reported enhancer assay [7], while remaining distinct from a new DNA-binding experiment or a direct measurement of transcription in the donors.')
# Reconcile discussion statements made obsolete by the new analyses.
replace('A genome-wide factor and disease-specific residuals would answer a different question and were not estimated from the regional data.', 'The separate genome-wide Genomic SEM sensitivity addresses that question: a well-fitting six-diagnosis measurement model still yielded strong SNP heterogeneity, and an exploratory joint-path model separated a negative PCOS component from a positive ovarian-cyst component. Because the model was selected after power assessment and direct-path screening, this decomposition needs external testing rather than being treated as a confirmed disease mechanism.')
replace('The protein effect replicated in nonoverlapping UKB participants, addressing discovery-instrument instability without providing an external platform validation.', 'The protein effect replicated in nonoverlapping UKB participants and in independent KARMA women, addressing instrument-direction stability across cohorts on the Olink platform. The BBJ-only endometriosis and fibroid comparisons further separate selected disease observations from the original EstBB–FinnGen source cohorts. These additions do not identify an assay-independent causal protein exposure.')
replace('The curated phenotype scan captures published positive associations without a tested-phenome denominator.', 'The curated phenotype annotation was complemented by a complete-denominator FinnGen PheWAS; its significant endpoints and the two linked variants are correlated, so their counts do not represent independent replication events.')
replace('Shared susceptibility at this locus predates the present analysis.', 'Shared susceptibility at this locus predates the present analysis.')
replace('The result does not identify a circulating protein treatment effect.', 'The new six-diagnosis decomposition additionally suggests that a shared susceptibility component alone does not account for the FSHB direction split. The result does not identify a circulating protein treatment effect.')
after('### From regulatory variation to the FSH axis and reproductive disease','The newly observed human pituitary peak overlap and the rs11031006 NR5A1 score increase provide context for the experimental literature below. Together with independent Olink protein replication and the disease-specific statistical decomposition, they strengthen a locus-level model while leaving its intermediate endocrine steps to be established.')
# Keep data sources current, without representing this intermediate draft as fully integrated.
after('## Data and code availability','The new analyses additionally use KARMA cis-pQTL statistics at https://zenodo.org/records/8387905, BBJ-only disease data at https://pheweb.jp/, FinnGen R12 phenotype queries at https://r12.finngen.fi/, and pituitary ATAC/multiome matrices from GSE178451 and the linked Human Cell Atlas project. Matrix identifiers and exact input/output tables are archived with the analysis code. Genomic SEM S, V and I matrices and allele-alignment audits accompany the new result tables.')
# Add fully verified references, then reorder all numerical citations by first appearance.
newrefs={28:'Grotzinger AD, Rhemtulla M, de Vlaming R, et al. Genomic structural equation modelling provides insights into the multivariate genetic architecture of complex traits. Nature Human Behaviour. 2019;3(5):513–525. https://doi.org/10.1038/s41562-019-0566-x',29:'Mälarstig A, Grassmann F, Dahl L, et al. Evaluation of circulating plasma proteins in breast cancer using Mendelian randomisation. Nature Communications. 2023;14:7680. https://doi.org/10.1038/s41467-023-43485-8',30:'Sakaue S, Kanai M, Tanigawa Y, et al. A cross-population atlas of genetic associations for 220 human phenotypes. Nature Genetics. 2021;53(10):1415–1424. https://doi.org/10.1038/s41588-021-00931-x',31:'Rauluseviciute I, Riudavets-Puig R, Blanc-Mathieu R, et al. JASPAR 2024: 20th anniversary of the open-access database of transcription factor binding profiles. Nucleic Acids Research. 2024;52(D1):D174–D182. https://doi.org/10.1093/nar/gkad1059',32:'Kurki MI, Karjalainen J, Palta P, et al. FinnGen provides genetic insights from a well-phenotyped isolated population. Nature. 2023;613:508–518. https://doi.org/10.1038/s41586-022-05473-8'}
body,tail=s.split('## References\n\n');refs,legends=tail.split('## Figure legends');records={int(m[1]):m[2] for m in re.finditer(r'^(\d+)\. (.+)$',refs,re.M)};records.update(newrefs);mapping={}
def cite(m):
 vals=[]
 for part in m[1].split(','):
  vv=range(int(re.split('[–-]',part)[0]),int(re.split('[–-]',part)[1])+1) if re.search('[–-]',part) else [int(part)]
  for v in vv:
   assert v in records
   if v not in mapping:mapping[v]=len(mapping)+1
   vals.append(mapping[v])
 return '['+','.join(map(str,sorted(set(vals))))+']'
body=re.sub(r'\[(\d+(?:[,–-]\d+)*)\]',cite,body);assert set(mapping)==set(records)
ordered='\n'.join(f'{mapping[k]}. {records[k]}' for k in sorted(records,key=mapping.get))
# Figure order follows the expanded Results sequence.
oldmap={1:1,2:2,3:3,4:6,5:8,6:5,7:9}
def figref(m):return m[1]+str(oldmap[int(m[2])])
body=re.sub(r'(Figure )(\d+)',figref,body);body=body.replace('[[SEM_FIG]]','4').replace('[[PHE_FIG]]','7')
legendblocks={}
for block in legends.strip().split('\n\n'):
 m=re.match(r'\*\*Figure (\d+)\.',block)
 if m:
  old=int(m[1]);legendblocks[oldmap[old]]=re.sub(r'Figure \d+\.',f'Figure {oldmap[old]}.',block,count=1)
legendblocks[4]='**Figure 4. Exploratory common-factor and disease-specific locus effects.** Panel A displays the genetic correlation estimates for the six diagnoses retained by the post-hoc heritability-Z sensitivity criterion. Panel B reports the fixed-measurement-model Q_SNP results for the two highly correlated variants. Panel C shows estimates and 95% confidence intervals from the exploratory joint direct-path model, oriented to rs11031005 T and rs11031006 G. Coefficients are on the effective-sample standardized model scale; the factor uses the model identification convention and is not a measured hormone. The measurement model has CFI=0.996 and SRMR=0.0418. Direct paths were selected after one-at-a-time screening and therefore remain exploratory.'
legendblocks[7]='**Figure 7. Bonferroni-significant associations from the complete FinnGen PheWAS.** Points show disease log-odds coefficients for rs11031005 C and rs11031006 A with 95% confidence intervals. The display is restricted to 21 unique reproductive endpoints passing the global 0.05/4,940 threshold; the testing family contained 2,470 phenotypes for each variant. Linked variants and nested diagnostic subtypes are not independent clinical replications. Coefficients are variant effects, not protein-oriented ratios.'
stage_note='*Stage 1 author-review working draft. Supported additions have been incorporated; integration of completed negative and sensitivity analyses remains pending for the next revision. This is an intermediate draft.*'
title_end=body.index('\n\n');body=body[:title_end]+'\n\n'+stage_note+body[title_end:]
final=body+'## References\n\n'+ordered+'\n\n## Figure legends\n\n'+'\n\n'.join(legendblocks[k] for k in sorted(legendblocks))+'\n';out=O/'FSHB_stage1_positive_additions.md';out.write_text(final,encoding='utf8')
assert hashlib.sha256(src.read_bytes()).hexdigest()==baseline_hash
# Figure generation uses only the specified six-trait sensitivity and correctly labeled selected PheWAS results.
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.right':False,'axes.spines.top':False,'svg.fonttype':'none'})
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(F/(name+'.'+ext),dpi=450,bbox_inches='tight')
 plt.close(fig)
S=pd.read_csv(G/'S.csv',index_col=0).to_numpy();ix=[0,1,2,3,4,7];rg=S/np.sqrt(np.outer(np.diag(S),np.diag(S)));rg=rg[np.ix_(ix,ix)];nm=['Fibroid','PCOS*','Endometriosis','Prolapse','Ovarian cyst','Bleeding'];q=pd.read_csv(G/'six_trait_fixed_SNP.csv');jp=pd.read_csv(G/'two_direct_paths.csv')
fig=plt.figure(figsize=(8.8,8.0),layout='constrained');grid=fig.add_gridspec(2,2,height_ratios=[1.2,.8]);axs=[fig.add_subplot(grid[0,0]),fig.add_subplot(grid[0,1]),fig.add_subplot(grid[1,:])];im=axs[0].imshow(rg,vmin=-1,vmax=1,cmap='RdBu_r');axs[0].set_xticks(range(6),nm,rotation=55,ha='right',fontsize=10.5);axs[0].set_yticks(range(6),nm,fontsize=10.5)
for i in range(6):
 for k in range(6):axs[0].text(k,i,f'{rg[i,k]:.2f}',ha='center',va='center',fontsize=10.5,color='white' if abs(rg[i,k])>.65 else 'black')
axs[0].set_title('A  Genetic correlations',fontsize=12);axs[1].barh([0,1],-np.log10(q.Q_SNP_pval),color='#0072B2');axs[1].set_yticks([0,1],q.SNP,fontsize=10.5);axs[1].set_xlabel('-log10(Q_SNP P)');axs[1].set_title('B  Locus heterogeneity',fontsize=12);axs[1].set_xlim(0,22)
for i,r in enumerate(q.itertuples()):axs[1].text(1,i,f'Q={r.Q_SNP:.2f}; df=5',color='white',va='center',fontsize=10.5)
axs[2].axvline(0,color='gray',ls='--')
for rs,color,dy in [('rs11031005','#0072B2',-.06),('rs11031006','#D55E00',.06)]:
 z=jp[jp.SNP==rs].set_index('lhs').loc[['F1','PCOS','OvarianCyst']];axs[2].errorbar(z.est,np.arange(3)+dy,xerr=1.96*z.SE,fmt='o',capsize=3,color=color,label=rs)
axs[2].set_yticks(range(3),['Common factor','PCOS direct','Cyst direct'],fontsize=10.5);axs[2].set_ylim(-.6,2.6);axs[2].set_xlabel('Model coefficient');axs[2].xaxis.set_major_locator(MaxNLocator(4));axs[2].xaxis.set_major_formatter(FormatStrFormatter('%.2f'));axs[2].legend(fontsize=10,loc='lower left');axs[2].set_title('C  Exploratory joint paths',fontsize=12);save(fig,'Figure4_GenomicSEM')
ph=pd.read_csv(R/'finngen_r12_full_phewas.csv');endpoints=ph[(ph.rsid=='rs11031006')&ph.bonferroni_global].sort_values('pval').phenocode.tolist();lab=ph[ph.rsid=='rs11031006'].set_index('phenocode').loc[endpoints].phenostring.str.replace(r' \(.*','',regex=True);lab=['\n'.join(textwrap.wrap(x,40)) for x in lab]
fig,ax=plt.subplots(figsize=(8.8,10),constrained_layout=True);ax.axvline(0,color='gray',ls='--')
for rs,color,dy in [('rs11031005','#0072B2',-.1),('rs11031006','#D55E00',.1)]:
 z=ph[ph.rsid==rs].set_index('phenocode').loc[endpoints];ax.errorbar(z.beta,np.arange(len(z))+dy,xerr=1.96*z.sebeta,fmt='o',ms=3,capsize=2,color=color,label=rs)
ax.set_yticks(range(len(endpoints)),lab,fontsize=9);ax.invert_yaxis();ax.set_xlabel('Disease log odds per alternate allele C or A');ax.set_title('21 significant endpoints from 4,940 tests\nGlobal Bonferroni threshold 1.012e-5',fontsize=12);ax.legend(fontsize=9,loc='upper right');save(fig,'Figure7_PheWAS')
assets={1:'Figure1_screen_coverage',2:'Figure2_discovery_and_direction',3:'Figure3_regional_sensitivity',6:'Figure4_replication_designs',8:'Figure5_human_single_cell',5:'Figure6_hyprcoloc_sensitivity',9:'Figure7_hormone_paths'};oldalt=json.loads(Path('manuscript/figures/figure_alt_text.json').read_text(encoding='utf8'));assetmap={};alt={}
for new,oldstem in assets.items():
 stem='Figure'+str(new)+'_'+oldstem.split('_',1)[1];assetmap[new]=stem;oldnum=int(re.match(r'Figure(\d+)',oldstem)[1]);alt[str(new)]=oldalt[str(oldnum)]
 for ext in ['png','pdf','svg']:
  f=Path('manuscript/figures')/(oldstem+'.'+ext)
  if f.exists():shutil.copy2(f,F/(stem+'.'+ext))
assetmap.update({4:'Figure4_GenomicSEM',7:'Figure7_PheWAS'});alt['4']='Six-diagnosis genetic correlations, Q_SNP heterogeneity and exploratory PCOS and ovarian-cyst direct SNP paths.';alt['7']='Twenty-one Bonferroni-significant reproductive endpoints from a PheWAS of 4,940 tests, with two linked variant coefficients.'
# Retain the original donor data, moving its legend away from the CGA observations.
from matplotlib.lines import Line2D
don=pd.read_csv('analysis_cache/strengthening/results/single_cell_donor_contrasts.csv');fig,ax=plt.subplots(3,1,figsize=(7,8.5),layout='constrained')
for a,(name,genes) in zip(ax,[('Human pituitary',['FSHB','LHB','CGA','GNRHR','NR5A1']),('Human ovary',['FSHR','CYP19A1','INHA','LHCGR']),('Independent human ovary',['FSHR','CYP19A1','INHA','LHCGR'])]):
 for i,gene in enumerate(genes):
  z=don[(don.dataset==name)&(don.gene==gene)];a.scatter(np.linspace(i-.13,i+.13,len(z)),z.difference,c=['#0072B2' if st=='Normal' else '#D55E00' for st in z.disease_status],s=25);a.plot([i-.2,i+.2],[z.difference.mean()]*2,color='black')
 a.set_xticks(range(len(genes)),genes);a.axhline(0,color='gray',ls='--');a.set_title(name,loc='left');a.set_ylabel('Within-donor expression contrast',fontsize=9);a.text(.99,.96,'Viewer normalized layer' if name=='Human pituitary' else 'log1p(CP10k)',ha='right',va='top',transform=a.transAxes,fontsize=8)
ax[0].legend(handles=[Line2D([0],[0],marker='o',ls='',color='#0072B2',label='Normal'),Line2D([0],[0],marker='o',ls='',color='#D55E00',label='Adjacent to disease')],fontsize=8,loc='upper left');save(fig,assetmap[8])
(F/'figure_assets.json').write_text(json.dumps(assetmap,indent=2));(F/'figure_alt_text.json').write_text(json.dumps(alt,indent=2))
copies={G/'six_trait_fixed_SNP.csv':'S18_six_trait_QSNP.csv',G/'two_direct_paths.csv':'S19_exploratory_joint_direct_paths.csv',R/'KARMA_FSHB_sentinel_replication.csv':'S20_KARMA_FSHB_replication.csv',R/'BBJ_independent_sentinel_validation.csv':'S21_BBJ_complete_sentinel_family.csv',R/'finngen_r12_full_phewas.csv':'S22_FinnGen_complete_PheWAS.csv',R/'ATAC_donor_pseudobulk.csv':'S23_ATAC_donor_peak_context.csv',R/'FSHB_motif_allele_predictions.csv':'S24_complete_motif_scores.csv'}
for f,name in copies.items():shutil.copy2(f,T/name)
for name in ['S.csv','V.csv','I.csv','sample_size_design.csv','h2_quality.csv','onefactor6_fit.csv','onefactor6_parameters.csv','allele_consistency_qc.json']:shutil.copy2(G/name,T/('S17_'+name))
pending='''# 第二批待整合清单

第一批为明确标记的作者审阅中间稿；V2与完整分析档案均保留。第二批必须基于已经完成的分析补齐下列结果，再统一核对摘要、讨论、图件与结论，不能把中间稿当作完成稿。

1. 八疾病单因子拟合较差、闭经/月经过少遗传力估计不稳定；六疾病模型为事后功效敏感性。补充两因子非负约束及边界结果。
2. 用LDSC估计误差相关后的HyPrColoc拆簇结果。更新第一批暂留的旧七情景Figure5与对应段落，不能只用未校正的全八病簇。
3. BBJ囊肿与脱垂阴性，以及BBJ区域共定位的严格先验限制。BBJ曾参与亚洲荟萃，不能重复计独立复制。
4. ATAC高比例未能可靠分类、可评价供者不足、增强子/启动子供者检验及深度校正联系弱。峰未被调用不是关闭。
5. deCODE/Fenland SomaScan FSHB阴性及完整FSH测量差异；核对不同平台的效应方向资料。
6. MVMR四结局均条件F<10及Q_A敏感性；不能解释朴素显著系数为独立激素作用。
7. 全PheWAS中其他/未明确生殖类FDR关联及多效性边界，完整4940项结果已保留。
8. 分祖源精细定位低分辨率、未形成可信集的拟合、混合亚洲缺匹配LD，不能称两因果变异已被区分。
9. 将新旧全部阴性与不确定结果、样本重叠与尺度限制统一纳入最终稿及配套材料；第一批没有删除V2既有阴性段落。
'''
(O/'stage2_pending_analyses.md').write_text(pending,encoding='utf8')
(O/'stage1_change_log_zh.md').write_text('# 第一批新增阳性结果\n\n本版是作者审阅阶段稿，未覆盖V2。新增Genomic SEM、独立KARMA与BBJ比较、完整PheWAS的显著谱、人垂体峰重叠及NR5A1序列预测。原有单细胞、激素及机制小综述保留，V2既有阴性结果未删除。\n\n新增结果已与方法、讨论、数据来源和参考文献联动。新增Figure4为SEM，Figure7为显著PheWAS谱；其余原7图保留并重排编号。共9图、32篇参考文献。\n\n第二批待补项见stage2_pending_analyses.md。\n',encoding='utf8')
manifest={'baseline':str(src.resolve()),'baseline_sha256':baseline_hash,'stage':'Stage 1 author-review draft; completed negative/sensitivity integration pending','changes':changes,'citation_order':mapping,'reference_count':len(records),'figure_count':len(assetmap),'abstract_words':len(re.sub(r'\*\*','',abstract).split())};(O/'stage1_manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8');print(json.dumps({'stage1_source':str(out.resolve()),'abstract_words':manifest['abstract_words'],'figures':len(assetmap),'refs':len(records)},ensure_ascii=False))
