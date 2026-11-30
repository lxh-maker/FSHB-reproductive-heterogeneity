"""Build a decision report and figures. Does not edit the manuscript."""
from pathlib import Path
import pandas as pd,numpy as np,json,shutil,hashlib
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator,FormatStrFormatter
from scipy.stats import norm
P=Path('analysis_cache/upgrade_v3');R=P/'results';G=P/'genomicsem';A=P/'ancestry';O=Path('analysis_outputs/revision3_for_selection');O.mkdir(parents=True,exist_ok=True);F=O/'figures';F.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':10,'axes.spines.top':False,'axes.spines.right':False,'svg.fonttype':'none'})
def save(fig,name):
 for ext in ['png','pdf','svg']:fig.savefig(F/(name+'.'+ext),dpi=400,bbox_inches='tight')
 plt.close(fig)
S=pd.read_csv(G/'S.csv',index_col=0).to_numpy();rg=S/np.sqrt(np.outer(np.diag(S),np.diag(S)));names=['Fibroid','PCOS*','Endometriosis','Prolapse','Ovarian cyst','Amenorrhea','Oligomenorrhea','Bleeding']
joint=pd.read_csv(G/'two_direct_paths.csv');j=joint[joint.SNP=='rs11031006']
fig,axs=plt.subplots(1,2,figsize=(12,5),gridspec_kw={'width_ratios':[1.2,1]},constrained_layout=True);ax=axs[0];im=ax.imshow(rg,vmin=-1,vmax=1,cmap='RdBu_r');ax.set_xticks(range(8),names,rotation=60,ha='right',fontsize=8);ax.set_yticks(range(8),names,fontsize=8)
for i in range(8):
 for k in range(8):ax.text(k,i,f'{rg[i,k]:.2f}',ha='center',va='center',fontsize=7,color='white' if abs(rg[i,k])>.65 else 'black')
ax.set_title('A. Genome-wide genetic correlation estimates\nValues >1 flag low-power estimation instability',fontsize=10);fig.colorbar(im,ax=ax,shrink=.7)
ax=axs[1];yy=np.arange(len(j));ax.errorbar(j.est,yy,xerr=1.96*j.SE,fmt='o',color='#0072B2',capsize=4);ax.axvline(0,ls='--',color='gray');ax.set_yticks(yy,['Common factor','PCOS direct path','Ovarian cyst direct path']);ax.xaxis.set_major_locator(MaxNLocator(5));ax.xaxis.set_major_formatter(FormatStrFormatter('%.2f'));ax.set_xlabel('Effective-sample standardized effect, rs11031006 G');ax.set_title('B. Exploratory six-trait decomposition',fontsize=10);ax.text(.02,.02,'Six-trait measurement model: CFI=0.996; SRMR=0.042\nQ_SNP=90.67 (5 df), P=4.85e-18\nTwo-direct-path model: chi-square P=0.726\nPCOS denotes historical source-GWAS diagnosis',transform=ax.transAxes,fontsize=8,va='bottom');ax.set_ylim(-.8,3.1);save(fig,'Genomic_SEM_summary')
at=pd.read_csv(R/'ATAC_donor_pseudobulk.csv');fig,axs=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
for ax,key,title in zip(axs,['enhancer_union','FSHB_promoter'],['Variant-overlapping called peaks','FSHB promoter called peaks']):
 z=at[at.target==key].copy();yy=np.arange(len(z));ok=z.n_peaks>0;ax.scatter(z.loc[ok,'log2_fold'],yy[ok],c=np.where(z.loc[ok,'n_gonadotroph']>=20,'#0072B2','#999999'),s=50);ax.axvline(0,ls='--',color='gray');ax.set_yticks(yy,[f'{r.donor} (G={r.n_gonadotroph}, O={r.n_other})' for r in z.itertuples()],fontsize=8);ax.set_xlabel('log2[(gonadotroph CPM + 0.5)/(other CPM + 0.5)]');ax.set_title(title,fontsize=10)
 for i,(_,r) in enumerate(z.iterrows()):
  if r.n_peaks==0:ax.text(.05,i,'Not in called-peak set',fontsize=8,color='gray')
 ax.invert_yaxis()
fig.suptitle('Predicted ATAC identities; six donors, only 2-3 evaluable for specificity\nMissing called peaks are unmeasured, not evidence of chromatin closure',fontsize=10);save(fig,'ATAC_donor_results')
hy=pd.read_csv(R/'hyprcoloc_LDSC_clusters.csv');hy=hy[hy.traits!='None'].dropna(subset=['traits']);labs=['FSHB','Leiomyoma','PMOS_historical_PCOS','Endometriosis','Genital_prolapse','Ovarian_cyst','Amenorrhea','Oligomenorrhea','Menstrual_bleeding'];mat=np.array([[int(x in t.split(', ')) for x in labs] for t in hy.traits]);fig,axs=plt.subplots(1,2,figsize=(12,4.5),gridspec_kw={'width_ratios':[2,1]},constrained_layout=True);axs[0].imshow(mat,vmin=0,vmax=1,cmap='Blues',aspect='auto');axs[0].set_yticks(range(len(hy)),[f'prior.c={r.prior_c:g}, cluster {r.iteration}' for r in hy.itertuples()],fontsize=8);axs[0].set_xticks(range(9),['FSHB','Fibroid','PCOS*','Endo','Prolapse','Cyst','Amen','Oligo','Bleed'],rotation=55,ha='right',fontsize=8);axs[0].set_title('Cluster membership with LDSC-derived error correlation',fontsize=10);axs[1].barh(range(len(hy)),hy.posterior_prob,color='#009E73');axs[1].set_yticks([]);axs[1].set_xlim(0,1);axs[1].invert_yaxis();axs[1].set_xlabel('Cluster posterior probability')
for i,r in enumerate(hy.itertuples()):axs[1].text(min(r.posterior_prob+.02,.96),i,f'{r.posterior_prob:.3f}',va='center',fontsize=8)
save(fig,'HyPrColoc_LDSC_sensitivity')
for name in ['cross_platform','full_phewas']:
 for ext in ['png','pdf','svg']:shutil.copy2(R/(name+'.'+ext),F/(name+'.'+ext))
ld=pd.read_csv(A/'two_variant_ancestry_LD.csv');s=pd.read_csv(A/'ancestry_susie_summary.csv');fig,axs=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True);axs[0].bar(ld.ancestry,ld.r2,color=['#D55E00','#009E73','#0072B2','#CC79A7']);axs[0].set_ylim(0,1.12);axs[0].set_ylabel('Reference r-squared');axs[0].set_title('rs11031005 vs rs11031006',fontsize=10)
for i,r in enumerate(ld.itertuples()):axs[0].text(i,r.r2+.02,f'{r.r2:.3f}\nn={r.n_reference}',ha='center',fontsize=8)
y=np.arange(len(s));axs[1].scatter(s.PIP_rs11031005,y,label='rs11031005',marker='o',color='#0072B2');axs[1].scatter(s.PIP_rs11031006,y,label='rs11031006',marker='s',color='#D55E00');axs[1].set_yticks(y,s.dataset.str.replace('_',' '),fontsize=8);axs[1].invert_yaxis();axs[1].set_xlabel('SuSiE PIP in common-variant sensitivity');axs[1].set_title('Low-resolution or null fits; no resolved causal SNP',fontsize=10);axs[1].legend(fontsize=8);save(fig,'Ancestry_finemapping_summary')
catalog=[
('N01','八疾病LDSC','完成','每个结局约113.65万HapMap3 SNP；取得S、36×36 V及I矩阵','闭经、月经过少h² Z<2；不能把LDSC截距换算成真实重叠人数','支撑所有跨病联合模型'),
('N02','八疾病单因子模型','完成，模型不佳','χ²=74.46/20，P=3.35e-8；CFI=0.905，SRMR=0.217','不能宣称八疾病均服从同一个充分拟合的因子','若采用SEM，应与敏感性一起交代'),
('N03','六疾病共同因子与Q_SNP','完成','CFI=0.996，SRMR=0.0418；rs11031006 Q=90.67/5，P=4.85e-18','排除两个低遗传力结局是事后功效敏感性；两个SNP并非独立复制','最值得考虑的主结果'),
('N04','疾病特异残余效应','完成','联合直接路径：PMOS/原PCOS β=-0.11905，P=2.58e-17；囊肿β=0.01971，P=6.03e-4','效应为统计标准化尺度，不是蛋白介导效应；直接路径模型为探索性选择','与Q_SNP一起考虑'),
('N05','两疾病组因子模型','完成，有边界约束','CFI=1，SRMR=0.0601；因子相关0.289','未约束时PCOS残余方差为负；约束后近零边界；仍受低功效结局影响','可选敏感性'),
('N06','LDSC误差相关校正HyPrColoc','完成','替换人为rho；FSHB簇随先验收缩，严格先验下核心为FSHB+PCOS+内异症','不支持稳定的八疾病共同簇；采样相关不等于遗传相关或重叠人数','若保留HyPrColoc，这项必须伴随报告'),
('N07','六供者人垂体ATAC','完成，细胞标注有限','候选变异落在3/6供者调用峰内；严格供者比较增强子2人P=.25，启动子3人P=.125','约81%查询细胞未可靠分类；缺峰不能当关闭；无供者基因型','定位背景，不宜写成特异增强子验证'),
('N08','同细胞RNA+ATAC联系','完成，未形成强连接','14279个质控后核；促性腺细胞内深度校正后增强子-RNA偏相关0.0262','同一位HF1供者；增强子-启动子偏相关-0.0084；不是物理接触或供者复制','可选择简述阴性/弱联系'),
('N09','TF基序改变','完成，计算预测','rs11031006 G>A令人NR5A1最高重叠位点得分增加4.90 bits','不是实测结合强度；SMAD/GATA许多候选位点背景证据弱；Smad4矩阵来自小鼠','只作机制语境，附完整矩阵结果'),
('N10','独立KARMA与跨平台蛋白','完成','KARMA rs11031006 A β=-.279168，SE=.0684347，P=5.17e-5，n=570；方向与UKB相同','仅预定SNP复制；不同平台/测量对象不能直接合并β；SomaScan FSHB阴性','值得考虑主文三角验证'),
('N11','独立BBJ结局与区域','完成，网页精度限制','内异症P=.0065、肌瘤P=9.3e-6；囊肿P=.74、脱垂P=.47；肌瘤PP4=.972/.774','与原EstBB/FinnGen分离；但BBJ参与其他亚洲随访荟萃；区域统计经舍入','建议正反结果一起考虑'),
('N12','完整分母PheWAS','完成','2 SNP×2470表型=4940测试；Bonferroni每SNP21项，均生殖相关；其他类别5项/变异达FDR','嵌套诊断非21次独立复制；其他类别含广义泌尿生殖；未显著不代表安全','值得考虑；宜替代仅Catalog阳性汇总'),
('N13','FSH/LH/睾酮MVMR','完成，条件弱工具','4结局各104工具；FSH条件F=.636-1.587，LH=.614-1.426，睾酮3.140-7.817','所有设定均低于10；不能确定三激素独立作用、不能作中介比例','保留为明确阴性诊断，不作阳性中介结论'),
('N14','分祖源精细定位','完成共同SNP集敏感性；联合模型未做','EUR两SNP r²=.992，EAS/SAS=1，AFR=.354；9数据集SuSiE均运行','非欧及独立队列分辨率低；亚洲混合结局缺匹配LD，不强作联合定位','可选；结论为尚未区分因果SNP'),
]
pd.DataFrame(catalog,columns=['编号','分析','完成情况','主要结果','限制','纳入建议']).assign(**{'你的选择':''}).to_csv(O/'analysis_catalog_zh.csv',index=False,encoding='utf-8-sig')
def table(df,cols=None):
 if cols:df=df[cols]
 d=df.fillna('').astype(str);lines=['| '+' | '.join(d.columns)+' |','| '+' | '.join(['---']*len(d.columns))+' |'];lines+=['| '+' | '.join(v.replace('|','/').replace('\n',' ') for v in row)+' |' for row in d.itertuples(index=False,name=None)];return '\n'.join(lines)
fits=[]
for fn,label in [('onefactor8_fit.csv','8疾病单因子'),('onefactor6_fit.csv','6疾病单因子'),('twofactor_nonnegative_fit.csv','7疾病两因子，非负约束')]:
 z=pd.read_csv(G/fn).iloc[0];fits.append({'模型':label,'χ²/df':f'{z.chisq:.3f}/{int(z.df)}','P':f'{z.p_chisq:.4g}','CFI':f'{z.CFI:.3f}','SRMR':f'{z.SRMR:.4f}'})
qq=pd.read_csv(G/'six_trait_fixed_SNP.csv');qtable=pd.DataFrame({'变异':qq.SNP,'共同因子β':qq.est.map(lambda x:f'{x:.5f}'),'SE':qq.SE.map(lambda x:f'{x:.5f}'),'Q_SNP':qq.Q_SNP.map(lambda x:f'{x:.3f}'),'df':qq.Q_SNP_df,'Q检验P':qq.Q_SNP_pval.map(lambda x:f'{x:.3g}')})
bt=pd.read_csv(R/'BBJ_independent_sentinel_validation.csv');bb=bt[bt.rsid=='rs11031006'];btab=pd.DataFrame({'结局':bb.phenostring,'A等位基因β':bb.beta,'SE':bb.sebeta,'P':bb.pval,'8项全局FDR':bb.FDR_eight_tests.map(lambda x:f'{x:.4g}')})
base=pd.read_csv('manuscript/tables/S3_FSHB_all_33_outcomes.csv');base=base[base.mr_fdr_global<.05];translations={'GCST90454204':'子宫肌瘤','GCST90454205':'PMOS/原PCOS','GCST90454213':'内异症','GCST90454214':'生殖器脱垂','GCST90454215':'卵巢囊肿','GCST90454219':'闭经','GCST90454220':'月经过少','GCST90454221':'月经异常出血'};base['结局']=base.outcome_accession.map(translations);base['位点比值OR（95%CI）']=[f'{r.mr_or:.3f} ({r.mr_or_lower:.3f}-{r.mr_or_upper:.3f})' for r in base.itertuples()];base['全局FDR']=base.mr_fdr_global.map(lambda x:f'{x:.3g}')
h2=pd.read_csv(G/'h2_quality.csv');h2['h²/SE']=h2.h2_effective_scale/h2.h2_se;h2=h2.round(4)
mr=pd.read_csv('manuscript/tables/strengthening_hormone_ld_mr_results.csv');mrt=mr[['hormone','outcome','nsnp','beta','se','p','fdr_primary','Q_p']].copy();mrt.columns=['激素','结局','SNP数','β','SE','P','FDR','异质性P'];mrt[['β','SE']]=mrt[['β','SE']].round(4)
for c in ['P','FDR','异质性P']:mrt[c]=mrt[c].map(lambda x:f'{x:.3g}')
cross=pd.read_csv(R/'cross_platform_published_evidence.csv');ct=pd.DataFrame({'队列':cross.cohort,'平台':cross.platform,'测量对象':cross.measurement,'队列N':cross.N_cohort,'位点N':cross.N_variant.fillna('').astype(str),'pQTL P':cross.p_pqtl.map(lambda x:f'{x:.3g}')})
report=f'''# FSHB全部分析结果与纳入选项

版本日期：2026年11月29日。用途：供作者选择分析内容，尚未写入或改动现有主稿。

## 一、先看最重要的变化

本轮最有价值的新增结果是：整体遗传结构可以包含共享易感成分，但FSHB位点对PMOS/历史PCOS与卵巢囊肿的效应，仍存在共同因子之外的方向差异。独立KARMA蛋白复制与BBJ疾病验证补充了外部证据。与此同时，真实采样相关校正后的HyPrColoc、ATAC和激素MVMR削弱了部分原先可能写得过强的机制解释。

本轮没有把“不显著”“模型不合格”或“数据条件不满足”改写成阳性验证。尚不能证明循环FSHB亚基本身是疾病的因果中介。

## 二、本轮14项分析总表

{table(pd.DataFrame(catalog,columns=['编号','分析','完成情况','主要结果','限制','纳入建议']))}

建议选择时按编号标记“主文/保留备查/不采用”。若采用一项方法，其决定结论的敏感性和阴性结果应一起交代，例如不能保留未校正的全疾病HyPrColoc共同簇，却省略采样相关校正后的拆簇结果。

## 三、N01-N05：Genomic SEM与疾病特异效应

### 1. 输入和尺度

下载八个疾病完整GWAS，每份约1827万至1830万行；过滤后每个约113.65万SNP进入HapMap3 LD-score分析。获得8×8遗传协方差S、36×36采样协方差V和8×8截距I。样本量使用EstBB和FinnGen各自有效样本量的总和，保留两个队列均有统计量的SNP。使用欧洲LD-score参考、200个区块jackknife、MAF≥0.01、排除MHC和歧义SNP。原始发布文件没有INFO列，不能额外实施INFO阈值。

效应和协方差采用一致的有效病例对照样本标准化尺度；不假设临床人群患病率。因此下列β不是log OR、不是血液FSHB浓度单位，也不是临床绝对风险。两个SNP的原始结果分别按T与G等位基因定向，不能与A/C定向的表格直接比正负而不对齐。

| 结局 | 有效样本标准化h² | SE | h²/SE |
| --- | --- | --- | --- |
'''
for r in h2.itertuples(index=False,name=None):report+='| '+ ' | '.join(str(v) for v in r[:4])+' |\n'
report+=f'''
闭经和月经过少h²/SE约1.68、1.65，估计不稳定；部分未约束遗传相关超过1，八疾病S矩阵因此需要平滑。这不代表真实相关可以超过1。

### 2. 因子模型拟合

{table(pd.DataFrame(fits))}

八疾病单因子模型不合适。排除上述两个低功效结局的六疾病分析是事后功效敏感性，不能改称预注册主分析。六疾病包括肌瘤、PMOS/历史PCOS、内异症、脱垂、囊肿和异常出血，模型拟合良好。六疾病SNP模型的平滑Z变化为0。

两因子模型采用用户提出的“结构/出血”与“排卵/月经稀少”分组，共7种诊断，不含脱垂。未约束模型出现PCOS负残余方差；非负约束后模型可拟合，PCOS残余方差位于接近零的边界，两因子相关约0.289。此结果作为敏感性，不能回避其边界和低功效问题。

### 3. 共同因子与Q_SNP

{table(qtable)}

在拟合合格的六疾病测量模型中，两个位点都不能仅用共同因子路径解释。rs11031005/6在欧洲参考LD极高，属于同一位点的相关证据，不能算两次独立复现。八疾病模型也提示异质性，但因测量模型拟合不佳，不宜作为首要解释。

### 4. 逐疾病直接路径和联合路径

先进行每次只允许一个疾病具有直接路径的12项检验：PCOS FDR=2.26×10^-17，囊肿FDR=1.32×10^-4；其他4种疾病的直接路径未通过FDR。

随后探索性联合允许PCOS和囊肿直接路径。rs11031006结果为：共同因子β=0.04191，SE=0.00291；PCOS直接路径β=-0.11905，SE=0.01406，P=2.58×10^-17；囊肿直接路径β=0.01971，SE=0.00575，P=6.03×10^-4。联合模型χ²=13.158，df=17，P=0.726；无SNP层面警告、无平滑改变。

可以支持：在该统计模型中，位点效应并不完全由共同易感性解释。不能支持：已经定位到FSHB蛋白介导的分子通路，或PCOS与囊肿存在被证明的相反治疗响应。联合直接路径是根据前一步结果提出的探索模型，需要后续数据检验。

![Genomic SEM](figures/Genomic_SEM_summary.png)

## 四、N06：用LDSC估计采样相关后，HyPrColoc发生什么变化

以跨疾病LDSC截距构建有效误差相关矩阵，蛋白与疾病因队列来源不同将重叠部分设为0；此工作矩阵替代原来人为设置的0.20/0.50情景。它估计的是误差相关的合成量，不能单独拆成真实共享人数和表型相关，也不能用遗传相关矩阵替代。该相关矩阵本身正定，数值修复最大约1.2×10^-15。

| 条件先验 | 包含FSHB的簇 | 后验 | 其他主要簇 |
| --- | --- | --- | --- |
| 0.020 | FSHB、PCOS、内异症、闭经、月经过少、异常出血 | 0.8147 | 肌瘤+囊肿：0.9011 |
| 0.010 | FSHB、PCOS、内异症、月经过少 | 0.7874 | 肌瘤+囊肿：0.8200 |
| 0.005 | FSHB、PCOS、内异症 | 0.8377 | 月经过少+异常出血：0.7171 |

原先“FSHB与八疾病固定共同簇”的说法不能继续成立。更稳妥的结果是：共享局部信号的聚类依赖先验和误差相关处理；FSHB、PCOS、内异症构成较稳定核心。此分析与Genomic SEM并不矛盾：局部信号共享不要求疾病效应方向一致，也不等同于全基因组共同因子。

![HyPrColoc](figures/HyPrColoc_LDSC_sensitivity.png)

## 五、N07-N09：人垂体ATAC、同细胞multiome与基序

### 1. 数据与细胞标注

使用[GSE178451](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178451)六位独立供者的峰矩阵，并用HF1同细胞RNA+ATAC作为标注参考。HF1参考与六供者中的HF1为同一人，不能计成第七位独立供者。来源：[HCA公开项目](https://explore.data.humancellatlas.org/projects/48f60534-ba4e-45bc-aa5b-6d3a6c45962e)。

参考multiome原有15024核，过滤后14279核。RNA聚类和标志物使用LHB/GNRHR/NR5A1/CGA等，排除FSHB；ATAC分类器排除整个FSHB局部区域，减少以被检验峰定义细胞类型的循环。六供者共33073个满足所用峰计数阈值的核，预测促性腺细胞1664个、其他可靠类型4474个，26935个未能可靠归类，约81%。此高比例未分类及单参考供者限制了细胞特异结论。标注为重分析预测，不是原作者细胞标签。

### 2. 峰重叠和供者汇总

rs11031005和rs11031006均落在HFA1、HFA2、HMA1三位供者调用的峰内；其余三位的峰矩阵没有该特征，不能据此写作“染色质关闭”。FSHB启动子调用峰覆盖HFA1、HFA2、HFA3、HMA1。

要求促性腺细胞及其他细胞各≥20后，增强子只剩2名可评价供者，均为正向富集，单侧Wilcoxon P=0.25；启动子剩3名，均正向，P=0.125。HFA2促性腺细胞只有12个，未进入严格比较。统计单位为供者，未用成千上万个细胞伪造独立生物学重复。现有结果不足以宣称“人垂体促性腺细胞特异增强子已得到验证”。

![ATAC](figures/ATAC_donor_results.png)

### 3. 增强子—启动子/FSHB RNA联系

同一HF1供者中，全部细胞的未校正增强子—FSHB RNA Spearman r=0.128；促性腺细胞内r=0.0516。控制RNA测序深度、ATAC峰计数深度和RNA簇后，全部细胞偏秩相关r=0.0279，促性腺细胞内r=0.0262。增强子—启动子偏秩相关分别为0.0055和-0.0084，接近零。

因此本次没有得到稳健的增强子—启动子共开放联系。这里只是同细胞测量关联，未运行完整Cicero图谱，也没有Hi-C/染色质接触或供者基因型；不能改称物理环化、等位基因特异开放或遗传变异到靶基因的因果证明。细胞级P值不作为独立供者机制检验。

### 4. 转录因子基序

对GRCh38参考序列及两个替换等位基因，用JASPAR NR5A1、SMAD2、SMAD3、Smad4、GATA2、GATA3矩阵扫描。rs11031006 G>A使人NR5A1重叠位点从TTCAGGGTCAA变为TTCAAGGTCAA，PWM得分9.28→14.18 bits，增加4.90 bits。rs11031005对NR5A1得分增加2.66 bits，但两种序列的位点背景支持均弱于rs11031006。

SMAD/GATA结果包含得分改变，但若原/替换序列本身不接近强基序，不能只根据变化绝对值大就报告结合改变；完整12行结果已保留。Smad4矩阵来自小鼠，单独标明。PWM差异不是实测亲和力倍数，更不是新做的SF1结合实验。相关实验机制小综述可继续作为外部文献证据，不能改为本研究实验结果。

## 六、N10：独立蛋白复制及跨平台三角验证

从[KARMA原始公开cis-pQTL](https://zenodo.org/records/8387905)重新提取FSHB统计量：rs11031006 A/G，β=-0.279168，SE=0.0684347，P=5.17107×10^-5，位点n=570（队列总人数598），F约16.64。方向与UKB-PPP中A降低Olink FSHB一致。rs11031005 C的β=-0.296519，P=6.43×10^-5；本队列的lead rs11031002 β=-0.299608，P=2.44×10^-5。

这是独立女性队列的预定SNP蛋白效应复制，不是新的全基因组显著发现。UKB与KARMA的β单位、变换及年龄/激素环境未统一，不能直接合并成一个跨队列效应。

{table(ct)}

其余平台的数值来自[British Journal of Cancer原文及补充表5](https://www.nature.com/articles/s41416-025-03143-w)。其中FSHB亚基在deCODE和Fenland SomaScan为阴性，完整FSH复合物在Fenland、INTERVAL、KORA有相关证据。Fenland不是“芬兰队列”。这些SomaScan结果为公开文献定量整理，尚未独立重提原始pQTL β；效应等位基因在该表中未完整给出，不能假装已全部方向对齐。

这组结果支持“测量层级与平台影响遗传信号解释”，不支持“所有平台均复现”。NR5A1序列预测方向与Olink FSHB效应方向不同，也不宜直接解释为循环FSHB因果中介。

![Cross platform](figures/cross_platform.png)

## 七、N11：真正独立于发现结局的BBJ验证

使用BBJ-only结果，原发现结局为EstBB+FinnGen R7；BBJ与其分离。该队列并非一套新的欧洲同祖源验证；且BBJ参与已用过的部分亚洲荟萃，因此不能再把BBJ与含BBJ的亚洲荟萃算成两次独立重复。

{table(btab)}

内异症1786例/80975对照；囊肿2896例/79865对照；肌瘤14475例/65733对照；脱垂423例/82338对照。两个候选SNP×四结局共8项进行FDR校正，内异症与肌瘤仍通过，囊肿和脱垂未通过。A等位基因在内异症、肌瘤的方向与发现数据相符。

补充区域单信号ABF共定位，475个共同SNP、欧洲蛋白对日本结局：肌瘤PP4=0.9717（p12=10^-5）与0.7745（10^-6）；内异症0.4898/0.0876；囊肿0.0398/0.0041；脱垂0.0511/0.0054。只有肌瘤在主先验下较强，严格先验低于0.8，不能写成双先验均稳健。

BBJ网页/区域接口β和SE经过舍入，且以上是跨祖源共同SNP集合分析。已核查原始ZIP目录，单个常染色体gzip超过1.55GB；本轮未下载该完整原始文件，因此不应把网页统计当作未舍入完整精度精细定位。相关限制随结果保留。

## 八、N12：完整PheWAS

FinnGen R12默认变异接口只提供P<0.05的完整数值；本轮逐一补取其余阴性表型，两个SNP均得到2470个有效P，共4940项、无缺失。全局Bonferroni阈值0.05/4940=1.012×10^-5，另做全局BH-FDR。

每个SNP有21项达到全局Bonferroni，均为明确生殖相关表型；共有42个“变异—表型”组合、21个唯一表型。每个SNP的BH-FDR结果为29项生殖相关、5项其他/未明确生殖分类；这5项包括冠脉粥样硬化、背部/椎间盘或脊柱病及广义泌尿生殖诊断，P约9×10^-5至5×10^-4，未达Bonferroni。

两个SNP全表型β的Spearman相关0.99992，表型谱几乎相同，不能视为两套独立证据。分类规则及全部标签已公开在CSV；“其他”不能简单等同于确定的非生殖组织效应。内异症亚型及其他嵌套诊断不是21次独立复现，未出现Bonferroni显著非生殖结果也不能证明靶点安全或排除多效性。

![PheWAS](figures/full_phewas.png)

## 九、N13：激素多变量MR

取得联合工具对FSH、LH、睾酮全部交叉效应，使用欧洲503人真实LD、r²<0.001/10Mb进行联合工具筛选。暴露完整矩阵105 SNP，四个结局各有104个可对齐工具。计算条件F、Q_A、IVW、留一法，并在暴露效应误差相关rho=-0.25/0/0.25/0.50下重复。

| 激素 | rho=0时条件F | 四种设定范围 | 判断 |
| --- | --- | --- | --- |
| FSH | 0.795 | 0.636-1.587 | 条件弱工具 |
| LH | 0.758 | 0.614-1.426 | 条件弱工具 |
| 睾酮 | 3.922 | 3.140-7.817 | 条件弱工具 |

四种结局使用同一完整工具集合，所以条件F相同。误差相关是敏感性设定，未从个体数据估计。虽然部分朴素MVMR系数P值小，但条件强度全部不足，不能用这些系数宣称独立激素效应或中介比例。Q_A在rho=0.50时部分结局仍有异质性。保留完整系数及留一法数据，作为方法诊断。

此前已完成的单激素MR仍可作为探索性内分泌路径分析，见下方既有结果；它们与MVMR的识别条件不同，不能相互替代。

## 十、N14：多祖源精细定位的实际结果

从1000G高覆盖基因型构建共同SNP集合的EUR503、AFR661、EAS504、SAS489参考。两候选SNP的LD如下：

{table(ld[['ancestry','n_reference','r2']].round(4).rename(columns={'ancestry':'祖源','n_reference':'参考人数','r2':'r²'}))}

非洲参考在理论上可区分两位点，但现有非洲蛋白和疾病证据弱。9个数据集均运行祖源匹配SuSiE；以下是参考覆盖、常见SNP集合敏感性，尚非各队列全部变异的最终精细定位：

{table(s[['dataset','n_variants','n_credible_sets','credible_set_sizes','PIP_rs11031005','PIP_rs11031006']].round(4).rename(columns={'dataset':'数据','n_variants':'SNP数','n_credible_sets':'可信集数','credible_set_sizes':'集合大小','PIP_rs11031005':'rs11031005 PIP','PIP_rs11031006':'rs11031006 PIP'}))}

CSA蛋白、BBJ肌瘤及KARMA分别形成21、30、41变异可信集，仍未解析成单一候选；其余数据集未形成符合所用纯度/覆盖设置的可信集。PIP全为0的空模型没有“top SNP”，已专门修正输出，不能把第一行变异当发现。RSS mismatch范围约0.0008-0.0676，较低也不等于模型无误。

混合东亚/南亚肌瘤GWAS保留完整区域，但没有把单一EAS或SAS LD硬套给混合队列，也没有实施假定跨祖源共享单一因果效应的联合模型。需要各祖源分开汇总统计、适配LD及更强信号才能完成决定性的联合跨祖源定位。目前结论为：尚不能用这些新增数据区分rs11031005与rs11031006，也不能推翻或独立确认欧洲蛋白的二变异可信集。

![Ancestry](figures/Ancestry_finemapping_summary.png)

## 十一、既有研究结果也一并列出，供整篇取舍

### A01. 33结局全蛋白筛选

1624个可工具化蛋白、33个结局、53498次测试；全局FDR得到35个蛋白—结局组合、22个蛋白、16个结局。FSHB出现8次、RSPO3四次、TFPI三次、FGF5两次。先分别筛选、再跨疾病总结的设计保留，不是预先只挑FSHB。完整53498行结果已作为既有表S4保留。

### A02. FSHB八结局位点比值

{table(base[['结局','位点比值OR（95%CI）','全局FDR']])}

这些OR为以蛋白测量方向标定的单个位点比值，不是已证明的循环FSHB蛋白治疗效应；八疾病不是八次独立验证。

### A03. 区域共定位及LD修复

四个FSHB对通过±100kb/±500kb及双先验的单信号共定位。进一步UKB大型LD多信号分析中，内异症、囊肿在严格先验较稳；五种LD修复下严格PP4范围：内异症0.985214-0.985218，囊肿0.912011-0.912049，肌瘤0.533375-0.533413，异常出血0.776940-0.777065。欧洲蛋白可信核心为rs11031005/rs11031006。模型收敛及修复后稳定不等于排除LD不匹配。

### A04. 既有复制、反向MR和样本来源

UKB非重叠蛋白复制样本17806人，rs11031006 A β=-0.136993，SE=0.0104668，与发现方向相符；仍是同平台同生物库。FinnGen R12与原R7部分重叠，不能叫独立结局验证。反向MR排除FSHB区域后，肌瘤P=.554、内异症P=.898、囊肿P=.928；异常出血无合格工具，不能当作阴性反证。结局33病原发现来自EstBB+FinnGen R7，源表未含UKB，不能沿用评审中“原发现结局包含UKB”的错误前提；后续激素及UKB参与的验证设计另有重叠风险。

### A05. 既有人类RNA供者分析

人垂体28330细胞、9供者、1990个促性腺细胞：FSHB等定位方向在9/9供者一致，FSHB供者单侧P=.001953。正常组织限定4供者及女性限定4供者虽方向一致，P=.0625，未显著。垂体是已归一化公开表达矩阵的定向重分析，不是原始读段重建。

独立卵巢单核数据42568核、8供者：FSHR在8/8供者向颗粒细胞富集，P=.003906，FDR=.008464；CYP19A1较弱支持；LHCGR未形成同样复制。早期5供者卵巢数据只有3供者满足目标细胞数条件，不能把所有细胞当独立重复。以上为定位一致性，不能冒充疾病状态机制验证；细胞注释使用标志基因的循环风险需保留。

### A06. 已完成的单激素MR全部16项

{table(mrt)}

FSH四结局均逆向，不能与FSHB位点总效应直接拼成普通同向中介；LH-肌瘤异质性很强，随机效应P不显著。睾酮在肌瘤、内异症的信号较一致；雌二醇四结局未显著。孕酮没有满足筛选标准的第二阶段工具，不能算零效应。此前中介百分比已取消，不能恢复成已验证比例。

### A07. 公开实验机制小综述

原稿“变异—增强子—SF1/FSHB转录—FSH轴—生殖疾病”段落已写，是外部实验文献综合。公共报告包括增强子标记、SF1结合、报告基因、区域删除及动物点突变；不同物种、删除与点突变、组织转录与循环蛋白测量层级不能混同。本轮ATAC/基序分析只能补上下文，不能把这一链条升级为本研究完成的实验验证。

## 十二、文件导航与建议取舍

本文件用于选择，尚未整合进论文。最值得优先讨论的组合是N03-N04的位点异质性、N10的独立蛋白复制、N11的独立正反结局和N12的完整分母PheWAS。N06会改变已有共享簇的表述；若保留HyPrColoc应如实反映。N07-N09与N13-N14主要定义机制及因果识别边界，不能作为堆叠的阳性证明。

全部数据表见tables目录，CSV保留完整精度；Word中的数值为便于阅读的舍入。figures包含6组PNG/PDF/SVG；scripts包含本轮代码；manifest.json给出校验和与来源。既有稿件作者、声明、代码永久DOI和逐页排版核查等仍是独立投稿事项，本轮未虚构或代填。
'''
(O/'FSHB_analysis_results_for_selection_20261129.md').write_text(report,encoding='utf8')
# Keep all numerical results, plus selected existing tables, separate from the manuscript.
T=O/'tables';T.mkdir(exist_ok=True)
for parent,prefix in [(R,'new_'),(G,'SEM_'),(A,'ancestry_')]:
 for f in parent.iterdir():
  if f.is_file() and (f.suffix=='.csv' or f.name.endswith('.csv.gz') or f.name.endswith('_qc.json') or f.name in ['upgrade_validation.json','atac_analysis_design.json']):
   if f.name.endswith('_LD.csv.gz') or f.name.endswith('_genotypes.csv.gz'):continue
   shutil.copy2(f,T/(prefix+f.name))
for f in Path('manuscript/tables').glob('*.csv'):
 if f.name.startswith(('S1_','S2_','S3_','Table1_','strengthening_single_cell_donor_tests','strengthening_hormone_ld_mr_results')):shutil.copy2(f,T/('existing_'+f.name))
C=O/'scripts';C.mkdir(exist_ok=True)
for f in Path('scripts').glob('*'):
 if f.is_file() and f.name[:2].isdigit() and 67<=int(f.name[:2])<=90:shutil.copy2(f,C/f.name)
manifest={'date':'2026-11-29','purpose':'Results for author selection, main manuscript unchanged','source_urls':['https://zenodo.org/records/8387905','https://pheweb.jp/variant/11:30226528-G-A','https://r12.finngen.fi/','https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE178451','https://explore.data.humancellatlas.org/projects/48f60534-ba4e-45bc-aa5b-6d3a6c45962e','https://www.nature.com/articles/s41416-025-03143-w','https://github.com/GenomicSEM/GenomicSEM','https://github.com/WSpiller/MVMR','https://jaspar.elixir.no/','https://rest.ensembl.org/'],'files':{str(f.relative_to(O)):hashlib.sha256(f.read_bytes()).hexdigest() for f in O.rglob('*') if f.is_file() and f.name!='manifest.json'}}
(O/'manifest.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8');print('RESULTS_REPORT',O.resolve(),'words',len(report),'tables',len(list(T.iterdir())),flush=True)
