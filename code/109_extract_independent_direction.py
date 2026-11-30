"""External PCOS sentinel evidence with cohort and orientation audits."""
from pathlib import Path
import xml.etree.ElementTree as ET
import re,json,math,tarfile,io,hashlib
import pandas as pd,numpy as np
from scipy.stats import norm
O=Path('analysis_cache/independent_direction');r=ET.parse(O/'Day2015_fulltext.xml').getroot()
t=next(t for t in r.findall('.//table-wrap') if t.get('id')=='t1')
row=next(x for x in t.findall('table/tbody/tr') if 'rs11031006' in ''.join(x.itertext()));cells=[''.join(c.itertext()).strip() for c in row]
assert cells[2]=='rs11031006' and cells[3]=='A/G/0.14',cells
foot=' '.join(t.find('table-wrap-foot').itertext());assert 'risk increasing' in foot
arms=['23andMe discovery','Rotterdam-criteria follow-up','NIH-criteria follow-up','Combined nonoverlapping participants']
rows=[]
for i,arm in enumerate(arms):
 vals=re.findall(r'[\d.]+',cells[4+2*i]);assert len(vals)==3,vals
 odds,lo,hi=map(float,vals);p=float(cells[5+2*i].replace('−','-'))
 rows.append(dict(study='Day et al. 2015',rsid='rs11031006',effect_allele='A',other_allele='G',trait='PCOS (historical diagnostic definitions)',arm=arm,OR=odds,CI_lower=lo,CI_upper=hi,P=p,beta_log_OR=math.log(odds),SE_approx_from_rounded_CI=(math.log(hi)-math.log(lo))/3.92,estimate_precision='Published rounded OR and CI; displayed intervals preserved; derived SE is approximate, not original GWAS SE',source_DOI='10.1038/ncomms9464',source_table='Table 1',primary_external_comparison=i==3,independence='No EstBB/EGCUT, FinnGen, UKB or BBJ source cohort; source-defined cohorts only',cohort_overlap_note='Two follow-up diagnostic arms share deCODE cases; do not meta-analyze arms with each other or with their combined result'))
d=pd.DataFrame(rows);d['cases']=[5184,1875,861,7229];d['controls']=[82759,np.nan,np.nan,181645]
d.to_csv(O/'Day2015_PCOS_all_arms_A.csv',index=False)
methods={}
for sec in r.findall('.//sec'):
 title=sec.find('title')
 if title is not None and ''.join(title.itertext()) in ['Discovery phase','Follow-up studies']:methods[''.join(title.itertext())]=' '.join(sec.itertext())
(O/'Day2015_cohort_audit.json').write_text(json.dumps({'source_DOI':'10.1038/ncomms9464','source_PMC':'PMC4598835','table_allele_definition':foot,'cohorts':['23andMe','deCODE','Rotterdam','Boston'],'source_methods':methods,'comparison':'External source GWAS association lookup, not a new GWAS or newly discovered PCOS association. Published combined comparison is used once.','sample_overlap_assessment':'Expected zero with primary EstBB/FinnGen sources by named-cohort provenance; participant identifiers unavailable.'},indent=2))
# A commonly reused 2018 summary resource is NOT a fully independent validation:
# it contains EGCUT/EstBB and reuses several Day2015 cohorts.
tar=O/'PCOS_summary_data_24012019.tar.gz';extract=[]
if tar.exists():
 with tarfile.open(tar,'r:gz') as z:
  for m in z.getmembers():
   if not m.isfile() or not m.name.endswith('.txt') or 'README' in m.name:continue
   f=z.extractfile(m)
   for chunk in pd.read_csv(f,sep=r'\s+',chunksize=300000):
    col='MarkerName';hit=chunk[col].astype(str).isin(['rs11031005','rs11031006','11:30226356','11:30226528'])
    if hit.any():
     v=chunk[hit].copy();v['rsid']=v[col].map({'rs11031005':'rs11031005','rs11031006':'rs11031006','11:30226356':'rs11031005','11:30226528':'rs11031006'});v['source_file']=m.name;v['independent_of_discovery']=False;v['cohort_limitation']='Includes EGCUT/EstBB; do not label fully independent. Top-10000 file additionally includes 23andMe; the full file excludes 23andMe.';extract.append(v)
 if extract:pd.concat(extract,ignore_index=True).to_csv(O/'Day2018_two_candidates_PARTLY_OVERLAPPING.csv',index=False)
# Retain original 2025 cohort metadata and available European/EAS evidence.
xlsx=O/'PCOS2025_supplementary_tables.xlsx'
if xlsx.exists():
 x=pd.ExcelFile(xlsx);st2=pd.read_excel(x,sheet_name='ST2',header=2);st14=pd.read_excel(x,sheet_name='ST14',header=2)
 for sheet,df in [('ST2',st2),('ST14',st14)]:
  hit=df.astype(str).apply(lambda c:c.str.contains('rs1103100[56]',regex=True)).any(axis=1)
  df[hit].to_csv(O/('PCOS2025_'+sheet+'_candidate_rows_NATIVE_ORIENTATION.csv'),index=False)
 # Source table ST14 does not provide EAS association SE/P. Its sign alone
 # cannot be promoted to a significance test or its between-ancestry P reused.
 audit={'source_DOI':'10.1038/s41588-025-02393-x','Chinese_only':'12,419 cases; 34,235 controls in ASA, CHB, ASI and SNP6. Distinct from mixed file.','European_or_mixed':'Includes FinnGen and Cambridge/EGCUT resources; not fully independent of discovery or Day2015.','ST14_limitation':'beta_eas and beta_eur are native signed coefficients; P_diff_beta tests ancestry difference, NOT PCOS association; no EAS SE/P is supplied for this row. Do not use it as the validation P.','candidate_rs11031005_native_EAS_beta':float(st14[st14.SNP.eq('rs11031005')].iloc[0].beta_eas)}
 (O/'PCOS2025_independence_audit.json').write_text(json.dumps(audit,indent=2))
primary=d[d.primary_external_comparison].iloc[0];bb=pd.read_csv('analysis_cache/upgrade_v3/results/BBJ_independent_sentinel_validation.csv').query("rsid=='rs11031006'")
result=[dict(study='Day2015 combined',trait='PCOS',rsid='rs11031006',effect_allele='A',OR=primary.OR,CI_lower=primary.CI_lower,CI_upper=primary.CI_upper,P=primary.P,cases=7229,controls=181645,evidence='Published independent sentinel association; rounded OR/CI',source_DOI=primary.source_DOI)]
for v in bb.itertuples():
 result.append(dict(study='BBJ only',trait=v.phenostring,rsid=v.rsid,effect_allele='A',OR=math.exp(v.beta),CI_lower=math.exp(v.beta-1.96*v.sebeta),CI_upper=math.exp(v.beta+1.96*v.sebeta),P=v.pval,cases=v.num_cases,controls=v.num_controls,evidence='Direct BBJ-only lookup; rounded beta/SE; includes all four prespecified diagnoses',source_DOI='10.1038/s41588-021-00931-x'))
pd.DataFrame(result).to_csv(O/'Independent_direction_PCOS_and_all_BBJ.csv',index=False)
md='''# 独立反方向疾病证据

## 核实结果

同一rs11031006-A等位基因在Day等2015年PCOS GWAS中增加风险：合并OR=1.16，95%CI 1.11–1.22，P=1.3×10⁻⁹，7,229病例/181,645对照。原表明确A为效应/风险等位基因。研究来源为23andMe、deCODE、Rotterdam和Boston，不含原发现EstBB或FinnGen；这是按队列来源判断独立，不能逐个参与者核对。两个临床随访诊断组有病例重叠，合并分析已去重，不能再次把各组当独立研究合并。

23andMe发现OR=1.11（1.05–1.18）、P=2.9×10⁻⁴；Rotterdam标准随访OR=1.25（1.14–1.37）、P=4.4×10⁻⁶；NIH标准随访OR=1.29（1.11–1.52）、P=0.0014。所有组A方向一致。主文仅把去重合并结果计为一项外部PCOS支持。

相同A等位基因在BBJ-only内异症和肌瘤降低风险，分别OR约0.733和0.819，与独立PCOS的1.16方向相反。BBJ囊肿、脱垂阴性完整保留。因此可以补充跨独立来源的方向分化支持，但不能把它称为新发现的PCOS关联、新的原始GWAS或全区域独立共定位。闭经/月经过少尚未取得同等质量的独立复制，不应类推为全部反方向结局均已重复。

## 避免错误独立性标签

2018年常用PCOS荟萃包含EGCUT/EstBB，且复用2015年的多个队列；即使排除23andMe，也不等于排除了EstBB。2025年研究的欧洲和混合荟萃含FinnGen/Cambridge等来源，同样不作为全独立结果。中国人群单独文件有独立性，但只有实际提取到候选SNP统计量后才能作正式检验。Supplementary Table 14的P_diff_beta是祖源差异P，不能替代中国PCOS关联P。

原文：Day FR, Hinds DA, Tung JY, et al. Causal mechanisms and balancing selection inferred from genetic associations with polycystic ovary syndrome. Nature Communications. 2015;6:8464. https://doi.org/10.1038/ncomms9464

公开原文表、XML、队列审计、全部分组与BBJ比较均随本结果归档。置信区间为公开表的舍入值，未冒充原始全精度系数。
'''
(O/'Independent_direction_results_zh.md').write_text(md,encoding='utf8')
print(d[['arm','OR','CI_lower','CI_upper','P','cases','controls']].to_string(index=False));print('INDEPENDENT_DIRECTION_EXTRACTED')
