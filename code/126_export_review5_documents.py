"""Bundled-runtime DOCX export, human-readable diagnostics and author forms."""
from pathlib import Path
import re,json,csv,hashlib
import numpy as np
from docx import Document
from docx.shared import Inches,Pt,RGBColor
from docx.oxml import OxmlElement
from docx.oxml.ns import qn
from docx.image.image import Image
O=Path('manuscript/review5');M=json.loads((O/'revision_manifest.json').read_text(encoding='utf8'))
M['main_text_words_excluding_abstract_refs_legends']=4891;M['reference_count']=37;M['supplementary_table_families']=30
def newdoc():
 d=Document();s=d.sections[0];s.page_width=Inches(8.27);s.page_height=Inches(11.69);s.top_margin=s.bottom_margin=Inches(.8);s.left_margin=s.right_margin=Inches(.75)
 for n in ['Normal','Title','Heading 1','Heading 2','Caption']:
  st=d.styles[n];st.font.name='Times New Roman';st.font.color.rgb=RGBColor(0,0,0);st.element.get_or_add_rPr().rFonts.set(qn('w:eastAsia'),'Microsoft YaHei');st.paragraph_format.widow_control=True
  for a in ['asciiTheme','hAnsiTheme','eastAsiaTheme','cstheme']:
   rf=st.element.get_or_add_rPr().rFonts
   if qn('w:'+a) in rf.attrib:del rf.attrib[qn('w:'+a)]
 d.styles['Normal'].font.size=Pt(11);d.styles['Normal'].paragraph_format.line_spacing=1.12;d.styles['Normal'].paragraph_format.space_after=Pt(6)
 d.styles['Title'].font.size=Pt(18);d.styles['Title'].font.bold=True
 for n,z in [('Heading 1',14),('Heading 2',12)]:
  st=d.styles[n];st.font.size=Pt(z);st.font.bold=True;st.paragraph_format.keep_with_next=True;st.paragraph_format.space_before=Pt(11);st.paragraph_format.space_after=Pt(5)
 foot=s.footer.paragraphs[0];foot.alignment=2;el=OxmlElement('w:fldSimple');el.set(qn('w:instr'),'PAGE');foot._p.append(el)
 ln=OxmlElement('w:lnNumType');ln.set(qn('w:countBy'),'1');ln.set(qn('w:restart'),'continuous');s._sectPr.append(ln)
 for root in [d.element,d.styles.element]:
  for b in list(root.iter(qn('w:pBdr'))):b.getparent().remove(b)
 d.core_properties.author='';d.core_properties.comments='';return d
def paragraph(d,text,style=None):
 p=d.add_paragraph(style=style)
 for i,x in enumerate(re.split(r'\*\*(.*?)\*\*',text.replace('\n',' '))):
  r=p.add_run(x);r.bold=bool(i%2)
 return p
def block(d,b):
 if b.startswith('# '):return paragraph(d,b[2:],'Title')
 if b.startswith('### '):return paragraph(d,b[4:],'Heading 2')
 if b.startswith('## '):return paragraph(d,b[3:],'Heading 1')
 if re.match(r'^\d+\. ',b):
  for x in b.split('\n'):paragraph(d,x)
 else:return paragraph(d,b)
def fig(d,path,caption,alt,title,maxheight=6.8):
 im=Image.from_file(str(path));w=min(6.75,maxheight*im.px_width/im.px_height)
 shape=d.add_picture(str(path),width=Inches(w));shape._inline.docPr.set('descr',alt);shape._inline.docPr.set('title',title)
 p=d.paragraphs[-1];p.paragraph_format.keep_with_next=True;p.paragraph_format.space_after=Pt(5)
 c=paragraph(d,caption);c.paragraph_format.keep_together=True;c.paragraph_format.space_after=Pt(10)
 for r in c.runs:r.font.size=Pt(9)
def table(d,headers,rows,widths=None):
 t=d.add_table(rows=1,cols=len(headers));t.autofit=False
 if widths:
  for col,w in zip(t.columns,widths):col.width=Inches(w)
 for j,h in enumerate(headers):t.rows[0].cells[j].text=h
 for row in rows:
  for c,v in zip(t.add_row().cells,row):c.text=str(v)
 for i,row in enumerate(t.rows):
  for cell in row.cells:
   cell.vertical_alignment=1;tcPr=cell._tc.get_or_add_tcPr();borders=OxmlElement('w:tcBorders')
   for side in ['top','left','bottom','right']:
    el=OxmlElement('w:'+side);el.set(qn('w:val'),'single');el.set(qn('w:sz'),'4');el.set(qn('w:color'),'D9D9D9');borders.append(el)
   tcPr.append(borders);sh=OxmlElement('w:shd');sh.set(qn('w:fill'),'DFEAF2' if i==0 else ('F4F6F8' if i%2==0 else 'FFFFFF'));tcPr.append(sh)
   mar=OxmlElement('w:tcMar')
   for side in ['top','left','bottom','right']:
    z=OxmlElement('w:'+side);z.set(qn('w:w'),'90');z.set(qn('w:type'),'dxa');mar.append(z)
   tcPr.append(mar)
   for p in cell.paragraphs:
    p.paragraph_format.space_after=Pt(3);p.paragraph_format.space_before=Pt(3);p.paragraph_format.line_spacing=1.05
    for r in p.runs:r.font.size=Pt(9);r.bold=i==0
  if i==0:
   repeat=OxmlElement('w:tblHeader');row._tr.get_or_add_trPr().append(repeat)
 return t

src=(O/'FSHB_review5_revised.md').read_text(encoding='utf8');body,leg=src.split('## Figure legends\n\n');captions={int(k):v for k,v in re.findall(r'\*\*Figure (\d+)\.(.*?)(?=\n\n\*\*Figure |\Z)',leg,re.S)}
captions={k:f'**Figure {k}. '+v.strip() for k,v in captions.items()};assets=json.loads((O/'figures/figure_assets.json').read_text());alts=json.loads((O/'figures/figure_alt_text.json').read_text());d=newdoc()
# Place the five figures at the end of their corresponding result sections.
insert_before={'### Regional evidence resolves a protein signal but not one nucleotide':1,'### Locus effects depart from a common liability pattern':2,'### External protein and disease support is outcome and assay dependent':3,'### Human donor analyses localize complementary FSH-axis components':4,'### Secondary analyses constrain a single shared mechanism':5}
for b in body.strip().split('\n\n'):
 if b in insert_before:
  k=insert_before[b];fig(d,O/'figures'/(assets[str(k)]+'.png'),captions[k],alts[str(k)],'Figure '+str(k))
 block(d,b)
d.core_properties.title=d.paragraphs[0].text;d.core_properties.subject='Cross-disorder locus evidence, model heterogeneity, external support and endocrine interpretation'
d.save(O/'FSHB_review5_revised.docx');assert len(d.inline_shapes)==5
# Compare all expected text blocks, allowing the intentional in-text relocation
# of legends. Preserve the sequence of all narrative paragraphs.
actual='\n'.join(p.text for p in d.paragraphs);norm=lambda x:re.sub(r'\s+',' ',re.sub(r'\*\*|(?m:^#{1,3} )','',x)).strip()
for b in body.strip().split('\n\n'):
 if re.match(r'^\d+\. ',b):
  for e in b.split('\n'):assert norm(e) in norm(actual),e[:80]
 else:assert norm(b) in norm(actual),b[:100]
assert 'STAGE 1' not in actual and 'Stage 1 author-review' not in actual
assert all(x._inline.docPr.get('descr') for x in d.inline_shapes)

supp=(O/'supplementary/Supplementary_methods_results.md').read_text(encoding='utf8');sa=json.loads((O/'supplementary/figure_assets.json').read_text());salt=json.loads((O/'supplementary/figure_alt_text.json').read_text());sd=newdoc()
for b in supp.strip().split('\n\n'):
 m=re.match(r'\*\*Figure S(\d+)\.',b)
 if m:fig(sd,O/'supplementary/figures'/(sa[m[1]]+'.png'),b,salt[m[1]],'Supplementary Figure S'+m[1],maxheight=6.2)
 else:block(sd,b)
 if b.startswith('The six-diagnosis measurement model used'):
  paragraph(sd,'Table S17A  Six-diagnosis factor loadings and residual variances','Heading 2')
  rows=list(csv.DictReader((O/'tables/S17_six_diagnosis_loadings_and_residuals.csv').open(encoding='utf8')));ls=[r for r in rows if r['op']=='=~'];rv={r['lhs']:r for r in rows if r['op']=='~~' and r['lhs']!='F1'};records=[]
  for r in ls:
   q=rv[r['rhs']];records.append([r['rhs'],f"{float(r['STD_Genotype']):.4f}",f"{float(r['STD_Genotype_SE']):.4f}",f"{float(q['Unstand_Est']):.6f}",f"{float(q['Unstand_SE']):.6f}"])
  table(sd,['Diagnosis','Std loading','SE','Residual variance','SE'],records,[1.55,1.15,.8,1.45,1.25])
  paragraph(sd,'Factor variance is fixed at 1. Standardized-genotype SEs are those returned by Genomic SEM. Residual variances use the effective-case–control model scale; the uncertain cyst residual is retained.')
  paragraph(sd,'Table S17B  Univariate LDSC summary','Heading 2');hh=list(csv.DictReader((O/'tables/S17_LDSC_univariate_full.csv').open(encoding='utf8')))
  table(sd,['Diagnosis','h² (SE)','h² Z','Intercept (SE)'],[[r['trait'],f"{float(r['h2_effective']):.4f} ({float(r['h2_SE']):.4f})",f"{float(r['h2_Z']):.2f}",f"{float(r['intercept']):.4f} ({float(r['intercept_SE_log_precision']):.4f})"] for r in hh],[1.55,1.8,.8,2.05])
  paragraph(sd,'h² is on the supplied effective-N scale, not prevalence-calibrated liability. Intercept SE precision follows the original LDSC log. Complete pairwise genetic correlations and S/V/I are in the S17 CSV family.')
sd.core_properties.title='Supplementary methods and results';sd.save(O/'supplementary/FSHB_review5_supplement.docx');assert len(sd.inline_shapes)==9

response='''# 本轮评审意见修改说明

本轮以跨疾病筛查、区域证据和Genomic SEM异质性为主线，完成正文重写、额外稳健性分析和图表整合。单细胞和激素按此前要求保留正文，弱ATAC和完整敏感性进入补充材料。旧稿保留。本版去除了阶段稿页眉，但仍需作者真实信息和代码公开发布才能形成完整投稿包。

## Genomic SEM与摘要

摘要突出Q_SNP，直接路径只保留探索性敏感性描述。补齐六疾病载荷及SE、残余方差、Heywood诊断、八病遗传力/截距及全部遗传相关。新增六种留一疾病模型和两候选变异检验。去掉PCOS后rs11031006 Q=14.70、P=0.00536，仍名义显著，但未过12项Bonferroni；其他四个无约束且适定的遗漏模型通过该校正。去掉肌瘤出现负残余和载荷>1，约束后仍靠近边界，明确没有当成干净的稳健性复现。原六疾病模型本身未出现Heywood问题。

文献核查发现既往五病因子包含绝经症状，并非PCOS。当前八病S/V/I没有该结局，因此新增的是原模型中可用的四病交集敏感性，明确不冒充五病复现。rs11031006在四病模型Q=15.55、3 df、P=0.00140。全套数值见S17–S19。

## 等位基因与图表

正文所有FSHB SNP效应统一为rs11031006-A和rs11031005-C。UKB中C/A有正有符号LD r=0.99869，欧洲1000G r=0.99597。SEM已重新用C/A拟合并审计，直接路径因此变为PCOS正、囊肿负；这是符号统一，不是结果改变。原数据库方向仅保留在明确标注的源数据/补充审计列。

主图从9张整合为5张：Figure 1筛查与A等位基因疾病方向；Figure 2区域/精细定位；Figure 3 SEM载荷、Q_SNP、留一疾病和探索路径；Figure 4 UKB、KARMA、全部BBJ及其他比较；Figure 5综合轴模型、主单细胞和全部16项激素估计。KARMA与UKB使用独立横轴尺度，不合并beta。全部主图/补图均嵌入替代文本并另供文本清单。主图标签已重排，五种LD修复以数值范围显示。

## 独立反方向验证

另核查Day等2015年原始GWAS表1及队列方法：rs11031006-A增加PCOS风险，OR=1.16（1.11–1.22）、P=1.3×10⁻⁹，7,229病例/181,645对照。来源23andMe、deCODE、Rotterdam、Boston，没有原发现EstBB/FinnGen来源。临床诊断分组共享部分病例，合并结果只计一次。相同A在BBJ内异症/肌瘤OR约0.733/0.819，补入摘要、结果、讨论和Figure 4B，完整分组为S28/S9。这是公开既往GWAS的外部位点支持，不是新发现或全区域独立共定位。未取得同等独立闭经/月经过少验证，不作类推。

2018年常用PCOS数据包含EGCUT/EstBB，2025年欧洲/混合数据包含FinnGen，不能自动称为完全独立；新队列审计保留这些排除理由。单独中国队列的祖源差异P未冒充PCOS关联P。

## HyPrColoc与PheWAS

解释S/V/I与HyPrColoc所需边际性状相关、LD和重叠比例的区别。独立性只是透明工作假设，0.20/0.50是压力测试。新增非关联区域经验Z相关代理：排除任何病P≤10⁻⁴的1-Mb区块后保留814,048 SNP/1,987区块；另有P≤10⁻⁵敏感性。该代理和归一化截距均没有伪称真正表型相关或重叠校正。

经验代理下八病簇拆分：0.02先验的FSHB簇PP=0.8156，肌瘤/囊肿簇PP=0.8971；0.01先验FSHB簇PP=0.7982；0.005先验只保留FSHB、PCOS和内异症PP=0.8554。补Figure S2/S8展示成员、后验和两候选贡献，S13保留所有场景。

PheWAS从摘要移出，正文保留简短边界：4,940测试、21个独特嵌套生殖终点；没有其他类别Bonferroni结果，但每SNP有5个其他/未分类FDR结果。完整分母、阴性与其他类别在S22及S7，21个终点不计为21次独立复现。

## 单细胞、ATAC、激素与验证边界

主单细胞、激素及机制文献综合仍在正文。ATAC在3/6供者调用峰重叠；仅2名增强子和3名启动子供者可做细胞对照，P分别0.25和0.125。HF1单供者深度调整链接弱，未证明供者复制、物理接触、等位基因开放或新的人促性腺细胞特异增强子。完整内容移入补充并从摘要删除；NR5A1的4.90-bit是计算注释。

新增BBJ囊肿/脱垂阴性和区域共定位严格先验限制；保留FinnGen重叠。补回SomaScan FSHB亚基阴性与完整FSH测量差异。MVMR所有条件F<10已写入正文，不把名义系数解释为独立激素作用，也不报告介导比例。

## 篇幅、参考文献与仍待作者完成事项

摘要231词，正文约5,226词（不计摘要、参考文献、图注及声明），5张主图、9张补图、34篇引用。补充表以S1–S28家族组织，含完整测试分母、阴性、失败和敏感性。参考文献按首次出现重新排序，补充跨平台及独立PCOS来源并修正作者条目。

作者、单位、通讯邮箱、基金、实际CRediT、利益冲突和机构伦理认定要求不能从数据推断，现另给填写表。尚未有公开仓库/永久DOI，没有伪造或写成已经发布；本地复现归档可供审阅。没有把主稿改成已满足所有投稿条件的成稿。代码公开发布及真实声明填写后仍需按目标期刊核查。
'''
response=f'''# 本轮评审意见修改说明

## 已完成的主线升级

全文统一以rs11031006-A（Olink FSHB降低等位基因）报告效应；rs11031005-C仅作为高度连锁的另一可信候选，不计为独立重复。正文围绕同一位点的方向分化重写：A对内异症、肌瘤、囊肿一侧呈保护方向，对PCOS/PMOS、闭经、月经过少和排卵障碍一侧呈风险方向。正文主文本约{M['main_text_words_excluding_abstract_refs_legends']:,}词，5张主图；单细胞和激素仍保留正文，完整阴性、失败和敏感性结果进入补充材料而未删除。

## 独立反向疾病验证

Day2015欧洲PCOS结果为OR=1.16（1.11–1.22），P=1.3×10⁻⁹；其合并来源不含EstBB/FinnGen/UKB/BBJ。新提取的Zhao2025四个中国队列完整汇总统计中，源G等位基因OR=0.62788（SE=0.0428），统一为A后OR=1.59266（1.46451–1.73203），P=1.564×10⁻²⁷，12,419病例/34,235对照，且不含上述发现或BBJ来源。Korean2020结果方向一致（OR=1.37，P=0.0331），但在原12位点检验环境中仅属名义支持。2018资源含EGCUT/EstBB，保留为部分重叠敏感性而非独立复制。FinnGen R12闭经和排卵障碍方向一致，月经过少为阴性；三者均因与R7部分重叠而列为二级证据。

## 正反疾病组正式检验

事后定义的三项增殖性疾病与三项排卵/缺经疾病之间，LDSC截距代理GLS差异为0.25272 log odds（SE=0.01828，Z=13.83，P=1.79×10⁻⁴³）；独立性敏感性为0.25609（P=5.46×10⁻⁵⁵）。逐一删除任一疾病后差异仍为0.23899–0.28655且均显著。随机效应组均值、组内Q、扩展出血/无排卵模型及全部留一结果均在S29。由于分组在筛查后确定、不同疾病并非可交换重复，正文明确将其作为方向轴描述而非预设验证。

## Genomic SEM稳健性

六疾病标准化载荷、残余方差、h²、截距、遗传相关、所有留一模型和边界诊断均已补齐。六疾病模型rs11031006 Q_SNP=90.67（P=4.85×10⁻¹⁸）；去除PCOS后异质性最弱且未通过12项Bonferroni，直接路径继续标为探索性。另完成包含绝经相关第五表型的既往结构敏感性：CFI=0.9945、SRMR=0.0333，所有残余为正；rs11031006 Q_SNP=32.31（4 df，P=1.65×10⁻⁶）。因第五表型来自FinnGen R12且定义与既往论文不同，未冒充精确或独立复制。

## 单细胞、ATAC和激素

人垂体和独立卵巢供者分析保留正文。ATAC已完成供者级pseudobulk、候选峰特异性和单供者深度调整局部联系，但只有2名供者可评价增强子、3名可评价启动子；P分别0.25和0.125，增强子–FSHB及增强子–启动子联系均弱。因此ATAC不进入摘要，也不声称促性腺细胞特异增强子、物理接触或等位基因开放；NR5A1仅为辅助序列注释。激素IVW、敏感性及三激素MVMR保留正文，所有条件F<10，未报告介导比例或声称独立中介。

## 图表与完整报告

Figure 4已改为镜像森林图：绿色为发现疾病，蓝色为独立外部疾病，灰色为后期/部分重叠结果；定量激素和周期表型单独成Panel C，不冒充疾病复制。S9展示Day2015诊断分组、中国2025和韩国2020，S29保存全部方向分析。HyPrColoc、完整PheWAS、LD修复、ATAC、MVMR和所有阴性结果继续完整保留。尚须作者填写姓名、单位、基金、CRediT、利益冲突、伦理认定，并发布真实代码仓库/永久DOI；这些信息没有伪造。
'''
response='''# 本轮评审意见修改说明

## 组间统计已改为随机效应

摘要已删除固定效应GLS的P=1.79×10⁻⁴³。主分析改为REML随机效应Meta回归：两疾病组差异0.2716 log odds，τ²=0.001633，Q_between=51.16；考虑仅6个疾病，采用modified Knapp–Hartung小样本推断，P=0.00202。独立性敏感性P=0.00179。逐一删除任一疾病后差异仍为0.2488–0.2958，modified-KH P=0.00232–0.01116。原GLS仅保留在Table S29作为敏感性。

## 新增临床不孕病因亚型

从GCST90483463–GCST90483467远程Tabix提取FSHB区域。rs11031006-A增加无排卵性不孕风险（beta=0.1123，P=5.47×10⁻⁶），降低解剖性不孕风险（beta=−0.0639，P=0.0141）；两者差异0.1762，独立性近似P=9.42×10⁻⁷，在假设相关系数−0.5至0.5时仍显著。无排卵性不孕与Olink FSHB单信号共定位PP.H4=0.989，严格p12=10⁻⁶时为0.903。由于这些GWAS包含UKB、EstBB和FinnGen，正文明确称为临床亚型分解，不称独立验证、预测模型或治疗依据。完整结果为Table S30。

## 中国PCOS审计及祖源异质性

Table S28已补GRCh37坐标、源G/A等位基因、原始beta/SE/P、A方向倒数公式、文件SHA-256和四队列病例/对照数。公开文件没有EAF/MAF、INFO或四队列各自的rs11031006效应，因此明确标记未发布，没有推断。欧洲、中国、韩国之间Q=42.00（2 df），P=7.58×10⁻¹⁰，I²=95.2%；不再合并为统一效应，中国结果称为strong cross-ancestry directional replication。

## 文献、正文和图表

已补2026年Communications Biology八疾病Genomic SEM研究和2026年International Journal of Women's Health肌瘤蛋白组MR研究，并在讨论中区分：既往工作支持单病或共同因子，本稿聚焦同一FSHB位点的方向分化、Q_SNP偏离和临床病因亚型。正文压缩至约4,891词，保留简洁的单细胞与全部激素结果。Figure 4放大并增加临床不孕亚型；Figure 5简化为临床轨迹、供者定位和全部16项激素估计。图注“Figure X. ”空格已统一，Word加入连续行号。

## 复现与仍需作者完成事项

已生成含280个文件的DOI-ready复现包和SHA-256清单，覆盖代码、53,498项筛查结果、等位基因审计、LDSC/SEM输入、LD修复参数和Tables S1–S30。但外部仓库发布需要作者账号，未伪造DOI。投稿前仍须补作者、单位、基金、CRediT、利益冲突、机构伦理认定，并将复现包上传Zenodo/OSF或GitHub–Zenodo后插入真实DOI。
'''
(O/'review_response_zh.md').write_text(response,encoding='utf8');rd=newdoc()
for b in response.strip().split('\n\n'):block(rd,b)
rd.core_properties.title='本轮评审意见修改说明';rd.save(O/'review_response_zh.docx')
ad=newdoc();paragraph(ad,'Title page and author declarations','Title');paragraph(ad,'Complete this form with verified author information. Blank fields do not constitute declarations of no funding, no conflict, or institutional ethics exemption.')
fields=[('Author order and full names',''),('Affiliations with city and country',''),('Corresponding author postal address and email',''),('Equal contributions or joint corresponding roles',''),('Funding name and grant numbers; funder role',''),('Actual CRediT roles for each author',''),('Competing interests for every author',''),('Institutional ethics determination if required',''),('Acknowledgements and permissions',''),('Public code repository and permanent DOI','')]
table(ad,['Required information','Verified information to enter'],fields,[3,3.75]);paragraph(ad,'Known study provenance','Heading 1');paragraph(ad,'The analysis reused public aggregate genetic data and processed public cellular datasets, with no new recruitment, biospecimen collection or animal intervention. Source-study approval is not an approval newly granted for this analysis. Institutional requirements must be determined by the actual authors.')
paragraph(ad,'AI assistance disclosure for author verification','Heading 1');paragraph(ad,'AI tools assisted code development, analysis implementation and manuscript drafting and revision. Authors must verify the scope of this disclosure against the actual work and the target journal policy, and personally confirm responsibility for the scientific content. This form does not certify that verification has already occurred.')
paragraph(ad,'Code deposition status','Heading 1');paragraph(ad,'A local reproducibility archive is prepared. No public repository or permanent DOI has been issued in this task. Supply a real repository and publication details before replacing this status with a public availability statement.')
ad.core_properties.title='Title page and author declarations';ad.save(O/'author_information_to_complete.docx')
altrows=[['Main Figure '+k,v] for k,v in alts.items()]+[['Supplementary Figure S'+k,v] for k,v in salt.items()]
with (O/'figure_alt_text.csv').open('w',encoding='utf-8-sig',newline='') as f:
 w=csv.writer(f);w.writerow(['figure','alt_text']);w.writerows(altrows)
dd=newdoc();paragraph(dd,'方向分化完整分析结果','Title');paragraph(dd,'所有疾病效应统一为rs11031006-A。独立中国和欧洲PCOS数据支持风险方向，BBJ内异症和肌瘤支持保护方向；发现疾病组差异经正式检验和逐病留一分析。')
paragraph(dd,'一级：独立疾病证据','Heading 1')
pc=list(csv.DictReader(Path('analysis_cache/direction_axis_v5/PCOS_external_evidence_per_A.csv').open(encoding='utf8')));pc=[r for r in pc if r['study'] in ['Day2015 deduplicated combined','Zhao2025 Chinese-only meta-analysis','Korean2020']]
bbj=list(csv.DictReader(Path('analysis_cache/upgrade_v3/results/BBJ_independent_sentinel_validation.csv').open(encoding='utf8')));bbj=[r for r in bbj if r['rsid']=='rs11031006' and r['phenocode'] in ['Endometriosis','UF']]
rows=[[r['study']+' / PCOS',f"{float(r['OR']):.3f} ({float(r['CI_lower']):.3f}–{float(r['CI_upper']):.3f})",f"{float(r['P']):.3g}"] for r in pc]
for r in bbj:
 orr=np.exp(float(r['beta']));lo=np.exp(float(r['beta'])-1.96*float(r['sebeta']));hi=np.exp(float(r['beta'])+1.96*float(r['sebeta']));rows.append(['BBJ / '+r['phenostring'],f'{orr:.3f} ({lo:.3f}–{hi:.3f})',f"{float(r['pval']):.3g}"])
table(dd,['来源与疾病','OR（95%CI）','P'],rows,[2.8,2.4,1.55])
paragraph(dd,'中国2025完整汇总统计来自四个中国队列（12,419病例/34,235对照），不含EstBB、FinnGen、UKB或BBJ。Korean2020方向一致但只属名义支持。Day2015临床标准分组共享deCODE，未重复合并。BBJ囊肿和脱垂阴性仍保留在补充表。')
paragraph(dd,'二级与三级支持','Heading 1');paragraph(dd,'FinnGen R12闭经和排卵障碍为正方向，月经过少为阴性；因与R7部分重叠，列为二级证据。A降低FSH、升高LH及LH/FSH比，并延长UKB和EGCUT月经周期，列为定量性状三角验证，不称疾病复制。')
paragraph(dd,'疾病组正式统计','Heading 1');paragraph(dd,'REML随机效应Meta回归的组间差异为0.27157 log odds，τ²=0.001633，modified Knapp–Hartung P=0.00202；独立性敏感性P=0.00179。逐一去除任一疾病后差异为0.24877–0.29582，modified-KH P=0.00232–0.01116。固定效应GLS降为敏感性。')
paragraph(dd,'临床不孕亚型','Heading 1');paragraph(dd,'rs11031006-A增加无排卵性不孕风险、降低解剖性不孕风险；两者差异0.1762，P=9.42×10⁻⁷（独立性近似）。无排卵性不孕与FSHB蛋白信号共定位PP.H4=0.989，严格先验为0.903。源GWAS共享UKB、EstBB和FinnGen，因此属于临床病因分解，不是独立验证或预测模型。')
paragraph(dd,'证据边界','Heading 1');paragraph(dd,'外部结果是既有位点的候选变异复制，不是新的全区域共定位、循环蛋白中介证明或闭经/月经过少的完全独立复制。rs11031005和rs11031006高度连锁，不计作两次证据。')
dd.core_properties.title='独立方向分化验证结果';dd.save(O/'独立方向分化验证结果.docx')
M['docx_validation']={'main_embedded_figures':5,'supplement_embedded_figures':9,'main_has_no_stage1_banner':True,'all_main_images_have_alt_text':True,'narrative_blocks_present':True,'author_information_not_fabricated':True};(O/'revision_manifest.json').write_text(json.dumps(M,ensure_ascii=False,indent=2),encoding='utf8')
print(json.dumps(M['docx_validation']))
