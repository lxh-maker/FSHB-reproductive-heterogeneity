from pathlib import Path
import json,csv,re,hashlib,zipfile,shutil
from docx import Document
O=Path('manuscript/review4');M=json.loads((O/'revision_manifest.json').read_text(encoding='utf8'))
d=Document(O/'FSHB_review4_revised.docx');s=Document(O/'supplementary/FSHB_review4_supplement.docx');t='\n'.join(p.text for p in d.paragraphs)
assert len(d.inline_shapes)==5 and len(s.inline_shapes)==9
assert all(x._inline.docPr.get('descr') for x in list(d.inline_shapes)+list(s.inline_shapes))
assert not any(x in t for x in ['STAGE 1','Stage 1 author-review','These coefficients reverse the old'])
assert all(x in t for x in ['7,229','181,645','1.11–1.22','1.3×10⁻⁹','1.593','1.56×10⁻²⁷','0.253','1.79×10⁻⁴³','32.31','1.65×10⁻⁶','0.00536','814,048','conditional F<10'])
legends=[int(re.match(r'Figure (\d+)\.',p.text)[1]) for p in d.paragraphs if re.match(r'Figure (\d+)\.',p.text)]
assert legends==[1,2,3,4,5]
md=(O/'FSHB_review4_revised.md').read_text(encoding='utf8');narrative=md.split('## References')[0];refs=md.split('## References')[1].split('## Figure legends')[0]
numbers=[int(x) for x in re.findall(r'(?m)^(\d+)\. ',refs)];assert numbers==list(range(1,M['reference_count']+1))
cited=set(int(x) for m in re.finditer(r'\[(\d+(?:,\d+)*)\]',narrative) for x in m[1].split(','));assert cited==set(numbers)
baseline=Path('manuscript/stage1_positive_additions/FSHB_stage1_positive_additions.md');assert hashlib.sha256(baseline.read_bytes()).hexdigest()==M['source_stage1_sha256']
pc=list(csv.DictReader(Path('analysis_cache/independent_direction/Day2015_PCOS_all_arms_A.csv').open(encoding='utf8')));p=pc[-1]
assert p['effect_allele']=='A' and float(p['OR'])==1.16 and int(p['cases'])==7229 and int(float(p['controls']))==181645
assert abs(float(p['P'])-1.3e-9)<1e-20
pcx=list(csv.DictReader(Path('analysis_cache/direction_axis_v5/PCOS_external_evidence_per_A.csv').open(encoding='utf8')))
cn=[r for r in pcx if r['study']=='Zhao2025 Chinese-only meta-analysis'][0]
assert cn['effect_allele']=='A' and abs(float(cn['OR'])-1.592661018)<1e-8 and int(cn['cases'])==12419 and int(float(cn['controls']))==34235
ctr=list(csv.DictReader(Path('analysis_cache/direction_axis_v5/primary_group_contrast_GLS.csv').open(encoding='utf8')))[0]
assert abs(float(ctr['ovulatory_minus_protective'])-.2527207)<1e-6 and float(ctr['contrast_p'])<2e-43
five=list(csv.DictReader(Path('analysis_cache/direction_axis_v5/five_trait_sem/five_QSNP_C_A.csv').open(encoding='utf8')))
assert len(five)==2 and max(float(r['Q_SNP_pval']) for r in five)<1.7e-6
q=list(csv.DictReader(Path('analysis_cache/review4/SEM_model_QSNP_C_A.csv').open(encoding='utf8')))
for snp in ['rs11031005','rs11031006']:
 z=[r for r in q if r['SNP']==snp and r['model'].startswith('omit_')]
 assert len(z)==6
 valid=[r for r in z if r['unconstrained_admissible']=='True'];assert len(valid)==5
 assert max(float(r['Q_SNP_pval']) for r in valid)<.006
 assert sum(float(r['LOO_Bonferroni_12'])<.05 for r in valid)==4
assert sum(1 for _ in csv.DictReader((O/'tables/S22_finngen_r12_full_phewas.csv').open(encoding='utf8')))==4940
inv=json.loads((O/'qa/page_inventory.json').read_text());counts={x:sum(r['document']==x for r in inv) for x in {r['document'] for r in inv}}
assert counts['main']==17 and counts['supplement']==12
for r in inv:assert r['min_x']>=20 and r['max_x']<=r['width']-20 and r['max_bottom']<=r['height']-35
readme=f'''# 方向分化完整修订包

主稿为FSHB_review4_revised.docx，正文约{M['main_text_words_excluding_abstract_refs_legends']:,}词、5张主图、{M['reference_count']}篇参考文献；所有FSHB SNP效应使用rs11031006-A或LD同相rs11031005-C。补充材料包含S1–S29完整家族及索引。独立方向分化验证结果.docx给出简明对照，review_response_zh.docx逐项说明修改。

PCOS独立支持包括Day2015欧洲数据（OR=1.16，P=1.3e-9）和Zhao2025四个中国队列（A OR=1.59266，P=1.564e-27）；Korean2020方向一致但为名义支持。BBJ内异症/肌瘤为相反保护方向。完整来源、诊断定义、重叠审计、闭经/月经过少/排卵障碍二级证据及激素/周期三级证据均保留。

正式疾病组GLS差异、随机效应、组内Q、逐病留一、扩展模型与诊断标准敏感性均在S29。五疾病既往结构敏感性现含绝经相关第五表型，rs11031006 Q_SNP=32.31、P=1.65e-6；由于第五表型来自FinnGen R12且定义不同，明确不是精确或独立复制。六疾病Genomic SEM、HyPrColoc、单细胞、激素、ATAC、完整PheWAS及全部弱/阴性/失败结果均保留。

作者身份、单位、实际基金/利益冲突/贡献及机构伦理要求需填写author_information_to_complete.docx。代码尚未公开发布，也没有永久DOI，不应把此本地包描述为已公开永久资源。

## 复现边界

reproducibility包含新增脚本、必要模型输出、会话记录与来源审计。旧工程脚本一并保存，保留原始相对路径和少数本机R库路径。原始全基因组、完整蛋白和细胞矩阵不随此包复制；需要按主文来源和数据许可另行获取，并配置R/GenomicSEM/hyprcoloc/SuSiE及Python依赖。本包不是无需原始输入的一键复跑包。表格包含完整统计家族和原始方向说明，源数据缺失没有编码成阴性。

所有PNG/PDF/SVG图件均另存；figure_alt_text.csv记录主/补图替代文本，Word内也已嵌入。QA渲染文件仅用于内部检查，不作为用户交付的额外PDF。旧稿未覆盖。
'''
(O/'README_zh.md').write_text(readme,encoding='utf8')
rep=O/'reproducibility';(rep/'scripts').mkdir(parents=True,exist_ok=True)
for f in Path('scripts').iterdir():
 if f.is_file() and f.suffix in ['.py','.R','.ps1','.sh']:shutil.copy2(f,rep/'scripts'/f.name)
# Keep small actual model objects and exact inputs; omit large raw GWASs.
for dirname,src in [('review4_models',Path('analysis_cache/review4')),('GenomicSEM_source_models',Path('analysis_cache/upgrade_v3/genomicsem'))]:
 target=rep/dirname;target.mkdir(exist_ok=True)
 for f in src.iterdir():
  if f.is_file() and f.stat().st_size<5_000_000 and not f.name.endswith('.sumstats.gz'):shutil.copy2(f,target/f.name)
source=rep/'independent_PCOS_sources';source.mkdir(exist_ok=True)
for f in Path('analysis_cache/independent_direction').iterdir():
 if f.is_file() and f.suffix in ['.pdf','.xml','.json','.csv','.md','.txt'] and f.stat().st_size<3_000_000:shutil.copy2(f,source/f.name)
axis=rep/'direction_axis_v5';axis.mkdir(exist_ok=True)
for f in Path('analysis_cache/direction_axis_v5').glob('*'):
 if f.is_file() and f.suffix in ['.csv','.json','.txt'] and f.stat().st_size<5_000_000:shutil.copy2(f,axis/f.name)
fiveout=axis/'five_trait_sem';fiveout.mkdir(exist_ok=True)
for f in Path('analysis_cache/direction_axis_v5/five_trait_sem').iterdir():
 if f.is_file() and f.stat().st_size<5_000_000 and not f.name.endswith('.sumstats.gz'):shutil.copy2(f,fiveout/f.name)
(rep/'stage1_source_snapshot.md').write_text(baseline.read_text(encoding='utf8'),encoding='utf8')
M['visual_QA']={'renderer':'Microsoft Word ExportAsFixedFormat with bundled pypdfium2 rasterization','canonical_renderer_fallback':'LibreOffice soffice.exe unavailable on PATH; native Word used','pages':counts,'all_pages_visually_reviewed':True,'body_bounds_check_passed':True,'last_adjustments':'Moved S8 legend above observations; shortened standalone direction report to keep its comparison readable; retained original draft.'}
M['external_direction']={'variant':'rs11031006','effect_allele':'A','Day2015_PCO_OR':1.16,'Day2015_P':1.3e-9,'Chinese2025_PCOS_OR':float(cn['OR']),'Chinese2025_P':float(cn['P']),'Chinese2025_cases':12419,'Chinese2025_controls':34235,'comparison_type':'Published nominated-sentinel lookup; not new GWAS or regional replication','independence':'Chinese cohorts exclude EstBB/FinnGen/UKB/BBJ; provenance-level assessment without participant identity matching'}
M['validation']={'main_figures':5,'supplementary_figures':9,'references':M['reference_count'],'complete_PheWAS_tests':4940,'admissible_LOO_models_per_SNP':5,'LOO_models_passing_Bonferroni_per_SNP':4,'direction_axis_LOO_models':6,'five_trait_QSNP_max_P':max(float(r['Q_SNP_pval']) for r in five),'stage1_source_unchanged':True,'source_directions_preserved_in_audit':True}
M['files']={str(f.relative_to(O)):hashlib.sha256(f.read_bytes()).hexdigest() for f in O.rglob('*') if f.is_file() and 'qa' not in f.relative_to(O).parts and f.name!='revision_manifest.json'}
(O/'revision_manifest.json').write_text(json.dumps(M,ensure_ascii=False,indent=2),encoding='utf8')
out=Path('manuscript/FSHB_方向分化完整修订包.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
 for f in O.rglob('*'):
  if f.is_file() and 'qa' not in f.relative_to(O).parts:z.write(f,str(f.relative_to(O)))
with zipfile.ZipFile(out) as z:assert z.testzip() is None;entries=len(z.namelist())
for name in ['FSHB_review4_revised.docx','FSHB_review4_revised.md','独立方向分化验证结果.docx']:shutil.copy2(O/name,Path('manuscript')/name)
print(json.dumps({'package':str(out.resolve()),'bytes':out.stat().st_size,'entries':entries,'pages':counts,'validated':True},ensure_ascii=False))
