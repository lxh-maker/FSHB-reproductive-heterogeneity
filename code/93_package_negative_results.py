"""Retain complete nonconfirmatory results and context for the next revision."""
from pathlib import Path
import pandas as pd,json,shutil,zipfile,hashlib
P=Path('analysis_cache/upgrade_v3');R=P/'results';G=P/'genomicsem';A=P/'ancestry';O=Path('analysis_outputs/negative_results');O.mkdir(exist_ok=True);index=[]
def copy(group,files,reason):
 dest=O/group;dest.mkdir(exist_ok=True)
 for f in files:
  f=Path(f)
  if not f.exists():raise FileNotFoundError(f)
  name=f.name
  if (dest/name).exists() and hashlib.sha256((dest/name).read_bytes()).digest()!=hashlib.sha256(f.read_bytes()).digest():name=f.parent.name+'_'+name
  shutil.copy2(f,dest/name);index.append({'分类':group,'文件':str((dest/name).relative_to(O)),'内容说明':reason,'来源':str(f)})
copy('01_因子模型限制',[G/n for n in ['h2_quality.csv','onefactor8_fit.csv','onefactor8_parameters.csv','onefactor8_nonnegative_fit.csv','onefactor8_nonnegative_parameters.csv','twofactor_fit.csv','twofactor_parameters.csv','twofactor_nonnegative_fit.csv','twofactor_nonnegative_parameters.csv','onefactor6_fit.csv','sample_size_design.csv','S.csv','V.csv','I.csv']],'八疾病拟合较差、两低功效结局及两因子边界；包含对照拟合以保留解释上下文')
copy('02_共定位敏感性',[R/'hyprcoloc_LDSC_clusters.csv',R/'LDSC_effective_error_correlation.csv',R/'LDSC_error_correlation_qc.csv',Path('analysis_cache/reviewer_revision/multitrait_hyprcoloc_clusters.csv')],'估计误差相关及先验变化后簇成员不稳定；并非固定八疾病共享簇')
copy('03_ATAC及细胞结果',[R/n for n in ['ATAC_donor_pseudobulk.csv','ATAC_donor_specificity_tests.csv','multiome_local_associations.csv','multiome_depth_adjusted_associations.csv','atac_analysis_design.json','ATAC_local_peaks.csv','multiome_RNA_cluster_annotations.csv']],'供者级特异性未通过、未分类比例高、深度调整联系弱；缺峰为未测量而非关闭')
sc=pd.read_csv('manuscript/tables/strengthening_single_cell_donor_tests.csv');sc[(sc.wilcoxon_one_sided_p>=.05)|(sc.fdr>=.05)].to_csv(O/'03_ATAC及细胞结果/既有细胞未显著比较.csv',index=False,encoding='utf-8-sig')
copy('03_ATAC及细胞结果',['manuscript/tables/strengthening_single_cell_donor_tests.csv'],'完整既有供者比较家族，含阳性作为上下文；未显著不等于证明无表达')
copy('04_激素条件识别',[R/n for n in ['mvmr_conditional_strength.csv','mvmr_QA_sensitivity.csv','mvmr_estimates.csv','mvmr_leave_one_out.csv','mvmr_exposure_matrix.csv','mvmr_union_ld_audit.csv']],'所有设定条件F<10；系数表中部分P小也不能构成可靠独立激素效应')
hm=pd.read_csv('manuscript/tables/strengthening_hormone_ld_mr_results.csv');hm[hm.fdr_primary>=.05].to_csv(O/'04_激素条件识别/既有单激素未通过FDR.csv',index=False,encoding='utf-8-sig');copy('04_激素条件识别',['manuscript/tables/strengthening_hormone_ld_mr_results.csv','manuscript/tables/strengthening_hormone_indirect_covariance_sensitivity.csv'],'单激素完整家族和路径产品敏感性；孕酮第二阶段无工具不是已测得零效应')
bb=pd.read_csv(R/'BBJ_independent_sentinel_validation.csv');dest=O/'05_独立结局及区域';dest.mkdir(exist_ok=True);bb[bb.FDR_eight_tests>=.05].to_csv(dest/'BBJ未通过FDR结局.csv',index=False,encoding='utf-8-sig');copy('05_独立结局及区域',[R/'BBJ_independent_sentinel_validation.csv',A/'BBJ_cross_ancestry_ABF_coloc.csv'],'完整8项测试与主/严格先验；囊肿、脱垂不支持，肌瘤严格PP4未达0.8')
cp=pd.read_csv(R/'cross_platform_published_evidence.csv');dest=O/'06_平台不一致';dest.mkdir(exist_ok=True);cp[(cp.platform=='SomaScan')&(cp.measurement=='FSHB')].to_csv(dest/'SomaScan_FSHB文献阴性.csv',index=False,encoding='utf-8-sig');copy('06_平台不一致',[R/'cross_platform_published_evidence.csv'],'文献整理中deCODE和Fenland FSHB阴性；其余测量为上下文，不是本轮独立重提的SomaScan效应')
copy('07_分祖源未解析',[A/n for n in ['ancestry_susie_summary.csv','ancestry_susie_PIPs.csv','ancestry_susie_credible_sets.csv','two_variant_ancestry_LD.csv','finemapping_dataset_design.csv']],'9组拟合多为低分辨或无可信集；未完成混合祖源联合定位，不代表已解析因果变异')
copy('07_分祖源未解析',['analysis_cache/results/fshb_ancestry_matched_pqtl_wald.csv','analysis_cache/results/fshb_external_ancestry_validation.csv'],'先前弱非欧蛋白工具及外部祖源比较上下文')
copy('08_多效性及未显著表型',[R/'finngen_r12_full_phewas.csv',R/'finngen_r12_phewas_summary.csv',R/'finngen_r12_phewas_denominator.csv'],'完整4940项，不截断阴性；其中其他类别FDR关联为阳性但可能影响排除限制，单独标明而不改称阴性')
ph=pd.read_csv(R/'finngen_r12_full_phewas.csv');ph[~ph.bonferroni_global].to_csv(O/'08_多效性及未显著表型/未达到全局Bonferroni.csv',index=False,encoding='utf-8-sig');ph[(ph.fdr_global<.05)&~ph.female_reproductive].to_csv(O/'08_多效性及未显著表型/其他类别FDR关联_并非阴性.csv',index=False,encoding='utf-8-sig')
copy('09_既有eQTL与反向分析',['analysis_cache/results/fshb_pqtl_gtex_v8_eqtl_coloc.csv','analysis_cache/project/data/results/finngen_r12_reverse_mr_fshb_results.csv','analysis_cache/project/data/results/finngen_r12_reverse_mr_fshb_instruments.csv'],'bulk eQTL未支持、反向MR未显著或无工具；不能由未显著排除反向机制')
copy('10_既有发现家族',['manuscript/tables/S3_FSHB_all_33_outcomes.csv','manuscript/tables/S4_all_53498_tests.tsv.gz'],'保留33结局FSHB及53498项完整发现家族，便于重算分母；此处完整表包含35个阳性作为上下文')
base=pd.read_csv('manuscript/tables/S3_FSHB_all_33_outcomes.csv');base[base.mr_fdr_global>=.05].to_csv(O/'10_既有发现家族/FSHB未通过全局FDR结局.csv',index=False,encoding='utf-8-sig')
pd.DataFrame(index).to_csv(O/'文件索引.csv',index=False,encoding='utf-8-sig')
readme='''# 阴性与不确定结果留存包

本包用于第二批修订，不表示这些分析未实施或可在最终解释中忽略。第一批只完成新增阳性段落整合，仍是作者审阅中间稿。

这里的“阴性结果”包括统计未显著、模型拟合不佳、条件弱工具、先验/误差相关敏感、缺少可评价数据及尚未解析等不同情况。这些不是同一种结论，尤其“未检出”不是证明没有效应，“无合格工具”不是已完成的零效应检验。

十个分类覆盖八病因子模型、多性状共定位、ATAC/单细胞、激素MVMR、BBJ结局、平台差异、多祖源定位、完整PheWAS、bulk eQTL/反向MR和原始发现家族。各分类同时保留完整测试家族或对照结果，避免只截取单独数字。部分文件因此也包含阳性行，不能把整份文件都描述为阴性。

重要的后续任务：更新LDSC校正后的HyPrColoc簇、八病模型适用性、ATAC供者及深度结果、MVMR条件强度、BBJ阴性与严格先验、平台差异及低分辨多祖源定位，并重新核对摘要与讨论。第一批保留的旧版HyPrColoc图需在第二批更新。

文件索引.csv逐项说明来源和内容。原论文主稿及原数据未被删除。所有数值均来自已有分析文件，本包未新造统计结果。
''';(O/'说明.md').write_text(readme,encoding='utf8')
pending=Path('manuscript/stage1_positive_additions/stage2_pending_analyses.md');shutil.copy2(pending,O/pending.name)
manifest={str(f.relative_to(O)):hashlib.sha256(f.read_bytes()).hexdigest() for f in O.rglob('*') if f.is_file() and f.name!='校验和.json'};(O/'校验和.json').write_text(json.dumps(manifest,ensure_ascii=False,indent=2),encoding='utf8')
out=Path('analysis_outputs/阴性结果.zip')
with zipfile.ZipFile(out,'w',zipfile.ZIP_DEFLATED) as z:
 for f in O.rglob('*'):
  if f.is_file():z.write(f,str(f.relative_to(O)))
with zipfile.ZipFile(out) as z:assert z.testzip() is None;print('NEGATIVE_ARCHIVE',len(z.namelist()),out.stat().st_size)
