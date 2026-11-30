suppressPackageStartupMessages(library(GenomicSEM));library(data.table)
p<-if(length(commandArgs(TRUE)))commandArgs(TRUE)[1] else 'analysis_cache/upgrade_v3/genomicsem';d<-read.csv(file.path(p,'sample_size_design.csv'));names8<-c('Leiomyoma','PCOS','Endometriosis','Prolapse','OvarianCyst','Amenorrhea','Oligomenorrhea','Bleeding')
files<-file.path(p,paste0(d$accession,'.sumstats.gz'))
if(!file.exists(file.path(p,'ldsc_8.rds'))){
 ld<-ldsc(traits=files,sample.prev=rep(NA,8),population.prev=rep(NA,8),ld=file.path(p,'ld'),wld=file.path(p,'weights'),sep_weights=TRUE,trait.names=names8,n.blocks=200,stand=TRUE,ldsc.log=file.path(p,'eight_traits'))
 saveRDS(ld,file.path(p,'ldsc_8.rds'))
}else ld<-readRDS(file.path(p,'ldsc_8.rds'))
for(n in c('S','V','I','N','S_Stand','V_Stand'))if(!is.null(ld[[n]]))write.csv(ld[[n]],file.path(p,paste0(n,'.csv')),row.names=TRUE)
qc<-data.frame(trait=names8,h2_effective_scale=diag(ld$S),h2_se=sqrt(diag(ld$V))[c(1,1+cumsum(8:2))]);write.csv(qc,file.path(p,'h2_quality.csv'),row.names=FALSE)
cf<-tryCatch(commonfactor(ld,estimation='DWLS'),error=function(e)list(error=conditionMessage(e)));saveRDS(cf,file.path(p,'onefactor.rds'));capture.output(print(cf),file=file.path(p,'onefactor_summary.txt'))
if(!is.null(cf$modelfit))write.csv(cf$modelfit,file.path(p,'onefactor_fit.csv'),row.names=FALSE)
if(!is.null(cf$results))write.csv(cf$results,file.path(p,'onefactor_parameters.csv'),row.names=FALSE)
# Effective-case-control scale: Z/sqrt(sum cohort effective N * Var(G)).
# No prevalence/penetrance interpretation. The same scale is used in S and SNP effects.
raw<-lapply(d$accession,function(a)read.csv(file.path(p,paste0(a,'_two_snps.csv'))));rr<-raw[[1]];snps<-data.frame(SNP=rr$rs_id,CHR=rr$chromosome,BP=rr$base_pair_location,MAF=pmin(rr$effect_allele_frequency,1-rr$effect_allele_frequency),A1=rr$effect_allele,A2=rr$other_allele)
for(i in 1:8){z<-raw[[i]][match(snps$SNP,raw[[i]]$rs_id),];sgn<-ifelse(z$effect_allele==snps$A1,1,-1);v<-2*snps$MAF*(1-snps$MAF);se<-1/sqrt(d$N_effective[i]*v);snps[[paste0('beta.',names8[i])]]<-sgn*z$beta/z$standard_error*se;snps[[paste0('se.',names8[i])]]<-se}
snps<-snps[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',names8),paste0('se.',names8))];write.csv(snps,file.path(p,'two_snp_effective_scale.csv'),row.names=FALSE)
g<-tryCatch(commonfactorGWAS(covstruc=ld,SNPs=snps,parallel=FALSE,GC='standard',smooth_check=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(g,file.path(p,'two_snp_commonfactorGWAS.rds'));capture.output(print(g),file=file.path(p,'two_snp_commonfactorGWAS.txt'));if(is.data.frame(g))write.csv(g,file.path(p,'two_snp_commonfactorGWAS.csv'),row.names=FALSE)
# Two-factor sensitivity: predeclared 7 diagnoses; prolapse excluded from this grouping.
ix<-c(1,2,3,5,6,7,8);pair<-which(lower.tri(matrix(0,8,8),diag=TRUE),arr.ind=TRUE);vix<-which(pair[,1]%in%ix & pair[,2]%in%ix)
ld7<-ld;ld7$S<-ld$S[ix,ix];ld7$V<-ld$V[vix,vix];ld7$I<-ld$I[ix,ix];ld7$N<-ld$N[,vix,drop=FALSE]
model<-'Structural =~ Leiomyoma + Endometriosis + OvarianCyst + Bleeding\nOvulatory =~ PCOS + Amenorrhea + Oligomenorrhea\nStructural ~~ Ovulatory'
two<-tryCatch(usermodel(ld7,estimation='DWLS',model=model,CFIcalc=TRUE,std.lv=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(two,file.path(p,'twofactor.rds'));capture.output(print(two),file=file.path(p,'twofactor_summary.txt'));if(!is.null(two$modelfit))write.csv(two$modelfit,file.path(p,'twofactor_fit.csv'),row.names=FALSE);if(!is.null(two$results))write.csv(two$results,file.path(p,'twofactor_parameters.csv'),row.names=FALSE)
capture.output(sessionInfo(),file=file.path(p,'sessionInfo.txt'))
