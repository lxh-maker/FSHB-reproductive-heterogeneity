suppressPackageStartupMessages(library(GenomicSEM));library(data.table)
p<-commandArgs(TRUE)[1];ld<-readRDS(file.path(p,'ldsc_8.rds'));nm<-colnames(ld$S);snps<-read.csv(file.path(p,'two_snp_effective_scale.csv'))
models<-list(onefactor8=paste0('F1 =~ ',paste(nm,collapse=' + ')),onefactor8_nonnegative=paste0('F1 =~ ',paste(nm,collapse=' + '),'\n',paste0(nm,' ~~ v',seq_along(nm),'*',nm,collapse='\n'),'\n',paste0('v',seq_along(nm),' > 0.000001',collapse='\n')))
for(key in names(models)){
 fit<-tryCatch(usermodel(ld,model=models[[key]],estimation='DWLS',CFIcalc=TRUE,std.lv=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(fit,file.path(p,paste0(key,'.rds')));capture.output(print(fit),file=file.path(p,paste0(key,'_summary.txt')));if(!is.null(fit$modelfit))write.csv(fit$modelfit,file.path(p,paste0(key,'_fit.csv')),row.names=FALSE);if(!is.null(fit$results))write.csv(fit$results,file.path(p,paste0(key,'_parameters.csv')),row.names=FALSE)
 if(key=='onefactor8_nonnegative'){
  g<-tryCatch(userGWAS(covstruc=ld,SNPs=snps,model=paste0(models[[key]],'\nF1 ~ SNP'),sub='F1~SNP',parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(g,file.path(p,paste0(key,'_SNP.rds')));capture.output(print(g),file=file.path(p,paste0(key,'_SNP.txt')))
 }
}
# Post-hoc power sensitivity excludes amenorrhea and oligomenorrhea (h2 Z<2).
ix<-c(1,2,3,4,5,8);pair<-which(lower.tri(matrix(0,8,8),diag=TRUE),arr.ind=TRUE);vix<-which(pair[,1]%in%ix & pair[,2]%in%ix);ld6<-ld;ld6$S<-ld$S[ix,ix];ld6$V<-ld$V[vix,vix];ld6$I<-ld$I[ix,ix];ld6$N<-ld$N[,vix,drop=FALSE]
model6<-paste0('F1 =~ ',paste(nm[ix],collapse=' + '));fit6<-tryCatch(usermodel(ld6,model=model6,estimation='DWLS',CFIcalc=TRUE,std.lv=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(fit6,file.path(p,'onefactor6.rds'));capture.output(print(fit6),file=file.path(p,'onefactor6_summary.txt'));if(!is.null(fit6$modelfit))write.csv(fit6$modelfit,file.path(p,'onefactor6_fit.csv'),row.names=FALSE);if(!is.null(fit6$results))write.csv(fit6$results,file.path(p,'onefactor6_parameters.csv'),row.names=FALSE)
s6<-snps[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',nm[ix]),paste0('se.',nm[ix]))];g6<-tryCatch(commonfactorGWAS(ld6,s6,parallel=FALSE,GC='standard',smooth_check=TRUE),error=function(e)list(error=conditionMessage(e)));saveRDS(g6,file.path(p,'onefactor6_SNP.rds'));if(is.data.frame(g6))write.csv(g6,file.path(p,'onefactor6_SNP.csv'),row.names=FALSE)
