suppressPackageStartupMessages({library(GenomicSEM);library(data.table)})
p<-'analysis_cache/upgrade_v3/genomicsem';o<-'analysis_cache/review4'
ld<-readRDS(file.path(p,'ldsc_8.rds'));nm<-colnames(ld$S);ix<-c(2,3,4,5,8)
pair<-which(lower.tri(matrix(0,8,8),diag=TRUE),arr.ind=TRUE);vi<-which(pair[,1]%in%ix & pair[,2]%in%ix)
q<-ld;q$S<-ld$S[ix,ix];q$V<-ld$V[vi,vi];q$I<-ld$I[ix,ix];q$N<-ld$N[,vi,drop=FALSE];ns<-nm[ix]
model<-paste0('F1 =~ ',paste(ns,collapse=' + '),'\nOvarianCyst ~~ vCyst*OvarianCyst\nvCyst > 0.000001')
f<-usermodel(q,model=model,estimation='DWLS',CFIcalc=TRUE,std.lv=TRUE)
saveRDS(f,file.path(o,'SEM_omit_Leiomyoma_boundary.rds'));write.csv(f$modelfit,file.path(o,'SEM_boundary_fit.csv'),row.names=FALSE);write.csv(f$results,file.path(o,'SEM_boundary_parameters.csv'),row.names=FALSE)
s<-read.csv(file.path(o,'SEM_two_snps_C_A.csv'));s<-s[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',ns),paste0('se.',ns))]
g<-userGWAS(q,s,model=paste0(model,'\nF1 ~ SNP'),sub='F1~SNP',parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=TRUE)
saveRDS(g,file.path(o,'SEM_boundary_SNP.rds'));write.csv(g[[1]],file.path(o,'SEM_boundary_QSNP_C_A.csv'),row.names=FALSE)
cat('BOUNDARY_MODEL_COMPLETE\n')
