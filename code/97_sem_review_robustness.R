suppressPackageStartupMessages({library(GenomicSEM);library(data.table)})
p <- 'analysis_cache/upgrade_v3/genomicsem'
o <- 'analysis_cache/review4'
dir.create(o, recursive=TRUE, showWarnings=FALSE)
ld <- readRDS(file.path(p,'ldsc_8.rds'))
nm <- colnames(ld$S)
snps <- read.csv(file.path(p,'two_snp_effective_scale.csv'))
# Primary presentation alleles are rs11031005-C and rs11031006-A.
target <- c(rs11031005='C',rs11031006='A')
flip <- ifelse(snps$A1==target[snps$SNP],1,-1)
for (n in nm) snps[[paste0('beta.',n)]] <- snps[[paste0('beta.',n)]]*flip
oldA1 <- snps$A1
snps$A1 <- ifelse(flip==1,snps$A1,snps$A2)
snps$A2 <- ifelse(flip==1,snps$A2,oldA1)
write.csv(snps,file.path(o,'SEM_two_snps_C_A.csv'),row.names=FALSE)
pair <- which(lower.tri(matrix(0,8,8),diag=TRUE),arr.ind=TRUE)
subset_ld <- function(ix){
 q<-ld; vix<-which(pair[,1]%in%ix & pair[,2]%in%ix)
 q$S<-ld$S[ix,ix,drop=FALSE];q$V<-ld$V[vix,vix,drop=FALSE]
 q$I<-ld$I[ix,ix,drop=FALSE];q$N<-ld$N[,vix,drop=FALSE]
 q
}
base6<-c(1,2,3,4,5,8)
models<-list(six_trait=base6,original_eight=1:8)
for(i in base6) models[[paste0('omit_',nm[i])]]<-setdiff(base6,i)
# A literature-defined sensitivity chosen before running these new models:
# Kiewa et al.'s five-trait model includes menopausal symptoms, unavailable in
# the current 8-trait S/V/I. Use its four available diagnoses without substituting
# PCOS or calling this an exact replication of the published five-trait model.
models[['literature_four_available']]<-c(1,3,5,8)
fitrows<-list();pars<-list();snpout<-list()
for(key in names(models)){
 ix<-models[[key]];q<-subset_ld(ix);ns<-nm[ix]
 model<-paste0('F1 =~ ',paste(ns,collapse=' + '))
 cat('MODEL',key,'\n');flush.console()
 warns<-character()
 f<-tryCatch(withCallingHandlers(usermodel(q,model=model,estimation='DWLS',CFIcalc=TRUE,std.lv=TRUE),warning=function(w){warns<<-c(warns,conditionMessage(w));invokeRestart('muffleWarning')}),error=function(e)list(error=conditionMessage(e)))
 saveRDS(f,file.path(o,paste0('SEM_',key,'.rds')))
 if(!is.null(f$modelfit)){
  ft<-as.data.table(f$modelfit);ft[,`:=`(model=key,traits=paste(ns,collapse=';'),warnings=paste(unique(warns),collapse=' | '))]
  pr<-as.data.table(f$results);pr[,model:=key];pars[[key]]<-pr
  resid<-pr[op=='~~' & lhs==rhs & lhs!='F1']
  load<-pr[op=='=~']
  ft[,`:=`(min_residual=min(resid$Unstand_Est),max_standardized_loading=max(abs(load$STD_All)),negative_residual=any(resid$Unstand_Est<0),loading_above_one=any(abs(load$STD_All)>1))]
  fitrows[[key]]<-ft
  ss<-snps[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',ns),paste0('se.',ns))]
  gw<-tryCatch(userGWAS(q,ss,model=paste0(model,'\nF1 ~ SNP'),sub='F1~SNP',parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=TRUE),error=function(e)list(error=conditionMessage(e)))
  saveRDS(gw,file.path(o,paste0('SEM_',key,'_SNP.rds')))
  if(is.list(gw)&&is.data.frame(gw[[1]])){z<-as.data.table(gw[[1]]);z[,model:=key];snpout[[key]]<-z}
 }
}
fwrite(rbindlist(fitrows,fill=TRUE),file.path(o,'SEM_model_fit_admissibility.csv'))
fwrite(rbindlist(pars,fill=TRUE),file.path(o,'SEM_all_model_parameters.csv'))
r<-rbindlist(snpout,fill=TRUE);r[,FDR_all_models:=p.adjust(Q_SNP_pval,'BH')]
fwrite(r,file.path(o,'SEM_model_QSNP_C_A.csv'))
# Refit the explicitly exploratory joint paths in the same presentation alleles.
q<-subset_ld(base6);ns<-nm[base6];ss<-snps[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',ns),paste0('se.',ns))]
joint<-userGWAS(q,ss,model=paste0('F1 =~ ',paste(ns,collapse=' + '),'\nF1 ~ SNP\nPCOS ~ SNP\nOvarianCyst ~ SNP'),sub=c('F1~SNP','PCOS~SNP','OvarianCyst~SNP'),parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=FALSE)
saveRDS(joint,file.path(o,'SEM_joint_paths_C_A.rds'));fwrite(rbindlist(joint,fill=TRUE),file.path(o,'SEM_joint_paths_C_A.csv'))
# Full h2/intercept and genetic-correlation delta-method SEs from S and V.
index<-function(i,j)which(pair[,1]==max(i,j)&pair[,2]==min(i,j))
h<-data.table(trait=nm,h2_effective=diag(ld$S),h2_SE=sqrt(diag(ld$V))[vapply(1:8,function(i)index(i,i),1L)],intercept=diag(ld$I))
h[,h2_Z:=h2_effective/h2_SE];fwrite(h,file.path(o,'LDSC_univariate_full.csv'))
rg<-list()
for(i in 1:7)for(j in (i+1):8){
 rho<-ld$S[i,j]/sqrt(ld$S[i,i]*ld$S[j,j]);ix<-c(index(i,j),index(i,i),index(j,j))
 grad<-c(1/sqrt(ld$S[i,i]*ld$S[j,j]),-rho/(2*ld$S[i,i]),-rho/(2*ld$S[j,j]))
 se<-sqrt(as.numeric(t(grad)%*%ld$V[ix,ix]%*%grad))
 rg[[length(rg)+1]]<-data.table(trait1=nm[i],trait2=nm[j],rg=rho,SE=se,P=2*pnorm(-abs(rho/se)),intercept=ld$I[i,j])
}
fwrite(rbindlist(rg),file.path(o,'LDSC_genetic_correlations_full.csv'))
capture.output(sessionInfo(),file=file.path(o,'SEM_sessionInfo.txt'))
cat('REVIEW4_SEM_COMPLETE\n')
