suppressPackageStartupMessages(library(GenomicSEM));library(data.table)
p<-commandArgs(TRUE)[1];ld<-readRDS(file.path(p,'ldsc_8.rds'));nm<-colnames(ld$S);snps<-read.csv(file.path(p,'two_snp_effective_scale.csv'));pair<-which(lower.tri(matrix(0,8,8),diag=TRUE),arr.ind=TRUE)
subset_ld<-function(ix){q<-ld;vix<-which(pair[,1]%in%ix & pair[,2]%in%ix);q$S<-ld$S[ix,ix];q$V<-ld$V[vix,vix];q$I<-ld$I[ix,ix];q$N<-ld$N[,vix,drop=FALSE];q}
ix<-c(1,2,3,4,5,8);q<-subset_ld(ix);ns<-nm[ix];ss<-snps[c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',ns),paste0('se.',ns))];model<-paste0('F1 =~ ',paste(ns,collapse=' + '),'\nF1 ~ SNP')
out<-userGWAS(q,ss,model=model,sub='F1~SNP',parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=TRUE);saveRDS(out,file.path(p,'six_trait_fixed_SNP.rds'));write.csv(out[[1]],file.path(p,'six_trait_fixed_SNP.csv'),row.names=FALSE)
res<-list()
for(tr in ns){
 g<-tryCatch(userGWAS(q,ss,model=paste0(model,'\n',tr,' ~ SNP'),sub=paste0(tr,'~SNP'),parallel=FALSE,GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=FALSE),error=function(e)list(error=conditionMessage(e)))
 saveRDS(g,file.path(p,paste0('direct_',tr,'.rds')))
 if(is.list(g)&&is.data.frame(g[[1]])){x<-g[[1]];x$direct_trait<-tr;res[[length(res)+1]]<-x}
}
if(length(res)){r<-rbindlist(res,fill=TRUE);r[,FDR:=p.adjust(Pval_Estimate,'BH')];fwrite(r,file.path(p,'one_at_time_direct_SNP_effects.csv'))}
ix<-c(1,2,3,5,6,7,8);q<-subset_ld(ix);model<-'Structural =~ Leiomyoma + Endometriosis + OvarianCyst + Bleeding\nOvulatory =~ PCOS + Amenorrhea + Oligomenorrhea\nStructural ~~ Ovulatory\nPCOS ~~ vPCOS*PCOS\nvPCOS > 0.000001'
f<-usermodel(q,model=model,CFIcalc=TRUE,std.lv=TRUE);saveRDS(f,file.path(p,'twofactor_nonnegative.rds'));write.csv(f$modelfit,file.path(p,'twofactor_nonnegative_fit.csv'),row.names=FALSE);write.csv(f$results,file.path(p,'twofactor_nonnegative_parameters.csv'),row.names=FALSE)
