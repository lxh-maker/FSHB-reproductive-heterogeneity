#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(hyprcoloc)})
out<-'analysis_cache/reviewer_revision'
b<-read.csv(file.path(out,'multitrait_betas.csv'),row.names=1,check.names=FALSE)
s<-read.csv(file.path(out,'multitrait_ses.csv'),row.names=1,check.names=FALSE)
labels<-c('FSHB','Leiomyoma','PMOS_historical_PCOS','Endometriosis','Genital_prolapse','Ovarian_cyst','Amenorrhea','Oligomenorrhea','Menstrual_bleeding')
stopifnot(ncol(b)==length(labels),identical(rownames(b),rownames(s)))
colnames(b)<-colnames(s)<-labels
ld<-read.delim(gzfile('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz'),check.names=FALSE)
rn<-ld[[1]];R0<-as.matrix(ld[,-1]);dimnames(R0)<-list(rn,colnames(ld)[-1])
v<-fread('analysis_cache/ukbb_ld_fshb_100kb_variants.tsv')
al<-read.csv(file.path(out,'multitrait_alleles.csv'),row.names=1,check.names=FALSE)
ids<-intersect(rownames(b),rn);b<-as.matrix(b[ids,]);s<-as.matrix(s[ids,])
# LD is oriented to reference allele2. Flip both trait coefficients together.
idx<-match(ids,v$rsid);flip<-ifelse(al[ids,'ALLELE1']==v$allele2[idx],1,-1)
b<-b*flip;R<-R0[ids,ids];R<-.95*R+.05*diag(nrow(R))
rownames(s)<-rownames(b)<-ids
configs<-data.table(name=c('default_independence','prior_c_0.01','prior_c_0.005','threshold_0.9','uniform_priors','overlap_rho_0.2','overlap_rho_0.5'),prior=c(.02,.01,.005,.02,.02,.02,.02),thresh=c(.8,.8,.8,.9,.8,.8,.8),uniform=c(FALSE,FALSE,FALSE,FALSE,TRUE,FALSE,FALSE),rho=c(0,0,0,0,0,.2,.5))
results<-list()
for(i in seq_len(nrow(configs))){
 c<-configs[i];message(c$name)
 tc<-diag(ncol(b));tc[-1,-1]<-c$rho;diag(tc)<-1
 overlap<-matrix(1,ncol(b),ncol(b));overlap[1,-1]<-overlap[-1,1]<-0
 args<-list(effect.est=b,effect.se=s,binary.outcomes=c(0,rep(1,ncol(b)-1)),trait.names=labels,snp.id=ids,prior.c=c$prior,reg.thresh=c$thresh,align.thresh=c$thresh,uniform.priors=c$uniform,ind.traits=c$rho==0,snpscores=TRUE)
 if(c$rho>0)args<-c(args,list(ld.matrix=R,trait.cor=tc,sample.overlap=overlap))
 fit<-do.call(hyprcoloc,args)
 saveRDS(fit,file.path(out,paste0('hyprcoloc_',c$name,'.rds')))
 z<-as.data.table(fit$results);z[,config:=c$name];z[,n_variants:=nrow(b)]
 results[[length(results)+1]]<-z
 fwrite(rbindlist(results,fill=TRUE),file.path(out,'multitrait_hyprcoloc_clusters.csv'))
 capture.output(str(fit),file=file.path(out,paste0('hyprcoloc_',c$name,'_structure.txt')))
}
writeLines(capture.output(sessionInfo()),file.path(out,'HyPrColoc_sessionInfo.txt'))
print(rbindlist(results,fill=TRUE))
