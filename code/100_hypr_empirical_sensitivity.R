suppressPackageStartupMessages({library(hyprcoloc);library(data.table);library(Matrix)})
p<-'analysis_cache/reviewer_revision';o<-'analysis_cache/review4'
b<-read.csv(file.path(p,'multitrait_betas.csv'),row.names=1,check.names=FALSE);s<-read.csv(file.path(p,'multitrait_ses.csv'),row.names=1,check.names=FALSE)
labs<-c('FSHB','Leiomyoma','PMOS_historical_PCOS','Endometriosis','Genital_prolapse','Ovarian_cyst','Amenorrhea','Oligomenorrhea','Menstrual_bleeding')
colnames(b)<-colnames(s)<-labs
rr<-read.delim(gzfile('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz'),check.names=FALSE);rn<-rr[[1]];R<-as.matrix(rr[,-1]);dimnames(R)<-list(rn,colnames(rr)[-1]);v<-fread('analysis_cache/ukbb_ld_fshb_100kb_variants.tsv');al<-read.csv(file.path(p,'multitrait_alleles.csv'),row.names=1)
ids<-intersect(rownames(b),rn);b<-as.matrix(b[ids,]);s<-as.matrix(s[ids,]);flip<-ifelse(al[ids,'ALLELE1']==v$allele2[match(ids,v$rsid)],1,-1);b<-b*flip;R<-.95*R[ids,ids]+.05*diag(length(ids))
overlap<-matrix(1,9,9);overlap[1,-1]<-overlap[-1,1]<-0
rows<-list();scores<-list();repairs<-list()
for(cut in c('P1e4','P1e5')){
 file<-if(cut=='P1e4')'HyPr_empirical_null_Z_correlation.csv' else 'HyPr_empirical_null_Z_correlation_P1e5.csv'
 E0<-as.matrix(read.csv(file.path(o,file),row.names=1,check.names=FALSE));E<-as.matrix(nearPD(E0,corr=TRUE)$mat);tc<-diag(9);tc[-1,-1]<-E
 repairs[[cut]]<-data.table(cutoff=cut,max_repair=max(abs(E-E0)),minimum_eigen_before=min(eigen(E0)$values))
 for(pr in c(.02,.01,.005)){
  config<-paste0('empirical_',cut,'_prior_',pr)
  f<-hyprcoloc(b,s,binary.outcomes=c(0,rep(1,8)),trait.names=labs,snp.id=ids,prior.c=pr,reg.thresh=.8,align.thresh=.8,ind.traits=FALSE,snpscores=TRUE,ld.matrix=R,trait.cor=tc,sample.overlap=overlap)
  saveRDS(f,file.path(o,paste0(config,'.rds')));z<-as.data.table(f$results);z[,`:=`(config=config,prior_c=pr,correlation_type='empirical null-region Z composite proxy; full disease overlap assumed')];rows[[length(rows)+1]]<-z
  # Preserve raw output structure, never infer a SNP score by its row order.
  capture.output(str(f$snpscores),file=file.path(o,paste0(config,'_score_structure.txt')))
 }
}
fwrite(rbindlist(rows,fill=TRUE),file.path(o,'HyPr_empirical_clusters.csv'));fwrite(rbindlist(repairs),file.path(o,'HyPr_empirical_matrix_QC.csv'))
capture.output(sessionInfo(),file=file.path(o,'HyPr_sessionInfo.txt'));cat('EMPIRICAL_HYPR_COMPLETE\n')
