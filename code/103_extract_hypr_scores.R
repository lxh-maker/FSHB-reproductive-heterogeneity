o<-'analysis_cache/review4';p<-'analysis_cache/reviewer_revision'
b<-read.csv(file.path(p,'multitrait_betas.csv'),row.names=1,check.names=FALSE);r<-read.delim(gzfile('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz'),check.names=FALSE);ids<-intersect(rownames(b),r[[1]])
files<-list.files(o,pattern='^empirical_.*\\.rds$',full.names=TRUE);rows<-list()
for(file in files){
 f<-readRDS(file);config<-sub('\\.rds$','',basename(file))
 for(j in seq_along(f$snpscores)){
  s<-f$snpscores[[j]];stopifnot(length(s)==length(ids),abs(sum(s)-1)<1e-7)
  if(is.null(names(s)))names(s)<-ids
  stopifnot(abs(s[f$results$candidate_snp[j]]-f$results$posterior_explained_by_snp[j])<.00011)
  for(rs in c('rs11031005','rs11031006'))rows[[length(rows)+1]]<-data.frame(config=config,cluster_iteration=f$results$iteration[j],rsid=rs,posterior_contribution=unname(s[rs]))
 }
}
write.csv(do.call(rbind,rows),file.path(o,'HyPr_empirical_two_variant_contributions.csv'),row.names=FALSE)
