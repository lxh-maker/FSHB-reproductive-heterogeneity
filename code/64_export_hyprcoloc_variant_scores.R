out<-'analysis_cache/reviewer_revision'
b<-read.csv(file.path(out,'multitrait_betas.csv'),row.names=1,check.names=FALSE)
ld<-read.delim(gzfile('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz'),check.names=FALSE)
ids<-intersect(rownames(b),ld[[1]])
configs<-c('default_independence','prior_c_0.01','prior_c_0.005','threshold_0.9','uniform_priors','overlap_rho_0.2','overlap_rho_0.5')
rows<-list()
for(n in configs){
 f<-readRDS(file.path(out,paste0('hyprcoloc_',n,'.rds')))
 score<-f$snpscores[[1]]
 if(is.null(names(score)))names(score)<-ids
 stopifnot(length(score)==length(ids),abs(sum(score)-1)<1e-7)
 for(snp in c('rs11031005','rs11031006'))rows[[length(rows)+1]]<-data.frame(config=n,cluster_iteration=f$results$iteration[1],rsid=snp,posterior_contribution=unname(score[snp]))
 candidate<-f$results$candidate_snp[1]
 stopifnot(abs(score[candidate]-f$results$posterior_explained_by_snp[1])<.0001)
}
result<-do.call(rbind,rows)
write.csv(result,file.path(out,'hyprcoloc_two_variant_contributions.csv'),row.names=FALSE)
print(result)
