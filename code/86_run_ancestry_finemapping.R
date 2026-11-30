suppressPackageStartupMessages({library(data.table);library(susieR);library(coloc)})
p<-'analysis_cache/upgrade_v3/ancestry';meta<-read.csv(file.path(p,'finemapping_dataset_design.csv'));summ<-list();pips<-list();css<-list()
for(i in seq_len(nrow(meta))){a<-meta[i,];v<-read.csv(file.path(p,paste0(a$dataset,'_variants.csv')));R<-as.matrix(read.csv(gzfile(file.path(p,paste0(a$dataset,'_LD.csv.gz'))),row.names=1,check.names=FALSE));stopifnot(identical(rownames(R),v$rsid));R<-.9999*R+.0001*diag(nrow(R));la<-tryCatch(estimate_s_rss(v$z,R,n=a$n_model),error=function(e)NA_real_)
 f<-tryCatch(susie_rss(z=v$z,R=R,n=a$n_model,L=5,estimate_residual_variance=FALSE,max_iter=1000),error=function(e)list(error=conditionMessage(e)));saveRDS(f,file.path(p,paste0(a$dataset,'_susie.rds')))
 if(is.null(f$pip)){summ[[length(summ)+1]]<-data.frame(dataset=a$dataset,n_variants=nrow(v),RSS_mismatch=la,error=f$error);next}
 pp<-data.frame(dataset=a$dataset,rsid=v$rsid,PIP=f$pip,z=v$z);pips[[length(pips)+1]]<-pp
 for(j in seq_along(f$sets$cs)){idx<-f$sets$cs[[j]];if(length(idx))css[[length(css)+1]]<-data.frame(dataset=a$dataset,credible_set=names(f$sets$cs)[j],rsid=v$rsid[idx],PIP=f$pip[idx])}
 summ[[length(summ)+1]]<-data.frame(dataset=a$dataset,n_variants=nrow(v),RSS_mismatch=la,converged=f$converged,n_credible_sets=length(f$sets$cs),top_variant=v$rsid[which.max(f$pip)],max_PIP=max(f$pip),PIP_rs11031005=f$pip[match('rs11031005',v$rsid)],PIP_rs11031006=f$pip[match('rs11031006',v$rsid)],error='')
}
fwrite(rbindlist(summ,fill=TRUE),file.path(p,'ancestry_susie_summary.csv'));fwrite(rbindlist(pips,fill=TRUE),file.path(p,'ancestry_susie_PIPs.csv'));if(length(css))fwrite(rbindlist(css,fill=TRUE),file.path(p,'ancestry_susie_credible_sets.csv'))
# Independent BBJ regional colocalization against European UKB-PPP: exploratory cross-ancestry comparison.
out<-list();ncc<-list(Endometriosis=c(1786,80975),Ovarian_Cyst=c(2896,79865),UF=c(14475,65733),Uterine_prolapse=c(423,82338))
for(key in names(ncc)){
 v<-read.csv(file.path('analysis_cache/upgrade_v3/results',paste0('BBJ_',key,'_coloc_input.csv')));v<-v[is.finite(v$BETA)&is.finite(v$sebeta)&v$sebeta>0,];ns<-ncc[[key]]
 for(pr in c(1e-5,1e-6)){
  f<-coloc.abf(list(beta=v$BETA,varbeta=v$SE^2,snp=v$rsid,type='quant',sdY=1,N=33042),list(beta=v$beta_bbj_aligned,varbeta=v$sebeta^2,snp=v$rsid,type='cc',s=ns[1]/sum(ns),N=sum(ns)),p1=1e-4,p2=1e-4,p12=pr);z<-as.list(f$summary);z$dataset<-key;z$p12<-pr;out[[length(out)+1]]<-as.data.table(z)
 }
}
fwrite(rbindlist(out,fill=TRUE),file.path(p,'BBJ_cross_ancestry_ABF_coloc.csv'));capture.output(sessionInfo(),file=file.path(p,'ancestry_sessionInfo.txt'))
