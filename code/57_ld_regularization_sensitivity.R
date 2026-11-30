#!/usr/bin/env Rscript
suppressPackageStartupMessages({library(data.table);library(coloc);library(Matrix)})
out <- 'analysis_cache/reviewer_revision';dir.create(out,recursive=TRUE,showWarnings=FALSE)
ld0 <- read.delim(gzfile('analysis_cache/ukbb_ld_fshb_100kb_matrix.tsv.gz'),check.names=FALSE)
ids <- ld0[[1]]; R0 <- as.matrix(ld0[,-1]);dimnames(R0)<-list(ids,colnames(ld0)[-1])
variants<-fread('analysis_cache/ukbb_ld_fshb_100kb_variants.tsv')
traits<-data.table(accession=c('GCST90454204','GCST90454213','GCST90454215','GCST90454221'),trait=c('Uterine leiomyoma','Endometriosis','Ovarian cyst','Menstrual bleeding abnormalities'),cases=c(51378,19588,32208,60359),controls=c(243913,213669,199850,189515))
summaries<-list();credible<-list();pips<-list()
for(i in seq_len(nrow(traits))){
  t<-traits[i];x<-as.data.table(read.delim(gzfile(sprintf('analysis_cache/fshb_coloc_details/%s_gene_100kb_coloc_snps.tsv.gz',t$accession))))
  x<-unique(x[startsWith(rsid,'rs') & nchar(ALLELE0)==1 & nchar(ALLELE1)==1 & is.finite(BETA) & is.finite(beta_o)],by='rsid')
  x<-merge(x,variants[,.(rsid,ld_allele1=allele1,ld_allele2=allele2)],by='rsid')
  x<-x[ALLELE1 %in% c(ld_allele1,ld_allele2) & ALLELE0 %in% c(ld_allele1,ld_allele2)]
  x[,ord:=match(rsid,ids)];setorder(x,ord)
  raw<-R0[x$rsid,x$rsid];flip<-ifelse(x$ALLELE1==x$ld_allele2,1,-1)
  b1<-x$BETA*flip;b2<-x$beta_o*flip;n2<-4/(1/t$cases+1/t$controls)
  min_eigen<-min(eigen(raw,symmetric=TRUE,only.values=TRUE)$values)
  minridge<-max(0,-min_eigen/(1-min_eigen)+1e-6)
  methods<-list(minimum_ridge=minridge,ridge_0.025=.025,ridge_0.05=.05,ridge_0.10=.10,nearPD=NA_real_)
  for(method in names(methods)){
    message(t$accession,' ',method)
    if(method=='nearPD') R<-as.matrix(nearPD(raw,corr=TRUE,keepDiag=TRUE,eig.tol=1e-7)$mat) else R<-(1-methods[[method]])*raw+methods[[method]]*diag(nrow(raw))
    dimnames(R)<-dimnames(raw);attr(R,'eigen')<-eigen(R,symmetric=TRUE)
    l1<-susieR::estimate_s_rss(b1/x$SE,R,n=33042,method='null-mle')
    l2<-susieR::estimate_s_rss(b2/x$standard_error,R,n=n2,method='null-mle')
    lr<-max(l1,l2);Rf<-(1-lr)*unclass(R)+lr*diag(nrow(R));dimnames(Rf)<-dimnames(raw)
    d1<-list(beta=b1,varbeta=x$SE^2,snp=x$rsid,N=33042,LD=Rf,type='quant',sdY=1)
    d2<-list(beta=b2,varbeta=x$standard_error^2,snp=x$rsid,N=n2,LD=Rf,type='cc',s=t$cases/(t$cases+t$controls))
    s1<-runsusie(d1,L=10,maxit=1000,repeat_until_convergence=FALSE)
    s2<-runsusie(d2,L=10,maxit=1000,repeat_until_convergence=FALSE)
    co<-coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-5)
    cs<-coloc.susie(s1,s2,p1=1e-4,p2=1e-4,p12=1e-6)
    h4<-function(z) if(is.null(z$summary)||!nrow(z$summary)) NA_real_ else max(z$summary$PP.H4.abf)
    summaries[[length(summaries)+1]]<-data.table(accession=t$accession,trait=t$trait,method=method,n_variants=nrow(x),ridge=methods[[method]],rss_exposure=l1,rss_outcome=l2,rss_used=lr,converged_protein=isTRUE(s1$converged),converged_outcome=isTRUE(s2$converged),n_cs_protein=length(s1$sets$cs),n_cs_outcome=length(s2$sets$cs),pp_h4=h4(co),pp_h4_strict=h4(cs),frobenius_relative_change=sqrt(sum((Rf-raw)^2)/sum(raw^2)))
    for(which in c('protein','outcome')){
      fit<-if(which=='protein')s1 else s2
      pp<-susieR::susie_get_pip(fit)
      pips[[length(pips)+1]]<-data.table(accession=t$accession,method=method,component=which,rsid=x$rsid,pip=pp)
      if(length(fit$sets$cs)) for(j in seq_along(fit$sets$cs)){
        members<-fit$sets$cs[[j]]
        credible[[length(credible)+1]]<-data.table(accession=t$accession,method=method,component=which,set=names(fit$sets$cs)[j],n_variants=length(members),members=paste(x$rsid[members],collapse=';'),coverage=fit$sets$coverage[j])
      }
    }
    saveRDS(list(protein=s1,outcome=s2,coloc=co,coloc_strict=cs),file.path(out,paste0(t$accession,'_',method,'.rds')))
    fwrite(rbindlist(summaries,fill=TRUE),file.path(out,'ld_regularization_summary.csv'))
    fwrite(rbindlist(credible,fill=TRUE),file.path(out,'ld_regularization_credible_sets.csv'))
    fwrite(rbindlist(pips,fill=TRUE),file.path(out,'ld_regularization_pips.csv.gz'))
  }
}
writeLines(capture.output(sessionInfo()),file.path(out,'R_sessionInfo.txt'))
print(rbindlist(summaries))
