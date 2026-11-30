library(data.table)
for(f in list.files('analysis_cache/upgrade_v3/mvmr_source/MVMR-master/R',pattern='\\.R$',full.names=TRUE))source(f)
p<-'analysis_cache/upgrade_v3/results'; hs<-c('FSH','LH','Testosterone');res<-list();strength<-list();loo<-list();het<-list();ix<-1
for(a in c('GCST90454204','GCST90454213','GCST90454215','GCST90454221')){
 z<-read.csv(file.path(p,paste0('mvmr_',a,'.csv')));b<-as.matrix(z[paste0('b_',hs)]);s<-as.matrix(z[paste0('s_',hs)])
 input<-format_mvmr(BXGs=b,BYG=z$by,seBXGs=s,seBYG=z$sy,RSID=z$rsid)
 for(rho in c(-.25,0,.25,.5)){
  R<-matrix(rho,3,3);diag(R)<-1;cv<-lapply(seq_len(nrow(z)),function(i)diag(s[i,])%*%R%*%diag(s[i,]))
  F<-strength_mvmr(input,gencov=cv)
  strength[[length(strength)+1]]<-data.frame(outcome=a,rho=rho,hormone=hs,conditional_F=as.numeric(F[1,]))
  q<-pleiotropy_mvmr(input,gencov=cv,estimator='qmin');het[[length(het)+1]]<-data.frame(outcome=a,rho=rho,nsnp=nrow(z),Q_A=q$Qstat,Q_A_df=nrow(z)-3,Q_A_p=q$Qpval)
 }
 fit<-lm.wfit(b,z$by,1/z$sy^2);Q<-sum(fit$residuals^2/z$sy^2);v<-solve(t(b)%*%(b/z$sy^2))*max(1,Q/(nrow(z)-3));se<-sqrt(diag(v));res[[length(res)+1]]<-data.frame(outcome=a,hormone=hs,nsnp=nrow(z),beta=fit$coefficients,se=se,p=2*pnorm(-abs(fit$coefficients/se)),Q_IVW=Q,Q_df=nrow(z)-3,Q_p=pchisq(Q,nrow(z)-3,lower.tail=FALSE),warning='Interpret only if conditional strength and assumptions adequate')
 for(j in seq_len(nrow(z))){f<-lm.wfit(b[-j,],z$by[-j],1/z$sy[-j]^2);loo[[length(loo)+1]]<-data.frame(outcome=a,dropped=z$rsid[j],hormone=hs,beta=f$coefficients)}
}
rr<-rbindlist(res);rr[,fdr:=p.adjust(p,'BH')];fwrite(rr,file.path(p,'mvmr_estimates.csv'));fwrite(rbindlist(strength),file.path(p,'mvmr_conditional_strength.csv'));fwrite(rbindlist(het),file.path(p,'mvmr_QA_sensitivity.csv'));fwrite(rbindlist(loo),file.path(p,'mvmr_leave_one_out.csv'));capture.output(sessionInfo(),file=file.path(p,'mvmr_sessionInfo.txt'));print(rr)
