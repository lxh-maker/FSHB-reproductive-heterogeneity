suppressPackageStartupMessages({library(GenomicSEM);library(data.table)})
args <- commandArgs(TRUE)
base <- if(length(args)>=1) args[1] else 'analysis_cache/upgrade_v3/genomicsem'
o <- if(length(args)>=2) args[2] else 'analysis_cache/direction_axis_v5/five_trait_sem'
dir.create(o, recursive=TRUE, showWarnings=FALSE)
acc <- c('GCST90454204','GCST90454213','GCST90454215','GCST90454221')
files <- c(file.path(base,paste0(acc,'.sumstats.gz')),file.path(o,'MenopausalSymptoms_FinnGenR12.sumstats.gz'))
nm <- c('Leiomyoma','Endometriosis','OvarianCyst','Bleeding','MenopausalSymptoms')
ld <- ldsc(traits=files,sample.prev=rep(NA,5),population.prev=rep(NA,5),
           ld=file.path(base,'ld'),wld=file.path(base,'weights'),sep_weights=TRUE,
           trait.names=nm,n.blocks=200,stand=TRUE,ldsc.log=file.path(o,'five_traits'))
saveRDS(ld,file.path(o,'ldsc_five.rds'))
for(n in c('S','V','I','N','S_Stand','V_Stand')) if(!is.null(ld[[n]]))
 write.csv(ld[[n]],file.path(o,paste0('five_',n,'.csv')),row.names=TRUE)

model <- paste0('F1 =~ ',paste(nm,collapse=' + '))
warns <- character()
fit <- withCallingHandlers(usermodel(ld,model=model,estimation='DWLS',CFIcalc=TRUE,std.lv=TRUE),
 warning=function(w){warns <<- c(warns,conditionMessage(w));invokeRestart('muffleWarning')})
saveRDS(fit,file.path(o,'five_factor_fit.rds'))
ft <- as.data.table(fit$modelfit);ft[,warnings:=paste(unique(warns),collapse=' | ')]
pr <- as.data.table(fit$results)
fwrite(ft,file.path(o,'five_factor_fit.csv'));fwrite(pr,file.path(o,'five_factor_parameters.csv'))

# Reuse the already harmonized effective-N candidate coefficients for the four
# discovery traits, and derive the fifth on the same standardized-genotype scale.
s <- fread(file.path(o,'SEM_two_snps_C_A.csv'))
for(x in c('PCOS','Prolapse','Amenorrhea','Oligomenorrhea'))
 s[, (c(paste0('beta.',x),paste0('se.',x))) := NULL]
m <- fread(file.path(o,'MenopausalSymptoms_FinnGenR12_two_snps.csv'))
m <- m[match(s$SNP,rsids)]
target <- c(rs11031005='C',rs11031006='A')
sgn <- ifelse(m$alt==target[s$SNP],1,-1)
z <- sgn*m$beta/m$sebeta
n_eff <- 82152.41442677261
v <- 2*s$MAF*(1-s$MAF)
s[,`:=`(beta.MenopausalSymptoms=z/sqrt(n_eff*v),se.MenopausalSymptoms=1/sqrt(n_eff*v))]
cols <- c('SNP','CHR','BP','MAF','A1','A2',paste0('beta.',nm),paste0('se.',nm))
s <- s[,..cols]
fwrite(s,file.path(o,'five_two_snps_C_A.csv'))
gw <- userGWAS(ld,s,model=paste0(model,'\nF1 ~ SNP'),sub='F1~SNP',parallel=FALSE,
               GC='standard',smooth_check=TRUE,fix_measurement=TRUE,Q_SNP=TRUE)
saveRDS(gw,file.path(o,'five_QSNP.rds'))
fwrite(rbindlist(gw,fill=TRUE),file.path(o,'five_QSNP_C_A.csv'))

pair <- which(lower.tri(matrix(0,5,5),diag=TRUE),arr.ind=TRUE)
index <- function(i,j) which(pair[,1]==max(i,j)&pair[,2]==min(i,j))
h <- data.table(trait=nm,h2_effective=diag(ld$S),
 h2_SE=vapply(1:5,function(i)sqrt(ld$V[index(i,i),index(i,i)]),numeric(1)),intercept=diag(ld$I))
h[,h2_Z:=h2_effective/h2_SE]
fwrite(h,file.path(o,'five_LDSC_univariate.csv'))
capture.output(sessionInfo(),file=file.path(o,'five_sessionInfo.txt'))
cat('FIVE_TRAIT_SEM_COMPLETE\n')
