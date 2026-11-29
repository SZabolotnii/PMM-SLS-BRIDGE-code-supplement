#!/usr/bin/env Rscript
# H1 equivalence table of the original submission: candidate generator of Supplement Table S2
# (PMM2, SLS, GMM2 relative efficiency over OLS and cor(PMM2, SLS) on chi^2(3) and Gamma(2,1),
# n = 100, 200, 500, 1000). Recovered from the pilot workspace in the round-2 revision
# (AISM-D-26-00101R1, Reviewer 1 minor 6); estimating code unchanged. Note M = 4000 here.
# Run from the repository root:  Rscript experiments/h1_table.R   [writes $OUT or the default]
suppressMessages({library(EstemPMM); library(gmm)})
sls_fit <- function(y,x){n<-length(y);o<-lm(y~x);b<-coef(o);e<-residuals(o)
 s2<-mean(e^2);m3<-mean(e^3);m4<-mean(e^4);mu<-b[1]+b[2]*x
 W11<-rep(s2,n);W12<-2*mu*s2+m3;W22<-4*mu^2*s2+4*mu*m3+(m4-s2^2);d<-W11*W22-W12^2+1e-10
 rho<-function(p){mm<-p[1]+p[2]*x;cbind(y-mm,y^2-mm^2-p[3])}
 ob<-function(p){r<-rho(p);sum((W22/d)*r[,1]^2-2*(W12/d)*r[,1]*r[,2]+(W11/d)*r[,2]^2)}
 unname(optim(c(b,s2),ob,method="BFGS",control=list(maxit=600,reltol=1e-11))$par[2])}
gmm_fit<-function(y,x){o<-lm(y~x);g<-function(th,d){yy<-d[,1];xx<-d[,2];e<-yy-th[1]-th[2]*xx;cbind(e,xx*e,e^2-th[3],xx*(e^2-th[3]))}
 f<-tryCatch(gmm(g,cbind(y,x),c(coef(o),mean(residuals(o)^2)),type="twoStep",wmatrix="optimal",vcov="iid"),error=function(e)NULL)
 if(is.null(f))NA else unname(coef(f)[2])}
gen<-function(n,t)switch(t,chisq3=rchisq(n,3)-3,gamma2=rgamma(n,2,1)-2)
g2<-function(t)switch(t,chisq3=1-(8/3)/6,gamma2=1-2/5)
B<-c(2,1.5);M<-4000
rows <- list()
cat(sprintf("err n OLS PMM2 SLS GMM theory cor\n"))
for(t in c("chisq3","gamma2"))for(n in c(100,200,500,1000)){
 set.seed(20260603+n+sum(utf8ToInt(t)))
 o<-p2<-sl<-gm<-numeric(M)
 for(m in 1:M){x<-runif(n,0,5);y<-B[1]+B[2]*x+gen(n,t);df<-data.frame(y=y,x=x)
  o[m]<-coef(lm(y~x,df))[2];p2[m]<-coef(lm_pmm2(y~x,data=df))[2];sl[m]<-sls_fit(y,x);gm[m]<-gmm_fit(y,x)}
 ms<-function(v)mean((v-B[2])^2,na.rm=T)
 cat(sprintf("%s %d %.3f %.3f %.3f %.3f %.3f %.4f\n",t,n,ms(o)/ms(o),ms(o)/ms(p2),ms(o)/ms(sl),ms(o)/ms(gm),1/g2(t),cor(p2,sl,use="complete.obs")))
 rows[[length(rows)+1]] <- data.frame(err=t, n=n, M=M, RE_pmm2=ms(o)/ms(p2), RE_sls=ms(o)/ms(sl),
   RE_gmm=ms(o)/ms(gm), inv_g2=1/g2(t), cor_p2_sls=cor(p2,sl,use="complete.obs"))
}
dest <- Sys.getenv("OUT", unset = "experiments/h1_table_results.csv")
dir.create(dirname(dest), recursive = TRUE, showWarnings = FALSE)
write.csv(do.call(rbind, rows), dest, row.names = FALSE)
cat("\nwrote", dest, "\n")
