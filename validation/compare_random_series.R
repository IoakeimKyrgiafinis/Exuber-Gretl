# Reference: exuber 2.0.0.9000 at commit 8044973 (23 December 2026),
# installed from https://github.com/kvasilopoulos/exuber
# writes the series and the reference values for compare_random_series.inp
suppressMessages(suppressWarnings(library(exuber))); options(warn=-1); set.seed(20261224)
D <- "random_series/"; mw <- function(m,f) write.table(rbind(c(nrow(m),ncol(m)),NULL),f,row.names=F,col.names=F)
out <- function(m,f){ m<-as.matrix(m); m[!is.finite(m)] <- NA; con<-file(f,"w"); writeLines(paste(nrow(m),ncol(m)),con); 
  write.table(format(m,digits=17,trim=TRUE),con,row.names=F,col.names=F,quote=F); close(con)}
q <- function(e) tryCatch(suppressMessages(e), error=function(z) NULL)
n <- 60
for (i in 1:n) {
  T <- sample(c(30,45,60,90,120,200,300),1); lag <- sample(0:3,1); k <- (i-1)%%12
  y <- switch(k+1, 100+cumsum(rnorm(T)), sim_psy1(T), sim_psy2(T), sim_evans(T)*20, sim_blan(T), 1e6+cumsum(rnorm(T,sd=50)),
     1e-6*(5+cumsum(rnorm(T,sd=.1))), exp(cumsum(rnorm(T,.01,.03))), round(100+cumsum(rnorm(T))), as.numeric(arima.sim(list(ar=.5),T)),
     cumsum(rt(T,2)), sim_ps1(T,sigma=3))
  y <- as.numeric(y); r <- q(radf(y,lag=lag)); if(is.null(r)) { cat("R error",i,k,T,lag,"\n"); next }
  m <- psy_minw(T); out(y,paste0(D,"y",i,".mat")); out(c(T,lag,k,m),paste0(D,"info",i,".mat"))
  S <- function(r) if(is.null(r)) rep(NA,3) else c(r$adf,r$sadf,r$gsadf)
  a <- rbind(S(r),S(q(radf_tt(y))),S(q(radf_kp(y))),S(q(radf_sbz(y))),S(q(radf_sign(y))),S(q(radf_sign_dm(y))))
  out(a,paste0(D,"rec",i,".mat")); out(cbind(r$badf,r$bsadf),paste0(D,"seq",i,".mat"))
}

suppressMessages(suppressWarnings(library(exuber))); options(warn=-1)
D <- "random_series/"
rd <- function(f){ x<-scan(f,quiet=T,skip=1); as.numeric(x)}
out <- function(m,f){ m<-as.matrix(m); m<-matrix(suppressWarnings(as.numeric(m)),nrow(m)); m[!is.finite(m)] <- NA; con<-file(f,"w"); writeLines(paste(nrow(m),ncol(m)),con); 
  write.table(format(m,digits=17,trim=TRUE),con,row.names=F,col.names=F,quote=F); close(con)}
q <- function(e) tryCatch(suppressMessages(e), error=function(z) {NULL})
P <- function(v,n) { v<-suppressWarnings(as.numeric(unlist(v))); if(length(v)==0) v<-rep(NA,n); length(v)<-n; v}
for (i in 1:60) { y<-rd(paste0(D,"y",i,".mat")); L<-NULL
 for (t in c("ssu","gssu")) { r<-q(ssu_test(y,type=t)); L<-rbind(L,P(max(r$stat,na.rm=T),5)) }
 for (t in c("cs","gcs","cssq","gcssq")) { r<-q(cusum_test(y,type=t)); L<-rbind(L,P(c(r$sup,if(is.null(r$inf)) NA else r$inf),5)) }
 r<-q(lbi_test(y)); L<-rbind(L,P(r$stat,5))
 r<-q(dating_hls(y)); L<-rbind(L,P(c(r$model,r$origination,r$collapse,r$recovery),5))
 for (k in 3:4) for (t in c("ols","wls")) { r<-q(dating_pdc(y,regimes=k,type=t)); L<-rbind(L,P(c(r$origination,r$collapse,if(k==4) r$recovery else NA),5)) }
 for (o in c(TRUE,FALSE)) { r<-q(dating_knp(y,omit=o)); L<-rbind(L,P(c(r$origination,r$collapse,r$delta),5)) }
 for (m in c(1,3)) { r<-q(dating_knp(y,breaks=m)); L<-rbind(L,P(c(r$origination,r$collapse,r$delta),5)) }
 for (s in c(0,.4)) { r<-q(monitor(y,r_star=.6,boundary="kurozumi",s0=s)); L<-rbind(L,P(c(r$alarm,max(r$stat,na.rm=T)),5)) }
 for (t in c("standard","kernel")) { r<-q(monitor_cusum(y,r_star=.5,type=t)); L<-rbind(L,P(c(r$alarm,sum(abs(r$S),na.rm=T)),5)) }
 r<-q(monitor_lbi(y,r_star=.5,c_bar=2)); L<-rbind(L,P(c(r$alarm,sum(abs(r$stat),na.rm=T)),5))
 out(L,paste0(D,"oth",i,".mat")) }
