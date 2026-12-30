# Reference: exuber 2.0.0.9000 at commit 8044973 (23 December 2026),
# installed from https://github.com/kvasilopoulos/exuber
suppressWarnings(suppressMessages({library(exuber); library(dplyr)}))
options(digits=17)
set.seed(42)
wm <- function(x, f) { x <- as.matrix(x); x[is.infinite(x)] <- NA; con <- file(f,"w"); writeLines(paste(nrow(x), ncol(x)), con); write.table(format(x, digits=17, trim=TRUE), con, row.names=FALSE, col.names=FALSE, quote=FALSE); close(con)}
D <- cbind(a=sim_psy1(120, seed=7), b=sim_psy2(160, seed=3)[1:120], c=sim_ps1(120, seed=11), d=cumsum(rnorm(120)))
D2 <- cbind(a=sim_psy2(300, seed=5), b=sim_ps1(300, seed=2), c=sim_psy1(300, seed=9, e=sim_vol_break(299, seed=4)))
S <- list(A=D, B=D2)
for (nm in names(S)) { X <- S[[nm]]; wm(X, paste0("X_",nm,".mat"))
  n <- nrow(X); out <- function(x, s) wm(x, paste0(s,"_",nm,".mat"))
  for (l in c(0,1,3)) { r <- radf(X, lag=l); out(cbind(r$adf,r$sadf,r$gsadf), paste0("psy",l)); out(r$bsadf, paste0("psybs",l)); out(r$badf, paste0("psyba",l)); out(cbind(r$bsadf_panel), paste0("panel",l)) }
  r <- radf_tt(X); out(cbind(r$adf,r$sadf,r$gsadf),"tt"); out(r$bsadf,"ttbs"); out(r$badf,"ttba")
  r <- radf_kp(X); out(cbind(r$adf,r$sadf,r$gsadf),"kp"); out(r$bsadf,"kpbs")
  r <- radf_sbz(X); out(cbind(r$adf,r$sadf,r$gsadf),"sbz"); out(r$bsadf,"sbzbs")
  r <- radf_sign(X); out(cbind(r$adf,r$sadf,r$gsadf),"sign"); out(r$bsadf,"signbs")
  r <- radf_sign_dm(X); out(cbind(r$adf,r$sadf,r$gsadf),"signdm"); out(r$bsadf,"signdmbs")
  r <- radf_common(X); out(cbind(r$adf,r$sadf,r$gsadf),"common"); out(cbind(r$bsadf),"commonbs")
  r <- suppressWarnings(quantile_test(X, nrep=50)); out(cbind(r$tstat, r$tau, r$delta),"qtest")
  for (t in c("ssu","gssu")) { r <- ssu_test(X, type=t); out(r$stat, t) }
  for (t in c("cs","gcs","cssq","gcssq")) { r <- cusum_test(X, type=t); out(cbind(r$sup, if(is.null(r$inf)) rep(NA,ncol(X)) else r$inf), t) }
  r <- lbi_test(X); out(cbind(r$stat), "lbi")
  r <- dating_hls(X); out(cbind(r$model,r$origination,r$collapse,r$recovery,r$bic),"hls")
  for (k in 3:4) for (t in c("ols","wls")) { r <- dating_pdc(X, regimes=k, type=t); out(cbind(r$origination,r$collapse,if(k==4) r$recovery else rep(NA,ncol(X))), paste0("pdc",k,t)) }
  for (o in c(TRUE,FALSE)) { r <- dating_knp(X, omit=o); out(cbind(r$origination,r$collapse,r$delta), paste0("knp2",o)) }
  for (m in c(1,3,4)) { r <- dating_knp(X, breaks=m); out(cbind(c(r$origination),c(r$collapse),c(r$delta)), paste0("knp",m)) }
  for (b in c("kurozumi","fluc")) for (rs in c(0.3,0.5)) { r <- monitor(X, r_star=rs, boundary=b, lag=1, minw=20); out(cbind(as.numeric(r$alarm), r$boundary), paste0("mon",b,rs)) }
  for (s in c(0.4,0.8)) { r <- monitor(X, r_star=0.4, boundary="kurozumi", s0=s); out(r$stat, paste0("mongs",s)); out(cbind(as.numeric(r$alarm)), paste0("mongsal",s)) ; out(cbind(r$boundary), paste0("mongsb",s))}
  for (t in c("standard","kernel")) for (b in c("asymptotic","finite")) { r <- monitor_cusum(X, r_star=0.3, type=t, boundary=b); out(r$S, paste0("cu",t,b)); out(cbind(as.numeric(r$alarm)), paste0("cual",t,b)); out(r$boundary, paste0("cub",t,b)) }
  for (cb in c(0,2)) { r <- monitor_lbi(X, r_star=0.3, c_bar=cb); out(r$stat, paste0("ml",cb)); out(cbind(as.numeric(r$alarm)), paste0("mlal",cb)) }
  r <- monitor_quantile(X, nrep=20, tau=0.6); out(r$stat, "qpwy"); out(cbind(r$delta),"qpwyd")
  r <- cobubble_test(X[,2], X[,1], nboot=20); out(cbind(r$S, r$lag), "cob")
  r <- contagion_reg(X[,2], X[,1], d=2); out(cbind(r$delta2), "cont"); out(cbind(r$h, attr(r,"S")),"conth")
  r <- contagion_reg(X[,2], X[,1], d=2, h=0.2); out(cbind(r$delta2), "cont2")
  for (t in c("normal","cauchy")) { r <- rootstamp(X[50:66,1], type=t); out(cbind(r$rho,r$se,r$t_stat,r$rho_ci[1],r$rho_ci[2],r$doubling_time,r$doubling_time_ci[1],r$doubling_time_ci[2]), paste0("root",t)) }
}
r <- monitor_quantile(D[,1:2], nrep=20, tau=0.5, type="qpsy"); wm(r$stat, "qpsy_A.mat")

# ---- second part: dates and simulated critical values ----
wm2 <- function(x, f) { x <- as.matrix(x); x[is.infinite(x)] <- NA; con <- file(f,"w"); writeLines(paste(nrow(x), ncol(x)), con); write.table(format(x, digits=17, trim=TRUE), con, row.names=FALSE, col.names=FALSE, quote=FALSE); close(con)}
rd <- function(f) { x <- as.matrix(read.table(f, skip=1)); colnames(x) <- letters[1:ncol(x)]; x }
dsm <- function(ds, nms) { o <- NULL; for (i in seq_along(nms)) { d <- ds[[nms[i]]]; if (!is.null(d) && nrow(d)>0) o <- rbind(o, cbind(i, as.numeric(d$Start), as.numeric(d$Peak), as.numeric(d$End), d$Duration, ifelse(d$Signal=="positive",1,-1), as.numeric(d$Ongoing))) }; if (is.null(o)) matrix(0,1,7) else o }
for (nm in c("A","B")) { X <- rd(paste0("X_",nm,".mat")); n <- nrow(X); out <- function(x,s) wm2(x, paste0(s,"_",nm,".mat"))
  # cut the data so that some bubbles are still running
  for (cut in c(n, round(.52*n))) { Z <- X[1:cut,]; r <- radf(Z); cv <- radf_mc_cv(cut, nrep=500, seed=1)
    out(cbind(cv$gsadf_cv, cv$sadf_cv), paste0("dcv",cut==n)); out(cv$bsadf_cv, paste0("dcvs",cut==n))
    for (md in c(0,5)) for (op in c("gsadf","sadf")) { ds <- try(suppressWarnings(datestamp(r, cv, min_duration=md, option=op)), silent=TRUE); out(if (inherits(ds,"try-error")) matrix(0,1,7) else dsm(ds, letters[1:ncol(X)]), paste0("ds",op,md,cut==n)) }
    ds <- suppressWarnings(datestamp(r, option="svadf")); out(dsm(ds, letters[1:ncol(X)]), paste0("dssv",cut==n))
  }
  # wild bootstrap values handed over, so HLW can be compared
  cv <- radf_wb_cv(X, nboot=199, seed=1); out(cbind(cv$gsadf_cv), "wcv"); for (j in 1:ncol(X)) out(cv$bsadf_cv[,,j], paste0("wcvs",j))
  h <- dating_hlw(X, cv=cv); o <- NULL; for (i in 1:ncol(X)) { d <- h[[letters[i]]]; if (!is.null(d) && nrow(d)>0) o <- rbind(o, cbind(i, as.matrix(d[,c("model","origination","collapse","recovery")]))) }; out(o, "hlw")
}
# distributions under the null: 4000 draws each
q <- function(cv) c(cv$sadf_cv, cv$gsadf_cv)
set.seed(1); y <- rd("X_B.mat")[,3]; z <- rd("X_A.mat")
O <- rbind(mc0=q(radf_mc_cv(120,nrep=4000,seed=1)), mc2=q(radf_mc_cv(120,nrep=4000,seed=1,lag=2)), tt=q(radf_tt_cv(120,nrep=4000,seed=1)), sign=q(radf_sign_cv(120,nrep=4000,seed=1)), signdm=q(radf_sign_dm_cv(120,nrep=4000,seed=1)),
 wild=q(radf_wb_cv(y,nboot=4000,seed=1)), wps=q(radf_wb_ps_cv(y,nboot=4000,seed=1)), sbz=q(radf_sbz_cv(y,nboot=2000,seed=1)), common=q(radf_common_cv(120,5,nrep=2000,seed=1)))
wm2(O,"null_R.mat"); print(round(O,3))
sb <- radf_sb_cv(z, nboot=2000, seed=1, lag=1); print(round(sb$gsadf_panel_cv,3)); wm2(cbind(sb$gsadf_panel_cv),"sb_R.mat"); wm2(sb$bsadf_panel_cv,"sbs_R.mat")
rc <- radf_recovery(z, nrep=4000, seed=1, min_duration=5); print(rc$f_c); print(rc$f_r)
u <- radf_sbz_union(z, nboot=2000, seed=1); print(round(cbind(u$supDF,u$supBZ,u$U,u$p_supDF,u$p_supBZ,u$p_U),3))
qt <- quantile_test(z, nrep=4000, seed=1); print(round(cbind(qt$tstat,qt$crit),3))
m <- monitor(z, nboot=4000, seed=1, r_star=.4); print(m$boundary); print(m$alarm)
co <- cobubble_test(z[,2], z[,1], nboot=4000, seed=1); print(c(co$S,co$cv,co$p_value))
mq <- monitor_quantile(z, nrep=4000, seed=1, tau=.5); print(mq$boundary); print(mq$alarm)
