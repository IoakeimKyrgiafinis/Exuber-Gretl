# Reference: exuber 2.0.0.9000 at commit 8044973 (23 December 2026),
# installed from https://github.com/kvasilopoulos/exuber
# Reference values for compare_settings.inp: simulators with given shocks and
# the less common settings. Run in the folder "validation".
suppressMessages(library(exuber))
wm <- function(x, f) { x <- as.matrix(x); con <- file(file.path("reference", f), "w"); writeLines(paste(nrow(x), ncol(x)), con)
  write.table(format(x, digits=17, trim=TRUE), con, row.names=FALSE, col.names=FALSE, quote=FALSE); close(con) }
set.seed(1); n <- 120
e <- rnorm(n-1)*6.79; w <- rnorm(n-1)
wm(cbind(e, w), "set_shocks.mat")
wm(cbind(sim_psy1(n, e=e),
         sim_psy1(n, te=40, tf=70, c=1.3, alpha=.7, e=e, shifts=data.frame(date=c(30,55), size=c(40,-60))),
         sim_psy1(n, e=e, coef_noise=w, coef_a=4),
         sim_psy1(n, te=1, tf=60, c=.03, alpha=0, e=e, coef_noise=w, coef_a=.5, shifts=data.frame(date=2, size=9)),
         sim_ps1(n, e=e),
         sim_ps1(n, te=30, tf=70, tr=80, c1=2, c2=.5, eta=.7, beta=.3, e=e)), "set_sim.mat")
X <- as.matrix(as.data.frame(lapply(sim_data, as.numeric))); wm(X, "set_X.mat")
q <- quantile_test(X, tau_grid=c(.3,.45,.7), nrep=20, seed=1); wm(cbind(q$tstat, q$tau, q$delta), "set_quantile.mat")
m <- monitor_cusum(X, r_star=.4, b_alpha=3); wm(m$S, "set_cusum.mat"); wm(m$boundary, "set_cusumb.mat")
g <- contagion_reg(X[,1], X[,2], d=1, h=.15, r_grid=seq(.3,1,length.out=15)); wm(cbind(g$r_grid, g$delta2), "set_contagion.mat")
p <- attr(radf_common(X, r=3), "prcomp"); wm(p$x, "set_common.mat"); wm(cbind(p$rotation, p$sdev^2/sum(p$sdev^2)), "set_loadings.mat")
r <- radf(X); cv <- radf_mc_cv(100, nrep=500, seed=1); wm(cv$bsadf_cv, "set_cv.mat"); wm(cbind(cv$adf_cv, cv$sadf_cv, cv$gsadf_cv), "set_cvs.mat")
d <- datestamp(r, cv, sig_lvl=90); o <- NULL
for (i in 1:5) { k <- d[[colnames(X)[i]]]; if (!is.null(k) && nrow(k) > 0) o <- rbind(o, cbind(i, k$Start, k$Peak, k$End, k$Duration)) }
wm(o, "set_dates.mat")
