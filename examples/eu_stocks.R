# Reference: exuber 2.0.0.9000 at commit 8044973 (23 December 2026),
# installed from https://github.com/kvasilopoulos/exuber
# The same example with exuber in R
library(exuber)
stocks <- aggregate(EuStockMarkets, nfrequency = 52, mean)
est <- radf(stocks, lag = 1)

# critical values from exuber's table, which R downloads the first time
print(summary(est))
print(datestamp(est, min_duration = psy_ds(stocks)))

# simulated critical values
t0 <- Sys.time()
cv <- radf_mc_cv(NROW(stocks), lag = 1, nrep = 999, seed = 1)
print(datestamp(est, cv, min_duration = psy_ds(stocks)))
cat("Run time with 999 simulated samples:", format(Sys.time() - t0), "\n")
