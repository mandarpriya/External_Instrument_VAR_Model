# Writes reference results from R/proxy_svar.R so the Python port can be checked.
# Run from the repository root:  Rscript python/r_reference.R
source("R/proxy_svar.R")
d <- read.csv("data/data_var.csv")
Y <- as.matrix(d[, c("IP", "HICP", "de1y", "eurostoxx50", "corp_spread")])
out <- list()
for (p in c(2, 12)) {
  est <- proxy_svar(Y, d$ois_1y, "de1y", p, H = 48, shock = 0.25)
  u <- est$fit$U[, "de1y"]; m <- lm(u ~ est$z)
  out[[length(out) + 1]] <- data.frame(case = paste0("EA_p", p), horizon = rep(0:48, 5),
    variable = rep(colnames(Y), each = 49), irf = as.vector(est$irf),
    F = unname(summary(m)$fstatistic[1]))
  lp <- lp_irf(Y, shock_series(est), p, 48, "de1y", 0.25)
  out[[length(out) + 1]] <- data.frame(case = paste0("EA_LP_p", p), horizon = rep(0:48, 5),
    variable = rep(colnames(Y), each = 49), irf = as.vector(lp), F = NA)
}
write.csv(do.call(rbind, out), "python/r_reference.csv", row.names = FALSE)
cat("written python/r_reference.csv\n")
