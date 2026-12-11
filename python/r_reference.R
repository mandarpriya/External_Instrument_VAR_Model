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

# Weak-IV-robust sets, LP-IV and heteroskedasticity identification (long format)
jk <- read.csv("data/raw/jk_shocks_ecb_m.csv")
d$MP_pm <- jk$MP_pm[match(d$date, sprintf("%d-%02d-01", jk$year, jk$month))]
h <- read.csv("data/hetero_monthly.csv"); h <- h[match(d$date, h$date), ]
long <- function(df, case, stats) do.call(rbind, lapply(stats, \(s)
  data.frame(case = case, horizon = df$horizon, variable = df$variable, stat = s, value = df[[s]])))
ext <- list()
for (inst in c("ois_1y", "MP_pm")) {
  est <- proxy_svar(Y, d[[inst]], "de1y", 12, H = 36, shock = 0.25)
  ar  <- ar_confidence_set(est)
  ext[[length(ext) + 1]] <- long(ar, paste0("AR_", inst), c("estimate", "lower68", "upper68", "lower90", "upper90"))
  ext[[length(ext) + 1]] <- data.frame(case = paste0("AR_", inst), horizon = NA, variable = NA,
                                       stat = "wald", value = attr(ar, "wald_first_stage"))
  li  <- lp_iv(Y, d[[inst]], "de1y", 12, H = 36)
  ext[[length(ext) + 1]] <- long(li, paste0("LPIV_", inst), c("estimate", "se"))
  ext[[length(ext) + 1]] <- data.frame(case = paste0("LPIV_", inst), horizon = NA, variable = NA,
                                       stat = "F", value = attr(li, "F_first_stage_nw"))
}
fit <- var_ols(Y, 12); al <- function(v) v[13:nrow(Y)]
rg <- rigobon_impact(fit$U, al(h$meeting), al(h$control), al(h$n_meeting) > 0, al(h$n_control) > 0, "de1y")
ext[[length(ext) + 1]] <- data.frame(case = "RIGOBON", horizon = 0, variable = c(colnames(Y), NA),
                                     stat = c(rep("impact", 5), "F"), value = c(rg$impact, rg$F_white))
write.csv(do.call(rbind, ext), "python/r_reference_ext.csv", row.names = FALSE)
cat("written python/r_reference_ext.csv\n")
