# Proxy SVAR (external instrument VAR) with wild bootstrap
# Gertler & Karadi (2015) / Mertens & Ravn (2013) identification.
# Base R only, so the point estimate and every bootstrap draw use the same code.

# ---------------------------------------------------------------------------
# Reduced-form VAR(p) with a constant, estimated by OLS
# Y: T x k matrix (columns named). Regressors ordered [y_{t-1}, ..., y_{t-p}, 1]
# ---------------------------------------------------------------------------
var_ols <- function(Y, p) {
  Y  <- as.matrix(Y)
  Tn <- nrow(Y)
  k  <- ncol(Y)
  X  <- do.call(cbind, lapply(1:p, \(l) Y[(p - l + 1):(Tn - l), , drop = FALSE]))
  X  <- cbind(X, const = 1)
  Yt <- Y[(p + 1):Tn, , drop = FALSE]
  B  <- solve(crossprod(X), crossprod(X, Yt))      # (k*p + 1) x k
  U  <- Yt - X %*% B                                # (T - p) x k residuals
  colnames(U) <- colnames(Y)
  list(B = B, U = U, Y = Y, p = p, k = k)
}

# Lag matrices A_1..A_p (k x k each), so that y_t = c + sum_l A_l y_{t-l} + u_t
var_lag_matrices <- function(fit) {
  k <- fit$k
  lapply(1:fit$p, \(l) t(fit$B[((l - 1) * k + 1):(l * k), , drop = FALSE]))
}

# Moving-average coefficients Phi_0..Phi_H (k x k x (H+1)); same as vars::Phi()
ma_coefs <- function(fit, H) {
  k   <- fit$k
  A   <- var_lag_matrices(fit)
  Phi <- array(0, dim = c(k, k, H + 1))
  Phi[, , 1] <- diag(k)
  for (h in seq_len(H)) {
    acc <- matrix(0, k, k)
    for (l in seq_len(min(h, fit$p))) acc <- acc + A[[l]] %*% Phi[, , h - l + 1]
    Phi[, , h + 1] <- acc
  }
  Phi
}

# ---------------------------------------------------------------------------
# Identification of the impact vector from residuals U and instrument z
#   policy : name of the instrumented variable (e.g. "de1y")
#   shock  : "sd" for a one-standard-deviation shock, or a number
#            (e.g. 0.25) for the impact on the policy variable itself
# ---------------------------------------------------------------------------
identify_proxy <- function(U, z, policy, p, shock = "sd") {
  stopifnot(policy %in% colnames(U), length(z) == nrow(U))
  keep <- !is.na(z)
  u    <- U[keep, , drop = FALSE]
  z    <- z[keep]
  vars_order <- c(policy, setdiff(colnames(u), policy))
  u    <- u[, vars_order, drop = FALSE]
  Tn   <- nrow(u)
  k    <- ncol(u)

  # 2SLS ratios: second-stage slope of u_i on fitted u_1 = cov(u_i, z) / cov(u_1, z)
  b <- as.vector(cov(u, z) / cov(u[, 1], z))
  names(b) <- vars_order

  # Mertens-Ravn / Gertler-Karadi scale (size of a 1 s.d. structural shock)
  Sigma <- crossprod(u) / (Tn - k * p - 1)
  s11 <- Sigma[1, 1]
  s21 <- Sigma[-1, 1, drop = FALSE]
  S22 <- Sigma[-1, -1, drop = FALSE]
  b21 <- matrix(b[-1], ncol = 1)
  Q   <- (b21 * s11) %*% t(b21) -(s21 %*% t(b21) + b21 %*% t(s21)) + S22
  s12s12 <- t(s21 - b21 * s11) %*% solve(Q) %*% (s21 - b21 * s11)
  sp  <- sqrt(as.numeric(s11 - s12s12))

  impact <- if (identical(shock, "sd")) sp * b else shock * b
  impact[colnames(U)]                      # back to the VAR's column order
}

# Impulse responses (H+1) x k for a given impact vector
irf_from_impact <- function(fit, impact, H) {
  Phi <- ma_coefs(fit, H)
  out <- t(apply(Phi, 3, \(P) P %*% impact))
  colnames(out) <- colnames(fit$Y)
  out
}

# Full point estimate
proxy_svar <- function(Y, z_full, policy, p, H = 48, shock = "sd") {
  fit    <- var_ols(Y, p)
  z      <- z_full[(p + 1):nrow(as.matrix(Y))]   # align instrument with residuals
  impact <- identify_proxy(fit$U, z, policy, p, shock)
  list(fit = fit, z = z, impact = impact,
       irf = irf_from_impact(fit, impact, H), H = H, policy = policy, shock = shock)
}

# ---------------------------------------------------------------------------
# Wild bootstrap (Gertler-Karadi; Mertens-Ravn 2013):
# Rademacher weights e_t multiply the residuals AND the instrument jointly,
# data are rebuilt recursively from the actual initial p observations,
# the VAR is re-estimated with the same p and the shock re-identified.
# ---------------------------------------------------------------------------

# Rebuild a sample recursively from coefficients B and (sign-flipped) residuals U
simulate_var <- function(B, U, Y, p) {
  k   <- ncol(Y)
  A   <- lapply(1:p, \(l) t(B[((l - 1) * k + 1):(l * k), , drop = FALSE]))
  cst <- B[nrow(B), ]
  Ys  <- Y
  for (t in (p + 1):nrow(Y)) {
    yt <- cst + U[t - p, ]
    for (l in 1:p) yt <- yt + A[[l]] %*% Ys[t - l, ]
    Ys[t, ] <- yt
  }
  Ys
}

# ---------------------------------------------------------------------------
# Kilian (1998) small-sample bias correction ("bootstrap-after-bootstrap")
# ---------------------------------------------------------------------------
slope_rows <- function(fit) seq_len(fit$k * fit$p)

# Largest modulus of the companion-matrix eigenvalues (>= 1: non-stationary)
companion_radius <- function(Bslope, k, p) {
  C <- matrix(0, k * p, k * p)
  C[1:k, ] <- t(Bslope)
  if (p > 1) C[(k + 1):(k * p), 1:(k * (p - 1))] <- diag(k * (p - 1))
  max(Mod(eigen(C, only.values = TRUE)$values))
}

# Replace the slope coefficients; re-estimate the intercept and residuals
refit_with_slopes <- function(fit, Bslope) {
  Y  <- fit$Y; p <- fit$p; Tn <- nrow(Y)
  X  <- do.call(cbind, lapply(1:p, \(l) Y[(p - l + 1):(Tn - l), , drop = FALSE]))
  Yt <- Y[(p + 1):Tn, , drop = FALSE]
  E  <- Yt - X %*% Bslope
  cst <- colMeans(E)
  U  <- sweep(E, 2, cst)
  colnames(U) <- colnames(Y)
  fit$B <- rbind(Bslope, const = cst)
  fit$U <- U
  fit
}

# Subtract the bias, shrinking it (delta = 1, 0.99, ...) until the VAR is
# stationary. If the OLS estimate itself is non-stationary, no correction.
kilian_correct <- function(Bslope, bias, k, p) {
  if (companion_radius(Bslope, k, p) >= 1) return(list(B = Bslope, delta = 0))
  delta <- 1
  Bc <- Bslope - bias
  while (companion_radius(Bc, k, p) >= 1 && delta > 0) {
    delta <- round(delta - 0.01, 2)
    Bc <- Bslope - delta * bias
  }
  list(B = Bc, delta = delta)
}

# First stage: bias of the slope coefficients from B_bias wild-bootstrap draws
estimate_bias <- function(fit, B_bias = 1000) {
  rows <- slope_rows(fit)
  acc  <- matrix(0, length(rows), fit$k)
  for (b in seq_len(B_bias)) {
    e   <- sample(c(-1, 1), nrow(fit$U), replace = TRUE)
    Ys  <- simulate_var(fit$B, fit$U * e, fit$Y, fit$p)
    acc <- acc + var_ols(Ys, fit$p)$B[rows, , drop = FALSE]
  }
  acc / B_bias - fit$B[rows, , drop = FALSE]
}

# ---------------------------------------------------------------------------
# Moving block bootstrap (Jentsch & Lunsford 2019), as in Kaenzig (2021)
# Blocks of VAR residuals and the instrument are drawn TOGETHER, which keeps
# their joint dependence (and any conditional heteroskedasticity) intact.
# The wild bootstrap is not valid for proxy SVARs (Jentsch & Lunsford 2019).
# ---------------------------------------------------------------------------
mbb_setup <- function(U, z, block_size = NULL) {
  Tn <- nrow(U)
  zl <- ifelse(is.na(z), 0, z)                     # missing instrument -> 0 ("censored")
  bs <- if (is.null(block_size)) round(5.03 * Tn^0.25) else block_size
  nb <- ceiling(Tn / bs)
  # centering terms (position within block), as in Jentsch & Lunsford / Kaenzig
  ucen <- t(sapply(seq_len(bs), \(j) colMeans(U[j:(Tn - bs + j), , drop = FALSE])))
  ucen <- ucen[rep(seq_len(bs), nb)[seq_len(Tn)], , drop = FALSE]
  nz_all <- mean(zl[zl != 0])
  zcen <- sapply(seq_len(bs), \(j) { sub <- zl[j:(Tn - bs + j)]; mean(sub[sub != 0]) - nz_all })
  zcen <- zcen[rep(seq_len(bs), nb)[seq_len(Tn)]]
  list(Tn = Tn, bs = bs, nb = nb, zl = zl, ucen = ucen, zcen = zcen, z_na = is.na(z))
}

mbb_draw <- function(U, m, min_nonzero = 15) {
  repeat {
    starts <- sample.int(m$Tn - m$bs + 1, m$nb, replace = TRUE)
    idx <- as.vector(sapply(starts, \(s0) s0:(s0 + m$bs - 1)))[seq_len(m$Tn)]
    Us <- U[idx, , drop = FALSE] - m$ucen
    zs <- m$zl[idx]
    nz <- zs != 0
    zs[nz] <- zs[nz] - m$zcen[nz]
    zs[m$z_na] <- NA                                # identify on the original proxy sample
    if (sum(nz & !m$z_na) >= min_nonzero) return(list(U = Us, z = zs))
  }
}

# ---------------------------------------------------------------------------
# Bootstrap for the proxy SVAR
#   method = "mbb"  : moving block bootstrap (Jentsch & Lunsford 2019) - valid
#   method = "wild" : wild bootstrap (Gertler & Karadi 2015) - for comparison
#   center = TRUE   : bands re-centred on the point estimate
#                     (quantile - bootstrap median + estimate), as in Kaenzig (2021)
#   bias_correct    : Kilian (1998) bootstrap-after-bootstrap
# Returns the bands and the (bias-corrected, if requested) point estimate.
# ---------------------------------------------------------------------------
bootstrap_svar <- function(est, B = 1000, method = c("mbb", "wild"), center = TRUE,
                           probs = c(0.05, 0.16, 0.84, 0.95), seed = 123,
                           bias_correct = FALSE, B_bias = 1000,
                           block_size = NULL, min_nonzero = 15, keep_data = FALSE) {
  method <- match.arg(method)
  set.seed(seed)
  fit  <- est$fit
  p    <- fit$p
  k    <- fit$k
  rows <- slope_rows(fit)
  info <- list(method = method, center = center,
               radius_ols = companion_radius(fit$B[rows, , drop = FALSE], k, p))

  if (bias_correct) {
    bias <- estimate_bias(fit, B_bias)
    corr <- kilian_correct(fit$B[rows, , drop = FALSE], bias, k, p)
    fit  <- refit_with_slopes(fit, corr$B)
    info$delta     <- corr$delta
    info$radius_bc <- companion_radius(corr$B, k, p)
  }

  # Point estimate (bias-corrected when requested)
  impact   <- identify_proxy(fit$U, est$z, est$policy, p, est$shock)
  estimate <- irf_from_impact(fit, impact, est$H)

  if (method == "mbb") {
    m <- mbb_setup(fit$U, est$z, block_size)
    info$block_size <- m$bs
  }

  draws <- array(NA_real_, dim = c(est$H + 1, k, B),
                 dimnames = list(NULL, colnames(fit$Y), NULL))
  if (keep_data) {                                  # for local projections on bootstrap samples
    data_draws  <- array(NA_real_, dim = c(nrow(fit$Y), k, B), dimnames = list(NULL, colnames(fit$Y), NULL))
    shock_draws <- matrix(NA_real_, nrow(fit$U), B)
  }
  for (b in seq_len(B)) {
    if (method == "wild") {
      e  <- sample(c(-1, 1), nrow(fit$U), replace = TRUE)
      dr <- list(U = fit$U * e, z = est$z * e)
    } else {
      dr <- mbb_draw(fit$U, m, min_nonzero)
    }
    Ys <- simulate_var(fit$B, dr$U, fit$Y, p)
    fb <- var_ols(Ys, p)
    if (bias_correct)
      fb <- refit_with_slopes(fb, kilian_correct(fb$B[rows, , drop = FALSE], bias, k, p)$B)
    imp <- identify_proxy(fb$U, dr$z, est$policy, p, est$shock)
    draws[, , b] <- irf_from_impact(fb, imp, est$H)
    if (keep_data) {
      data_draws[, , b] <- Ys
      shock_draws[, b]  <- shock_from_fit(fb, dr$z, est$policy)
    }
  }

  bands <- apply(draws, c(1, 2), quantile, probs = probs, na.rm = TRUE)
  if (center) {
    med <- apply(draws, c(1, 2), median, na.rm = TRUE)
    for (i in seq_along(probs)) bands[i, , ] <- bands[i, , ] - med + estimate
  }
  out <- list(draws = draws, bands = bands, probs = probs, B = B,
              estimate = estimate, impact = impact, bias_correct = bias_correct, info = info)
  if (keep_data) { out$data_draws <- data_draws; out$shock_draws <- shock_draws }
  out
}

# Wild bootstrap with uncentred percentile bands: the earlier default, kept so
# that existing results can be reproduced exactly.
wild_bootstrap <- function(est, B = 1000, probs = c(0.05, 0.16, 0.84, 0.95),
                           seed = 123, bias_correct = FALSE, B_bias = 1000) {
  bootstrap_svar(est, B = B, method = "wild", center = FALSE, probs = probs,
                 seed = seed, bias_correct = bias_correct, B_bias = B_bias)
}

# Shock series (Kaenzig 2021): epsilon_t = b1' Sigma^{-1} u_t for the unit-variance
# shock, on the estimation sample (length T - p)
shock_from_fit <- function(fit, z, policy) {
  U <- fit$U
  keep <- !is.na(z)
  Sigma <- crossprod(U[keep, , drop = FALSE]) / (sum(keep) - fit$k * fit$p - 1)
  b1 <- identify_proxy(U, z, policy, fit$p, "sd")
  as.vector(U %*% solve(Sigma, b1))
}
shock_series <- function(est) shock_from_fit(est$fit, est$z, est$policy)

# ---------------------------------------------------------------------------
# Local projections on the identified shock series (Jorda 2005), as in Kaenzig (2021):
#   y_{i,t+h} = a + beta_h * eps_t + sum_{j=1..n_lags} c_j y_{i,t-j} + e_{t+h}
# estimated for every horizon on the same sample (t = p+1 .. T-H), then normalised
# so that the policy variable moves by `shock` on impact (shock = "sd": one s.d.).
#   Y   : T x k data used in the VAR;  eps : shock series of length T - p
# ---------------------------------------------------------------------------
lp_irf <- function(Y, eps, p, H, policy, shock = "sd", n_lags = 1) {
  Y  <- as.matrix(Y); Tn <- nrow(Y); k <- ncol(Y)
  tt <- (p + 1):(Tn - H)                        # fixed sample across horizons
  e  <- eps[tt - p]
  out <- matrix(NA_real_, H + 1, k, dimnames = list(NULL, colnames(Y)))
  for (i in seq_len(k)) {
    lags <- sapply(seq_len(n_lags), \(j) Y[tt - j, i])
    X <- cbind(1, e, lags)
    XtX_inv_Xt <- solve(crossprod(X), t(X))
    for (h in 0:H) out[h + 1, i] <- (XtX_inv_Xt %*% Y[tt + h, i])[2]
  }
  if (identical(shock, "sd")) out else out / out[1, policy] * shock
}

# Local projections on every bootstrap sample (needs bootstrap_svar(..., keep_data = TRUE)),
# bands re-centred on the point estimate as for the VAR
lp_bootstrap <- function(est, boot, H = est$H, n_lags = 1, center = TRUE,
                         probs = c(0.05, 0.16, 0.84, 0.95)) {
  stopifnot(!is.null(boot$data_draws))
  p <- est$fit$p
  estimate <- lp_irf(est$fit$Y, shock_series(est), p, H, est$policy, est$shock, n_lags)
  B <- dim(boot$data_draws)[3]
  draws <- array(NA_real_, dim = c(H + 1, est$fit$k, B), dimnames = list(NULL, colnames(est$fit$Y), NULL))
  for (b in seq_len(B))
    draws[, , b] <- lp_irf(boot$data_draws[, , b], boot$shock_draws[, b], p, H, est$policy, est$shock, n_lags)
  bands <- apply(draws, c(1, 2), quantile, probs = probs, na.rm = TRUE)
  if (center) {
    med <- apply(draws, c(1, 2), median, na.rm = TRUE)
    for (i in seq_along(probs)) bands[i, , ] <- bands[i, , ] - med + estimate
  }
  list(draws = draws, bands = bands, probs = probs, estimate = estimate)
}

# Long data frame (horizon, variable, estimate, bands) for ggplot.
# The estimate is taken from the bootstrap object, so it is the bias-corrected
# point estimate when bias_correct = TRUE.
irf_table <- function(est, boot) {
  H   <- est$H
  vrs <- colnames(est$irf)
  do.call(rbind, lapply(vrs, \(v) data.frame(
    horizon  = 0:H,
    variable = v,
    estimate = boot$estimate[, v],
    lo90 = boot$bands[1, , v], lo68 = boot$bands[2, , v],
    hi68 = boot$bands[3, , v], hi90 = boot$bands[4, , v]
  )))
}
