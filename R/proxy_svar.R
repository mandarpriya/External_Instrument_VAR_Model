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

# ---------------------------------------------------------------------------
# Newey-West long-run variance of the rows of a T x m matrix (Bartlett kernel).
# Default lag: floor(4 (T/100)^(2/9)), the rule of thumb also used by Kaenzig (2021).
# ---------------------------------------------------------------------------
nw_lrv <- function(psi, lag = NULL) {
  psi <- sweep(as.matrix(psi), 2, colMeans(psi))
  Tn  <- nrow(psi)
  if (is.null(lag)) lag <- floor(4 * (Tn / 100)^(2 / 9))
  S <- crossprod(psi) / Tn
  if (lag > 0) for (l in seq_len(lag)) {
    G <- crossprod(psi[(l + 1):Tn, , drop = FALSE], psi[1:(Tn - l), , drop = FALSE]) / Tn
    S <- S + (1 - l / (lag + 1)) * (G + t(G))
  }
  S
}

# ---------------------------------------------------------------------------
# Weak-instrument-robust (Anderson-Rubin) confidence sets for the impulse
# responses, Montiel Olea, Stock & Watson (2021).
#
# theta = (vec(B), Gamma) with Gamma = E[u_t z_t]. The response of variable i at
# horizon h to a shock that moves `policy` by `shock` on impact is
#     lambda_ih = shock * e_i' Phi_h Gamma / e_j' Gamma.
# H0: lambda_ih = lambda0 is tested with g = e_i' Phi_h Gamma - (lambda0/shock) e_j' Gamma,
# whose variance (delta method, Newey-West) is quadratic in lambda0. Inverting the
# test gives a set that is
#   "bounded" : [lower, upper]
#   "rays"    : (-Inf, lower] U [upper, Inf)
#   "all"     : the whole real line (instrument too weak at this level)
# The sets stay valid however weak the instrument is; they are exact (no draws).
# ---------------------------------------------------------------------------

# Derivatives of v_h = Phi_h Gamma with respect to the slope coefficients.
# Returns an array k x (k*p*k) x (H+1); parameter (l, j, i) is B[(l-1)k+j, i],
# i.e. element [i, j] of A_l, in the column-major order of vec(B[slope rows, ]).
dvh_dslopes <- function(fit, Gamma, H) {
  k <- fit$k; p <- fit$p
  A <- var_lag_matrices(fit)
  Phi <- ma_coefs(fit, H)
  v <- sapply(0:H, \(h) Phi[, , h + 1] %*% Gamma)             # k x (H+1)
  nr <- k * p
  npar <- nr * k
  par_row <- rep(seq_len(nr), times = k)                      # row in B (slope rows)
  par_eq  <- rep(seq_len(k), each = nr)                       # column in B (equation)
  par_lag <- (par_row - 1) %/% k + 1
  par_var <- (par_row - 1) %% k + 1
  dV <- array(0, dim = c(k, npar, H + 1))
  for (h in seq_len(H)) {
    acc <- matrix(0, k, npar)
    for (m in seq_len(min(h, p))) acc <- acc + A[[m]] %*% dV[, , h - m + 1]
    sel <- which(par_lag <= h)
    acc[cbind(par_eq[sel], sel)] <- acc[cbind(par_eq[sel], sel)] +
      v[cbind(par_var[sel], h - par_lag[sel] + 1)]
    dV[, , h + 1] <- acc
  }
  dV
}

ar_confidence_set <- function(est, H = est$H, levels = c(0.68, 0.90), lag = NULL) {
  fit <- est$fit
  k <- fit$k; p <- fit$p
  shock <- if (identical(est$shock, "sd")) 1 else est$shock
  z <- est$z
  stopifnot(!anyNA(z))
  Y  <- fit$Y; Tn <- nrow(Y)
  X  <- cbind(do.call(cbind, lapply(1:p, \(l) Y[(p - l + 1):(Tn - l), , drop = FALSE])), 1)
  U  <- fit$U
  n  <- nrow(U)
  zt <- z - mean(z)
  Gamma <- as.vector(crossprod(U, zt)) / n
  Qinv  <- solve(crossprod(X) / n)
  m_xz  <- as.vector(crossprod(X, zt)) / n
  # influence functions: Delta_t = Qinv x_t u_t'  ((kp+1) x k), vec() column-major
  QX  <- X %*% Qinv                                         # row t: (Qinv x_t)'
  psiB <- do.call(cbind, lapply(seq_len(k), \(i) QX * U[, i]))   # n x (kp+1)k
  corr <- t(sapply(seq_len(n), \(t) as.vector(crossprod(m_xz, QX[t, ] %o% U[t, ]))))
  psiG <- U * zt - matrix(Gamma, n, k, byrow = TRUE) - corr
  V <- nw_lrv(cbind(psiB, psiG), lag) / n                   # Var(theta_hat)

  # map slope-parameter derivatives into the full vec(B) (constant rows: zero)
  nB  <- (k * p + 1) * k
  idx_slope <- as.vector(sapply(seq_len(k), \(i) (i - 1) * (k * p + 1) + seq_len(k * p)))
  dV  <- dvh_dslopes(fit, Gamma, H)
  Phi <- ma_coefs(fit, H)
  j   <- match(est$policy, colnames(Y))
  gj  <- Gamma[j]
  d   <- c(rep(0, nB), replace(numeric(k), j, 1))
  Vd  <- V %*% d
  dVd <- as.numeric(crossprod(d, Vd))

  out <- list()
  for (h in 0:H) for (i in seq_len(k)) {
    a <- numeric(nB + k)
    a[idx_slope] <- dV[i, , h + 1]
    a[nB + seq_len(k)] <- Phi[i, , h + 1]
    s   <- sum(Phi[i, , h + 1] * Gamma)
    aVa <- as.numeric(crossprod(a, V %*% a))
    aVd <- as.numeric(crossprod(a, Vd))
    row <- data.frame(horizon = h, variable = colnames(Y)[i], estimate = shock * s / gj)
    for (lv in levels) {
      q  <- qchisq(lv, 1)
      A2 <- gj^2 - q * dVd
      B1 <- -2 * (s * gj - q * aVd)
      C0 <- s^2 - q * aVa
      disc <- B1^2 - 4 * A2 * C0
      if (A2 > 0) {                      # bounded (disc >= 0 since the estimate is inside)
        r <- sort((-B1 + c(-1, 1) * sqrt(max(disc, 0))) / (2 * A2))
        type <- "bounded"
      } else if (disc > 0) {
        r <- sort((-B1 + c(-1, 1) * sqrt(disc)) / (2 * A2))
        type <- "rays"
      } else {
        r <- c(NA_real_, NA_real_); type <- "all"
      }
      tag <- round(100 * lv)
      row[[paste0("lower", tag)]] <- shock * r[1]
      row[[paste0("upper", tag)]] <- shock * r[2]
      row[[paste0("type", tag)]]  <- type
    }
    out[[length(out) + 1]] <- row
  }
  res <- do.call(rbind, out)
  attr(res, "wald_first_stage") <- gj^2 / dVd      # robust first-stage Wald statistic
  res
}

# ---------------------------------------------------------------------------
# LP-IV (Stock & Watson 2018; Jorda 2005): for every horizon h and variable i,
#   y_{i,t+h} = a + beta_h * y_{policy,t} + sum_{l=1..p} D_l y_{t-l} + e_{t+h},
# with y_{policy,t} instrumented by the surprise z_t (2SLS). The controls are p lags
# of all variables, as in the VAR. Same sample for all horizons (t = p+1 .. T-H).
# beta_h is the response to a shock that moves the policy variable by 1 on impact;
# it is scaled by `shock`. Newey-West standard errors with h + 1 lags.
# At h = 0 and on the VAR's sample, beta_0 equals the proxy-VAR impact exactly.
# ---------------------------------------------------------------------------
lp_iv <- function(Y, z_full, policy, p, H, shock = 0.25, levels = c(0.68, 0.90)) {
  Y  <- as.matrix(Y); Tn <- nrow(Y); k <- ncol(Y)
  j  <- match(policy, colnames(Y))
  tt <- (p + 1):(Tn - H)
  W  <- cbind(1, do.call(cbind, lapply(1:p, \(l) Y[tt - l, , drop = FALSE])))
  M  <- function(v) v - W %*% solve(crossprod(W), crossprod(W, v))   # residual maker
  zt <- as.vector(M(z_full[tt]))
  xt <- as.vector(M(Y[tt, j]))
  n  <- length(tt)
  # first stage: robust (Newey-West) Wald statistic for the instrument
  pi_hat <- sum(zt * xt) / sum(zt^2)
  F_nw <- pi_hat^2 / (nw_lrv(cbind(zt * (xt - pi_hat * zt)))[1, 1] / n / (sum(zt^2) / n)^2)
  out <- list()
  for (h in 0:H) for (i in seq_len(k)) {
    yt <- as.vector(M(Y[tt + h, i]))
    b  <- sum(zt * yt) / sum(zt * xt)
    e  <- yt - b * xt
    se <- sqrt(nw_lrv(cbind(zt * e), lag = h + 1)[1, 1] / n) / abs(sum(zt * xt) / n)
    row <- data.frame(horizon = h, variable = colnames(Y)[i], estimate = shock * b, se = abs(shock) * se)
    for (lv in levels) {
      c <- qnorm(1 - (1 - lv) / 2)
      row[[paste0("lower", round(100 * lv))]] <- shock * b - c * abs(shock) * se
      row[[paste0("upper", round(100 * lv))]] <- shock * b + c * abs(shock) * se
    }
    out[[length(out) + 1]] <- row
  }
  res <- do.call(rbind, out)
  attr(res, "F_first_stage_nw") <- F_nw
  res
}

# ---------------------------------------------------------------------------
# Identification through heteroskedasticity (Rigobon 2003; Nakamura & Steinsson
# 2018), ported from Kaenzig (2021), subfiles/runRigobonVAR.m.
#   treat, ctrl : monthly sums of the policy rate's daily changes on meeting days
#                 and on control days (length T - p, aligned with the residuals)
#   ind1, ind2  : months with a meeting day / with a control day
# Stacked IV: X = [treat; ctrl], Z = [treat; -ctrl], y = [U; U], each block
# demeaned and divided by the square root of its size. The instrument is valid
# because the policy shock has a larger variance on meeting days; its strength
# is (var(treat) - var(ctrl)), reported as the first-stage F (White, as Kaenzig).
# ---------------------------------------------------------------------------
rigobon_impact <- function(U, treat, ctrl, ind1, ind2, policy, shock = 0.25) {
  sc  <- function(v, ind) (v[ind] - mean(v[ind])) / sqrt(sum(ind))
  scU <- function(ind) sweep(U[ind, , drop = FALSE], 2, colMeans(U[ind, , drop = FALSE])) / sqrt(sum(ind))
  X <- c(sc(treat, ind1), sc(ctrl, ind2))
  Z <- c(sc(treat, ind1), -sc(ctrl, ind2))
  Yv <- rbind(scU(ind1), scU(ind2))
  Zc <- cbind(1, Z)
  pi <- solve(crossprod(Zc), crossprod(Zc, X))
  xhat <- as.vector(Zc %*% pi)
  b <- as.vector(crossprod(xhat, Yv)) / sum(xhat^2)          # second stage, no constant
  names(b) <- colnames(U)
  e <- X - xhat                                              # White (HC1) first-stage F
  n <- length(X)
  meat <- crossprod(Zc * e)
  Vpi <- solve(crossprod(Zc)) %*% meat %*% solve(crossprod(Zc)) * n / (n - 2)
  list(impact = b / b[policy] * shock, F_white = as.numeric(pi[2]^2 / Vpi[2, 2]))
}

rigobon_svar <- function(Y, hetero, policy, p, H = 48, shock = 0.25, B = 1000,
                         probs = c(0.05, 0.16, 0.84, 0.95), seed = 123, min_nonzero = 15) {
  fit <- var_ols(Y, p)
  al  <- function(v) v[(p + 1):nrow(as.matrix(Y))]
  treat <- al(hetero$meeting); ctrl <- al(hetero$control)
  ind1 <- al(hetero$n_meeting) > 0; ind2 <- al(hetero$n_control) > 0
  id  <- rigobon_impact(fit$U, treat, ctrl, ind1, ind2, policy, shock)
  estimate <- irf_from_impact(fit, id$impact, H)

  # moving block bootstrap: residuals, both proxies and both indicators in the same blocks
  set.seed(seed)
  m1 <- mbb_setup(fit$U, treat); m2 <- mbb_setup(fit$U, ctrl)
  k <- fit$k
  draws <- array(NA_real_, dim = c(H + 1, k, B), dimnames = list(NULL, colnames(fit$Y), NULL))
  b <- 1
  while (b <= B) {
    starts <- sample.int(m1$Tn - m1$bs + 1, m1$nb, replace = TRUE)
    idx <- as.vector(sapply(starts, \(s0) s0:(s0 + m1$bs - 1)))[seq_len(m1$Tn)]
    Us <- fit$U[idx, , drop = FALSE] - m1$ucen
    ts <- treat[idx]; cs <- ctrl[idx]
    nz1 <- ts != 0; nz2 <- cs != 0
    ts[nz1] <- ts[nz1] - m1$zcen[nz1]; cs[nz2] <- cs[nz2] - m2$zcen[nz2]
    i1 <- ind1[idx]; i2 <- ind2[idx]
    if (sum(nz1) < min_nonzero) next
    Ys <- simulate_var(fit$B, Us, fit$Y, p)
    fb <- var_ols(Ys, p)
    imp <- rigobon_impact(fb$U, ts, cs, i1, i2, policy, shock)$impact
    draws[, , b] <- irf_from_impact(fb, imp, H)
    b <- b + 1
  }
  bands <- apply(draws, c(1, 2), quantile, probs = probs, na.rm = TRUE)
  med <- apply(draws, c(1, 2), median, na.rm = TRUE)
  for (i in seq_along(probs)) bands[i, , ] <- bands[i, , ] - med + estimate
  v1 <- var(treat[ind1]); v2 <- var(ctrl[ind2])
  list(fit = fit, impact = id$impact, estimate = estimate, draws = draws, bands = bands,
       probs = probs, H = H, policy = policy, shock = shock,
       info = list(F_white = id$F_white, var_ratio = v1 / v2,
                   n_meeting_months = sum(ind1), n_control_months = sum(ind2)))
}
