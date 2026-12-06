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
wild_bootstrap <- function(est, B = 1000, probs = c(0.05, 0.16, 0.84, 0.95), seed = 123) {
  set.seed(seed)
  fit <- est$fit
  p   <- fit$p
  k   <- fit$k
  Y   <- fit$Y
  Tn  <- nrow(Y)
  A   <- var_lag_matrices(fit)
  cst <- fit$B[nrow(fit$B), ]
  draws <- array(NA_real_, dim = c(est$H + 1, k, B), dimnames = list(NULL, colnames(Y), NULL))

  for (b in seq_len(B)) {
    e     <- sample(c(-1, 1), nrow(fit$U), replace = TRUE)
    Ustar <- fit$U * e
    zstar <- est$z * e
    Ystar <- Y
    for (t in (p + 1):Tn) {
      yt <- cst + Ustar[t - p, ]
      for (l in 1:p) yt <- yt + A[[l]] %*% Ystar[t - l, ]
      Ystar[t, ] <- yt
    }
    fb  <- var_ols(Ystar, p)
    imp <- identify_proxy(fb$U, zstar, est$policy, p, est$shock)
    draws[, , b] <- irf_from_impact(fb, imp, est$H)
  }

  bands <- apply(draws, c(1, 2), quantile, probs = probs, na.rm = TRUE)
  list(draws = draws, bands = bands, probs = probs, B = B)
}

# Long data frame (horizon, variable, estimate, bands) for ggplot
irf_table <- function(est, boot) {
  H   <- est$H
  vrs <- colnames(est$irf)
  do.call(rbind, lapply(vrs, \(v) data.frame(
    horizon  = 0:H,
    variable = v,
    estimate = est$irf[, v],
    lo90 = boot$bands[1, , v], lo68 = boot$bands[2, , v],
    hi68 = boot$bands[3, , v], hi90 = boot$bands[4, , v]
  )))
}
