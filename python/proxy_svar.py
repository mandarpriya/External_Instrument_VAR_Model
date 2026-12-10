"""
Proxy SVAR (external instrument VAR) with wild bootstrap.
Gertler & Karadi (2015) / Mertens & Ravn (2013) identification.

Python port of R/proxy_svar.R. Same functions, same conventions:
  - VAR(p) with a constant, regressors ordered [y_{t-1}, ..., y_{t-p}, 1]
  - B has shape (k*p + 1, k): row block l holds the coefficients on y_{t-l}
  - all stacking is done with explicit matrix blocks, never with flatten()/reshape,
    so there is no row-major vs column-major (MATLAB/R vs NumPy) pitfall.
"""

from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import pandas as pd


# ---------------------------------------------------------------------------
# Reduced-form VAR
# ---------------------------------------------------------------------------
@dataclass
class VarFit:
    B: np.ndarray            # (k*p + 1, k) coefficients, last row = constant
    U: np.ndarray            # (T - p, k) residuals
    Y: np.ndarray            # (T, k) data
    p: int
    names: list[str]

    @property
    def k(self) -> int:
        return self.Y.shape[1]


def lag_matrix(Y: np.ndarray, p: int) -> np.ndarray:
    """[y_{t-1}, ..., y_{t-p}] for t = p+1..T, shape (T-p, k*p)."""
    T = Y.shape[0]
    return np.hstack([Y[p - l:T - l, :] for l in range(1, p + 1)])


def var_ols(Y, p: int, names: list[str] | None = None) -> VarFit:
    """VAR(p) with a constant, estimated by OLS (equation by equation)."""
    if isinstance(Y, pd.DataFrame):
        names = list(Y.columns)
        Y = Y.to_numpy(dtype=float)
    Y = np.asarray(Y, dtype=float)
    X = np.hstack([lag_matrix(Y, p), np.ones((Y.shape[0] - p, 1))])
    Yt = Y[p:, :]
    B = np.linalg.solve(X.T @ X, X.T @ Yt)
    U = Yt - X @ B
    return VarFit(B=B, U=U, Y=Y, p=p, names=names or [f"y{i}" for i in range(Y.shape[1])])


def lag_matrices(fit: VarFit) -> list[np.ndarray]:
    """A_1..A_p (k x k each) so that y_t = c + sum_l A_l y_{t-l} + u_t."""
    k = fit.k
    return [fit.B[(l - 1) * k:l * k, :].T for l in range(1, fit.p + 1)]


def ma_coefs(fit: VarFit, H: int) -> np.ndarray:
    """Moving-average coefficients Phi_0..Phi_H, shape (H+1, k, k)."""
    k = fit.k
    A = lag_matrices(fit)
    Phi = np.zeros((H + 1, k, k))
    Phi[0] = np.eye(k)
    for h in range(1, H + 1):
        for l in range(1, min(h, fit.p) + 1):
            Phi[h] += A[l - 1] @ Phi[h - l]
    return Phi


# ---------------------------------------------------------------------------
# Identification
# ---------------------------------------------------------------------------
def identify_proxy(U: np.ndarray, z: np.ndarray, names: list[str], policy: str,
                   p: int, shock="sd") -> np.ndarray:
    """
    Impact vector of the instrumented shock (in the column order of U).
    shock = "sd" -> one-standard-deviation shock;
    shock = number -> impact on the policy variable equals that number (e.g. 0.25).
    Rows where z is NaN are skipped (instrument available only on a subsample).
    """
    z = np.asarray(z, dtype=float)
    keep = ~np.isnan(z)
    i_pol = names.index(policy)
    order = [i_pol] + [i for i in range(len(names)) if i != i_pol]
    u = U[keep][:, order]
    zk = z[keep]
    T, k = u.shape

    # 2SLS ratios: slope of u_i on fitted u_1 = cov(u_i, z) / cov(u_1, z)
    zc = zk - zk.mean()
    uc = u - u.mean(axis=0)
    cov_uz = uc.T @ zc
    b = cov_uz / cov_uz[0]

    # Mertens-Ravn / Gertler-Karadi scale
    Sigma = u.T @ u / (T - k * p - 1)
    s11 = Sigma[0, 0]
    s21 = Sigma[1:, [0]]
    S22 = Sigma[1:, 1:]
    b21 = b[1:].reshape(-1, 1)
    Q = (b21 * s11) @ b21.T - (s21 @ b21.T + b21 @ s21.T) + S22
    d = s21 - b21 * s11
    s12s12 = (d.T @ np.linalg.solve(Q, d)).item()
    sp = np.sqrt(s11 - s12s12)

    impact_ordered = sp * b if shock == "sd" else float(shock) * b
    impact = np.empty(k)
    impact[order] = impact_ordered
    return impact


def irf_from_impact(fit: VarFit, impact: np.ndarray, H: int) -> np.ndarray:
    """Impulse responses, shape (H+1, k)."""
    Phi = ma_coefs(fit, H)
    return np.einsum("hij,j->hi", Phi, impact)


@dataclass
class ProxySvar:
    fit: VarFit
    z: np.ndarray
    impact: np.ndarray
    irf: np.ndarray
    H: int
    policy: str
    shock: object


def proxy_svar(Y, z_full, policy: str, p: int, H: int = 48, shock="sd") -> ProxySvar:
    """Full point estimate. z_full has one value per row of Y (NaN allowed)."""
    fit = var_ols(Y, p)
    z = np.asarray(z_full, dtype=float)[p:]          # align with residuals
    impact = identify_proxy(fit.U, z, fit.names, policy, p, shock)
    return ProxySvar(fit, z, impact, irf_from_impact(fit, impact, H), H, policy, shock)


# ---------------------------------------------------------------------------
# Kilian (1998) bias correction
# ---------------------------------------------------------------------------
def companion_radius(Bslope: np.ndarray, k: int, p: int) -> float:
    """Largest modulus of the companion-matrix eigenvalues."""
    C = np.zeros((k * p, k * p))
    C[:k, :] = Bslope.T
    if p > 1:
        C[k:, :k * (p - 1)] = np.eye(k * (p - 1))
    return float(np.max(np.abs(np.linalg.eigvals(C))))


def refit_with_slopes(fit: VarFit, Bslope: np.ndarray) -> VarFit:
    """Replace the slope coefficients; re-estimate the intercept and residuals."""
    X = lag_matrix(fit.Y, fit.p)
    E = fit.Y[fit.p:, :] - X @ Bslope
    c = E.mean(axis=0)
    return VarFit(B=np.vstack([Bslope, c]), U=E - c, Y=fit.Y, p=fit.p, names=fit.names)


def kilian_correct(Bslope, bias, k, p):
    """Subtract the bias, shrinking it until the VAR is stationary.
    No correction if the OLS estimate itself is non-stationary."""
    if companion_radius(Bslope, k, p) >= 1:
        return Bslope, 0.0
    delta = 1.0
    Bc = Bslope - bias
    while companion_radius(Bc, k, p) >= 1 and delta > 0:
        delta = round(delta - 0.01, 2)
        Bc = Bslope - delta * bias
    return Bc, delta


def simulate_var(B: np.ndarray, U: np.ndarray, Y: np.ndarray, p: int) -> np.ndarray:
    """Rebuild a sample recursively from coefficients B and residuals U,
    starting from the actual first p observations of Y."""
    k = Y.shape[1]
    A = [B[(l - 1) * k:l * k, :].T for l in range(1, p + 1)]
    c = B[-1, :]
    Ys = Y.copy()
    for t in range(p, Y.shape[0]):
        yt = c + U[t - p]
        for l in range(1, p + 1):
            yt = yt + A[l - 1] @ Ys[t - l]
        Ys[t] = yt
    return Ys


def estimate_bias(fit: VarFit, B_bias: int, rng: np.random.Generator) -> np.ndarray:
    nk = fit.k * fit.p
    acc = np.zeros((nk, fit.k))
    for _ in range(B_bias):
        e = rng.choice([-1.0, 1.0], size=fit.U.shape[0])
        Ys = simulate_var(fit.B, fit.U * e[:, None], fit.Y, fit.p)
        acc += var_ols(Ys, fit.p).B[:nk]
    return acc / B_bias - fit.B[:nk]


# ---------------------------------------------------------------------------
# Wild bootstrap (Gertler-Karadi; Mertens-Ravn), optionally bias-corrected
# ---------------------------------------------------------------------------
@dataclass
class Bootstrap:
    draws: np.ndarray        # (B, H+1, k)
    bands: dict              # quantile -> (H+1, k)
    estimate: np.ndarray     # (H+1, k), bias-corrected if requested
    impact: np.ndarray
    info: dict = field(default_factory=dict)


def wild_bootstrap(est: ProxySvar, B: int = 1000, probs=(0.05, 0.16, 0.84, 0.95),
                   seed: int = 123, bias_correct: bool = False, B_bias: int = 1000) -> Bootstrap:
    rng = np.random.default_rng(seed)
    fit = est.fit
    k, p = fit.k, fit.p
    nk = k * p
    info = {"radius_ols": companion_radius(fit.B[:nk], k, p)}

    if bias_correct:
        bias = estimate_bias(fit, B_bias, rng)
        Bc, delta = kilian_correct(fit.B[:nk], bias, k, p)
        fit = refit_with_slopes(fit, Bc)
        info.update(delta=delta, radius_bc=companion_radius(Bc, k, p))

    impact = identify_proxy(fit.U, est.z, fit.names, est.policy, p, est.shock)
    estimate = irf_from_impact(fit, impact, est.H)

    draws = np.empty((B, est.H + 1, k))
    for b in range(B):
        e = rng.choice([-1.0, 1.0], size=fit.U.shape[0])   # Rademacher
        zstar = est.z * e                                     # same sign as the residuals
        Ys = simulate_var(fit.B, fit.U * e[:, None], fit.Y, p)
        fb = var_ols(Ys, p, names=fit.names)
        if bias_correct:
            fb = refit_with_slopes(fb, kilian_correct(fb.B[:nk], bias, k, p)[0])
        imp = identify_proxy(fb.U, zstar, fit.names, est.policy, p, est.shock)
        draws[b] = irf_from_impact(fb, imp, est.H)

    bands = {q: np.nanquantile(draws, q, axis=0) for q in probs}
    return Bootstrap(draws, bands, estimate, impact, info)


def irf_table(est: ProxySvar, boot: Bootstrap) -> pd.DataFrame:
    """Long table: horizon, variable, estimate, lo90, lo68, hi68, hi90."""
    q = sorted(boot.bands)
    rows = []
    for j, v in enumerate(est.fit.names):
        rows.append(pd.DataFrame({
            "horizon": np.arange(est.H + 1), "variable": v,
            "estimate": boot.estimate[:, j],
            "lo90": boot.bands[q[0]][:, j], "lo68": boot.bands[q[1]][:, j],
            "hi68": boot.bands[q[2]][:, j], "hi90": boot.bands[q[3]][:, j],
        }))
    return pd.concat(rows, ignore_index=True)


# ---------------------------------------------------------------------------
# First stage
# ---------------------------------------------------------------------------
def first_stage(est: ProxySvar, hac_lags: int | None = None) -> dict:
    """Regression of the policy residual on the instrument.
    Returns the plain F and a Newey-West HAC F (statsmodels).
    Note: R's sandwich::vcovHAC uses a different kernel/bandwidth by default,
    so the HAC F differs slightly between R and Python; the plain F is identical."""
    import statsmodels.api as sm
    u = est.fit.U[:, est.fit.names.index(est.policy)]
    keep = ~np.isnan(est.z)
    X = sm.add_constant(est.z[keep])
    ols = sm.OLS(u[keep], X).fit()
    if hac_lags is None:
        hac_lags = int(np.floor(4 * (keep.sum() / 100) ** (2 / 9)))
    hac = sm.OLS(u[keep], X).fit(cov_type="HAC", cov_kwds={"maxlags": hac_lags})
    return {"F": float(ols.fvalue), "F_HAC_NW": float(hac.tvalues[1] ** 2), "hac_lags": hac_lags}
