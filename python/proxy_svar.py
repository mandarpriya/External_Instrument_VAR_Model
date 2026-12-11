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
# Bootstrap: moving block (Jentsch & Lunsford 2019, as in Kaenzig 2021) or wild
# ---------------------------------------------------------------------------
@dataclass
class Bootstrap:
    draws: np.ndarray        # (B, H+1, k)
    bands: dict              # quantile -> (H+1, k)
    estimate: np.ndarray     # (H+1, k), bias-corrected if requested
    impact: np.ndarray
    info: dict = field(default_factory=dict)


class _MBB:
    """Moving block bootstrap of VAR residuals and instrument, drawn together.
    Centering as in Jentsch & Lunsford (2019) / Kaenzig (2021)."""

    def __init__(self, U, z, block_size=None):
        self.T = U.shape[0]
        self.z_na = np.isnan(z)
        self.zl = np.where(self.z_na, 0.0, z)                 # missing -> 0 ("censored")
        self.bs = int(round(5.03 * self.T ** 0.25)) if block_size is None else block_size
        self.nb = int(np.ceil(self.T / self.bs))
        pos = np.tile(np.arange(self.bs), self.nb)[:self.T]
        ucen = np.array([U[j:self.T - self.bs + j + 1].mean(axis=0) for j in range(self.bs)])
        self.ucen = ucen[pos]
        nz_all = self.zl[self.zl != 0].mean()
        zcen = np.array([self.zl[j:self.T - self.bs + j + 1][self.zl[j:self.T - self.bs + j + 1] != 0].mean() - nz_all
                         for j in range(self.bs)])
        self.zcen = zcen[pos]

    def draw(self, U, rng, min_nonzero=15):
        while True:
            starts = rng.integers(0, self.T - self.bs + 1, size=self.nb)
            idx = (starts[:, None] + np.arange(self.bs)[None, :]).ravel()[:self.T]
            Us = U[idx] - self.ucen
            zs = self.zl[idx].copy()
            nz = zs != 0
            zs[nz] -= self.zcen[nz]
            zs[self.z_na] = np.nan                             # identify on the original proxy sample
            if np.sum(nz & ~self.z_na) >= min_nonzero:
                return Us, zs


def bootstrap_svar(est: ProxySvar, B: int = 1000, method: str = "mbb", center: bool = True,
                   probs=(0.05, 0.16, 0.84, 0.95), seed: int = 123, bias_correct: bool = False,
                   B_bias: int = 1000, block_size: int | None = None, min_nonzero: int = 15,
                   keep_data: bool = False) -> Bootstrap:
    """
    method = "mbb"  : moving block bootstrap (Jentsch & Lunsford 2019) - valid for proxy SVARs
    method = "wild" : wild bootstrap (Gertler & Karadi 2015) - for comparison
    center = True   : bands re-centred on the point estimate (quantile - median + estimate)
    bias_correct    : Kilian (1998) bootstrap-after-bootstrap
    """
    if method not in ("mbb", "wild"):
        raise ValueError("method must be 'mbb' or 'wild'")
    rng = np.random.default_rng(seed)
    fit = est.fit
    k, p = fit.k, fit.p
    nk = k * p
    info = {"method": method, "center": center, "radius_ols": companion_radius(fit.B[:nk], k, p)}

    if bias_correct:
        bias = estimate_bias(fit, B_bias, rng)
        Bc, delta = kilian_correct(fit.B[:nk], bias, k, p)
        fit = refit_with_slopes(fit, Bc)
        info.update(delta=delta, radius_bc=companion_radius(Bc, k, p))

    impact = identify_proxy(fit.U, est.z, fit.names, est.policy, p, est.shock)
    estimate = irf_from_impact(fit, impact, est.H)
    if method == "mbb":
        mbb = _MBB(fit.U, est.z, block_size)
        info["block_size"] = mbb.bs

    draws = np.empty((B, est.H + 1, k))
    if keep_data:                                   # for local projections on bootstrap samples
        data_draws = np.empty((B,) + fit.Y.shape)
        shock_draws = np.empty((B, fit.U.shape[0]))
    for b in range(B):
        if method == "wild":
            e = rng.choice([-1.0, 1.0], size=fit.U.shape[0])   # Rademacher
            Ustar, zstar = fit.U * e[:, None], est.z * e
        else:
            Ustar, zstar = mbb.draw(fit.U, rng, min_nonzero)
        Ys = simulate_var(fit.B, Ustar, fit.Y, p)
        fb = var_ols(Ys, p, names=fit.names)
        if bias_correct:
            fb = refit_with_slopes(fb, kilian_correct(fb.B[:nk], bias, k, p)[0])
        imp = identify_proxy(fb.U, zstar, fit.names, est.policy, p, est.shock)
        draws[b] = irf_from_impact(fb, imp, est.H)
        if keep_data:
            data_draws[b] = Ys
            shock_draws[b] = shock_from_fit(fb, zstar, est.policy)

    bands = {q: np.nanquantile(draws, q, axis=0) for q in probs}
    if center:
        med = np.nanmedian(draws, axis=0)
        bands = {q: v - med + estimate for q, v in bands.items()}
    if keep_data:
        info.update(data_draws=data_draws, shock_draws=shock_draws)
    return Bootstrap(draws, bands, estimate, impact, info)


def wild_bootstrap(est: ProxySvar, B: int = 1000, probs=(0.05, 0.16, 0.84, 0.95),
                   seed: int = 123, bias_correct: bool = False, B_bias: int = 1000) -> Bootstrap:
    """Wild bootstrap with uncentred percentile bands (the earlier default)."""
    return bootstrap_svar(est, B=B, method="wild", center=False, probs=probs, seed=seed,
                          bias_correct=bias_correct, B_bias=B_bias)


def shock_from_fit(fit: VarFit, z: np.ndarray, policy: str) -> np.ndarray:
    U = fit.U
    keep = ~np.isnan(z)
    Sigma = U[keep].T @ U[keep] / (keep.sum() - fit.k * fit.p - 1)
    b1 = identify_proxy(U, z, fit.names, policy, fit.p, "sd")
    return U @ np.linalg.solve(Sigma, b1)


def shock_series(est: ProxySvar) -> np.ndarray:
    """Structural shock series (unit variance), epsilon_t = b1' Sigma^-1 u_t (Kaenzig 2021)."""
    return shock_from_fit(est.fit, est.z, est.policy)


# ---------------------------------------------------------------------------
# Local projections on the identified shock series (Jorda 2005), as in Kaenzig (2021)
#   y_{i,t+h} = a + beta_h eps_t + sum_{j=1..n_lags} c_j y_{i,t-j} + e_{t+h},
# same sample for every horizon (t = p+1 .. T-H), normalised like the VAR.
# ---------------------------------------------------------------------------
def lp_irf(Y: np.ndarray, eps: np.ndarray, p: int, H: int, names: list[str], policy: str,
           shock="sd", n_lags: int = 1) -> np.ndarray:
    Y = np.asarray(Y, dtype=float)
    T, k = Y.shape
    tt = np.arange(p, T - H)                     # 0-based rows p .. T-H-1
    e = eps[tt - p]
    out = np.empty((H + 1, k))
    for i in range(k):
        X = np.column_stack([np.ones(len(tt)), e] + [Y[tt - j, i] for j in range(1, n_lags + 1)])
        P = np.linalg.solve(X.T @ X, X.T)
        for h in range(H + 1):
            out[h, i] = (P @ Y[tt + h, i])[1]
    if shock == "sd":
        return out
    return out / out[0, names.index(policy)] * float(shock)


def lp_bootstrap(est: ProxySvar, boot: Bootstrap, H: int | None = None, n_lags: int = 1,
                 center: bool = True, probs=(0.05, 0.16, 0.84, 0.95)) -> Bootstrap:
    """Local projections on every bootstrap sample; needs bootstrap_svar(..., keep_data=True)."""
    H = est.H if H is None else H
    names, p = est.fit.names, est.fit.p
    estimate = lp_irf(est.fit.Y, shock_series(est), p, H, names, est.policy, est.shock, n_lags)
    Dd, Sd = boot.info["data_draws"], boot.info["shock_draws"]
    draws = np.stack([lp_irf(Dd[b], Sd[b], p, H, names, est.policy, est.shock, n_lags)
                      for b in range(Dd.shape[0])])
    bands = {q: np.nanquantile(draws, q, axis=0) for q in probs}
    if center:
        med = np.nanmedian(draws, axis=0)
        bands = {q: v - med + estimate for q, v in bands.items()}
    return Bootstrap(draws, bands, estimate, impact=np.array([]), info={"method": "lp"})


def irf_table(est: ProxySvar, boot: Bootstrap) -> pd.DataFrame:
    """Long table: horizon, variable, estimate, lo90, lo68, hi68, hi90."""
    q = sorted(boot.bands)
    rows = []
    for j, v in enumerate(est.fit.names):
        rows.append(pd.DataFrame({
            "horizon": np.arange(boot.estimate.shape[0]), "variable": v,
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
    white = sm.OLS(u[keep], X).fit(cov_type="HC1")   # as olsest.m in Kaenzig (2021)
    return {"F": float(ols.fvalue), "F_HAC_NW": float(hac.tvalues[1] ** 2),
            "F_robust_White": float(white.tvalues[1] ** 2), "hac_lags": hac_lags}


# ---------------------------------------------------------------------------
# Newey-West long-run variance (Bartlett kernel); default lag floor(4 (T/100)^(2/9))
# ---------------------------------------------------------------------------
def nw_lrv(psi: np.ndarray, lag: int | None = None) -> np.ndarray:
    psi = np.asarray(psi, dtype=float)
    if psi.ndim == 1:
        psi = psi[:, None]
    psi = psi - psi.mean(axis=0)
    T = psi.shape[0]
    if lag is None:
        lag = int(np.floor(4 * (T / 100) ** (2 / 9)))
    S = psi.T @ psi / T
    for l in range(1, lag + 1):
        G = psi[l:].T @ psi[:-l] / T
        S += (1 - l / (lag + 1)) * (G + G.T)
    return S


# ---------------------------------------------------------------------------
# Anderson-Rubin confidence sets (Montiel Olea, Stock & Watson 2021); see the R
# version in R/proxy_svar.R for the derivation. Set types: "bounded" [lower, upper],
# "rays" (-inf, lower] U [upper, inf), "all" (whole line).
# ---------------------------------------------------------------------------
def dvh_dslopes(fit: VarFit, Gamma: np.ndarray, H: int) -> np.ndarray:
    """d(Phi_h Gamma)/d slopes, shape (H+1, k, k*p*k); parameter order = column-major vec(B[slopes])."""
    k, p = fit.k, fit.p
    A = lag_matrices(fit)
    Phi = ma_coefs(fit, H)
    v = np.stack([Phi[h] @ Gamma for h in range(H + 1)], axis=1)      # k x (H+1)
    nr = k * p
    par = np.arange(nr * k)
    par_row, par_eq = par % nr, par // nr
    par_lag, par_var = par_row // k + 1, par_row % k
    dV = np.zeros((H + 1, k, nr * k))
    for h in range(1, H + 1):
        acc = np.zeros((k, nr * k))
        for m in range(1, min(h, p) + 1):
            acc += A[m - 1] @ dV[h - m]
        sel = par_lag <= h
        acc[par_eq[sel], par[sel]] += v[par_var[sel], h - par_lag[sel]]
        dV[h] = acc
    return dV


def ar_confidence_set(est: ProxySvar, H: int | None = None, levels=(0.68, 0.90),
                      lag: int | None = None) -> pd.DataFrame:
    from scipy.stats import chi2
    H = est.H if H is None else H
    fit = est.fit
    k, p = fit.k, fit.p
    shock = 1.0 if est.shock == "sd" else float(est.shock)
    z = est.z
    assert not np.isnan(z).any()
    X = np.hstack([lag_matrix(fit.Y, p), np.ones((fit.Y.shape[0] - p, 1))])
    U = fit.U
    n = U.shape[0]
    zt = z - z.mean()
    Gamma = U.T @ zt / n
    Qinv = np.linalg.inv(X.T @ X / n)
    m_xz = X.T @ zt / n
    QX = X @ Qinv
    psiB = np.hstack([QX * U[:, [i]] for i in range(k)])
    corr = (QX @ m_xz)[:, None] * U
    psiG = U * zt[:, None] - Gamma - corr
    V = nw_lrv(np.hstack([psiB, psiG]), lag) / n
    nB = (k * p + 1) * k
    idx_slope = np.concatenate([i * (k * p + 1) + np.arange(k * p) for i in range(k)])
    dV = dvh_dslopes(fit, Gamma, H)
    Phi = ma_coefs(fit, H)
    j = fit.names.index(est.policy)
    gj = Gamma[j]
    d = np.zeros(nB + k); d[nB + j] = 1
    Vd = V @ d
    dVd = d @ Vd
    rows = []
    for h in range(H + 1):
        for i in range(k):
            a = np.zeros(nB + k)
            a[idx_slope] = dV[h, i]
            a[nB:] = Phi[h, i]
            s = Phi[h, i] @ Gamma
            aVa, aVd = a @ V @ a, a @ Vd
            row = {"horizon": h, "variable": fit.names[i], "estimate": shock * s / gj}
            for lv in levels:
                q = chi2.ppf(lv, 1)
                A2 = gj ** 2 - q * dVd
                B1 = -2 * (s * gj - q * aVd)
                C0 = s ** 2 - q * aVa
                disc = B1 ** 2 - 4 * A2 * C0
                if A2 > 0:
                    r = np.sort((-B1 + np.array([-1, 1]) * np.sqrt(max(disc, 0))) / (2 * A2)); typ = "bounded"
                elif disc > 0:
                    r = np.sort((-B1 + np.array([-1, 1]) * np.sqrt(disc)) / (2 * A2)); typ = "rays"
                else:
                    r = np.array([np.nan, np.nan]); typ = "all"
                tag = round(100 * lv)
                row[f"lower{tag}"], row[f"upper{tag}"], row[f"type{tag}"] = shock * r[0], shock * r[1], typ
            rows.append(row)
    out = pd.DataFrame(rows)
    out.attrs["wald_first_stage"] = gj ** 2 / dVd
    return out


# ---------------------------------------------------------------------------
# LP-IV (Stock & Watson 2018): 2SLS of y_{i,t+h} on y_{policy,t}, instrumented by
# z_t, controls = constant + p lags of all variables, fixed sample, NW (h+1 lags).
# ---------------------------------------------------------------------------
def lp_iv(Y, z_full, policy: str, p: int, H: int, shock: float = 0.25,
          levels=(0.68, 0.90)) -> pd.DataFrame:
    from scipy.stats import norm
    names = list(Y.columns) if isinstance(Y, pd.DataFrame) else None
    Y = np.asarray(Y, dtype=float)
    z_full = np.asarray(z_full, dtype=float)
    T, k = Y.shape
    names = names or [f"y{i}" for i in range(k)]
    j = names.index(policy)
    tt = np.arange(p, T - H)
    W = np.hstack([np.ones((len(tt), 1))] + [Y[tt - l] for l in range(1, p + 1)])
    P = np.linalg.solve(W.T @ W, W.T)
    M = lambda v: v - W @ (P @ v)
    zt, xt = M(z_full[tt]), M(Y[tt, j])
    n = len(tt)
    pi = (zt @ xt) / (zt @ zt)
    F_nw = pi ** 2 / (nw_lrv(zt * (xt - pi * zt))[0, 0] / n / (zt @ zt / n) ** 2)
    rows = []
    for h in range(H + 1):
        for i in range(k):
            yt = M(Y[tt + h, i])
            b = (zt @ yt) / (zt @ xt)
            e = yt - b * xt
            se = np.sqrt(nw_lrv(zt * e, lag=h + 1)[0, 0] / n) / abs(zt @ xt / n)
            row = {"horizon": h, "variable": names[i], "estimate": shock * b, "se": abs(shock) * se}
            for lv in levels:
                c = norm.ppf(1 - (1 - lv) / 2)
                row[f"lower{round(100 * lv)}"] = shock * b - c * abs(shock) * se
                row[f"upper{round(100 * lv)}"] = shock * b + c * abs(shock) * se
            rows.append(row)
    out = pd.DataFrame(rows)
    out.attrs["F_first_stage_nw"] = F_nw
    return out


# ---------------------------------------------------------------------------
# Identification through heteroskedasticity (Rigobon 2003; Kaenzig 2021,
# runRigobonVAR.m): stacked IV with X = [treat; ctrl], Z = [treat; -ctrl].
# ---------------------------------------------------------------------------
def rigobon_impact(U, treat, ctrl, ind1, ind2, names, policy, shock=0.25):
    def sc(v, ind):
        return (v[ind] - v[ind].mean()) / np.sqrt(ind.sum())

    def scU(ind):
        return (U[ind] - U[ind].mean(axis=0)) / np.sqrt(ind.sum())

    X = np.concatenate([sc(treat, ind1), sc(ctrl, ind2)])
    Z = np.concatenate([sc(treat, ind1), -sc(ctrl, ind2)])
    Yv = np.vstack([scU(ind1), scU(ind2)])
    Zc = np.column_stack([np.ones_like(Z), Z])
    pi = np.linalg.solve(Zc.T @ Zc, Zc.T @ X)
    xhat = Zc @ pi
    b = xhat @ Yv / (xhat @ xhat)
    e = X - xhat
    n = len(X)
    ZZi = np.linalg.inv(Zc.T @ Zc)
    Vpi = ZZi @ ((Zc * e[:, None]).T @ (Zc * e[:, None])) @ ZZi * n / (n - 2)
    return b / b[names.index(policy)] * shock, pi[1] ** 2 / Vpi[1, 1]


def rigobon_point(Y, hetero: pd.DataFrame, policy: str, p: int, H: int = 48, shock=0.25):
    """Point estimate of the heteroskedasticity-identified VAR (bootstrap: R version)."""
    fit = var_ols(Y, p)
    al = lambda c: np.asarray(hetero[c], dtype=float)[p:]
    treat, ctrl = al("meeting"), al("control")
    ind1, ind2 = al("n_meeting") > 0, al("n_control") > 0
    impact, F = rigobon_impact(fit.U, treat, ctrl, ind1, ind2, fit.names, policy, shock)
    return irf_from_impact(fit, impact, H), impact, F
