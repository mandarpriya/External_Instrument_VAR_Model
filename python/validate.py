"""Check the Python port against the R implementation and against Gertler & Karadi (2015).
Run from the repository root:  python python/validate.py [path/to/Gertler-Karadi/data]"""
import sys
import numpy as np
import pandas as pd

sys.path.insert(0, "python")
from proxy_svar import (ar_confidence_set, first_stage, lp_irf, lp_iv, proxy_svar,
                        rigobon_point, shock_series, wild_bootstrap)

ok = True

# 1. Euro area: Python vs R (python/r_reference.csv, written by python/r_reference.R)
d = pd.read_csv("data/data_var.csv")
Y = d[["IP", "HICP", "de1y", "eurostoxx50", "corp_spread"]]
ref = pd.read_csv("python/r_reference.csv")
for p in (2, 12):
    est = proxy_svar(Y, d["ois_1y"], "de1y", p, H=48, shock=0.25)
    r = ref[ref.case == f"EA_p{p}"]
    py = pd.DataFrame(est.irf, columns=est.fit.names).melt(ignore_index=False, var_name="variable", value_name="irf")
    py["horizon"] = py.index
    m = r.merge(py, on=["horizon", "variable"], suffixes=("_r", "_py"))
    diff = np.max(np.abs(m.irf_r - m.irf_py))
    F_py, F_r = first_stage(est)["F"], r.F.iloc[0]
    good = diff < 1e-7 and abs(F_py - F_r) < 1e-6   # numerical tolerance (61 regressors in levels for p = 12)
    ok &= good
    print(f"EA VAR({p}): max |IRF_py - IRF_R| = {diff:.1e}, F: py {F_py:.4f} / R {F_r:.4f}  {'OK' if good else 'MISMATCH'}")
    lp = lp_irf(est.fit.Y, shock_series(est), p, 48, est.fit.names, "de1y", 0.25)
    rl = ref[ref.case == f"EA_LP_p{p}"]
    pyl = pd.DataFrame(lp, columns=est.fit.names).melt(ignore_index=False, var_name="variable", value_name="irf")
    pyl["horizon"] = pyl.index
    dl = np.max(np.abs(rl.merge(pyl, on=["horizon", "variable"], suffixes=("_r", "_py")).eval("irf_r - irf_py")))
    ok &= dl < 1e-7
    print(f"EA local projections ({p} lags in the VAR): max |LP_py - LP_R| = {dl:.1e}  {'OK' if dl < 1e-7 else 'MISMATCH'}")

# 1b. Anderson-Rubin sets, LP-IV and heteroskedasticity identification: Python vs R
ext = pd.read_csv("python/r_reference_ext.csv")
jk = pd.read_csv("data/raw/jk_shocks_ecb_m.csv")
jk["date"] = [f"{a}-{b:02d}-01" for a, b in zip(jk.year, jk.month)]
d2 = d.merge(jk[["date", "MP_pm"]], on="date", how="left")
for inst in ("ois_1y", "MP_pm"):
    est = proxy_svar(Y, d2[inst], "de1y", 12, H=36, shock=0.25)
    for case, df, stats, scal in (
            (f"AR_{inst}", ar_confidence_set(est), ["estimate", "lower68", "upper68", "lower90", "upper90"], "wald_first_stage"),
            (f"LPIV_{inst}", lp_iv(Y, d2[inst], "de1y", 12, 36), ["estimate", "se"], "F_first_stage_nw")):
        r = ext[(ext.case == case) & ext.horizon.notna()]
        py = df.melt(id_vars=["horizon", "variable"], value_vars=stats, var_name="stat", value_name="py")
        m = r.merge(py, on=["horizon", "variable", "stat"])
        diff = np.nanmax(np.abs(m.value - m.py))
        dsc = abs(ext[(ext.case == case) & ext.horizon.isna()].value.iloc[0] - df.attrs[scal])
        good = len(m) == len(r) and diff < 1e-7 and dsc < 1e-6
        ok &= good
        print(f"{case}: max |py - R| = {diff:.1e} over {len(m)} values, first stage diff {dsc:.1e}  {'OK' if good else 'MISMATCH'}")
h = pd.read_csv("data/hetero_monthly.csv").set_index("date").loc[d["date"]].reset_index()
_, imp, F = rigobon_point(Y, h, "de1y", 12, 36)
r = ext[ext.case == "RIGOBON"]
diff = max(np.max(np.abs(r[r.stat == "impact"].value.to_numpy() - imp)), abs(r[r.stat == "F"].value.iloc[0] - F))
ok &= diff < 1e-7
print(f"Heteroskedasticity identification: max |py - R| = {diff:.1e}  {'OK' if diff < 1e-7 else 'MISMATCH'}")

# 2. Gertler & Karadi (2015) baseline, US data (optional: needs their replication files)
if len(sys.argv) > 1:
    gk = sys.argv[1]
    v = pd.read_csv(f"{gk}/VAR_data.csv")
    f = pd.read_csv(f"{gk}/factor_data.csv")
    g = v.merge(f, on=["year", "month"], how="left").sort_values(["year", "month"])
    ym = g.year * 100 + g.month
    g = g[(ym >= 197907) & (ym <= 201206)].reset_index(drop=True)
    z = g["ff4_tc"].where(g.year >= 1991)
    est = proxy_svar(g[["gs1", "logcpi", "logip", "ebp"]], z, "gs1", p=12, H=48, shock="sd")
    F = first_stage(est)["F"]
    imp = dict(zip(est.fit.names, est.impact))
    good = abs(F - 21.55) < 0.01 and abs(imp["gs1"] - 0.20) < 0.005 and abs(imp["ebp"] - 0.11) < 0.005
    ok &= good
    print(f"Gertler-Karadi baseline: F = {F:.2f} (R: 21.55), impact GS1 = {imp['gs1']:.3f}, EBP = {imp['ebp']:.3f}  {'OK' if good else 'MISMATCH'}")

# 3. Bootstrap runs and the bands contain the point estimate at most horizons
est = proxy_svar(Y, d["ois_1y"], "de1y", 12, H=36, shock=0.25)
bt = wild_bootstrap(est, B=200, seed=1)
inside = np.mean((bt.estimate >= bt.bands[0.05]) & (bt.estimate <= bt.bands[0.95]))
print(f"Wild bootstrap (200 draws): point estimate inside 90% band at {inside:.0%} of horizons")

print("ALL CHECKS PASSED" if ok else "SOME CHECKS FAILED")
sys.exit(0 if ok else 1)
