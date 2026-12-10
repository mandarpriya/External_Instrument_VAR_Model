"""
Replicate the baseline of Kaenzig (2021, AER), "The macroeconomic effects of oil supply
news", with our proxy SVAR code, using his replication data.
Run from the repository root:
    python python/validate_kaenzig.py path/to/replicationOilSupplyNews
Needs h5py (his surprise file is MATLAB v7.3) and scipy.
"""
import sys

import h5py
import numpy as np
import scipy.io as sio

sys.path.insert(0, "python")
from proxy_svar import bootstrap_svar, first_stage, proxy_svar

repo = sys.argv[1] if len(sys.argv) > 1 else "../replicationOilSupplyNews"

# --- data, as in mainAnalysisOilSupplyNews.m -------------------------------------
m = sio.loadmat(f"{repo}/data/OilDataM.mat")
dates = [d[0][0] for d in m["datesStringRaw"]]
i0, i1 = dates.index("1974M01"), dates.index("2017M12") + 1
v = {k: m[k].ravel()[i0:i1] for k in ["POIL", "OILPROD", "OILSTOCKS", "WORLDIP", "IP", "CPI"]}
Y = np.column_stack([
    np.log(v["POIL"]) * 100 - np.log(v["CPI"] / 100) * 100,   # real oil price
    np.log(v["OILPROD"]) * 100, np.log(v["OILSTOCKS"]) * 100,
    np.log(v["WORLDIP"]) * 100, np.log(v["IP"]) * 100, np.log(v["CPI"]) * 100,
])
names = ["POIL", "OILPROD", "OILSTOCKS", "WORLDIP", "IP", "CPI"]

# --- instrument: column 15 = first principal component of the 1-12 month futures ---
with h5py.File(f"{repo}/data/OilSurprisesMLog.mat", "r") as f:
    prox = np.array(f["oilProxiesWTIM"]).T[:, 14]
    refs = np.array(f["sampleDatesProxy"]).ravel()
    pdates = ["".join(chr(c) for c in np.array(f[r]).ravel()) for r in refs]
z_full = np.full(len(Y), np.nan)
for t, d in enumerate(dates[i0:i1]):
    if d in pdates:
        z_full[t] = prox[pdates.index(d)]   # missing values are already censored to 0

import pandas as pd
est = proxy_svar(pd.DataFrame(Y, columns=names), z_full, "POIL", p=12, H=50, shock=10)
fs = first_stage(est)
print(f"Sample 1974M01-2017M12, VAR(12), identification 1975M01-2017M12 ({np.sum(~np.isnan(est.z))} months)")
print(f"First-stage F        : {fs['F']:6.2f}   (paper: 22.67)")
print(f"First-stage robust F : {fs['F_robust_White']:6.2f}   (paper: 10.55)")

irf = est.irf
peaks = {
    "OILPROD (min)": (irf[:, 1].min(), -0.7), "OILSTOCKS (max)": (irf[:, 2].max(), 1.2),
    "WORLDIP (min)": (irf[:, 3].min(), -0.6), "IP (min)": (irf[:, 4].min(), -1.0),
    "CPI (max)": (irf[:, 5].max(), 0.4),
}
print("Peak responses to a 10% oil price shock (ours vs paper, section 4):")
for k_, (ours, paper) in peaks.items():
    print(f"  {k_:16s} {ours:6.2f}  vs {paper:5.1f}")

ok = abs(fs["F"] - 22.67) < 0.05 and abs(fs["F_robust_White"] - 10.55) < 0.05
ok &= all(abs(o - p) < 0.1 for o, p in peaks.values())

# moving block bootstrap as in his baseline (bands only reported, not checked)
bt = bootstrap_svar(est, B=200, method="mbb", seed=1)
lo, hi = bt.bands[0.05], bt.bands[0.95]
print(f"MBB (200 draws, block {bt.info['block_size']}): 90% band for U.S. CPI at 12 months "
      f"[{lo[12, 5]:.2f}, {hi[12, 5]:.2f}], point {irf[12, 5]:.2f}")
print("KAENZIG REPLICATION OK" if ok else "KAENZIG REPLICATION: CHECK DIFFERENCES")
sys.exit(0 if ok else 1)
