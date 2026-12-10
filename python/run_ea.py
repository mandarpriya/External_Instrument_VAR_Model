"""
Euro-area proxy SVAR in Python: baseline and information-effect comparison.
Same specification as VAR_External_Instrument_ECB.Rmd (Robustness 2 and 4).
Run from the repository root:  python python/run_ea.py
"""
import sys

import matplotlib.pyplot as plt
import pandas as pd

sys.path.insert(0, "python")
from proxy_svar import bootstrap_svar, first_stage, irf_table, proxy_svar

P, H, SHOCK, B = 12, 36, 0.25, 1000
VARS = ["IP", "HICP", "de1y", "eurostoxx50", "corp_spread"]

d = pd.read_csv("data/data_var.csv", parse_dates=["date"])
jk = pd.read_csv("data/raw/jk_shocks_ecb_m.csv")
jk["date"] = pd.to_datetime(dict(year=jk.year, month=jk.month, day=1))
d = d.merge(jk[["date", "pc1_hf", "MP_pm"]], on="date", how="left")
print(f"Sample {d.date.min():%Y-%m} to {d.date.max():%Y-%m}, {len(d)} months, VAR({P})")

instruments = {
    "ois_1y": "OIS 1Y surprise (baseline)",
    "pc1_hf": "JK policy surprise (pc1)",
    "MP_pm": "JK pure monetary policy shock (MP_pm)",
}
tables = []
for col, label in instruments.items():
    est = proxy_svar(d[VARS], d[col], "de1y", P, H=H, shock=SHOCK)
    fs = first_stage(est)
    print(f"{label:40s} F = {fs['F']:5.1f}   robust F = {fs['F_robust_White']:5.1f}   HAC (Newey-West) F = {fs['F_HAC_NW']:5.1f}")
    tab = irf_table(est, bootstrap_svar(est, B=B, method="mbb", seed=123))
    tab["spec"] = label
    tables.append(tab)
irfs = pd.concat(tables, ignore_index=True)
irfs.to_csv("python/irfs_ea_p12.csv", index=False)

# Plot: one panel per variable, 68% bands
fig, axes = plt.subplots(3, 2, figsize=(10, 10))
for ax, v in zip(axes.flat, VARS):
    for label, g in irfs[irfs.variable == v].groupby("spec", sort=False):
        ax.fill_between(g.horizon, g.lo68, g.hi68, alpha=0.15)
        ax.plot(g.horizon, g.estimate, label=label, linewidth=1.5)
    ax.axhline(0, color="black", linestyle="--", linewidth=0.8)
    ax.set_title(v)
axes.flat[-1].axis("off")
handles, labels = axes.flat[0].get_legend_handles_labels()
fig.legend(handles, labels, loc="lower right", bbox_to_anchor=(0.95, 0.12))
fig.suptitle(f"25bp shock, VAR({P}), {d.date.min():%Y}-{d.date.max():%Y}, 68% moving block bootstrap bands (Python)")
fig.tight_layout()
fig.savefig("figures/python_info_effect.png", dpi=110)
print("saved figures/python_info_effect.png and python/irfs_ea_p12.csv")
