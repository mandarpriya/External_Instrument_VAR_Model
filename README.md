# External_Instrument_VAR_Model

Proxy SVAR (external-instrument VAR) for euro-area monetary policy, identified with
high-frequency surprises around ECB Governing Council announcements, in the spirit of
[Gertler & Karadi (2015)](https://www.aeaweb.org/articles?id=10.1257/mac.20130329).
The specification follows earlier applications to the euro area (e.g. Balogun 2020);
this repository rebuilds the dataset from public sources without gaps, corrects the
sample construction, and adds lag-length, spread and information-effect robustness
following Jarociński & Karadi (2020).
The analysis is in R; a Python port of the model code gives identical results.

![Responses to a 25bp monetary policy shock, VAR(12), 1999–2025](figures/irf_p12.png)

## Method

- **Reduced form:** monthly VAR in levels with a constant, estimated by OLS.
  Baseline: 12 lags, as in Gertler & Karadi (2015) and Känzig (2021); 2 lags (Schwarz
  criterion) as a comparison.
- **Identification:** external instrument / 2SLS (Mertens & Ravn 2013; Gertler & Karadi 2015).
  The instrument is the monthly sum of 1-year OIS surprises in the ECB monetary event window.
  The shock is normalised to a 25bp rise in the 1-year Bund yield on impact.
- **Inference:** moving block bootstrap (Jentsch & Lunsford 2019), as in Känzig (2021):
  blocks of VAR residuals and the instrument are drawn together, the data rebuilt
  recursively and the shock re-identified in every draw; bands re-centred on the point
  estimate; 68% and 90% bands. The wild bootstrap of Gertler & Karadi (2015) is kept for
  comparison only, because it is not valid for proxy SVARs (Jentsch & Lunsford 2019).
  Optional Kilian (1998) bias correction.
- **Diagnostics:** first-stage F, heteroskedasticity-robust and HAC-robust F.
- **Shock series and historical decomposition** as in Känzig (2021).

## Repository structure

```
External_Instrument_VAR_Model/
├── VAR_External_Instrument_ECB.Rmd   main analysis: baseline + 4 robustness checks
├── R/
│   ├── proxy_svar.R                  estimation, identification, bootstrap (moving block / wild), shock series
│   └── make_figures.R                regenerates the plots in figures/
├── python/
│   ├── proxy_svar.py                 Python port of R/proxy_svar.R (same functions)
│   ├── run_ea.py                     euro-area baseline + information effect in Python
│   ├── validate.py                   checks Python against R and Gertler & Karadi
│   ├── validate_kaenzig.py           replicates Känzig (2021) with his data
│   └── r_reference.R / .csv          reference results from R used by validate.py
│                                     (r_reference_ext.csv: AR sets, LP-IV, heteroskedasticity)
├── data/
│   ├── build_data.R                  raw downloads -> data_var.csv (runs the two scripts below)
│   ├── build_de1y.R                  daily 1-year Bund yield -> monthly
│   ├── build_instrument.R            EA-MPD surprises -> monthly instrument
│   ├── build_hetero.R                meeting-day vs control-day yield changes (Robustness 8)
│   ├── data_var.csv                  final dataset used by the Rmd (built)
│   ├── de1y_bundesbank_monthly.csv   intermediate (built)
│   ├── instrument_monthly.csv        intermediate (built)
│   ├── hetero_days.csv, hetero_monthly.csv   built by build_hetero.R
│   └── raw/                          original downloads, file names unchanged
├── figures/                          impulse-response plots used in this README
└── archive/                          superseded files from the first version (not used)
```

## Workflow

```
data/raw/  ──►  data/build_data.R  ──►  data/data_var.csv  ──►  VAR_External_Instrument_ECB.Rmd  ──►  html / figures
               (calls build_de1y.R                               (sources R/proxy_svar.R)
                and build_instrument.R)
```

1. Put the downloads into `data/raw/` (see the data table below).
2. From the repository root: `Rscript data/build_data.R`.
   It stops with an error if any month or value is missing.
3. Knit `VAR_External_Instrument_ECB.Rmd` in RStudio.

R packages: `tidyverse`, `vars` (lag selection only), `sandwich`, `lmtest`, `readxl`, `skimr`.

**Python** (`numpy`, `pandas`, `statsmodels`, `matplotlib`), from the repository root:
`python python/run_ea.py` (results and `figures/python_info_effect.png`) and
`python python/validate.py [path to Gertler-Karadi data folder]` (checks).

## Which code does what

### `R/proxy_svar.R`: the model (base R)

| Function | What it does |
|---|---|
| `var_ols(Y, p)` | reduced-form VAR(p) with a constant, OLS; returns coefficients and residuals |
| `ma_coefs(fit, H)` | moving-average coefficients for horizons 0..H (same as `vars::Phi`) |
| `identify_proxy(U, z, policy, p, shock)` | external-instrument identification: 2SLS ratios plus the Mertens–Ravn / Gertler–Karadi scaling; months without an instrument value are skipped |
| `irf_from_impact(fit, impact, H)` | impulse responses for a given impact vector |
| `proxy_svar(Y, z, policy, p, H, shock)` | wrapper: estimation, instrument alignment, identification, IRFs |
| `bootstrap_svar(est, B, method, center, bias_correct)` | `method = "mbb"` (default): moving block bootstrap of residuals **and** instrument (Jentsch & Lunsford 2019); `"wild"`: Gertler–Karadi wild bootstrap; `center = TRUE`: bands re-centred on the estimate; `bias_correct = TRUE`: Kilian (1998) |
| `wild_bootstrap(est, B)` | the earlier default (wild, uncentred), kept to reproduce old results |
| `shock_series(est)` | structural shock series, unit variance: b1' Σ⁻¹ u_t (Känzig 2021) |
| `lp_irf(Y, eps, p, H, policy, shock, n_lags)` | local projections of each variable on the shock series, one lag of the variable and a constant, same sample for all horizons, normalised like the VAR |
| `lp_bootstrap(est, boot)` | local projections on every bootstrap sample; needs `bootstrap_svar(..., keep_data = TRUE)`, which stores each sample's data and shock series |
| `ar_confidence_set(est)` | weak-instrument-robust Anderson–Rubin sets for every response (Montiel Olea, Stock & Watson 2021); set type `bounded`, `rays` or `all`; attribute `wald_first_stage` |
| `lp_iv(Y, z, policy, p, H, shock)` | LP-IV (Stock & Watson 2018): 2SLS per horizon, p lags of all variables as controls, Newey–West SEs; attribute `F_first_stage_nw` |
| `rigobon_svar(Y, hetero, policy, p, H, shock, B)` | identification through heteroskedasticity (Rigobon 2003), port of Känzig's `runRigobonVAR.m`, with moving block bootstrap; `rigobon_impact()` is the stacked IV |
| `nw_lrv(psi, lag)` | Newey–West long-run variance, used by the two estimators above |
| `mbb_setup`, `mbb_draw`, `estimate_bias`, `kilian_correct`, `companion_radius`, `refit_with_slopes`, `simulate_var` | helpers for the bootstraps and the bias correction |
| `irf_table(est, boot)` | long table (horizon, variable, estimate, 68%/90% bands) for plotting |

### `data/`: building the dataset

| Script | Input (`data/raw/`) | Output |
|---|---|---|
| `build_de1y.R` | Bundesbank daily 1-year zero-coupon yield | `de1y_bundesbank_monthly.csv` (end of month and monthly average) |
| `build_instrument.R` | `Dataset_EA-MPD-update.xlsx`, sheet "Monetary Event Window" | `instrument_monthly.csv`: OIS 1Y, OIS 6M and Stoxx surprises summed per month, **0 if no meeting** |
| `build_hetero.R` | daily 1-year yield + EA-MPD meeting dates | `hetero_days.csv` (daily change on each meeting day and on the same weekday a week earlier), `hetero_monthly.csv` (monthly sums); run separately: `Rscript data/build_hetero.R` |
| `build_data.R` | all raw files | `data_var.csv`: logs of IP, HICP, Stoxx; `de1y`; `corp_spread`; instruments; checks for gaps and missing values |

### `VAR_External_Instrument_ECB.Rmd`: the analysis

| Section | Content |
|---|---|
| Data, lag selection | reads `data_var.csv`, information criteria (constant included) |
| Instrument relevance | first-stage regression and HAC-robust F test |
| Point estimate, bootstrap, IRFs | baseline proxy SVAR, 25bp shock, moving block bootstrap (wild for comparison), 68%/90% bands |
| Robustness 1 | Kilian bias-corrected bootstrap |
| Robustness 2 | 12 lags as in Gertler & Karadi |
| Robustness 3 | German corporate spread vs euro BBB OAS, 1999–2016 |
| Robustness 4 | information effect: OIS 1Y vs Jarociński–Karadi `pc1_hf` and `MP_pm` as instruments |
| Shock series, historical decomposition | identified shock over time and its contribution to each variable (Känzig 2021) |
| Robustness 5 | local projections on the shock series vs VAR, for OIS 1Y and `MP_pm` |
| Robustness 6 | Anderson–Rubin (weak-instrument-robust) sets vs bootstrap bands |
| Robustness 7 | LP-IV vs proxy VAR |
| Robustness 8 | identification through heteroskedasticity (daily data) |

## Data

Monthly, **1999-01 to 2025-09, 321 observations, no gaps.** Raw files in `data/raw/`:

| Variable | Transformation | Source |
|---|---|---|
| Industrial production excl. construction (sa) | log | ECB Data Portal `STS.M.I9.Y.PROD.NS0020.4.000` |
| HICP overall index (sa) | log | ECB Data Portal `ICP.M.U2.Y.000000.3.INX` |
| Euro Stoxx 50, monthly average | log | ECB Data Portal `FM.M.U2.EUR.DS.EI.DJES50I.HSTA` |
| 1-year German government yield (`de1y`) | % p.a., end of month | Bundesbank, Svensson zero-coupon curve, `BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A` |
| Corporate spread (`corp_spread`) | corporate minus public-sector bond yield, pp | Bundesbank `BBSIS.M.I.UMR.RD.EUR.X2000.B.A.A.R.A.A._Z._Z.A` and `…S13.B.A.A.R.A.A._Z._Z.A` (`bbk.csv`) |
| Instrument (`ois_1y`, also `ois_6m`, `stoxx50_hf`) | monthly sum of surprises, 0 in months without a meeting | EA-MPD, Altavilla et al. (2019), "Monetary Event Window" |
| Information-effect shocks (`pc1_hf`, `MP_pm`, `CBI_pm`) | monthly | Jarociński & Karadi, [jkshocks_update_ecb](https://github.com/marekjarocinski/jkshocks_update_ecb) (CC BY 4.0), `jk_shocks_ecb_m.csv` |
| Euro BBB OAS (Robustness 3 only) | pp, 1998–2016 | Jarociński & Karadi (2020) replication files, kept locally in `data/raw/Karadi-Jaronski-Data/` (not in the repository) |

## What has been done

Starting point: an R Markdown file estimating a VAR(2) without a constant on a dataset
that followed an earlier Python implementation (Balogun 2020). Changes, in order:

1. **Model code rewritten** in base R (`R/proxy_svar.R`). The identification reproduces
   the original `lm()`-based 2SLS exactly on the same residuals.
2. **Constant added to the VAR.** IP, HICP and Stoxx are in log levels and trend; the
   original `type = "none"` distorted the coefficients.
3. **Lag length** taken from the selection criteria instead of being hardcoded; 12 lags
   (Gertler & Karadi) added as a robustness check. With 12 lags the price puzzle disappears.
4. **Wild bootstrap added.** The original README mentioned a bootstrap, but the code had none.
   Checked step by step against Gertler & Karadi's MATLAB `doProxySVARbootstrap_single.m`.
5. **Kilian (1998) bias-corrected bootstrap** added as an option. With a unit root in the
   levels VAR the point estimate is not corrected (as Kilian's procedure prescribes).
6. **Dataset rebuilt without gaps.** The old `data_final.csv` had only 261 of 298 months:
   months without an ECB meeting had been dropped (`dropna()` after merging the
   instrument). Now every month is kept and the surprise is 0 when there was no meeting.
   Sample extended to 2025-09.
7. **1-year yield at end of month.** The instrument sums all surprises within a month, so
   the rate is measured after the last meeting; with a monthly average the first-stage F
   halves. Free Bundesbank series instead of Bloomberg.
8. **Spread.** FRED now keeps only three years of ICE BofA data, so a free German
   corporate spread from the Bundesbank is used and compared with the euro BBB OAS.
9. **Information effect.** Jarociński–Karadi's pure monetary policy shock used as
   instrument; with it, stock prices fall and the spread rises after a tightening.
10. **Python port** (`python/proxy_svar.py`), checked against R and Gertler & Karadi.
11. **Moving block bootstrap** (Jentsch & Lunsford 2019) as the default, following Känzig
    (2021); the bands are about 20–40% wider than with the wild bootstrap. Shock series and
    historical decomposition added. The code reproduces Känzig's oil results exactly.
12. **Local projections on the shock series** (Jordà 2005), set up as in Känzig (2021):
    one lag of the dependent variable, constant, fixed sample across horizons, bands from
    local projections on the same moving block bootstrap samples. Why: they estimate each
    horizon directly instead of iterating the VAR, so they show which results depend on
    the VAR's dynamics (see "Local projections" below).
13. **Knitting fix:** `autodep = TRUE` in the setup chunk, so cached chunks re-run when
    the data they depend on change (a stale cache had kept the old 261-month data).
14. **Weak-instrument-robust (Anderson–Rubin) confidence sets** (Montiel Olea, Stock &
    Watson 2021). Why: `MP_pm` is a borderline instrument, and bootstrap bands are not
    reliable for weak instruments; AR sets are.
15. **LP-IV** (Stock & Watson 2018). Why: it uses the instrument without any VAR
    structure, the least restrictive check.
16. **Identification through heteroskedasticity** (Rigobon 2003), port of Känzig's
    `runRigobonVAR.m` on daily data. Why: it does not need the surprise to be a clean
    measure of the shock. Result: not identified with free daily data (see below).

## Validation

- **Känzig (2021), oil supply news, his data:** our code gives first-stage F = 22.67 and
  robust F = 10.55, exactly as in his paper, and the peak responses to a 10% oil price shock
  (oil production −0.68, inventories +1.22, world IP −0.59, U.S. IP −1.06, U.S. CPI +0.45)
  match his text (−0.7, +1.2, −0.6, −1, +0.4). `python/validate_kaenzig.py`.

- **Python vs R:** impulse responses agree to within 1e-9 and the first-stage F is identical
  (`python/validate.py`); the local projections agree to within 2e-9, and the AR sets, LP-IV and
  heteroskedasticity estimates to within 4e-9 (`python/r_reference_ext.csv`). The HAC F differs slightly because Python uses Newey–West and R
  `sandwich::vcovHAC` (Andrews kernel).

- **Gertler & Karadi (2015), US data:** with their baseline (VAR(12), 1979:7–2012:6,
  GS1/CPI/IP/EBP, FF4 instrument from 1991) the code gives first-stage F = 21.55 and an
  impact of +0.20 on GS1 and +0.11 on EBP, with IP and CPI falling, in line with
  their baseline figure.
- **Balogun (2020), NOVA SBE master thesis:** with her specification (VAR(2) without a
  constant, 1999:01–2019:06, 100bp shock) the code reproduces her identified shock size
  (0.1555 vs 0.1558) and the bond-rate peak of 1.35 pp after two months.

## Main results (VAR(12), 1999–2025, 25bp tightening)

| | OIS 1Y surprise (baseline) | JK pure monetary policy shock (`MP_pm`) |
|---|---|---|
| HAC first-stage F (R `vcovHAC`) | 18.1 | 9.8 |
| Euro Stoxx 50 on impact | +2.1% | −3.0% |
| Corporate spread on impact | −0.02 pp | +0.05 pp |
| Industrial production, month 1 | −0.4% | −1.7% |
| HICP after 2 years | −0.3% | −0.7% |

- With 12 lags there is **no price puzzle**; with 2 lags it reappears.
- With the plain OIS surprise, stock prices **rise** and spreads **fall** after a tightening.
  This is the central-bank information effect (Jarociński & Karadi 2020). Using the pure
  monetary policy shock as instrument, all responses have the signs theory predicts.
- With the moving block bootstrap, the fall in stock prices for `MP_pm` (−3.0% on impact)
  is significant at 68% but not at 90%; the fall in HICP after two years (−0.7%) is
  significant at 90%. The rise of the spread on impact is not significant.
- Caveat: `MP_pm` is a borderline instrument for the 1-year rate (robust F ≈ 10).

![Information effect](figures/info_effect.png)

### Local projections (Jordà 2005): what was added and why

**Why.** A VAR(12) computes the response at horizon h by iterating the estimated
one-month-ahead dynamics h times. If those dynamics are slightly misspecified, the error
compounds, and the long-horizon responses are partly extrapolation. Jordà (2005) proposed
estimating each horizon directly instead, with one regression per horizon, so nothing is
iterated. In population, VARs and local projections estimate the same impulse responses
(Plagborg-Møller & Wolf 2021); in finite samples, local projections have less bias but
more variance (Li, Plagborg-Møller & Wolf 2024). Comparing the two shows which results
depend on the VAR's structure.

**What.** Following Känzig (2021), the proxy VAR is used only to identify the shock series
$\varepsilon_t = b_1' \Sigma^{-1} u_t$, and then for every variable $y$ and horizon
$h = 0, \dots, 36$:

$$y_{t+h} = \alpha_h + \beta_h \, \varepsilon_t + \gamma_h \, y_{t-1} + e_{t+h}$$

$\beta_h$ is the response at horizon h. All horizons use the same sample, so the response
path is not affected by the sample shrinking as h grows. The responses are scaled so that
the 1-year yield rises 25bp on impact, as for the VAR. Bands: the same regressions are run
on each of the 1000 moving block bootstrap samples (data and shock series of each draw),
then re-centred on the estimate.

**In the code** it is short and readable on purpose; `lp_irf()` in `R/proxy_svar.R` is
the whole estimator (about 15 lines):

```r
est  <- proxy_svar(Y, z, policy = "de1y", p = 12, H = 36, shock = 0.25)
boot <- bootstrap_svar(est, B = 1000, method = "mbb", keep_data = TRUE)
lp   <- lp_bootstrap(est, boot)      # lp$estimate, lp$bands
irf_table(est, lp)                   # same format as for the VAR
```

Python: `lp_irf()` / `lp_bootstrap()` in `python/proxy_svar.py`, identical to R up to 2e-9.

This is a *shock-series* local projection: the instrument enters through the VAR-identified
shock. The alternative, LP-IV (Stock & Watson 2018), puts the instrument directly into each
horizon's regression; it is listed under Next steps.

**Result** (Robustness 5, 25bp, 68% MBB bands). Up to about a year the two agree closely, so
the results above are not an artefact of the VAR dynamics:

| | VAR | Local projection |
|---|---|---|
| HICP after 12 months, OIS 1Y | −0.22% (68% sig.) | −0.22% (68% sig.) |
| HICP after 12 months, `MP_pm` | −0.48% (90% sig.) | −0.48% (90% sig.) |
| Euro Stoxx 50 on impact, `MP_pm` | −3.0% (68% sig.) | −3.2% (68% sig.) |
| Euro Stoxx 50 after 12 months, OIS 1Y | +3.9% (90% sig.) | +2.7% (68% sig.) |
| HICP after 24 months, `MP_pm` | −0.67% (90% sig.) | −0.26% (n.s.) |

Beyond a year the local projections are less persistent and much less precise, as expected
when less structure is imposed. The fall in prices within the first year is robust; the
VAR's larger price effect after two years for `MP_pm` comes partly from the VAR's
extrapolation.

![VAR vs local projections](figures/lp_vs_var.png)

### Weak-instrument-robust sets, LP-IV and heteroskedasticity

**Anderson–Rubin sets (Robustness 6).** *Why:* the bootstrap bands assume a strong
instrument; with `MP_pm` (robust F about 10) that is doubtful. The AR sets of Montiel Olea,
Stock & Watson (2021) test every candidate response directly and stay valid however weak
the instrument. *Result:* every set, at 68% and 90%, for both instruments and all
horizons, is a bounded interval (first-stage Wald 14.5 for OIS 1Y, 8.9 for `MP_pm`, both
above the 2.71 needed for bounded 90% sets). The AR sets are about as wide as the moving
block bootstrap bands (median width ratio 0.97–0.98). With `MP_pm`, the fall in HICP stays
significant at 90% at 12 months (−0.48%, AR set −1.24% to −0.02%) and is borderline at 24
months (upper end −0.00%). So the main findings do not depend on assuming a strong
instrument.

![Anderson-Rubin sets](figures/ar_sets.png)

**LP-IV (Robustness 7).** *Why:* it uses the instrument without any VAR dynamics, so it is
the least restrictive check. 2SLS of each variable at t+h on the 1-year yield at t,
instrumented by the surprise, with 12 lags of all variables as controls; Newey–West
standard errors. *Result:* on the VAR's sample the impact responses equal the proxy VAR's
(by construction, checked to 4e-10). Within the first year the shapes agree: HICP after 12 months −0.23%
for OIS 1Y (68% significant), stocks rise with OIS 1Y and fall on impact with `MP_pm`
(−3.3%, 68% significant). Beyond a year LP-IV is very noisy and drifts (e.g. HICP
turns positive), the usual bias–variance trade-off of local projections. First-stage
F (Newey–West): 44.7 for OIS 1Y, 15.2 for `MP_pm`.

![LP-IV](figures/lp_iv.png)

**Heteroskedasticity (Robustness 8).** *Why:* it identifies the shock only from the higher
volatility of rates on ECB meeting days, so it does not need the surprise to measure the
shock without error. Daily changes of the 1-year Bund yield on the 315 meeting days are
compared with the same weekday a week earlier. *Result:* **not identified.** The variance
on meeting days is only 1.19 times that on control days (Brown–Forsythe p = 0.99), and
the stacked IV's first-stage F is 0.04. Känzig's version works because OPEC
announcements make oil futures far more volatile than on control days; ECB meetings barely
change the daily volatility of the 1-year Bund yield, since much policy news is expected or
arrives on other days. This is a documented negative result, not evidence against the
baseline.

![Heteroskedasticity](figures/hetero.png)

### Figures

Regenerate with `Rscript R/make_figures.R` (R) and `python python/run_ea.py` (Python).

| File | Shows |
|---|---|
| `figures/irf_p12.png` | baseline, VAR(12), 1999–2025, OIS 1Y instrument |
| `figures/info_effect.png` | OIS 1Y vs JK `pc1_hf` vs JK `MP_pm` as instrument |
| `figures/robust_spread.png` | German corporate spread vs euro BBB OAS, 1999–2016 |
| `figures/python_info_effect.png` | same as `info_effect.png`, produced by the Python port |
| `figures/lp_vs_var.png` | VAR vs local projections on the shock series, OIS 1Y and `MP_pm` |
| `figures/ar_sets.png` | Anderson–Rubin 90% sets vs moving block bootstrap 90% bands |
| `figures/lp_iv.png` | LP-IV (68% and 90% bands) vs proxy VAR |
| `figures/hetero.png` | daily 1-year yield changes, meeting days vs control days |

### Archive

`archive/` keeps files from the first version for reference only: the old dataset with
gaps (`data_final.csv`), the old IRF plots, and the old data-profiling report. They are
not used by any script.

## Possible extensions

All planned steps are done (v1.0). Open questions for later work:

- Heteroskedasticity identification with intraday windows around the press release and
  press conference and matching control windows (needs tick data, not freely available).
- AR sets for LP-IV, and Bayesian VAR or penalised local projections, which Li,
  Plagborg-Møller & Wolf (2024) find attractive when precision matters.

## References

- Altavilla, C., Brugnolini, L., Gürkaynak, R. S., Motto, R., Ragusa, G. (2019). Measuring euro area monetary policy. *Journal of Monetary Economics*. https://doi.org/10.1016/j.jmoneco.2019.08.016
- Balogun, N. (2020). Empirical Analysis of the Impact of Monetary Policy in the Euro Area. Master thesis, NOVA School of Business and Economics.
- Gertler, M., Karadi, P. (2015). Monetary Policy Surprises, Credit Costs, and Economic Activity. *AEJ: Macroeconomics*. https://www.aeaweb.org/articles?id=10.1257/mac.20130329
- Jarociński, M., Karadi, P. (2020). Deconstructing Monetary Policy Surprises — The Role of Information Shocks. *AEJ: Macroeconomics*. https://doi.org/10.1257/mac.20180090
- Jentsch, C., Lunsford, K. G. (2019). The Dynamic Effects of Personal and Corporate Income Tax Changes in the United States: Comment. *American Economic Review*. https://doi.org/10.1257/aer.20162011
- Jordà, Ò. (2005). Estimation and Inference of Impulse Responses by Local Projections. *American Economic Review*. https://doi.org/10.1257/0002828053828518
- Känzig, D. R. (2021). The Macroeconomic Effects of Oil Supply News: Evidence from OPEC Announcements. *American Economic Review*. https://doi.org/10.1257/aer.20190964 (code: https://github.com/dkaenzig/replicationOilSupplyNews)
- Kilian, L. (1998). Small-Sample Confidence Intervals for Impulse Response Functions. *Review of Economics and Statistics*.
- Li, D., Plagborg-Møller, M., Wolf, C. K. (2024). Local Projections vs. VARs: Lessons from Thousands of DGPs. *Journal of Econometrics*, 244(2). Working paper: https://arxiv.org/abs/2104.00655
- Mertens, K., Ravn, M. O. (2013). The Dynamic Effects of Personal and Corporate Income Tax Changes in the United States. *American Economic Review*. https://doi.org/10.1257/aer.103.4.1212
- Montiel Olea, J. L., Stock, J. H., Watson, M. W. (2021). Inference in Structural Vector Autoregressions Identified with an External Instrument. *Journal of Econometrics*, 225(1), 74–87. https://doi.org/10.1016/j.jeconom.2020.05.014
- Nakamura, E., Steinsson, J. (2018). High-Frequency Identification of Monetary Non-Neutrality: The Information Effect. *Quarterly Journal of Economics*, 133(3), 1283–1330.
- Plagborg-Møller, M., Wolf, C. K. (2021). Local Projections and VARs Estimate the Same Impulse Responses. *Econometrica*, 89(2), 955–980. https://doi.org/10.3982/ECTA17813
- Rigobon, R. (2003). Identification through Heteroskedasticity. *Review of Economics and Statistics*, 85(4), 777–792.
- Rigobon, R., Sack, B. (2004). The Impact of Monetary Policy on Asset Prices. *Journal of Monetary Economics*, 51(8), 1553–1575.
- Stock, J. H., Watson, M. W. (2018). Identification and Estimation of Dynamic Causal Effects in Macroeconomics Using External Instruments. *Economic Journal*, 128(610), 917–948. https://doi.org/10.1111/ecoj.12593
