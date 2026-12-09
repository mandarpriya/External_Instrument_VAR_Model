# External_Instrument_VAR_Model

Proxy SVAR (external-instrument VAR) for euro-area monetary policy, identified with
high-frequency surprises around ECB Governing Council announcements, in the spirit of
[Gertler & Karadi (2015)](https://www.aeaweb.org/articles?id=10.1257/mac.20130329).
The specification follows earlier applications to the euro area (e.g. Balogun 2020);
this repository rebuilds the dataset from public sources without gaps, corrects the
sample construction, and adds lag-length, spread and information-effect robustness
following Jarociński & Karadi (2020).
The analysis is in R. A Python port is in progress.

## Method

- **Reduced form:** monthly VAR in levels with a constant, estimated by OLS.
  Baseline: 12 lags, as in Gertler & Karadi; 2 lags (Schwarz criterion) as a comparison.
- **Identification:** external instrument / 2SLS (Mertens & Ravn 2013; Gertler & Karadi 2015).
  The instrument is the monthly sum of 1-year OIS surprises in the ECB monetary event window.
  The shock is normalised to a 25bp rise in the 1-year Bund yield on impact.
- **Inference:** wild bootstrap (Rademacher weights applied jointly to the VAR residuals
  and the instrument, data rebuilt recursively, shock re-identified in every draw),
  68% and 90% bands. Optional Kilian (1998) bias-corrected bootstrap.
- **Diagnostics:** HAC-robust first-stage F test for instrument strength.

The code is base R in [`R/proxy_svar.R`](R/proxy_svar.R): `var_ols`, `identify_proxy`,
`irf_from_impact`, `proxy_svar`, `wild_bootstrap`.

## Data

Monthly, **1999-01 to 2025-09, 321 observations, no gaps.**

| Variable | Transformation | Source |
|---|---|---|
| Industrial production excl. construction (sa) | log | ECB Data Portal `STS.M.I9.Y.PROD.NS0020.4.000` |
| HICP overall index (sa) | log | ECB Data Portal `ICP.M.U2.Y.000000.3.INX` |
| Euro Stoxx 50, monthly average | log | ECB Data Portal `FM.M.U2.EUR.DS.EI.DJES50I.HSTA` |
| 1-year German government yield (`de1y`) | % p.a., end of month | Bundesbank, Svensson zero-coupon curve, `BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A` |
| Corporate spread (`corp_spread`) | corporate minus public-sector bond yield, pp | Bundesbank `BBSIS.M.I.UMR.RD.EUR.X2000.B.A.A.R.A.A._Z._Z.A` and `…S13.B.A.A.R.A.A._Z._Z.A` |
| Instrument (`ois_1y`, also `ois_6m`, `stoxx50_hf`) | monthly sum of surprises, **0 in months without a meeting** | EA-MPD, Altavilla et al. (2019), "Monetary Event Window" |
| Information-effect shocks (`pc1_hf`, `MP_pm`, `CBI_pm`) | monthly | Jarociński & Karadi, [jkshocks_update_ecb](https://github.com/marekjarocinski/jkshocks_update_ecb) (CC BY 4.0) |

Notes on construction:

- **No dropped months.** Since 2015 the ECB meets every six weeks, so some months have no
  announcement. Those months get a zero surprise. Dropping them (as a `dropna()` after
  merging the instrument does) removes 37 months and makes the VAR lags inconsistent.
- **End-of-month 1-year yield.** The instrument sums all surprises within the month, so the
  rate has to be measured after the last meeting of the month. With a monthly average the
  first-stage F roughly halves. The monthly average is kept as `de1y_avg`.
- **Spread.** FRED now limits the ICE BofA euro spreads to the last three years, so the
  baseline uses a free German proxy from the Bundesbank. It is cruder than a euro-area BBB
  spread (Germany only, all ratings, maturity mismatch; scope change in May 2020).
  Robustness 3 compares it with the euro BBB OAS for 1999–2016.

## Repository structure

```
R/proxy_svar.R                     estimation, identification, wild bootstrap
VAR_External_Instrument_ECB.Rmd    full analysis (baseline + robustness)
data/build_data.R                  builds data/data_var.csv from the raw downloads
data/build_de1y.R                  1-year yield: daily Bundesbank values -> monthly
data/build_instrument.R            EA-MPD surprises -> monthly instrument
data/data_var.csv                  final dataset used in the Rmd
data/jk_shocks_ecb_m.csv           Jarociński–Karadi monthly shocks (CC BY 4.0)
data/data_final.csv                old dataset (with gaps), kept for reference only
```

## How to reproduce

1. Put the raw downloads into `data/` (file names as downloaded; the scripts find the
   ECB and Bundesbank files by their series keys): the three ECB Data Portal CSVs, the
   three Bundesbank CSVs and `Dataset_EA-MPD-update.xlsx`.
2. From the repository root: `Rscript data/build_data.R`.
   The script stops with an error if a month or a value is missing.
3. Knit `VAR_External_Instrument_ECB.Rmd`.

R packages: `tidyverse`, `vars` (lag selection only), `sandwich`, `lmtest`, `readxl`, `skimr`.
Robustness 3 also needs the Jarociński & Karadi (2020) replication files in
`data/Karadi-Jaronski-Data/` (kept local, not in the repository).

## Validation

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
| HAC first-stage F | 18.1 | 9.8 |
| Euro Stoxx 50 on impact | +2.1% | −3.0% |
| Corporate spread on impact | −0.02 pp | +0.05 pp |
| Industrial production, month 1 | −0.4% | −1.7% |
| HICP after 2 years | −0.3% | −0.7% |

- With 12 lags there is **no price puzzle**; with 2 lags it reappears.
- With the plain OIS surprise, stock prices **rise** and spreads **fall** after a tightening.
  This is the central-bank information effect (Jarociński & Karadi 2020). Using the pure
  monetary policy shock as instrument, all responses have the signs theory predicts.
- Caveat: `MP_pm` is a borderline instrument for the 1-year rate (F ≈ 10), so its
  bootstrap bands may be too narrow.

## Next steps

- Weak-instrument-robust confidence sets (Anderson–Rubin / Montiel Olea, Stock & Watson).
- Python port of `R/proxy_svar.R`, validated against the R results above.
- Känzig's approach: https://papers.ssrn.com/sol3/papers.cfm?abstract_id=3185839

## References

- Altavilla, C., Brugnolini, L., Gürkaynak, R. S., Motto, R., Ragusa, G. (2019). Measuring euro area monetary policy. *Journal of Monetary Economics*. https://doi.org/10.1016/j.jmoneco.2019.08.016
- Balogun, N. (2020). Empirical Analysis of the Impact of Monetary Policy in the Euro Area. Master thesis, NOVA School of Business and Economics.
- Gertler, M., Karadi, P. (2015). Monetary Policy Surprises, Credit Costs, and Economic Activity. *AEJ: Macroeconomics*. https://www.aeaweb.org/articles?id=10.1257/mac.20130329
- Jarociński, M., Karadi, P. (2020). Deconstructing Monetary Policy Surprises — The Role of Information Shocks. *AEJ: Macroeconomics*. https://doi.org/10.1257/mac.20180090
- Kilian, L. (1998). Small-Sample Confidence Intervals for Impulse Response Functions. *Review of Economics and Statistics*.
- Mertens, K., Ravn, M. O. (2013). The Dynamic Effects of Personal and Corporate Income Tax Changes in the United States. *American Economic Review*. https://doi.org/10.1257/aer.103.4.1212
