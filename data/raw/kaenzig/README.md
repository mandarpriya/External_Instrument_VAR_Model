# Känzig (2021) oil supply news data, exported to CSV

Source: https://github.com/dkaenzig/replicationOilSupplyNews (CC0 1.0), files
`data/OilDataM.mat` and `data/OilSurprisesMLog.mat` (variable `oilProxiesWTIM`).

- `kaenzig_oil_data_monthly.csv`: date, POIL (WTI spot), OILPROD, OILSTOCKS, WORLDIP, IP (U.S.), CPI (U.S.), levels.
- `kaenzig_oil_surprises_monthly.csv`: monthly oil price surprises around OPEC announcements,
  1974-01 to 2017-12 (0 = no announcement): futures front to 12-month contract, spot,
  `pc_1to12m` (first principal component of the 1-12 month futures; his baseline instrument,
  `ncontract = 15`) and `pc_spot_0to12m`.

His VAR uses 100 x log of each series, with the real oil price = 100 x log(POIL) - 100 x log(CPI/100).
