# Build the monthly 1-year German government yield from the Bundesbank download
# Series: BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A
#         Zinsstrukturkurve (Svensson-Methode), boersennotierte Bundeswertpapiere,
#         1 Jahr Restlaufzeit, Tageswerte (zero-coupon, % p.a.)
# Output: data/de1y_bundesbank_monthly.csv (monthly average of daily values)

library(dplyr)
library(readr)

raw <- read_delim(
  "data/raw/BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A.csv",
  delim = ";", skip = 9, col_names = c("day", "value", "flag"),
  col_types = cols(.default = col_character()),
  locale = locale(encoding = "UTF-8")
)

de1y <- raw |>
  mutate(day   = as.Date(day),
         value = parse_number(value, na = ".", locale = locale(decimal_mark = ","))) |>
  filter(!is.na(day), !is.na(value)) |>
  mutate(date = as.Date(format(day, "%Y-%m-01"))) |>
  group_by(date) |>
  summarise(de1y_bbk = mean(value), n_days = n(), de1y_bbk_eom = last(value),
            .groups = "drop")

write_csv(de1y, "data/de1y_bundesbank_monthly.csv")
de1y
