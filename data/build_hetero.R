# Daily data for identification through heteroskedasticity (Rigobon 2003;
# Rigobon & Sack 2004; Nakamura & Steinsson 2018), as in Kaenzig (2021),
# runRigobonVAR.m, but with daily rather than intraday data.
#
# Treatment: daily change in the 1-year Bund yield on each ECB Governing Council
#            meeting day (dates from EA-MPD, Altavilla et al. 2019)
# Control:   daily change on the same weekday one week earlier (no meeting that day)
# Daily change = yield on the day minus yield on the previous trading day, in bp.
#
# Inputs:  data/raw/BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A.csv
#          data/raw/Dataset_EA-MPD-update.xlsx (sheet "Monetary Event Window")
# Outputs: data/hetero_days.csv     one row per meeting / control day
#          data/hetero_monthly.csv  monthly sums, every month (0 = no such day)
# Run from the repository root: Rscript data/build_hetero.R

library(dplyr)
library(readr)
library(readxl)

raw <- read_delim(
  "data/raw/BBSIS.D.I.ZST.ZI.EUR.S1311.B.A604.R01XX.R.A.A._Z._Z.A.csv",
  delim = ";", skip = 9, col_names = c("day", "value", "flag"),
  col_types = cols(.default = col_character()), locale = locale(encoding = "UTF-8"))

yld <- raw |>
  mutate(day = as.Date(day),
         value = parse_number(value, na = ".", locale = locale(decimal_mark = ","))) |>
  filter(!is.na(day), !is.na(value)) |>
  arrange(day) |>
  mutate(change_bp = 100 * (value - lag(value)))          # vs previous trading day

parse_mpd_date <- function(x) {          # Excel serial numbers to 2023, dd/mm/yyyy after
  out <- as.Date(rep(NA_real_), origin = "1970-01-01")
  serial <- grepl("^[0-9.]+$", x)
  out[serial]  <- as.Date(as.numeric(x[serial]), origin = "1899-12-30")
  out[!serial] <- as.Date(x[!serial], format = "%d/%m/%Y")
  out
}
meetings <- read_excel("data/raw/Dataset_EA-MPD-update.xlsx",
                       sheet = "Monetary Event Window", col_types = "text") |>
  transmute(day = parse_mpd_date(date)) |>
  filter(!is.na(day))

treat <- meetings |>
  inner_join(yld, by = "day") |>
  transmute(day, type = "meeting", change_bp)
ctrl <- meetings |>
  transmute(day = day - 7) |>
  filter(!day %in% meetings$day) |>
  inner_join(yld, by = "day") |>
  transmute(day, type = "control", change_bp)

days <- bind_rows(treat, ctrl) |> filter(!is.na(change_bp)) |> arrange(day)
write_csv(days, "data/hetero_days.csv")

monthly_sum <- function(df, name) df |>
  mutate(date = as.Date(format(day, "%Y-%m-01"))) |>
  group_by(date) |>
  summarise("{name}" := sum(change_bp), "n_{name}" := n(), .groups = "drop")

grid <- tibble(date = seq(as.Date(format(min(days$day), "%Y-%m-01")),
                          as.Date(format(max(days$day), "%Y-%m-01")), by = "month"))
monthly <- grid |>
  left_join(monthly_sum(filter(days, type == "meeting"), "meeting"), by = "date") |>
  left_join(monthly_sum(filter(days, type == "control"), "control"), by = "date") |>
  mutate(across(-date, \(v) coalesce(v, 0)))
write_csv(monthly, "data/hetero_monthly.csv")

v <- tapply(days$change_bp, days$type, var)
cat("Meeting days:", sum(days$type == "meeting"), " control days:", sum(days$type == "control"), "\n")
cat("Variance ratio meeting / control:", round(v["meeting"] / v["control"], 2), "\n")
cat("Months:", nrow(monthly), format(min(monthly$date)), "to", format(max(monthly$date)), "\n")
