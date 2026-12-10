# Build the complete monthly VAR dataset from the raw downloads in data/
# Run from the repository root:  Rscript data/build_data.R
#
# Raw files (all in data/raw/, names as downloaded):
#   ECB Data Portal  STS.M.I9.Y.PROD.NS0020.4.000   industrial production excl. construction (sa)
#   ECB Data Portal  ICP.M.U2.Y.000000.3.INX        HICP overall index (sa)
#   ECB Data Portal  FM.M.U2.EUR.DS.EI.DJES50I.HSTA Euro Stoxx 50, monthly average
#   Bundesbank       BBSIS.D.I.ZST.ZI...R01XX       1-year zero-coupon Bund yield (daily)   -> build_de1y.R
#   Bundesbank       BBSIS.M.I.UMR.RD.EUR.X2000...  yield on corporate bonds (non-MFIs), monthly average
#   Bundesbank       BBSIS.M.I.UMR.RD.EUR.S13...    yield on public sector bonds, monthly average
#   EA-MPD           Dataset_EA-MPD-update.xlsx     high-frequency surprises       -> build_instrument.R
#
# Output: data/data_var.csv, one row per month, no gaps:
#   date, IP, HICP, de1y (end of month), eurostoxx50 (IP, HICP, Stoxx in logs), corp_spread (pp),
#   ois_1y, ois_6m, stoxx50_hf (monthly sums of surprises, 0 if no ECB meeting)

library(dplyr)
library(readr)

source("data/build_de1y.R")        # -> data/de1y_bundesbank_monthly.csv
source("data/build_instrument.R")  # -> data/instrument_monthly.csv

# ---- helpers ---------------------------------------------------------------
# ECB Data Portal CSVs have generic file names; find each one by the series key in its header
read_ecb <- function(key, name) {
  files <- list.files("data/raw", pattern = "^ECB Data Portal.*\\.csv$", full.names = TRUE)
  hit <- files[vapply(files, \(f) grepl(key, readLines(f, n = 1), fixed = TRUE), logical(1))]
  if (length(hit) != 1) stop("Expected one ECB file with series ", key, ", found ", length(hit))
  read_csv(hit, col_types = cols(.default = col_character())) |>
    select(DATE = 1, value = 3) |>
    transmute(date = as.Date(format(as.Date(DATE), "%Y-%m-01")),
              !!name := as.numeric(value))
}

# Bundesbank monthly series. Two download formats exist:
#  (a) classic page download, file named after the key: 9 header lines, then
#      "YYYY-MM;value;flag" with decimal comma ("." = no value)
#  (b) new time-series database "Export options -> CSV" (any file name): SDMX-style
#      CSV with columns BBK_ID, TIME_PERIOD, OBS_VALUE, OBS_STATUS (N = not available)
read_bbk_monthly <- function(key, name) {
  f <- file.path("data/raw", paste0(key, ".csv"))
  if (file.exists(f)) {
    return(
      read_delim(f, delim = ";", skip = 9, col_names = c("month", "value", "flag"),
                 col_types = cols(.default = col_character())) |>
        transmute(date = as.Date(paste0(month, "-01")),
                  !!name := parse_number(value, na = ".", locale = locale(decimal_mark = ","))) |>
        filter(!is.na(date))
    )
  }
  files <- list.files("data/raw", pattern = "\\.csv$", full.names = TRUE)
  sdmx  <- files[vapply(files, \(x) {
    l <- readLines(x, n = 2, warn = FALSE)
    length(l) == 2 && grepl("BBK_ID", l[1]) && grepl(key, l[2], fixed = TRUE)
  }, logical(1))]
  if (length(sdmx) != 1) stop("Expected one Bundesbank file for ", key, ", found ", length(sdmx))
  read_csv(sdmx, col_types = cols(.default = col_character())) |>
    filter(BBK_ID == key) |>
    transmute(date = as.Date(paste0(TIME_PERIOD, "-01")),
              !!name := if_else(coalesce(OBS_STATUS, "") == "N", NA_real_,
                                as.numeric(OBS_VALUE))) |>
    filter(!is.na(date))
}

# ---- read --------------------------------------------------------------------
ip    <- read_ecb("STS.M.I9.Y.PROD.NS0020.4.000",   "ip_index")
hicp  <- read_ecb("ICP.M.U2.Y.000000.3.INX",        "hicp_index")
stoxx <- read_ecb("FM.M.U2.EUR.DS.EI.DJES50I.HSTA", "stoxx_index")
corp  <- read_bbk_monthly("BBSIS.M.I.UMR.RD.EUR.X2000.B.A.A.R.A.A._Z._Z.A", "yield_corp")
publ  <- read_bbk_monthly("BBSIS.M.I.UMR.RD.EUR.S13.B.A.A.R.A.A._Z._Z.A",   "yield_public")
# 1-year rate at the END of the month: the instrument is a plain monthly sum of
# surprises, so the rate must be measured after all of the month's meetings.
# (A monthly average only partly reflects a late-month surprise; with it the
# first-stage F roughly halves.) The monthly average is kept as de1y_avg.
de1y  <- read_csv("data/de1y_bundesbank_monthly.csv", show_col_types = FALSE) |>
  select(date, de1y = de1y_bbk_eom, de1y_avg = de1y_bbk)
instr <- read_csv("data/instrument_monthly.csv", show_col_types = FALSE) |>
  select(date, ois_1y, ois_6m, stoxx50_hf = stoxx50)

# ---- merge by month and transform -------------------------------------------
# Logs as in the thesis and in data_final.csv (log levels, not x100)
merged <- ip |>
  full_join(hicp,  by = "date") |>
  full_join(stoxx, by = "date") |>
  full_join(corp,  by = "date") |>
  full_join(publ,  by = "date") |>
  full_join(de1y,  by = "date") |>
  full_join(instr, by = "date") |>
  arrange(date) |>
  mutate(IP          = log(ip_index),
         HICP        = log(hicp_index),
         eurostoxx50 = log(stoxx_index),
         corp_spread = yield_corp - yield_public)

vars_needed <- c("IP", "HICP", "de1y", "eurostoxx50", "corp_spread", "ois_1y")

# Sample: from 1999-01 to the last month in which every variable is available
start <- as.Date("1999-01-01")
end   <- merged |>
  filter(if_all(all_of(vars_needed), \(v) !is.na(v))) |>
  pull(date) |> max()

data_var <- merged |>
  filter(date >= start, date <= end) |>
  select(date, IP, HICP, de1y, eurostoxx50, corp_spread, ois_1y, ois_6m, stoxx50_hf, de1y_avg)

# ---- checks ----------------------------------------------------------------------
expected <- seq(start, end, by = "month")
missing_months <- setdiff(format(expected), format(data_var$date))
if (length(missing_months) > 0) stop("Months missing: ", paste(missing_months, collapse = ", "))
if (anyNA(data_var[, vars_needed])) {
  print(data_var[!complete.cases(data_var[, vars_needed]), ])
  stop("Missing values inside the sample")
}

write_csv(data_var, "data/data_var.csv")
cat("data/data_var.csv:", nrow(data_var), "months,",
    format(start), "to", format(end), "- no gaps, no missing values\n")
